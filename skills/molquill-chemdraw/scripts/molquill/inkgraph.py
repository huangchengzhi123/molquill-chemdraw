"""Recover draft graphs from measured strokes. Any uncertainty remains visible for review."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdDepictor

from .abbreviations import DIRECTIONAL, LEFT_FORMS, PATTERNS
from .chemistry import (
    allene_center,
    allene_terminal,
    canonical,
    check_scope,
    equivalent_ligand,
    imine_at,
)
from .glyphs import glyphs, words
from .ink import (
    classify,
    cumulenes,
    hatch,
    join_gaps,
    merge_orders,
    norm,
    outline,
    perp,
    triples,
    unit,
)
from .schema import Item

# Key = visible spelling in page reading order. Value = structural spelling, anchor character.
REVERSED = {
    "NC": ("CN", -1),
    "OHC": ("CHO", -1),
    "HO2C": ("CO2H", -1),
    "HOOC": ("COOH", -1),
    "t-BuPh2SiO": ("OSiPh2t-Bu", -1),
    "t-BuO": ("Ot-Bu", -1),
    "TfO": ("OTf", -1),
    "H3C": ("CH3", -1),
    "Me3Si": ("SiMe3", -2),
    "BnMe2Si": ("SiMe2Bn", -2),
    "Et3Si": ("SiEt3", -2),
    "Et3SiO": ("OSiEt3", -1),
    "H3CO": ("OCH3", -1),
    "EtO2C": ("CO2Et", -1),
    "EtOOC": ("COOEt", -1),
    "O2N": ("NO2", -1),
    "HO": ("O", -1),
    "NH": ("N", 0),
    "HN": ("N", -1),
    "H2N": ("N", -1),
    "NH2": ("N", 0),
    "OH": ("O", 0),
    "SH": ("S", 0),
    "HS": ("S", -1),
    "MeO": ("OMe", -1),
    "EtO": ("OEt", -1),
    "BnO": ("OBn", -1),
    "BzO": ("OBz", -1),
    "MeOOC": ("COOMe", -1),
    "MeO2C": ("CO2Me", -1),
    "Cy2P": ("PCy2", -1),
    "t-BuNH": ("NHt-Bu", -2),
    "tBuNH": ("NHt-Bu", -2),
    "NHtBu": ("NHt-Bu", 0),
    "BocHN": ("NHBoc", -1),
    "AcHN": ("NHAc", -1),
    "TBSO": ("OTBS", -1),
    "TMSO": ("OTMS", -1),
    "AcO": ("OAc", -1),
    "AllylO": ("OAllyl", -1),
    "AIIyIO": ("OAllyl", -1),
    "PMBO": ("OPMB", -1),
    "TrO": ("OTr", -1),
    "PMPO": ("OPMP", -1),
    "BnHN": ("NHBn", -1),
    "TrocHN": ("NHTroc", -1),
    "FmocHN": ("NHFmoc", -1),
    "TolS": ("STol", -1),
    "SToI": ("STol", 0),
    "MOMO": ("OMOM", -1),
    "TBDPSO": ("OTBDPS", -1),
}
ATOMS = {"H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Br", "I", "Se", "As"}


@dataclass
class Node:
    xy: np.ndarray
    label: str = "C"
    color: str = "#000000"
    glyph: int | None = None
    spelling: str = ""
    edges: list = field(default_factory=list)
    charge: int = 0
    radical: bool = False
    perspective: str = ""


@dataclass
class Sketch:
    nodes: list
    links: list
    notes: list
    labels: list
    ignored: list
    width: float
    released: list = field(default_factory=list)
    label_bounds: dict = field(default_factory=dict)
    hydrochloride: np.ndarray | None = None

    def summary(self):
        return {
            "notes": list(self.notes),
            "read_labels": self.labels,
            "unclassified_paths": self.ignored,
            "returned_to_text": self.released,
            "vertices": [
                {
                    "xy": n.xy.round(5).tolist(),
                    "label": n.label,
                    "degree": len(n.edges),
                    **({"spelling": n.spelling} if n.spelling and n.spelling != n.label else {}),
                    **({"charge": n.charge} if n.charge else {}),
                    **({"radical": 1} if n.radical else {}),
                }
                for n in self.nodes
            ],
            "bonds": [
                {"from": a, "to": b, "kind": e.kind, "double": e.double, "paths": list(e.ids)}
                for a, b, e in self.links
            ],
        }


def _occluded(lines, notes):
    """Keep two almost coincident ring edges distinct across a clipped, lighter bond."""
    joints = {}
    for s in lines:
        if s.double != "center" or s.color == "#000000":
            continue
        blockers = [
            e
            for e in lines
            if e.kind == "bold"
            and e.color != s.color
            and abs(e.u @ s.u) > 0.96
            and norm(s.mid - e.mid) < 0.20
        ]
        if len(blockers) != 1:
            continue
        picks = []
        for side, pt in enumerate((s.a, s.b)):
            opts = []
            for other in lines:
                if other.kind != "plain" or other.double or abs(other.u @ s.u) > 0.93:
                    continue
                for j, q in enumerate((other.a, other.b)):
                    if norm(pt - q) > 0.45:
                        continue
                    v = other.u * (1 if j else -1)
                    u = s.u * (1 if side else -1)
                    dt, ds = np.linalg.solve(np.stack([u, -v], axis=1), q - pt)
                    if 0.02 < dt < 0.36 and 0.02 < ds < 0.34:
                        opts.append((other.ids, j, pt + u * dt))
            if len(opts) == 1:
                picks.append(opts[0])
        if len(picks) != 2 or picks[0][0] == picks[1][0]:
            continue
        for k, (ids, j, xy) in enumerate(picks):
            n = Node(xy)
            joints[s.ids, k] = n
            joints[ids, j] = n
        notes.append(f"Review clipped junctions beside path {s.ids[0]}.")
    return joints


def _paired_stems(raw, width, *, discovery=False):
    """A short carbonyl stroke can resemble the letter I. Check its companion."""
    paired = set()
    thin = [
        e
        for e in raw.values()
        if e
        and 0.29 < e.length < 1.29
        and 0.55 * width < min(e.w0, e.w1)
        and max(e.w0, e.w1) < 1.28 * width
    ]
    if len(thin) > (1050 if discovery else 700):
        raise ValueError("Too many thin strokes in this region")
    centers = np.array([e.mid for e in thin])
    for e in thin:
        if e.length > 0.74:
            continue
        for index in np.flatnonzero((np.abs(centers - e.mid) < 0.31).all(1)):
            other = thin[index]
            if other.length < e.length or abs(e.u @ other.u) < 0.997:
                continue
            delta = other.mid - e.mid
            if 0.115 < abs(delta @ perp(e.u)) < 0.26 and abs(delta @ e.u) < 0.145:
                paired.update(e.ids)
                break
    return paired


def _separate_termini(word, strokes):
    """Split crowded labels only if two different tapers point at the two anchors."""
    text = "".join(g.char for g in word)
    if text[:2] not in {"Me", "Et", "Ph", "Bn"} or text[2:] not in {"OH", "NH2", "SH"}:
        return False
    if max(g.score for g in word) > 0.18:
        return False

    def aims(edge, letter):
        delta = letter.pos - edge.b
        return 0.16 < delta @ edge.u < 0.53 and abs(delta @ perp(edge.u)) < 0.085

    near = [edge for edge in strokes if aims(edge, word[0])]
    other = [edge for edge in strokes if aims(edge, word[2])]
    return len(near) == len(other) == 1 and norm(near[0].a - other[0].a) > 0.38


def _chemical_words(gs, part, fs, tapers=()):
    """Read explicit parentheses in condensed, triply substituted carbon groups."""
    tokens = []
    for w in words(gs, fs, gap=0.20):
        while (
            len(w) > 1
            and w[0].char.isdigit()
            and w[0].mark.color != w[-1].mark.color
            and w[0].size < 0.91 * fs
        ):
            # A small locant in a contrasting colour precedes a bond label.
            tokens.append(w[:1])
            w = w[1:]
        if (
            "".join(g.char for g in w) == "CH3O"
            and w[3].base - w[0].base > 0.24 * fs
            and abs(w[0].base - w[1].base) < 0.09 * fs
        ):
            # Distinct methyl and ring oxygen on adjacent lines of a projection.
            tokens.extend((w[:3], w[3:]))
        elif tapers and _separate_termini(w, tapers):
            tokens.extend((w[:2], w[2:]))
        elif "".join(g.char for g in w) == "HCH3" and abs(w[0].base - w[1].base) > 0.13 * fs:
            tokens.extend((w[:1], w[1:]))
        else:
            tokens.append(w)
    skip = set()
    for i, w in enumerate(tokens):
        if i in skip:
            continue
        s = "".join(g.char for g in w)
        # A capital I and lowercase l are identical stems in many figures.
        if s == "CI" and abs(w[0].base - w[1].base) < 0.06 * fs and w[1].mark.ext[0] < 0.15 * fs:
            s = "Cl"
        if (
            s == "ZnCI"
            and w[-1].mark.ext[0] < 0.16 * fs
            and abs(w[-1].base - w[-2].base) < 0.06 * fs
        ):
            s = "ZnCl"
        if s == "CCI3" and w[2].mark.ext[0] < 0.15 * fs and w[3].pos[1] > w[2].pos[1] + 0.13 * fs:
            s = "CCl3"
        if (
            s in ("CI2BnO", "OBnCI2")
            and w[s.index("I")].mark.ext[0] < 0.15 * fs
            and w[s.index("2")].pos[1] - w[s.index("I")].pos[1] > 0.12 * fs
        ):
            s = s.replace("CI", "Cl")
        if s in ("C", "Si"):
            followers = sorted(
                [
                    (j, t)
                    for j, t in enumerate(tokens)
                    if j != i
                    and 0 < t[0].pos[0] - w[0].pos[0] < 3.6 * fs
                    and abs(t[0].pos[1] - w[0].pos[1]) < 0.43 * fs
                ],
                key=lambda z: z[1][0].pos[0],
            )
            if "".join(g.char for _, t in followers[:2] for g in t) == "OEt3":
                extra = [g for _, t in followers[:2] for g in t]
                pairs = [(w[-1], extra[0]), (extra[-2], extra[-1])]
                if all(
                    any(
                        p.curved
                        and 0.75 * fs < p.ext[1] < 1.1 * fs
                        and p.ext[0] < 0.32 * fs
                        and left.pos[0] < p.mid[0] < right.pos[0]
                        and abs(p.mid[1] - left.pos[1]) < 0.34 * fs
                        for p in part
                    )
                    for left, right in pairs
                ):
                    w = w + extra
                    s += "(OEt)3"
                    skip.update(j for j, t in followers[:2])
        yield w, s


def _protecting_ends(nodes, observations, boxes, labels, notes):
    """A short bond can end on a centred or right-justified protecting group.

    Require an actual, three-connected ring nitrogen, a single isolated stub
    and an independently read word. Never infer a group from an empty tip.
    """
    words = {v["path"]: v for v in labels}
    names = {"Boc", "TIPS", "TBS", "Cbz", "Bn", "PMB", "Ac", "Ts"}
    free = [
        n
        for n in observations
        if n.label in names
        and not n.edges
        and n.glyph in boxes
        and n.glyph in words
        and words[n.glyph]["worst_error"] < 0.20
    ]
    if not free:
        return
    matches = []
    for tail in nodes:
        if tail.label != "C" or tail.glyph is not None or len(tail.edges) != 1:
            continue
        i, bond = tail.edges[0]
        anchor = nodes[i]
        if (
            anchor.label != "N"
            or anchor.spelling != "N"
            or len(anchor.edges) != 3
            or bond.double
            or bond.kind != "plain"
        ):
            continue
        # The two other N bonds must close a ring without the N.
        # A free word next to an acyclic N-methyl group is not enough.
        ring_neighbors = [j for j, _ in anchor.edges if nodes[j] is not tail]
        if len(set(ring_neighbors)) != 2:
            continue
        start, goal = ring_neighbors
        seen = {i, start}
        pending = [start]
        while pending and goal not in seen:
            for j, _ in nodes[pending.pop()].edges:
                if j not in seen:
                    seen.add(j)
                    pending.append(j)
        if goal not in seen:
            continue
        v = tail.xy - anchor.xy
        if not 0.40 < norm(v) < 0.84:
            continue
        axis = unit(v)
        for label in free:
            lo, hi = boxes[label.glyph]
            middle = (lo + hi) * 0.5
            if abs(axis[0]) < 0.28:
                endpoint = middle
            elif axis[0] < -0.35:
                endpoint = np.array([hi[0] - 0.47 * (hi[1] - lo[1]), middle[1]])
            else:
                continue
            delta = endpoint - tail.xy
            if (
                0.13 < delta @ axis < 0.59
                and abs(delta @ perp(axis)) < 0.19
                and 0.73 < norm(endpoint - anchor.xy) < 1.43
            ):
                matches.append((tail, label, endpoint))
    for tail, label, endpoint in matches:
        if sum(t is tail or g is label for t, g, _ in matches) != 1:
            continue
        tail.xy = endpoint.copy()
        tail.label = label.label
        tail.spelling = label.spelling
        tail.glyph = label.glyph
        tail.color = label.color
        label.edges = tail.edges
        notes.append(f"Review the centred N protecting group {label.label} at path {label.glyph}.")


def _overprinted(lines, notes):
    """Collapse a shorter inset copy only when both outlines describe the same band."""
    if len(lines) > 900:
        return lines
    centers = np.array([e.mid for e in lines])
    used = set()
    for i, e in enumerate(lines):
        if e.kind != "plain" or not 0.90 < e.length < 1.21 or e.double:
            continue
        ids = list(e.ids)
        for k in np.flatnonzero((np.abs(centers - e.mid) < 0.14).all(1)):
            f = lines[k]
            if (
                k in used
                or f.kind != "plain"
                or f.double
                or e.color != f.color
                or not 0.65 < f.length < 0.92 * e.length
            ):
                continue
            ends = (f.a - e.a, f.b - e.a)
            depths = sorted(float(q @ e.u) for q in ends)
            if (
                abs(f.u @ e.u) > 0.9998
                and max(abs(q @ perp(e.u)) for q in ends) < 0.018
                and 0.028 < depths[0] < 0.21
                and 0.028 < e.length - depths[1] < 0.21
                and max(e.w0, e.w1, f.w0, f.w1) - min(e.w0, e.w1, f.w0, f.w1) < 0.009
            ):
                ids.extend(f.ids)
                used.add(int(k))
                notes.append(f"Review coincident outlines at paths {e.ids[0]} and {f.ids[0]}.")
        if len(ids) > len(e.ids):
            from dataclasses import replace

            lines[i] = replace(e, ids=tuple(ids))
    return [e for k, e in enumerate(lines) if k not in used]


def measure(part, gray, factor, fs, *, edits=None, auto=False, discovery=False):
    edits = edits or {}
    if len(part) > (3200 if discovery else 2000):
        raise ValueError("Too many paths in a single region. Tighten the box.")
    if not part:
        raise ValueError("No vector outlines in region")
    raw = {m.idx: outline(m) for m in part}
    th = [
        min(e.w0, e.w1)
        for e in raw.values()
        if e and 0.60 < e.length < 1.23 and 0.018 < min(e.w0, e.w1) < 0.105
    ]
    width = float(np.median(th)) if th else 0.044
    from .ink import full_hatches

    hs, hu = full_hatches(part) if auto else hatch(part)
    observations = []
    reverse = {}
    notes = []
    labels = []
    if auto:
        from .stereoread import split_aligned

        split_aligned(part, raw, width, notes)
        from .inkfeatures import split_mitres

        split_mitres(part, raw, width, notes)
    used = set(hu)
    stems = _paired_stems(raw, width, discovery=discovery)
    gs = glyphs(
        [
            m
            for m in part
            if m.idx not in hu
            and m.idx not in stems
            and not (
                raw[m.idx]
                and max(raw[m.idx].w0, raw[m.idx].w1) < 1.18 * width
                and 0.16 < raw[m.idx].length < (0.625 if auto and len(m.xy) > 4 else 0.41)
            )
        ],
        gray,
        factor,
        fs,
    )
    word_boxes = {}
    protected = {}
    tapers = []
    if auto:
        tapers = [e for e in hs if e.kind == "hash"]
        tapers.extend(
            e
            for i, k in raw.items()
            if i not in hu and (e := classify(k, width)) and e.kind == "wedge"
        )
    for w, s in _chemical_words(gs, part, fs, tapers):
        if auto and s in {"PMBN", "NPMB", "CbzN", "NCbz", "BocN", "NBoc", "BnN", "NBn"}:
            # Inline protecting group. Two ring bonds end on N. A
            # separate single bond to the expanded group is implicit.
            left = s[-1] == "N"
            letters = w[:-1] if left else w[1:]
            nit = w[-1] if left else w[0]
            if max(q.score for q in w) < 0.185 and all(
                abs(q.pos[1] - nit.pos[1]) < 0.18 * fs for q in letters
            ):
                gid = letters[0].mark.idx
                word_boxes[gid] = (
                    np.min([q.mark.lo for q in letters], axis=0),
                    np.max([q.mark.hi for q in letters], axis=0),
                )
                used.update(q.mark.idx for q in letters)
                protected[nit.mark.idx] = (
                    s[:-1] if left else s[1:],
                    gid,
                    -1 if left else 1,
                    max(q.score for q in letters),
                )
                w, s = [nit], "N"
        ident = w[0].mark.idx
        word_boxes[ident] = (
            np.min([h.mark.lo for h in w], axis=0),
            np.max([h.mark.hi for h in w], axis=0),
        )
        rep = edits.get("labels", {}).get(str(ident))
        label, pos = REVERSED.get(rep or s, (rep or s, 0))
        if auto and not rep and s in DIRECTIONAL:
            label, pos = s, 0
        pending = auto and not rep and s in ("Cl2BnO", "OBnCl2")
        if pending:
            label, pos = "OBnCl2", -1 if s.endswith("O") else 0
        g = w[pos] if -len(w) <= pos < len(w) else w[0]
        labels.append(
            {
                "path": ident,
                "reading": s,
                "label": label,
                "worst_error": round(max(h.score for h in w), 4),
            }
        )
        used.update(h.mark.idx for h in w)
        if label in PATTERNS or label in ATOMS or pending:
            observations.append(Node(g.pos.copy(), label, g.mark.color, ident, rep or s))
            if len(w) > 1 and auto and not rep and s in DIRECTIONAL:
                reverse[ident] = w[-1].pos.copy()
            if len(w) > 1 and s in {
                "Me",
                "TMS",
                "Ph",
                "Br",
                "Cl",
                "t-BuNH",
                "tBuNH",
                "Et",
                "Ns",
                "Cy",
                "Bn",
                "Cbz",
                "PMB",
            }:
                reverse[ident] = np.array([w[-1].pos[0], w[0].pos[1]])
        else:
            notes.append(f"Unresolved text {s!r} at path {ident}.")
    unmerged = []
    for i, k in raw.items():
        if not k or i in used:
            continue
        r = classify(k, width)
        if (
            not r
            and auto
            and 0.48 < k.length < 1.1
            and min(k.w0, k.w1) < 1.55 * width
            and max(k.w0, k.w1) > 3.1 * width
        ):
            # A clipped narrow tip can be wider than an ordinary stroke.
            # Require a printed hydrogen at the flared end.
            pt = k.a if k.w0 > k.w1 else k.b
            if any(n.label == "H" and norm(n.xy - pt) < 0.46 for n in observations):
                r = classify(k, width * 1.23)
                if r:
                    notes.append(f"Review clipped wedge to H at path {i}.")
        if r:
            unmerged.append(r)
    if auto:
        from .inkfeatures import overrun

        overrun(unmerged, observations, notes)
        unmerged = _overprinted(unmerged, notes)
    lines = (
        cumulenes(
            merge_orders(triples(join_gaps(unmerged, notes, discovery=discovery))), part, notes
        )
        + hs
    )
    if auto:
        from .mechanism import centred_ends, wave

        lines.extend(z for p in part if p.idx not in used and (z := wave(p, width)) is not None)
        from .inkfeatures import centre_terminal_pairs

        centre_terminal_pairs(lines, observations, raw, notes)
        centred_ends(lines, observations, raw, notes)
        from .inkfeatures import clipped_hetero, coincident_ends, occluded_hydrogens

        occluded_hydrogens(lines, part, observations, width, notes)
        clipped_hetero(lines, observations, notes)
        exact = coincident_ends(lines)
    for edge in hs:
        if len(edge.ids) == 2:
            notes.append(f"Review short two-dash wedge {edge.ids[0]}.")
    if len(lines) > (700 if discovery else 320):
        raise ValueError("Too many bond-like strokes in one molecule")
    if not lines:
        raise ValueError("No plausible bonds in vector region")
    used.update(j for e in lines for j in e.ids)
    # Labels and their counters can contain short strokes. Warn about orphan long paths.
    ignored = [m.idx for m in part if m.idx not in used and max(m.ext) > 0.53 and not m.curved]
    if ignored:
        notes.append("Unclassified paths remain in the region.")
    nodes = []
    links = []
    joints = _occluded(lines, notes)
    reserved = set(map(id, joints.values()))

    def linked(pt, direction, key):
        if key in joints:
            node = joints[key]
            for i, n in enumerate(nodes):
                if n is node:
                    return i
            nodes.append(node)
            return len(nodes) - 1
        near = [
            (norm(pt - n.xy), j)
            for j, n in enumerate(nodes)
            if n.glyph is None and id(n) not in reserved
        ]
        opts = []
        for node in observations:
            centers = [node.xy]
            if (
                not node.edges
                and node.glyph in reverse
                and (
                    direction[0] < -0.12
                    or node.spelling in DIRECTIONAL
                    and direction[0] < 0.42
                    or auto
                    and node.spelling in {"Me", "Et"}
                    and abs(direction[0]) <= 0.12
                    and any(e.ids == key[0] and key[1] == 1 for e in tapers)
                )
            ):
                centers.append(reverse[node.glyph])
            for center in centers:
                delta = center - pt
                advance = delta @ direction
                error = abs(delta @ perp(direction))
                if -0.035 < advance < 0.62 and error < min(0.218, 0.105 + 0.36 * advance):
                    opts.append((error + 0.23 * abs(advance - 0.32), node, center))
        if opts and (not auto or key not in exact) and (not near or min(near)[0] > 0.10):
            best, node, node.xy = min(opts, key=lambda z: z[0])
            if auto and node.spelling in DIRECTIONAL and node.glyph in reverse and not node.edges:
                if any(
                    other is node
                    and abs(score - best) < 0.058
                    and not np.array_equal(center, node.xy)
                    for score, other, center in opts
                ):
                    raise ValueError(
                        f"Ambiguous bonded letter of {node.spelling} at path {node.glyph}."
                    )
                if np.array_equal(node.xy, reverse[node.glyph]):
                    node.label = node.spelling[::-1]
                for entry in labels:
                    if entry["path"] == node.glyph:
                        entry["label"] = node.label
                notes.append(f"Check attachment of {node.spelling} through {node.label[0]}.")
            for j, n in enumerate(nodes):
                if n is node:
                    return j
            nodes.append(node)
            return len(nodes) - 1
        if near and min(near)[0] < 0.186:
            d, j = min(near)
            k = len(nodes[j].edges)
            nodes[j].xy = (nodes[j].xy * k + pt) / (k + 1)
            return j
        nodes.append(Node(pt.copy()))
        return len(nodes) - 1

    for e in lines:
        a, b = linked(e.a, -e.u, (e.ids, 0)), linked(e.b, e.u, (e.ids, 1))
        if a == b:
            notes.append(f"Self-joined stroke {e.ids[0]}.")
        if any(j == b for j, _ in nodes[a].edges):
            notes.append(f"Repeated link at stroke {e.ids[0]}.")
        nodes[a].edges.append((b, e))
        nodes[b].edges.append((a, e))
        links.append((a, b, e))

    if auto:
        _protecting_ends(nodes, observations, word_boxes, labels, notes)
    if protected:
        from .ink import Stroke

        for i, n in enumerate(list(nodes)):
            if n.glyph not in protected:
                continue
            if len(n.edges) != 2 or any(e.double for _, e in n.edges):
                raise ValueError("Check connectivity at a condensed N-protecting group.")
            label, gid, sign, err = protected[n.glyph]
            loc = n.xy + np.array([0.91 * sign, 0])
            j = len(nodes)
            edge = Stroke((gid,), n.xy.copy(), loc.copy(), n.color, width, width)
            nodes.append(Node(loc, label, n.color, gid, label, [(i, edge)]))
            n.edges.append((j, edge))
            links.append((i, j, edge))
            labels.append(dict(path=gid, label=label, reading=label, worst_error=round(err, 4)))
            notes.append(f"Expanded printed N protecting group {label} at vertex {i}.")
    for n in observations:
        if n.edges:
            continue
        if n.label == "H":
            neighbors = [
                j
                for j in nodes
                if j.label in {"N", "O", "S"}
                and j.spelling == j.label
                and abs(j.xy[0] - n.xy[0]) < 0.18 * fs
                and 0.65 * fs < abs(j.xy[1] - n.xy[1]) < 1.25 * fs
            ]
            if len(neighbors) == 1:
                neighbors[0].spelling += "H"
                dest = neighbors[0].glyph
                if dest in word_boxes and n.glyph in word_boxes:
                    lo, hi = word_boxes[dest]
                    lo2, hi2 = word_boxes[n.glyph]
                    word_boxes[dest] = (np.minimum(lo, lo2), np.maximum(hi, hi2))
                word_boxes.pop(n.glyph, None)
                continue
        notes.append(f"Detached label {n.spelling} at path {n.glyph}.")
    for i, n in enumerate(nodes):
        if not n.glyph and len(n.edges) == 1:
            n.color = n.edges[0][1].color
        if len(n.edges) > 4:
            notes.append(f"Unusual coordination at vertex {i}.")
    # A rectangle may capture a neighbouring compound number or condition.
    # Return only detached glyph paths to the text reader, never a bonded label.
    attached = {n.glyph for n in nodes if n.glyph is not None}
    blocked = {j for _, _, e in links for j in e.ids}
    released = set()
    for token, (lo, hi) in word_boxes.items():
        if token in attached:
            continue
        for p in part:
            if p.idx in blocked:
                continue
            if (
                np.all(p.mid >= lo - 0.27 * fs)
                and np.all(p.mid <= hi + 0.27 * fs)
                and not any(
                    np.all(p.mid >= word_boxes[j][0]) and np.all(p.mid <= word_boxes[j][1])
                    for j in attached
                )
            ):
                released.add(p.idx)
    return Sketch(nodes, links, notes, labels, ignored, width, sorted(released), word_boxes)


def _separate_branches(frag, xy):
    """Make room for rings around a congested achiral S/Si/P hub.

    Translate an entire terminal branch, preserving ring shape, attachment
    direction and substituent angles. Never move the visible atom or its
    external placeholder. Keep the change only if it improves the distances.
    """
    from .geometry import _edges, _quality

    hubs = [a for a in frag.GetAtoms() if a.GetAtomicNum() in (14, 15, 16) and a.GetDegree() >= 3]
    if not hubs:
        return xy
    edges = _edges(frag)
    hetero = np.array([a.GetAtomicNum() != 6 for a in frag.GetAtoms()])

    def score(p):
        _, q = _quality(p, edges, hetero)
        return q["crossings"], round(q["crowding"] + 2 * q["bond_proximity"], 4)

    best = score(xy)
    if best == (0, 0):
        return xy
    for hub in hubs:
        i = hub.GetIdx()
        vectors = np.zeros_like(xy)
        for b in hub.GetBonds():
            if b.IsInRing() or b.GetBondTypeAsDouble() != 1:
                continue
            j = b.GetOtherAtomIdx(i)
            if j <= 1 or frag.GetAtomWithIdx(j).GetDegree() < 3:
                continue
            seen = {i}
            queue = [j]
            while queue:
                k = queue.pop()
                if k in seen:
                    continue
                seen.add(k)
                queue.extend(n.GetIdx() for n in frag.GetAtomWithIdx(k).GetNeighbors())
            seen.remove(i)
            if seen & {0, 1}:
                continue
            vectors[sorted(seen)] = unit(xy[j] - xy[i])
        start = xy.copy()
        for step in (0.08, 0.15, 0.21, 0.28):
            trial = start + vectors * step
            candidate = score(trial)
            if candidate < best:
                best, xy = candidate, trial
                if best == (0, 0):
                    break
    return xy


def _decoration(label, base, direction):
    """Orient a true expandable subgraph away from its attachment, retaining the printed anchor."""
    frag = Chem.MolFromSmiles("*" + PATTERNS[label])
    rdDepictor.Compute2DCoords(frag)
    xy = frag.GetConformer().GetPositions()[:, :2] * [1 / 1.5, -1 / 1.5]
    xy = _separate_branches(frag, xy)
    v = unit(xy[1] - xy[0])
    r = np.stack([v, perp(v)]).T @ np.stack([direction, perp(direction)])
    return frag, (xy - xy[1]) @ r + base


def _complete_tetrahedra(draft, reference):
    """Complete only missing tetrahedra on a stereo-compatible graph isomorphism.

    A symmetric scaffold can align in more than one way. Compare all induced
    assignments on labelled draft vertices and stop if they disagree.
    """
    unset = Chem.ChiralType.CHI_UNSPECIFIED

    def stripped(m):
        copy = Chem.Mol(m)
        for a in copy.GetAtoms():
            a.SetChiralTag(unset)
        return Chem.MolToSmiles(copy, canonical=True, isomericSmiles=True)

    if (
        draft.GetNumAtoms() != reference.GetNumAtoms()
        or draft.GetNumBonds() != reference.GetNumBonds()
        or stripped(draft) != stripped(reference)
    ):
        raise ValueError(
            "Stereo completion cannot change connectivity, elements, charge, bond orders or alkene geometry"
        )
    matches = reference.GetSubstructMatches(
        draft, useChirality=True, uniquify=False, maxMatches=257
    )
    if not matches:
        raise ValueError("A drawn stereocentre conflicts with the reference")
    if len(matches) > 256:
        raise ValueError(
            "Too many symmetry-equivalent mappings. Supply explicit stereobonds instead"
        )
    signatures = set()
    for mapping in matches:
        marked = Chem.RenumberAtoms(reference, list(mapping))
        for a in marked.GetAtoms():
            a.SetAtomMapNum(a.GetIdx() + 1)
        signatures.add(Chem.MolToSmiles(marked, canonical=True, isomericSmiles=True))
        if len(signatures) > 1:
            raise ValueError("Ambiguous assignment of stereocentres to the drawing")
    mol = Chem.RenumberAtoms(reference, list(matches[0]))
    mol.RemoveAllConformers()
    mol.AddConformer(draft.GetConformer())
    new = [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetChiralTag() != unset and draft.GetAtomWithIdx(a.GetIdx()).GetChiralTag() == unset
    ]
    if not new:
        raise ValueError(
            "No missing tetrahedral stereo. Remove complete_stereo and use reference matching"
        )
    return mol, new


def decode_sketch(
    sketch,
    *,
    edits=None,
    reference_stereo=None,
    record=None,
    perspective=False,
    check_occlusions=False,
):
    nodes, links = sketch.nodes, sketch.links
    for token in sketch.labels:
        label = token["label"]
        if label not in PATTERNS and label not in ATOMS and any(ch.isalpha() for ch in label):
            raise ValueError(f"Unreadable group at path {token['path']}. Review label or crop.")
    edits = edits or {}
    if len(nodes) > 240:
        raise ValueError("Too many vector vertices")
    rw = Chem.RWMol()
    xy = []
    sites = defaultdict(list)
    pending = []
    for i, node in enumerate(nodes):
        label = node.label
        if label not in PATTERNS:
            atom = Chem.Atom(label)
            if node.charge:
                atom.SetFormalCharge(node.charge)
            if node.radical:
                atom.SetNoImplicit(True)
                atom.SetNumExplicitHs(1)
                atom.SetNumRadicalElectrons(1)
        else:
            if len(node.edges) != 1:
                raise ValueError(f"Expected a terminal {label} at vertex {i}")
            j, e = node.edges[0]
            if PATTERNS[label].startswith("=") != bool(e.double):
                raise ValueError(f"Check terminal {label} bond order at vertex {i}")
            frag, pts = _decoration(label, node.xy, unit(node.xy - nodes[j].xy))
            atom = frag.GetAtomWithIdx(1)
            sites[label].append(i)
            pending.append((i, frag, pts))
        rw.AddAtom(atom)
        xy.append(node.xy)
    wedges = []
    from .chairs import foreground

    foregrounds = foreground(sketch) if perspective and not edits.get("stereo") else {}
    depth_strokes = {path for paths in foregrounds.values() for path in paths}
    if foregrounds and record is not None:
        record["chair_edges"] = [
            {"ring": sorted(ring), "paths": paths} for ring, paths in foregrounds.items()
        ]
    has_bars = any(e.kind == "bars" for _, _, e in links)
    hatched = {
        a if len(nodes[a].edges) >= len(nodes[b].edges) else b
        for a, b, e in links
        if e.kind == "bars"
    }
    for a, b, e in links:
        manual = edits.get("stereo", {}).get(str(e.ids[0]))
        kind = e.kind
        if manual:
            if manual.startswith("reverse-"):
                a, b = b, a
            kind = manual.split("-")[-1]
        if e.ids[0] in depth_strokes and kind == "wedge":
            kind = "plain"
        if kind == "bars":
            if len(nodes[a].edges) < len(nodes[b].edges):
                a, b = b, a
            kind = "hash"
            sketch.notes.append(f"Review direction of equal-width hatches {e.ids[0]}.")
        if (
            kind == "bold"
            and has_bars
            and not e.double
            and not (
                perspective
                and (
                    e.color != "#000000"
                    or any(
                        mark.kind in ("wedge", "hash", "bars")
                        for z in (a, b)
                        for _, mark in nodes[z].edges
                    )
                )
            )
        ):
            # With perspective hash marks an aliphatic bold bond may encode a
            # forward substituent. Accept only a unique tetrahedral end.
            ends = [z for z in (a, b) if len(nodes[z].edges) == 4 and nodes[z].label == "C"]
            if not ends:
                ends = [
                    z
                    for z, t in ((a, b), (b, a))
                    if len(nodes[z].edges) == 3
                    and nodes[z].label == "C"
                    and len(nodes[t].edges) == 1
                    and (
                        any(j in hatched for j, _ in nodes[z].edges)
                        or (
                            perspective
                            and len(hatched) >= 2
                            and len(links) - len(nodes) >= 2
                            and all(not q.double for _, q in nodes[z].edges)
                            and sum(
                                any(k in hatched for k, _ in nodes[j].edges)
                                for j, _ in nodes[z].edges
                            )
                            == 2
                        )
                    )
                ]
            if len(ends) == 1 and ends[0] not in hatched:
                if ends[0] != a:
                    a, b = b, a
                kind = "wedge"
                sketch.notes.append(f"Review perspective bond {e.ids[0]} interpreted as forward.")
        if a == b or rw.GetBondBetweenAtoms(a, b) is not None:
            raise ValueError("Check duplicate or self-connected segments")
        order = (
            Chem.BondType.TRIPLE
            if kind == "triple"
            else Chem.BondType.DOUBLE
            if e.double
            else Chem.BondType.SINGLE
        )
        rw.AddBond(a, b, order)
        if kind in ("wedge", "hash"):
            if e.double:
                raise ValueError("A stereobond cannot be a double bond")
            bond = rw.GetBondBetweenAtoms(a, b)
            bond.SetBondDir(Chem.BondDir.BEGINWEDGE if kind == "wedge" else Chem.BondDir.BEGINDASH)
            wedges.append((a, b, kind, e.ids[0]))
    for i, frag, pts in pending:
        ids = {1: i}
        for atom in list(frag.GetAtoms())[2:]:
            j = atom.GetIdx()
            ids[j] = rw.AddAtom(atom)
            xy.append(pts[j])
        for bond in frag.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if a and b:
                rw.AddBond(ids[a], ids[b], bond.GetBondType())
    if len(xy) > 240:
        raise ValueError("Too many atoms in expanded vector graph")
    if len(Chem.GetMolFrags(rw)) != 1:
        raise ValueError(
            f"Found {len(Chem.GetMolFrags(rw))} disconnected pieces. Review labels and joints."
        )
    for i, node in enumerate(nodes):
        if node.spelling != "OLi":
            continue
        if node.charge or node.label != "O" or len(node.edges) != 1:
            raise ValueError("Check the oxygen of the lithium salt.")
        j, link = node.edges[0]
        if (
            link.double
            or nodes[j].label != "C"
            or not any(e.double and nodes[u].label == "O" for u, e in nodes[j].edges)
        ):
            raise ValueError("Check the lithium salt. Only a clear carboxylate OLi is supported.")
        rw.GetAtomWithIdx(i).SetFormalCharge(-1)
        cation = Chem.Atom("Li")
        cation.SetFormalCharge(1)
        rw.AddAtom(cation)
        xy.append(node.xy + np.array([1.28, 0.0]))
        sketch.notes.append("Carboxylate OLi read as an ion pair. Verify the counterion.")
        if record is not None:
            record["salt"] = {
                "notation": "OLi",
                "vertex": i,
                "policy": "Separate Li+ and carboxylate O−.",
            }
    if sketch.hydrochloride is not None:
        rw.AddAtom(Chem.Atom("Cl"))
        xy.append(sketch.hydrochloride)
    mol = rw.GetMol()
    conf = Chem.Conformer(len(xy))
    conf.Set3D(False)
    for i, (x, y) in enumerate(xy):
        conf.SetAtomPosition(i, (float(x * 1.5), float(-y * 1.5), 0))
    mol.AddConformer(conf)
    with rdBase.BlockLogs():
        Chem.SanitizeMol(mol)
        Chem.AssignChiralTypesFromBondDirs(mol, -1, True)
        Chem.SetDoubleBondNeighborDirections(mol, mol.GetConformer())
        Chem.SetBondStereoFromDirections(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    for a, b, mark in links:
        if mark.kind == "wavy":
            adjacent = imine_at(mol.GetBondBetweenAtoms(a, b))
            if adjacent is not None:
                # Geometry here is a page layout. The source explicitly
                # marks the N substituent with a wavy line.
                adjacent.SetStereo(Chem.BondStereo.STEREOANY)
                for i in (adjacent.GetBeginAtom(), adjacent.GetEndAtom()):
                    for j in i.GetBonds():
                        if j.GetBondDir() in (Chem.BondDir.ENDDOWNRIGHT, Chem.BondDir.ENDUPRIGHT):
                            j.SetBondDir(Chem.BondDir.NONE)
                sketch.notes.append("Unspecified imine geometry marked by wavy N-substituent.")
    if perspective:
        from .stereoread import double_geometry

        inferred_geometry = double_geometry(mol, sketch)
        if inferred_geometry and record is not None:
            record["double_geometry"] = inferred_geometry
    check_scope(mol)
    choices = {}
    for a, b, k, idx in wedges:
        if allene_terminal(mol, a):
            sketch.notes.append(
                f"Path {idx} encodes an allene projection. Axial chirality is unverified."
            )
            continue
        if (
            perspective
            and equivalent_ligand(mol, a, b)
            and {mark for j, k, mark, _ in wedges if j == a and equivalent_ligand(mol, j, k)}
            == {"wedge", "hash"}
        ):
            sketch.notes.append(
                f"Path {idx} projects an equivalent ligand. Kept the display without assigning chirality."
            )
            continue
        if mol.GetAtomWithIdx(a).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            raise ValueError(f"Unresolved wedge {idx}. Check stereocentre and narrow end.")
        if a not in choices or k == "wedge":
            choices[a] = b
    for i, node in enumerate(nodes):
        if (
            perspective
            and node.spelling == "O"
            and not node.charge
            and mol.GetAtomWithIdx(i).GetTotalNumHs()
        ):
            raise ValueError(
                f"Bare oxygen would gain an unprinted H at vertex {i}. Check the carbonyl or hydroxyl label."
            )
        if node.spelling in ("OH", "HO", "NH", "HN", "NH2", "H2N", "SH", "HS"):
            want = 2 if "2" in node.spelling else 1
            if mol.GetAtomWithIdx(i).GetTotalNumHs() != want:
                raise ValueError(f"Inconsistent H count for {node.spelling} at vertex {i}")
    if perspective:
        from .chairs import infer_chairs, protect_unspecified

        plain = canonical(mol)
        from .bridge import annulated_chair, bridged_chairs, fused_chairs
        from .cagestereo import projected_centres

        cage = projected_centres(mol, sketch)
        inferred = list(cage)
        if not cage:
            inferred.extend(infer_chairs(mol, sketch, foregrounds))
            inferred.extend(bridged_chairs(mol, sketch))
            inferred.extend(fused_chairs(mol, sketch))
            inferred.extend(annulated_chair(mol, sketch))
            if not inferred:
                from .bridge import crossed_chairs

                inferred.extend(crossed_chairs(mol, sketch))
        from .tilted import tilted_envelopes

        tilted = tilted_envelopes(mol, sketch) if not inferred else []
        inferred.extend(tilted)
        occluded = []
        if check_occlusions and not inferred and record is not None:
            from .occlusion import assign, projected_chain

            occluded = projected_chain(mol, sketch)
            if occluded:
                assign(mol, occluded)
                inferred.extend(occluded)
                record["occlusion"] = occluded
        if any(
            sum(site["vertex"] in ring for site in inferred) < len(ring) - 2 for ring in foregrounds
        ):
            raise ValueError("Unresolved heavy-edge sugar chair. Review substituent directions.")
        if inferred:
            if record is not None:
                record["chair_projection"] = {
                    "before": plain,
                    "assumption": "Fused chairs with opposite crossing cues. Verify both junctions and all projected substituents, including an adjacent ether when present. The lower side is assumed in front."
                    if any(entry.get("projection") == "crossed chairs" for entry in inferred)
                    else "Provisional piperidone projection. Confirm the crossing of the axial hydrogen and the rear C-C bond, the front edge and the orientation of each ring junction."
                    if any(n.perspective == "aza_N" for n in nodes)
                    else "Provisional folded perspective. Use both bridgeheads and the interrupted rear path. Reading the short methyl taper as an isolated wedge can invert the junction. Verify the three connecting paths, the axial group and the reference hydrogen."
                    if any(n.perspective == "fold_joint" for n in nodes)
                    else "Provisional projection. Read the thick edge in front of the interrupted H bond, with vertical H at the back. A shared drawing convention does not establish configuration after a reaction."
                    if occluded
                    else "Provisional cage. Several 3D embeddings fit the two-dimensional drawing and foreground crossings. Check the deposited coordinates or source independently. The fit alone cannot establish absolute configuration."
                    if any(e.rear for a, b, e in links)
                    else "Bicyclo[3.1.1] projection. The two bold bridge bonds and any external bold heteroatom bonds face the reader. Check this assumption independently."
                    if any("methylene_bridge" in site for site in inferred)
                    else "Bicyclic perspective, lower side in front. Confirm the projection, crossing and relative configuration independently."
                    if cage
                    else "Tilted envelope, lower edge facing the viewer. Verify the entire projection independently."
                    if tilted
                    else "Haworth projection. Read the heavy edge in front, the two tapers as depth and substituents above or below the plane. Check the anomer independently."
                    if any("haworth" in site for site in inferred)
                    else "Horizontal chair. The lower side is in front. Verify axial and equatorial assignments independently.",
                    "centres": inferred,
                }
            sketch.notes.append("Check perspective-derived stereochemistry independently.")
            for centre in inferred:
                wedges.append((centre["vertex"], centre["outside"], "perspective", None))
        protected = protect_unspecified(mol, sketch, folded=bool(cage) and reference_stereo is None)
        if protected:
            sketch.notes.append(
                "Wavy marks added to preserve unspecified tetrahedra in a folded ring."
            )
            if record is not None:
                record["protected_unspecified"] = protected
    if reference_stereo is not None:
        traced = canonical(mol)
        mol, added = _complete_tetrahedra(mol, reference_stereo)
        if record is not None:
            record["stereo_completion"] = {
                "traced": traced,
                "vertices": added,
                "source": "supplied identity, not inferred from the PDF",
            }
        sketch.notes.append(
            f"Added {len(added)} tetrahedral assignments from the supplied reference. Check new wedges."
        )
        for i in added:
            outside = [b for b in mol.GetAtomWithIdx(i).GetBonds() if not b.IsInRing()]
            if len(outside) == 1:
                target = outside[0].GetOtherAtomIdx(i)
                if target < len(nodes) and not any({a, b} == {i, target} for a, b, _, _ in wedges):
                    wedges.append((i, target, "reference", None))
    if perspective:
        from .parity import check_local
        from .stereosites import site_evidence

        local = check_local(mol, xy, wedges)
        if record is not None:
            record["local_parity"] = local
        if local["issues"]:
            raise ValueError(local["issues"][0])
        if record is not None:
            record["stereo_audit"] = site_evidence(mol, xy, sketch, wedges, record)
    from .alkenes import serialize_checked

    smiles = serialize_checked(mol, canonical=False)
    order = list(map(int, mol.GetProp("_smilesAtomOutputOrder").strip("[]").strip(",").split(",")))
    ids = {z: j for j, z in enumerate(order)}
    dest = {k: [ids[j] for j in v] for k, v in sites.items()}
    item = Item(
        smiles=smiles,
        abbreviate=list(sites),
        abbreviation_sites=dest,
        left_abbreviations=[
            ids[i] for i, n in enumerate(nodes) if LEFT_FORMS.get(n.label) == n.spelling
        ],
        keep_hydrogens=any(n.label == "H" for n in nodes),
    )
    coords = np.array(xy)[order]
    wedge_bonds = [[ids[a], ids[b]] for a, b in choices.items()]
    aromatic = [
        [ids[a], ids[b]]
        for a, b, e in links
        if e.double and mol.GetBondBetweenAtoms(a, b).GetIsAromatic()
    ]
    # Include a complete Kekulé pattern for aromatic rings inside abbreviations.
    if aromatic:
        other = Chem.Mol(mol)
        Chem.Kekulize(other, clearAromaticFlags=True)
        aromatic.extend(
            [ids[b.GetBeginAtomIdx()], ids[b.GetEndAtomIdx()]]
            for b in other.GetBonds()
            if max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) >= len(nodes)
            and mol.GetBondWithIdx(b.GetIdx()).GetIsAromatic()
            and b.GetBondTypeAsDouble() == 2
        )
    return mol, item, coords, wedge_bonds, aromatic, ids, wedges


def ink_pose(sketch, result, points):
    from .schema import AtomInk, BondInk, Pose

    mol, _, _, _, aromatic, ids, wedges = result
    projections = {
        frozenset((a, b)): (a, b, k)
        for a, b, k, _ in wedges
        if allene_terminal(mol, a) or equivalent_ligand(mol, a, b)
    }
    wedge_pairs = [
        [ids[a], ids[b]] for a, b, _, _ in wedges if frozenset((a, b)) not in projections
    ]
    touched = {frozenset(pair) for pair in wedge_pairs}
    atoms = []
    for i, n in enumerate(sketch.nodes):
        side = None
        if (
            n.spelling in ("OH", "HO", "SH", "HS")
            and len(n.edges) == 1
            and n.label in ("O", "S")
            and not n.charge
            and not n.radical
            and not n.edges[0][1].double
        ):
            # Auto-positioning can put H on top of a neighbouring carbonyl.
            side = "left" if n.spelling.startswith("H") else "right"
        if side or n.color != "#000000":
            atoms.append(AtomInk(atom=ids[i], color=n.color, hydrogen_side=side))
    bonds = []
    for a, b, e in sketch.links:
        pair = [ids[a], ids[b]]
        bold = e.kind == "bold" and frozenset(pair) not in touched
        color = e.color if e.color != "#000000" else None
        projection = None
        if frozenset((a, b)) in projections:
            start, end, projection = projections[frozenset((a, b))]
            pair = [ids[start], ids[end]]
        if bold or color or e.double or projection or e.kind == "wavy":
            bonds.append(
                BondInk(
                    atoms=pair,
                    color=color,
                    bold=bold,
                    wavy=e.kind == "wavy",
                    double_position=e.double,
                    allene_projection=projection
                    if projection and allene_terminal(mol, start)
                    else None,
                    equivalent_projection=projection
                    if projection and equivalent_ligand(mol, start, end)
                    else None,
                )
            )
    dots = set()
    for a, b, e in sketch.links:
        if e.dot is None:
            continue
        middle = min((a, b), key=lambda n: norm(sketch.nodes[n].xy - e.dot))
        if not allene_center(mol.GetAtomWithIdx(middle)):
            raise ValueError("Unresolved dot on a possible cumulene")
        dots.add(ids[middle])
    return Pose(
        points=points,
        wedge_bonds=wedge_pairs,
        aromatic_doubles=aromatic,
        allene_dots=sorted(dots),
        atom_ink=atoms,
        bond_ink=bonds,
    )
