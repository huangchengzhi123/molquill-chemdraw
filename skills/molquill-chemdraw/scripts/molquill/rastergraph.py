"""Infer candidate molecular graphs from local label, vertex and ink evidence."""

from dataclasses import dataclass

import numpy as np

from .abbreviations import DIRECTIONAL, PATTERNS
from .glyphs import words
from .ink import Stroke, norm, perp, unit
from .inkgraph import ATOMS, REVERSED, Node
from .landmarks import _measure_pair


@dataclass
class Token:
    chars: list
    spelling: str
    label: str
    centres: list

    @property
    def ids(self):
        return [c.mark.idx for c in self.chars]


def labels(chars, fs, bond):
    groups = []
    for group in words(chars, fs, gap=0.14):
        if "".join(g.char for g in group) == "OHO":
            # Two differently aligned carbonyl and hydroxyl labels can
            # touch. Use baseline and spacing, and never read OHO as one O.
            cost = [
                abs(g.base - h.base) + 0.52 * abs(h.left - g.right)
                for g, h in zip(group, group[1:], strict=False)
            ]
            split = 1 if cost[0] > cost[1] else 2
            groups.extend((group[:split], group[split:]))
            continue
        for i, g in enumerate(group):
            if not i or (
                abs(group[i - 1].base - g.base) > 0.069 * fs
                and min(group[i - 1].size, g.size) > 0.87 * fs
                and group[i - 1].char.isupper()
                and g.char.isupper()
            ):
                groups.append([])
            groups[-1].append(g)
    out = []
    for group in groups:
        s = "".join(g.char for g in group)
        if (
            s == "CI"
            and group[-1].mark.ext[0] < 0.13 * fs
            and group[1].left - group[0].right < 0.13 * fs
        ):
            s = "Cl"
        if s.replace("I", "l") in ("AllylO", "OAllyl"):
            s = s.replace("I", "l")
        label, pos = REVERSED.get(s, (s, 0))
        if s in DIRECTIONAL:
            label, pos = s, 0
        if label not in ATOMS and label not in PATTERNS:
            continue
        centres = [group[pos].pos / bond]
        if s in DIRECTIONAL:
            centres.append(group[-1].pos / bond)
        if s in ("Me", "Ph", "Et", "Cl", "Br", "Cy", "Bn"):
            centres.append(np.array([group[-1].pos[0], group[0].pos[1]]) / bond)
        out.append(Token(group, s, label, centres))
    return out


def _clusters(lines):
    """Join stroke tips within printing tolerance, including centred doubles."""
    if not lines:
        return [], {}
    pts = np.vstack([(e.a, e.b) for e in lines])
    group = np.arange(len(pts))
    for i, p in enumerate(pts):
        near = np.flatnonzero(np.max(abs(pts[:i] - p), axis=1) < 0.372)
        for j in near:
            if i // 2 == j // 2 or group[i] == group[j]:
                continue
            r, s = lines[i // 2], lines[j // 2]
            pair = (
                abs(r.u @ s.u) > 0.998
                and min(r.length, s.length) > 0.8
                and max(r.length, s.length) < 1.27
                and norm(pts[i ^ 1] - pts[j ^ 1]) < 0.25
                and 0.11 < abs((p - pts[j]) @ perp(r.u)) < 0.249
            )
            if norm(pts[j] - p) < (0.372 if pair else 0.287):
                group[group == group[i]] = group[j]
    nodes = []
    ids = {}
    for k in sorted(set(group.tolist())):
        members = np.flatnonzero(group == k)
        for t in members:
            ids[int(t)] = len(nodes)
        nodes.append(Node(np.unique(pts[members], axis=0).mean(axis=0)))
    return nodes, ids


def _attach(lines, tokens):
    nodes, ids = _clusters(lines)
    neighbors = [set() for _ in nodes]
    supports = {}
    for j, e in enumerate(lines):
        a, b = ids[2 * j], ids[2 * j + 1]
        if a == b:
            continue
        neighbors[a].add(b)
        neighbors[b].add(a)
        supports.setdefault(tuple(sorted((a, b))), []).extend(e.ids)
    options = []
    for j, node in enumerate(nodes):
        if len(neighbors[j]) != 1:
            continue
        other = nodes[next(iter(neighbors[j]))]
        delta = node.xy - other.xy
        if norm(delta) > 0.905 or norm(delta) < 0.21:
            continue
        u = unit(delta)
        for t in tokens:
            for z, q in enumerate(t.centres):
                if (
                    z
                    and u[0] > -0.18
                    and not (t.label in ("Me", "Et", "Ph", "Bn") and abs(u[0]) < 0.29)
                    and not (t.label in DIRECTIONAL and u[0] < 0.42)
                ):
                    continue
                d = q - node.xy
                length = norm(q - other.xy)
                # A foreshortened drawing may have a long, tightly
                # aligned stroke to a printed oxygen. Require a clear
                # axial continuation and space for exactly one label.
                extended = (
                    (t.label.startswith("O") or t.label == "CO2Me")
                    and 1.14 < length < 1.39
                    and 0.33 < d @ u < 0.677
                    and abs(d @ perp(u)) < 0.081
                )
                if not extended and (
                    not 0.74 < length < 1.23 or not 0.1 < d @ u < 0.61 or abs(d @ perp(u)) > 0.172
                ):
                    continue
                error = abs(d @ perp(u)) + 0.47 * abs(length - 1) + 0.23 * abs(d @ u - 0.342)
                if error < (0.317 if extended else 0.226):
                    options.append((error, j, t, q))
    attached = {}
    redirect = {}
    taken = set()
    for cost, j, t, q in sorted(options, key=lambda row: row[0]):
        token = t.ids[0]
        if j in taken:
            continue
        if t.label in DIRECTIONAL and any(
            j2 == j and t2 is t and q2 is not q and abs(z - cost) < 0.056
            for z, j2, t2, q2 in options
        ):
            raise ValueError("Ambiguous bonded letter. Check which end of the group is attached.")
        if token in attached:
            if norm(nodes[attached[token]].xy - q) > 0.07 or t.label not in (
                "O",
                "S",
                "N",
                "P",
                "C",
            ):
                continue
            redirect[j] = attached[token]
        else:
            label = t.label[::-1] if t.label in DIRECTIONAL and q is t.centres[-1] else t.label
            nodes[j] = Node(q, label, glyph=token, spelling=t.spelling)
            attached[token] = j
        taken.add(j)
    # Detached labels can be reached by a series of hatches.
    for t in tokens:
        if t.ids[0] not in attached:
            nodes.append(Node(t.centres[0], t.label, glyph=t.ids[0], spelling=t.spelling))
            if len(t.centres) > 1 and (
                t.label in DIRECTIONAL or t.label in ("Me", "Et", "Ph", "Bn")
            ):
                label = t.label[::-1] if t.label in DIRECTIONAL else t.label
                nodes.append(Node(t.centres[-1], label, glyph=t.ids[0], spelling=t.spelling))
    refs = {}
    for (i, j), seq in supports.items():
        pair = tuple(sorted((redirect.get(i, i), redirect.get(j, j))))
        refs.setdefault(pair, []).extend(seq)
    return nodes, refs, set(redirect)


def _shared_components(nodes, refs):
    evidence = [set() for _ in nodes]
    for (i, j), parts in refs.items():
        evidence[i].update(parts)
        evidence[j].update(parts)
    return evidence


def _links(nodes, refs, removed, gray, bond, hatches, small=()):
    evidence = []
    members = _shared_components(nodes, refs)
    links = []
    pts = np.array([n.xy for n in nodes])
    for i, a in enumerate(nodes):
        if i in removed:
            continue
        near = np.flatnonzero(np.max(abs(pts[i + 1 :] - a.xy), axis=1) < 1.31) + i + 1
        near = sorted(set(near.tolist()) | {j for k, j in refs if k == i})
        for j in near:
            if j in removed:
                continue
            b = nodes[j]
            support = refs.get((i, j))
            d = norm(a.xy - b.xy)
            if not support and not 0.77 < d < (1.306 if (i, j) in hatches else 1.23):
                continue
            mark, rev, detail = _measure_pair(gray, a, b, bond, raster=True)
            dash = hatches.get((i, j))
            if (
                not support
                and not dash
                and mark in ("hash", "bars")
                and a.glyph is not None
                and b.glyph is not None
            ):
                # Clipped components from adjacent characters can look
                # like a hatch. Require distinct physical bars here.
                continue
            if not support and dash:
                mark = "bars" if dash["uniform"] else "hash"
                rev = dash["reverse"]
                detail.update(hatches=dash)
                if detail.get("review") in ("uncertain hatch direction", "possible wavy bond"):
                    detail.pop("review")
            wave = mark == "wavy" and detail["coverage"] > 0.93 and b.glyph is not None
            if not support and mark not in ("hash", "bars") and not wave:
                shared = members[i] & members[j]
                if (
                    shared
                    and 0.90 < d < 1.084
                    and mark in ("single", "double-left", "double-right")
                    and detail["coverage"] > 0.98
                    and min(detail["widths"]) > 0.019
                    and max(detail["widths"]) < 0.103
                    and a.glyph is None
                    and b.glyph is None
                ):
                    # A thinning spur can open a cycle. Require continuous ink
                    # between vertices of the very same connected component.
                    support = sorted(shared)
                    detail["recovered"] = "continuous closing stroke on same ink component"
                elif (
                    a.glyph is not None
                    and b.glyph is not None
                    and (members[i] or members[j])
                    and a.label in {"O", "N", "S"}
                    and (b.label in PATTERNS or b.label == "H")
                    and 0.88 < d < 1.14
                    and mark == "single"
                    and detail["coverage"] > 0.79
                    and min(detail["widths"]) > 0.022
                    and max(detail["widths"]) < 0.088
                ):
                    axis = unit(a.xy - b.xy)
                    dots = [
                        p
                        for p in small
                        if 0.15 < max(p.ext) / bond < 0.42
                        and norm(p.mid / bond - 0.5 * (a.xy + b.xy)) < 0.108
                        and np.ptp(p.coords() @ perp(axis)) < 0.093 * bond
                        and np.ptp(p.coords() @ axis) > 0.195 * bond
                    ]
                    if len(dots) != 1:
                        continue
                    support = [dots[0].idx]
                    detail["recovered"] = "short connector between two printed labels"
                else:
                    continue
            if (
                not mark
                and support
                and (a.label.startswith("O") or b.label.startswith("O"))
                and detail.get("bars") == 1
                and 0.731 < detail.get("coverage", 0) < 0.80
                and 0.025 < max(detail["widths"]) < 0.078
                and min(detail["widths"]) < 0.049
                and 0.83 < d < 1.14
            ):
                mark = "single"
                detail["recovered"] = "short single bond to a printed oxygen"
            if not mark:
                mark = "single"
                detail["review"] = "skeleton without a continuous bond profile"
            extended_oxygen = (
                (
                    a.label.startswith("O")
                    or b.label.startswith("O")
                    or "CO2Me" in (a.label, b.label)
                )
                and support
                and mark in ("wedge", "double", "single")
                and detail.get("coverage", 0) > 0.90
            )
            if not 0.76 < d < (1.39 if extended_oxygen else 1.306 if dash else 1.24):
                detail["review"] = "unusual intervertex distance"
            u, v = (j, i) if rev else (i, j)
            side = {"double": "center", "double-left": "left", "double-right": "right"}.get(mark)
            kind = "plain" if side or mark == "single" else mark
            w0, w1 = detail["widths"]
            if rev:
                w0, w1 = w1, w0
            edge = Stroke((len(evidence),), nodes[u].xy, nodes[v].xy, "#000000", w0, w1, kind, side)
            detail.update(
                pair=[u, v],
                candidate=mark,
                length=round(d, 4),
                components=sorted(set(support or [])),
            )
            evidence.append(detail)
            links.append((u, v, edge))
            nodes[u].edges.append((v, edge))
            nodes[v].edges.append((u, edge))
    return links, evidence


def groups(nodes, links):
    seen = set()
    for i, n in enumerate(nodes):
        if i in seen or not n.edges:
            continue
        todo = [i]
        local = set()
        while todo:
            k = todo.pop()
            if k in local:
                continue
            local.add(k)
            todo.extend(j for j, e in nodes[k].edges)
        seen.update(local)
        yield sorted(local), [(a, b, e) for a, b, e in links if a in local]


def strokes(lines, tokens, small, gray, bond):
    nodes, refs, removed = _attach(lines, tokens)
    from .dashes import hatch_evidence

    hatches = hatch_evidence(nodes, small, bond)
    links, evidence = _links(nodes, refs, removed, gray, bond, hatches, small)
    occupied = [
        n.glyph
        for n in nodes
        if n.edges and (n.label in DIRECTIONAL or n.label in ("Me", "Et", "Ph", "Bn"))
    ]
    if len(set(occupied)) != len(occupied):
        raise ValueError("Ambiguous attachment at a condensed group. Check the bonded end.")
    return nodes, links, evidence
