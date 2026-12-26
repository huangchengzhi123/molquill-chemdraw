"""Read open-ended scaffolds as checked graphics, never concrete molecules."""

from collections import Counter

import numpy as np
from rdkit import Chem

from .ink import norm
from .schema import Vector


def _open_sites(sk, cuts, bond):
    """A transverse wavy stroke must terminate one bare, unbranched end."""
    ends = []
    for p, axis in cuts:
        mid = p.mid / bond
        matches = [
            i
            for i, n in enumerate(sk.nodes)
            if n.label == "C"
            and n.glyph is None
            and len(n.edges) == 1
            and norm(n.xy - mid) < 0.30
            and abs(n.edges[0][1].u @ axis) < 0.39
            and not n.edges[0][1].double
            and n.edges[0][1].kind == "plain"
        ]
        if len(matches) != 1 or matches[0] in ends:
            raise ValueError("Ambiguous open end of a partial drawing.")
        ends.append(matches[0])
    if not ends:
        raise ValueError("A transverse wave must identify an open valence.")
    return ends


def _inspect(sk, ends):
    """Check the drawn local wedges, then check again with open valences."""
    from .inkgraph import decode_sketch
    from .parity import check_local

    audit = {}
    frame, *_ = decode_sketch(sk, record=audit, perspective=True)
    if audit.get("chair_projection") or len(sk.nodes) != frame.GetNumAtoms():
        raise ValueError("Do not interpret projections or expanded labels at a cut.")
    graph = Chem.RWMol(frame)
    for i in ends:
        graph.ReplaceAtom(i, Chem.Atom(0))
        sk.nodes[i].label = "*"
    Chem.SanitizeMol(graph)
    Chem.AssignStereochemistry(graph, cleanIt=True, force=True)
    wedges = [(a, b, e.kind, e.ids[0]) for a, b, e in sk.links if e.kind in ("hash", "wedge")]
    waves = [[a, b] for a, b, e in sk.links if e.kind == "wavy"]
    local = check_local(graph, [n.xy for n in sk.nodes], wedges)
    if local["issues"] or any(
        graph.GetAtomWithIdx(i).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
        for pair in waves
        for i in pair
    ):
        raise ValueError("Uncertain stereochemistry at a cut or a wavy bond.")
    graph.RemoveAllConformers()
    symbolic = Chem.MolToSmiles(Chem.RemoveHs(graph))
    if symbolic.count("*") != len(ends):
        raise ValueError("A cut was lost in the symbolic drawing.")
    return symbolic, local, waves


def _undulation(coords, a, b, resolution):
    """Require alternating lobes and fit a short train of half arcs."""
    span = norm(b - a)
    if not 0.31 < span < 1.5:
        raise ValueError("Unexpected wave length.")
    u = (b - a) / span
    v = np.array([-u[1], u[0]])
    x, y = ((coords - a) @ np.stack((u, v)).T).T
    near = (x >= 0) & (x <= span) & (abs(y) < 0.155)
    n = min(42, max(10, round(span * min(resolution / 2.0, 38))))
    bins = np.minimum(n - 1, (x[near] / span * n).astype(int))
    counts = np.bincount(bins, minlength=n)
    if min(counts) == 0:
        raise ValueError("Gap in a wavy stroke.")
    centre = np.bincount(bins, weights=y[near], minlength=n) / counts
    if np.ptp(centre) < 0.065:
        raise ValueError("Wave oscillation too small.")
    # A transverse cut can begin either side of the centre line.
    # Ignore noise near zero and fit only the number and phase of bends.
    centre -= np.mean(centre)
    t = (np.arange(n) + 0.5) / n
    modes = np.arange(max(3, round(span * 4)), min(15, round(span * 12)) + 1)
    motif = np.sin(np.pi * modes[:, None] * t)
    motif -= motif.mean(axis=1, keepdims=True)
    score = (motif @ centre) / (np.linalg.norm(motif, axis=1) * norm(centre))
    peak = int(np.argmax(abs(score)))
    if abs(score[peak]) < 0.50:
        raise ValueError("No stable alternating wave profile.")
    return int(modes[peak]), float(np.sign(score[peak]))


def _art(sk, obs, cuts, raw, parts, bond, factor, dims):
    lines = []
    unit = dims / bond

    def line(a, b, width):
        lines.append(
            Vector(
                kind="rule",
                start=(a / unit).round(7).tolist(),
                end=(b / unit).round(7).tolist(),
                line_width=round(width * bond / factor, 4),
            )
        )

    def wave(p, a, b):
        n, sign = _undulation(p.coords() / bond, a, b, bond)
        for k in range(n):
            x = a + (b - a) * k / n
            y = a + (b - a) * (k + 1) / n
            lines.append(
                Vector(
                    kind="arc",
                    start=(x / unit).round(7).tolist(),
                    end=(y / unit).round(7).tolist(),
                    sweep=sign * 166,
                    line_width=round(sk.width * bond / factor, 4),
                )
            )
            sign = -sign

    for p, axis in cuts:
        coords = p.coords() / bond
        centre = coords.mean(axis=0)
        t = (coords - centre) @ axis
        wave(p, centre + axis * t.min(), centre + axis * t.max())

    remaining = set(range(len(raw)))
    for i, j, e in sk.links:
        info = obs[e.ids[0]]
        if e.kind == "plain":
            continue
        if e.kind == "hash":
            ids = info.get("hatches", {}).get("components", [])
            if len(ids) < 3 or len(ids) != info["bars"]:
                raise ValueError("Hatch series incomplete.")
            for idx in ids:
                pts = parts[idx].coords() / bond
                mid = pts.mean(axis=0)
                axis = np.linalg.svd(pts - mid, full_matrices=False)[2][0]
                t = (pts - mid) @ axis
                if np.ptp(t) < 0.055:
                    raise ValueError("Unresolved short stereohatch.")
                line(mid + axis * t.min(), mid + axis * t.max(), len(pts) / np.ptp(t) / bond**2)
            continue
        if e.kind not in ("wedge", "wavy"):
            raise ValueError("Unresolved graphic bond.")
        a, b = sk.nodes[i].xy, sk.nodes[j].xy
        axis = (b - a) / norm(b - a)
        candidates = []
        for idx in remaining:
            r = raw[idx]
            coords = np.array([r.a - a, r.b - a])
            t = coords @ axis
            if (
                max(abs(coords @ np.array([-axis[1], axis[0]]))) < 0.104
                and -0.12 < min(t) < 0.24
                and 0.31 < max(t) < 1.19
                and len(r.ids) == 1
            ):
                candidates.append((idx, max(t)))
        if len(candidates) != 1:
            raise ValueError("No unique graphical stroke for a wedge or wave.")
        idx, extent = candidates[0]
        remaining.remove(idx)
        if e.kind == "wavy":
            wave(parts[raw[idx].ids[0]], a, a + axis * extent)
        else:
            # The skeleton of a filled taper stops short of its broad end.
            delta = axis * min(extent + 0.077, norm(b - a) - 0.055)
            for z in range(8):
                line(
                    a + delta * max(0, z - 0.15) / 8,
                    a + delta * (z + 1.1) / 8,
                    sk.width * (1 + 2 * (z + 0.5) / 8),
                )
    for idx in sorted(remaining):
        edge = raw[idx]
        line(edge.a - 0.03 * edge.u, edge.b + 0.03 * edge.u, sk.width)
        for q in (edge.a, edge.b):
            nearby = [n for n in sk.nodes if n.label == "C" and 0.044 < norm(n.xy - q) < 0.105]
            if len(nearby) == 1:
                line(q, nearby[0].xy, sk.width)
    return lines


def read_open_scaffold(image, parts, lines, chars, small, fs, bond, factor, existing):
    """Try one cut-out in isolation. Any doubtful reading keeps the omission notice."""
    from .bitmap import _mask, _sketch
    from .insets import _wave_bar
    from .pixels import remove_insets
    from .rastergraph import groups, labels, strokes
    from .rastertext import read_raster_text

    if not 2 <= len(parts) <= 100 or bond < 30:
        return
    objects = {p.idx: p for p in parts}
    dims = np.array(image.size)
    cuts = [(p, u) for p in parts if (u := _wave_bar(p, bond)) is not False]
    barred = {p.idx for p, _ in cuts}
    if not barred:
        return
    gray = 255 - np.asarray(image).min(2)
    glyphs = [g for g in chars if g.mark.idx in objects and g.mark.idx not in barred]
    skip = barred | {g.mark.idx for g in glyphs}
    tokens = labels(glyphs, fs, bond)
    raw = [e for e in lines if set(e.ids) <= objects.keys() and skip.isdisjoint(e.ids)]
    props = [p for p in small if p.idx in objects and p.idx not in skip]
    if len(raw) > 120:
        return
    mask = _mask(parts, gray, skip)
    nodes, links, details = strokes(remove_insets(raw), tokens, props, mask, bond)
    connected = [(v, e) for v, e in groups(nodes, links) if len(v) >= 2]
    if len(connected) != 1 or len(connected[0][0]) < 5:
        return
    sk, obs, issues = _sketch(nodes, *connected[0], details, {t.ids[0]: t for t in tokens})
    if issues or any(e.color != "#000000" for e in raw):
        return
    ends = _open_sites(sk, cuts, bond)
    symbolic, local, waves = _inspect(sk, ends)
    used = barred | {i for e in raw for i in e.ids}
    used.update(i for o in obs for i in o.get("hatches", {}).get("components", []))
    marks = []
    for p in parts:
        if p.idx in used:
            continue
        if max(p.ext) > 1.42 * fs:
            # A separator can intersect the annotation crop. Accept it only
            # if an existing full-length line already covers the mark.
            if not any(
                v.kind == "rule"
                and norm((np.asarray(v.start) + v.end) * dims / 2 - p.mid) < 0.12 * bond
                and abs(norm((np.asarray(v.start) - v.end) * dims) - max(p.ext)) < 0.2 * bond
                for v in existing
            ):
                return
            continue
        marks.append(p.mark().scaled(factor))
    captions = read_raster_text(marks, gray, factor, fs / factor, dims / factor)
    seen = Counter(t.text for t, _ in captions if any(c.isalpha() for c in t.text))
    if seen != Counter(t["reading"] for t in sk.labels):
        return
    art = _art(sk, obs, cuts, raw, objects, bond, factor, dims)
    if len(art) > 180 or len(art) + len(existing) > 272:
        return
    return (
        art,
        captions,
        dict(
            reason="Truncated drawing. Transverse waves indicate open ends. Graphics only, no molecular record.",
            open_ends=ends,
            wavy_pairs=waves,
            symbolic_smiles=symbolic,
            local_parity=local,
            trace=sk.summary(),
        ),
    )
