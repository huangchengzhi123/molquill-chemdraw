"""Projected piperidones. Validate visible strokes before assigning a face.

An upright C–H crosses the rear edge. The gap *on both sides* of the
uninterrupted upright stroke establishes the near face. A second crossing
may have exactly the opposite depth. Do not propagate stereochemistry
between drawings. Mirror images reverse the sense of the ligand orders.
"""

import numpy as np
from rdkit import Chem

from .cageink import Repair, _alone
from .chairs import _frame, _tag
from .ink import norm, perp, unit
from .inkgraph import Node


def _double(lines, oxygen, carbon):
    paths = []
    for e in lines:
        near, far = sorted((e.a, e.b), key=lambda q: norm(q - oxygen))
        if (
            norm(near - oxygen) < 0.57
            and 0.44 < e.length < 1.16
            and norm(far - carbon) < 0.29
            and norm(near - oxygen) < norm(far - oxygen) * 0.54
        ):
            paths.append((near, far, e))
    if len(paths) != 2:
        return
    (a, b, _), (c, d, _) = paths
    if (
        unit(a - b) @ unit(c - d) < 0.982
        or not all(0.075 < abs((p - q) @ perp(unit(a - b))) < 0.24 for p, q in [(a, c), (b, d)])
        or (a - c) @ (b - d) <= 0
    ):
        return
    return (b + d) / 2, [i for _, _, e in paths for i in e.ids]


def _interrupted(profile, end=0.96):
    """Black, white, black, white, black. Reject a vertex or a single break."""
    a = profile[: round(len(profile) * end)]
    runs = np.diff(np.r_[0, np.flatnonzero(a[1:] != a[:-1]) + 1, len(a)])
    if len(runs) != 5 or not a[0] or min(runs) < 2:
        return False
    return bool(
        max(runs[1], runs[3]) <= 0.225 * len(a)
        and runs[2] <= 0.29 * len(a)
        and min(runs[0], runs[-1]) >= 0.09 * len(a)
    )


def _tint(rgb, xy, bond):
    x, y = (xy * bond).astype(int)
    radius = round(0.43 * bond)
    q = rgb[max(0, y - radius) : y + radius, max(0, x - radius) : x + radius]
    return np.count_nonzero(np.ptp(q, axis=2) > 30) > 0.036 * bond**2


def _read(r, lines, rgb, i, h):
    ns = r.nodes
    p = r.xy[i]
    dx = r.xy[h, 0] - p[0]
    axes = np.array([dx, abs(dx)])
    xy = (r.xy - p) / axes

    def point(x, y):
        return p + axes * [x, y]

    def find(x, y, label="C", tol=0.23):
        return _alone(
            j for j in r.near(point(x, y), label, tol * abs(dx)) if label != "C" or ns[j].edges
        )

    # In a horizontal chair, adjacent short edges at the near corner
    # converge. The axial hydrogen is above them, opposite the side chain.
    near = find(1, -0.24)
    tip = find(2, 0)
    left = find(-0.50, -0.87)
    o = find(2, -1.80, "O", 0.31)
    if None in (near, tip, left, o) or ns[o].spelling != "O":
        return
    chain = _alone(k for k, e in ns[near].edges if xy[k, 1] > 0.31 and not e.double)
    if chain is None or not 0.72 < norm(r.xy[chain] - r.xy[near]) < 1.22:
        return
    pair = _double(lines, r.xy[o], point(1.5, -0.87))
    if pair is None:
        return
    carbonyl, ids = pair
    top = _alone(
        k for k, e in ns[left].edges if xy[k, 1] < -1.47 and abs(xy[k, 0] - xy[left, 0]) < 0.24
    )
    unsaturated = any(e.double and xy[k, 0] > 0.12 for k, e in ns[left].edges)
    if unsaturated == (top is not None):
        return
    lower = find(0.5, 0.52, "H")
    joint = find(0, -1.53, "C", 0.24)
    if (lower is None) != (joint is None) or (unsaturated and joint is not None):
        return
    # The junction is opposite the near corner. In a half-chair the
    # unsaturated side slopes upward instead. Fit to the measured double.
    if unsaturated:
        j = _alone(k for k, e in ns[left].edges if e.double and xy[k, 0] > 0.12)
        if j is None or norm(xy[j] - [0.5, -1.12]) > 0.22:
            return
        back = r.xy[j]
    else:
        back = point(0.5, -0.65)
        if lower is not None:
            back[0] = r.xy[lower, 0]
    front = r.xy[near].copy()
    front[0] = r.xy[h, 0]
    # A vertical bond above the chair must be continuous past the
    # intersection. The reverse crossing is required below the fused ring.
    if not (
        _interrupted(r.profile(back, carbonyl, 0.042))
        and r.profile(front, r.xy[h], 0.046)[:28].all()
        and r.profile(r.xy[left], back, 0.061).mean() > 0.91
        and r.profile(carbonyl, r.xy[tip]).mean() > 0.93
        and r.profile(front, r.xy[tip], 0.048).mean() > 0.94
        and r.profile(p, front, 0.047)[17:].all()
    ):
        return
    if lower is not None and (
        not _interrupted(r.profile(back, r.xy[lower], 0.045), 0.69)
        or r.profile(back, r.xy[joint]).mean() < 0.92
    ):
        return

    central = {
        j for j, (x, y) in enumerate(xy) if 0.16 < x < 2.26 and -1.63 < y < 0.14 and ns[j].edges
    }
    protected = {i, o, near, tip, left, h, lower, joint}
    if not {near, tip} <= central:
        return
    unknown = central - protected
    if any(
        ns[j].glyph is not None
        or ns[j].perspective
        or any(k not in central | protected for k, e in ns[j].edges)
        for j in unknown
    ):
        return
    if any(
        k not in central | protected | {chain} for j in [near, tip, o, h] for k, e in ns[j].edges
    ):
        return
    if any(k not in central for k, e in ns[h].edges + ns[o].edges):
        return
    if lower is not None and any(k not in central for k, e in ns[lower].edges):
        return
    if not any(k == i for k, e in ns[left].edges):
        return
    if top is not None and sum(k not in central for k, e in ns[left].edges) != 3:
        return

    # Require an actual contiguous printed protecting group or a fully
    # accounted-for nitrogen. Never complete an N substituent by valence.
    cap = None
    if ns[i].spelling == "N" and not any(k != left and k not in central for k, e in ns[i].edges):
        cap = find(-0.50, 0, "CO2Me", 0.18)
        if (
            cap is None
            or ns[cap].edges
            or abs(xy[cap, 1]) > 0.09
            or ns[cap].spelling != ("MeO2C" if dx > 0 else "CO2Me")
        ):
            return
    elif ns[i].spelling not in ("N", "HN", "NH"):
        return
    for k, e in ns[left].edges:
        if k in central:
            continue
        if e.kind != "plain" and not (e.kind == "wedge" and _tint(rgb, r.xy[left], r.bond)):
            return
    if any(
        e.kind not in ("plain", "bold") and not (e.kind == "wedge" and _tint(rgb, front, r.bond))
        for k, e in ns[near].edges
        if k == chain
    ):
        return
    return dict(
        ring=(i, near, tip, left),
        top=top,
        o=o,
        axial=h,
        lower=lower,
        chain=chain,
        side=joint,
        cap=cap,
        front=front,
        back=back,
        carbonyl=carbonyl,
        patch=unknown,
        ids=ids,
        unsaturated=unsaturated,
    )


def _restore(r, t, trace):
    ns = r.nodes
    i, a, b, f = t["ring"]
    h, o = t["axial"], t["o"]
    removed = t["patch"] | {a, b, f}
    ext = [j for j, _ in ns[f].edges if j not in removed and j != i]
    r.components = sorted(
        set(t["ids"])
        | {k for j in removed for _, e in ns[j].edges for k in r.details[e.ids[0]]["components"]}
    )
    r.drop(removed)
    r.move(a, t["front"])
    c, d = len(ns), len(ns) + 1
    ns.extend([Node(t["carbonyl"]), Node(t["back"])])
    r.xy = np.vstack([r.xy, t["carbonyl"], t["back"]])
    r.metrics = []

    def edge(j, k, minimum=0.85, reason="piperidone perspective", **kw):
        r.connect(j, k, min_ink=minimum, proof=reason, **kw)

    edge(f, i, 0.47)
    edge(i, a, 0.59, "near edge interrupted only by N", kind="bold")
    edge(a, b, kind="bold")
    edge(b, c)
    edge(c, o, 0.48, "paired carbonyl strokes", double="center")
    edge(c, d, 0.61, "axial H crossing in front of rear edge")
    edge(
        d,
        f,
        double="right"
        if t["unsaturated"] and r.xy[i, 0] < r.xy[a, 0]
        else "left"
        if t["unsaturated"]
        else None,
    )
    edge(a, h, 0.6, "continuous axial H bond")
    edge(a, t["chain"])
    for k in ext:
        edge(f, k)
    if t["lower"] is not None:
        edge(d, t["lower"], 0.42, "opposite axial H crossing behind near edge")
        edge(d, t["side"])
    if t["cap"] is not None:
        # The adjoining printed labels provide the evidence, not a stroke.
        edge(i, t["cap"], 0, "contiguous carbamate label", ink=0)
    for j, role in zip(
        (i, a, b, c, d, f), ("N", "alpha", "tip", "keto", "rear", "junction"), strict=True
    ):
        r.hint(j, "aza_" + role)
    r.reset()
    trace.setdefault("aza_chairs", []).append(
        dict(
            paths=list(r.metrics),
            axial_crossings=1 + int(t["lower"] is not None),
            enone=t["unsaturated"],
            components=r.components,
        )
    )


def _halide(r, i):
    """Attach a measured terminal halide on the outer side of a fused chair."""
    alpha = _alone(j for j, e in r.nodes[i].edges if r.nodes[j].perspective == "aza_alpha")
    if alpha is None:
        return
    outer = np.sign(r.xy[i, 0] - r.xy[alpha, 0])
    for j, _ in list(r.nodes[i].edges):
        if r.nodes[j].label != "C" or r.nodes[j].perspective:
            continue
        for k, _ in r.nodes[j].edges:
            if k == i or len(r.nodes[k].edges) != 3 or r.nodes[k].label != "C":
                continue
            for end, edge in r.nodes[k].edges:
                if (
                    end == j
                    or len(r.nodes[end].edges) != 1
                    or r.nodes[end].glyph is not None
                    or edge.double
                    or edge.kind != "plain"
                ):
                    continue
                stop = r.xy[end] - r.xy[k]
                if not 0.53 < norm(stop) < 0.91:
                    continue
                opts = [
                    n
                    for n, v in enumerate(r.nodes)
                    if v.label in ("Cl", "Br")
                    and not v.edges
                    and 0.36 < norm(v.xy - r.xy[end]) < 0.69
                    and unit(v.xy - r.xy[end]) @ unit(stop) > 0.97
                    and unit(stop)[0] * outer > 0.78
                ]
                x = _alone(opts)
                if x is None or r.coverage(k, x) < 0.51 or r.coverage(k, end) < 0.92:
                    continue
                r.remove(k, end)
                r.connect(
                    k,
                    x,
                    min_ink=0.51,
                    parts=r.details[edge.ids[0]]["components"],
                    proof="aligned halide beyond terminal stub",
                )
                r.reset()
                return


def recover(nodes, links, details, tokens, parts, mask, bond, lines, rgb, trace):
    hydrogen = [j for j, n in enumerate(nodes) if n.label == "H"]
    if not hydrogen:
        return
    r = Repair(nodes, links, details, tokens, parts, mask, bond)
    for i, n in enumerate(nodes):
        if n.label != "N" or not n.edges or n.perspective:
            continue
        candidates = []
        for h in hydrogen:
            dx, dy = r.xy[h] - n.xy
            if 0.73 < abs(dx) < 1.28 and -1.73 < dy / abs(dx) < -1.08:
                q = _read(r, lines, rgb, i, h)
                if q:
                    candidates.append(q)
        if len(candidates) == 1:
            _restore(r, candidates[0], trace)
            _halide(r, i)


def centres(mol, sketch, refs):
    ns = sketch.nodes
    ring = [refs.get("aza_" + k) for k in ("N", "alpha", "tip", "keto", "rear", "junction")]
    if None in ring:
        raise ValueError("Incomplete projected piperidone.")
    n, a, b, c, d, f = ring
    right = ns[n].xy[0] < ns[a].xy[0]
    out = []

    def apply(j, order, target, down, feature):
        atom = mol.GetAtomWithIdx(j)
        actual = {a.GetIdx() for a in atom.GetNeighbors()}
        if (
            len(order) != len(actual)
            or set(order) != actual
            or target not in actual
            or int(atom.GetChiralTag())
        ):
            raise ValueError("Ambiguous piperidone junction. Review the axial substituents.")
        atom.SetChiralTag(_tag(atom, order, down))
        out.append(dict(vertex=j, outside=target, position=feature, ligands=order, chair=ring))

    for k in [1, 4, 5]:
        j = ring[k]
        if any(e.double for _, e in ns[j].edges):
            continue
        branches = [sub for sub, _ in ns[j].edges if sub not in ring]
        if k == 4 and not branches:
            continue
        axial = _alone(
            sub
            for sub in branches
            if (
                ns[sub].label == "H"
                if k != 5
                else abs(ns[j].xy[0] - ns[sub].xy[0]) < 0.26 and ns[j].xy[1] - ns[sub].xy[1] > 0.68
            )
        )
        if axial is None or len(branches) != 2:
            raise ValueError("Missing vertical ligand on a projected ring.")
        lateral = next(sub for sub in branches if sub != axial)
        apply(
            j,
            [ring[k - 1], ring[(k + 1) % 6], axial, lateral],
            axial,
            (k != 4) == right,
            "axial down" if k == 4 else "axial up",
        )
    xy = np.array([v.xy for v in ns])
    for cycle in mol.GetRingInfo().AtomRings():
        if len(cycle) != 6 or set(ring) & set(cycle) != {f, n} or max(cycle) >= len(ns):
            continue
        frame = _frame(cycle, xy)
        if not frame:
            raise ValueError("Uncertain projection at fused amine.")
        seq, axis, bend = frame
        for k, j in enumerate(seq):
            if j in ring:
                continue
            ext = [sub for sub, _ in ns[j].edges if sub not in seq]
            if not ext:
                continue
            if len(ext) != 1 or ns[ext[0]].label not in ("F", "Cl", "Br", "I"):
                raise ValueError("Unresolved substituent in fused chair.")
            other = ext[0]
            direction = unit(xy[other] - xy[j])
            if (direction @ axis) * (1 if k in (0, 1, 5) else -1) < 0.87:
                raise ValueError("Review axial/equatorial direction of the halide.")
            apply(
                j,
                [seq[k - 1], seq[(k + 1) % 6], other],
                other,
                (k % 2 == 1) == (bend > 0),
                "equatorial halide",
            )
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if any(not int(mol.GetAtomWithIdx(x["vertex"]).GetChiralTag()) for x in out):
        raise ValueError("Degenerate stereochemistry in projected amine.")
    return out
