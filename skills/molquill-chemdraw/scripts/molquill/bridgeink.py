"""A clipped ester bridge in an oblique bicyclic projection.

Pixel skeletons can mistake the gap behind an oxygen for a carbon
junction. Resolve only with a complete carbonyl, a two-sided interrupted
bond and the continuous front leg. Never assign a face to a lone stub.
"""

import numpy as np
from rdkit import Chem

from .chairs import _tag
from .ink import Stroke, norm, perp, unit


def _one(values):
    return values[0] if len(values) == 1 else None


def resolve_bridges(nodes, links, details, small, bond, mask, trace):
    xy = np.array([v.xy for v in nodes])

    def carbon(i):
        return nodes[i].label == "C" and nodes[i].glyph is None

    def unlink(i, j):
        n, m = nodes[i], nodes[j]
        n.edges[:] = [(k, o) for k, o in n.edges if k != j]
        m.edges[:] = [(k, o) for k, o in m.edges if k != i]
        links[:] = [(a, b, e) for a, b, e in links if {a, b} != {i, j}]

    def add(i, j, components, reason):
        e = Stroke((len(details),), xy[i], xy[j], "#000000", 0.057, 0.057)
        nodes[i].edges.append((j, e))
        nodes[j].edges.append((i, e))
        links.append((i, j, e))
        details.append(
            {
                "pair": [i, j],
                "candidate": "single",
                "components": sorted(set(components)),
                "recovered": reason,
                "length": round(e.length, 4),
            }
        )

    def continuous(i, j):
        a, b = xy[i], xy[j]
        t = np.linspace(0.28, 0.86, 37)
        z = np.linspace(-0.053, 0.053, 9)
        p = (a + (b - a) * t[:, None, None] + z[None, :, None] * perp(unit(b - a))) * bond
        x, y = np.clip(p.astype(int), 0, np.array(mask.shape[::-1]) - 1).T
        return np.mean(mask[y, x].max(0) > 118) > 0.88

    for o, node in enumerate(nodes):
        if node.spelling != "O" or len(node.edges) != 1:
            continue
        c, leg = node.edges[0]
        if leg.double or not carbon(c) or len(nodes[c].edges) != 3:
            continue
        if not any(e.double and nodes[k].label == "O" for k, e in nodes[c].edges):
            continue
        a = _one([j for j, e in nodes[c].edges if carbon(j) and not e.double])
        if a is None or len(nodes[a].edges) != 4:
            continue
        # At the crossing the three short skeleton traces appear to
        # converge, although the back stroke actually contains a gap.
        x = _one(
            [
                j
                for j, e in nodes[a].edges
                if carbon(j)
                and 0.41 < e.length < 0.83
                and len(nodes[j].edges) == 3
                and 0.24 < norm(xy[o] - xy[j]) < 0.56
            ]
        )
        if x is None or any(e.double or not carbon(j) for j, e in nodes[x].edges):
            continue
        v = unit(xy[x] - xy[o])
        b = _one(
            [
                j
                for j, e in nodes[x].edges
                if j != a and 0.82 < norm(xy[o] - xy[j]) < 1.41 and unit(xy[j] - xy[x]) @ v > 0.96
            ]
        )
        if b is None or len(nodes[b].edges) != 3:
            continue
        r = next(j for j, e in nodes[x].edges if j not in (a, b))
        axis = unit(xy[r] - xy[a])
        if not (
            1.03 < norm(xy[r] - xy[a]) < 1.49
            and abs(axis @ v) < 0.47
            and abs((xy[x] - xy[a]) @ perp(axis)) < 0.095
            and continuous(o, b)
        ):
            continue
        # The other side closes via exactly one more vertex. Reject
        # two unsplit, fully intersecting solid strokes.
        end = _one(
            [
                j
                for j, e in nodes[b].edges
                if carbon(j) and j != x and any(k == r for k, f in nodes[j].edges)
            ]
        )
        if end is None:
            continue
        p = (xy[x] + np.linspace(-0.25, 0.25, 51)[:, None] * axis) * bond
        px, py = np.clip(p.astype(int), 0, np.array(mask.shape[::-1]) - 1).T
        dark = mask[py, px] > 100
        if not np.any(~dark[11:24]) or not np.any(~dark[27:40]) or not dark[19:32].any():
            continue
        pieces = [part for k, e in nodes[x].edges for part in details[e.ids[0]]["components"]]
        if not pieces:
            continue
        rear = None
        stubs = [
            j
            for j, e in nodes[r].edges
            if j not in (x, end)
            and carbon(j)
            and len(nodes[j].edges) == 1
            and 0.33 < norm(xy[j] - xy[r]) < 0.78
        ]
        if stubs:
            stub = _one(stubs)
            if stub is None:
                continue
            along = unit(xy[stub] - xy[r])
            me = _one(
                [
                    j
                    for j, m in enumerate(nodes)
                    if m.spelling == "Me"
                    and not m.edges
                    and 1.13 < norm(xy[j] - xy[r]) < 1.56
                    and unit(xy[j] - xy[r]) @ along > 0.987
                ]
            )
            if me is None:
                continue
            border = unit(xy[b] - xy[end])
            if abs(border @ along) > 0.6:
                continue
            t, s = np.linalg.solve(np.stack([along, -border], axis=1), xy[end] - xy[r])
            if not (
                0 < s < norm(xy[b] - xy[end]) and norm(xy[stub] - xy[r]) < t < norm(xy[me] - xy[r])
            ):
                continue
            bars = [
                p
                for p in small
                if 0.11 < max(p.ext) / bond < 0.38
                and abs((p.mid / bond - xy[r]) @ perp(along)) < 0.072
                and t < (p.mid / bond - xy[r]) @ along < norm(xy[me] - xy[r])
                and np.ptp(p.coords() @ along) > 0.11 * bond
            ]
            if len(bars) != 1:
                continue
            unlink(r, stub)
            add(r, me, pieces + [bars[0].idx], "separate aligned stem behind the front edge")
            rear = me
        for i in (a, b, r):
            unlink(i, x)
        add(a, r, pieces, "interrupted edge behind the ester bridge")
        add(o, b, pieces, "continuous ester bridge across a clipped stroke")
        for label, i in [
            ("bridgeHead", a),
            ("bridgeFoot", b),
            ("bridgeOxygen", o),
            ("bridgeEster", c),
            ("rearCorner", r),
            ("outerCorner", end),
            ("rearTip", rear),
        ]:
            if i is not None:
                nodes[i].perspective = label
        # Foreshortened edges on the same ink component may be
        # shorter than a normal skeletal bond. Require an uninterrupted
        # single ridge between carbon junctions with full local support.
        for u, w, e in links:
            info = details[e.ids[0]]
            if (
                info.get("review") == "unusual intervertex distance"
                and set(info["components"]) & set(pieces)
                and 0.717 < e.length < 0.76
                and carbon(u)
                and carbon(w)
                and min(len(nodes[u].edges), len(nodes[w].edges)) >= 2
                and e.kind == "plain"
                and not e.double
                and info["coverage"] >= 0.97
                and 0.038 < min(info["widths"]) <= max(info["widths"]) < 0.104
                and len(info["ridges"]) == 1
            ):
                info.pop("review")
                info["recovered"] = "foreshortened carbon edge in bridge projection"
        trace.setdefault("projected_crossings", []).append(
            {
                "components": sorted(set(pieces)),
                "xy_bonds": xy[x].round(4).tolist(),
                "second_crossing": rear is not None,
            }
        )


def centres(mol, sketch, refs):
    """Require a closed six-ring and a common face for both bridge legs."""
    n = sketch.nodes
    a, b, r, end, o, c = (
        refs[k]
        for k in [
            "bridgeHead",
            "bridgeFoot",
            "rearCorner",
            "outerCorner",
            "bridgeOxygen",
            "bridgeEster",
        ]
    )

    def fresh(i):
        return [j for j, e in n[i].edges if n[j].label == "C" and j not in refs.values()]

    paths = [
        (x, y) for x in fresh(b) for y in fresh(a) if x != y and any(k == x for k, e in n[y].edges)
    ]
    if len(paths) != 1:
        raise ValueError("The perimeter of a projected bridge is uncertain.")
    x, y = paths[0]
    ring = [a, r, end, b, x, y]
    # The two existing wedge-to-H bonds corroborate a coherent
    # foreground convention. Do not lift a flat unmarked bridge.
    if not all(
        any(k == i and n[j].label == "H" and e.kind == "wedge" for k, j, e in sketch.links)
        for i in (x, y)
    ):
        raise ValueError("Check the two adjacent marked bridge junctions.")
    pts = np.asarray([n[i].xy for i in ring])
    signed = float(pts[:, 0] @ np.roll(pts[:, 1], -1) - pts[:, 1] @ np.roll(pts[:, 0], -1))
    if abs(signed) < 1.55:
        raise ValueError("Degenerate projected bridge.")
    if signed < 0:
        ring.reverse()
    signals = [(a, c, True), (b, o, True)]
    if "rearTip" in refs:
        signals.append((r, refs["rearTip"], False))
    result = []
    for i, j, face in signals:
        k = ring.index(i)
        m = mol.GetAtomWithIdx(i)
        order = [j, ring[(k + 1) % 6], ring[k - 1]]
        order.extend(h.GetIdx() for h in m.GetNeighbors() if h.GetIdx() not in order)
        if (
            m.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
            or m.GetDegree() != len(order)
            or not 3 <= len(order) <= 4
        ):
            raise ValueError("Unexpected stereochemistry at a projected bridge.")
        m.SetChiralTag(_tag(m, order, face))
        # Prefer a wedge to a visible terminal branch if possible.
        dst = order[3] if len(order) == 4 and order[3] < len(n) else j
        result.append({"vertex": i, "outside": dst, "position": "bridge" if face else "behind"})
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if any(not int(mol.GetAtomWithIdx(s["vertex"]).GetChiralTag()) for s in result):
        raise ValueError("Lost a centre in the projected bridge.")
    return result
