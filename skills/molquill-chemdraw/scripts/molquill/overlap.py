"""Repair short collinear ink on both sides of a bold bond in a compact cage."""

from itertools import combinations

import numpy as np

from .cageink import Repair
from .ink import norm, perp, unit
from .projectionfit import intersection
from .rastergraph import groups


def _bridges(nodes, ix, edges, parts, bond):
    """A pair of loose ends needs two interrupted lines and two overpasses."""
    bold = [(a, b) for a, b, e in edges if e.kind == "bold" and not e.double]
    if len(bold) < 2 or len(edges) < len(ix) + 2 or any(nodes[i].perspective for i in ix):
        return []
    tips = []
    for i in ix:
        n = nodes[i]
        if len(n.edges) != 1 or n.glyph is not None:
            continue
        j, e = n.edges[0]
        if (
            len(nodes[j].edges) >= 2
            and 0.215 < e.length < 0.68
            and not e.double
            and nodes[j].label == "C"
        ):
            tips.append((i, j))
    if len(tips) < 3 or len(tips) > 18:
        return []
    xy = np.array([n.xy for n in nodes])
    links = []
    for (i, j), (tip, k) in combinations(tips, 2):
        if j == k or not 0.68 < norm(xy[k] - xy[j]) < 1.55:
            continue
        v = unit(xy[k] - xy[j])
        if min(v @ unit(xy[i] - xy[j]), v @ unit(xy[k] - xy[tip])) < 0.93:
            continue
        if not 0.15 < (xy[tip] - xy[i]) @ v < 0.61:
            continue
        for a, b in bold:
            if len({a, b, j, k}) < 4:
                continue
            if intersection(xy[a], xy[b], xy[i], xy[tip]) is not None:
                links.append((j, k, {i, tip}, (a, b), None))
    for i, j in tips:
        if not any(j in (a, b) for a, b, *_ in links):
            continue
        v = unit(xy[i] - xy[j])
        for p in parts:
            if not 0.112 * bond < max(p.ext) < 0.47 * bond or p.density < 0.32:
                continue
            mid = p.mid / bond
            vec = mid - xy[j]
            if not 0.59 < vec @ v < 1.18 or abs(vec @ perp(v)) > 0.124:
                continue
            pts = p.coords() / bond
            if np.ptp(pts @ v) < 1.18 * np.ptp(pts @ perp(v)):
                continue
            for a, b in bold:
                if j in (a, b) or intersection(xy[a], xy[b], xy[i], mid) is None:
                    continue
                target = xy[j] + unit(vec) * np.max((pts - xy[j]) @ unit(vec))
                links.append((j, i, set(), (a, b), (p.idx, target)))
    if len(links) != 2 or len({link[3] for link in links}) != 2:
        return []
    if len({i for link in links for i in link[:2]}) != 3:
        return []
    return links


def recover_overpasses(nodes, links, details, tokens, parts, mask, bond, trace):
    frames = []
    for ix, edges in groups(nodes, links):
        proposals = _bridges(nodes, ix, edges, parts, bond)
        if proposals:
            frames.append((ix, edges, proposals))
    if not frames:
        return
    repair = Repair(nodes, links, details, tokens, parts, mask, bond)
    for _, edges, proposals in frames:
        for a, b, tips, front, tail in proposals:
            repair.components = sorted(
                {
                    i
                    for m, n, e in edges
                    if {m, n}.intersection(tips | {a, b})
                    for i in details[e.ids[0]]["components"]
                }
            )
            if tail is not None:
                repair.remove(a, b)
                repair.move(b, tail[1])
                repair.components.append(tail[0])
            else:
                repair.drop(tips)
            repair.connect(a, b, min_ink=0.58, proof="Aligned strokes continue behind a bold bond")
            links[-1][2].rear = True
            trace.setdefault("depth_evidence", []).append(
                dict(
                    rear=[a, b],
                    front=list(front),
                    proof="two aligned segments with a foreground crossing",
                )
            )
        repair.reset()
        # Defer foreshortening and bold thickness decisions to the 3-D
        # fit, but keep all other measurement warnings as hard stops.
        for i, j, e in edges:
            q = details[e.ids[0]]
            reason = q.get("review")
            if (e.kind == "bold" and reason == "broad solid stroke") or (
                e.kind == "plain"
                and reason == "unusual intervertex distance"
                and 0.56 < e.length < 1.4
                and len(nodes[i].edges) >= 3
                and len(nodes[j].edges) >= 3
                and q["coverage"] > 0.8
            ):
                q["perspective_review"] = q.pop("review")
    trace["warnings"].append(
        "Provisional depth reading at interrupted strokes. Verify every bridgehead and all rear substituents."
    )
