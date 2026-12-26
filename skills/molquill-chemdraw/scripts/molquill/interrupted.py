"""Read compact ring projections using actual interruptions in the source ink.

A crossing is supported by a solid stroke and clear gutters on both sides.
Never join strokes on valence alone. A restored graph still has to pass the
independent perspective and stereo checks in projectionfit.
"""

from itertools import combinations

import numpy as np

from .cageink import Repair, _alone
from .ink import norm, perp, unit
from .projectionfit import intersection
from .rastergraph import groups


def _gap(r, i, j, a, b, *, label=False):
    """Require visible near and far segments bracketing a single overpass."""
    if len({i, j, a, b}) < 4:
        return None
    x, y, f, g = r.xy[[i, j, a, b]]
    length = norm(x - y)
    if not 0.64 < length < 1.94:
        return None
    t = intersection(x, y, f, g)
    if t is None or not 0.17 < t[0] < 0.83:
        return None
    ink = r.profile(x, y, 0.051)
    centre = int(round((t[0] - 0.055) * (len(ink) - 1) / 0.89))
    if not ink[centre]:
        return None
    left = np.flatnonzero(~ink[:centre])
    right = np.flatnonzero(~ink[centre:]) + centre
    if not len(left) or not len(right):
        return None
    left_inner, h = int(left[-1]), int(right[0])
    pitch = 0.89 * length / (len(ink) - 1)
    if (h - left_inner - 1) * pitch > 0.39 or min(left_inner, len(ink) - 1 - h) < 2:
        return None
    # Reject a pair of isolated anti-aliased pixels and strokes without
    # ink continuing beyond the gutter.
    lo, hi = left_inner, h
    while lo and not ink[lo - 1]:
        lo -= 1
    while hi + 1 < len(ink) and not ink[hi + 1]:
        hi += 1
    widths = (left_inner - lo + 1, hi - h + 1)
    if min(widths) * pitch < 0.018 or max(widths) * pitch > 0.23 or sum(widths) * pitch < 0.080:
        return None
    far = ink[hi + 1 :]
    if lo < 3 or len(far) < 3 or ink[:lo].mean() < 0.78:
        return None
    if far[:5].mean() < 0.72 or (not label and far.mean() < 0.78):
        return None
    return (i, j, a, b, round(float(ink.mean()), 4), [round(w * pitch, 3) for w in widths])


def _back(r, item, proof, record, parts=()):
    i, j, a, b, ink, spaces = item
    r.remove(i, j)
    r.connect(i, j, proof=proof, ink=ink, min_ink=0.49, parts=r.components + list(parts))
    r.links[-1][2].rear = True
    for x, y, e in r.links:
        if {x, y} == {a, b}:
            e.overpass = True
    record.setdefault("depth_evidence", []).append(
        dict(rear=[i, j], front=[a, b], gutters=spaces, proof=proof)
    )


def _adj(r, i, exclude=()):
    return [j for j, e in r.nodes[i].edges if j not in exclude]


def _tip(r, i):
    n = r.nodes[i]
    return len(n.edges) == 1 and n.glyph is None and n.label == "C" and not n.edges[0][1].double


def _inside(r, m, i, j, width=0.19):
    a, b, x = r.xy[[i, j, m]]
    t = unit(b - a)
    return abs((x - a) @ perp(t)) < width and 0.04 < (x - a) @ t < norm(b - a) - 0.04


def _dangling(r, ix, paths):
    return {
        j
        for j in ix
        if _tip(r, j)
        and any(r.nodes[j].edges[0][0] in (a, b) and _inside(r, j, a, b) for a, b, *_ in paths)
    }


def _fan(r, ix):
    for pivot in ix:
        body = r.nodes[pivot]
        if body.label != "C" or len(body.edges) != 3:
            continue
        front = _alone(j for j, e in body.edges if e.kind == "bold" and not e.double)
        ends = [j for j, e in body.edges if e.kind == "wedge" and not e.double]
        if front is None or len(ends) != 2:
            continue
        crown = _alone(
            j
            for j in ends
            if len(r.nodes[j].edges) == 4 and any(r.nodes[k].label == "Me" for k in _adj(r, j))
        )
        if crown is None:
            continue
        end = next(j for j in ends if j != crown)
        turn = _alone(_adj(r, end, [pivot]))
        if turn is None or not any(e.double for _, e in r.nodes[turn].edges):
            continue
        back = [j for j in _adj(r, crown, [pivot]) if r.nodes[j].label == "C"]
        if len(back) != 2:
            continue
        for base, rim in (back, back[::-1]):
            down = _gap(r, base, turn, front, pivot)
            if not down:
                continue
            # A single printed terminal label, not either of two neighbours.
            hits = []
            for label in r.near(r.xy[base], "Me", 1.94):
                if r.nodes[label].edges:
                    continue
                up = _gap(r, base, label, rim, crown, label=True)
                if not up:
                    continue
                if not any(_tip(r, t) and _inside(r, t, base, label) for t in _adj(r, base)):
                    continue
                hits.append(up)
            if len(hits) == 1:
                yield pivot, front, crown, end, turn, base, rim, down, hits[0]


def _edge(r, i, j):
    return _alone(e for k, e in r.nodes[i].edges if k == j)


def _bend(r, i, j):
    e = _edge(r, i, j)
    if not e or e.double or e.kind not in ("plain", "bold", "wedge"):
        return
    e.kind = "bold"
    d = r.details[e.ids[0]]
    d["projection"] = "continuous heavy ring edge"


def _review(r, vertices):
    for a, b, e in r.links:
        if a not in vertices or b not in vertices:
            continue
        d = r.details[e.ids[0]]
        why = d.get("review")
        if (e.kind == "bold" and why == "broad solid stroke") or (
            why == "unusual intervertex distance"
            and 0.56 < e.length < 1.59
            and len(r.nodes[a].edges) >= 2
            and len(r.nodes[b].edges) >= 2
            and d["coverage"] > 0.81
        ):
            d["perspective_review"] = d.pop("review")


def _doubletip(r, center):
    # Distinguish a shortened C=O stroke from a true terminal methylene.
    for tip, e in r.nodes[center].edges:
        if not e.double or len(r.nodes[tip].edges) != 1 or r.nodes[tip].glyph is not None:
            continue
        v = unit(r.xy[tip] - r.xy[center])
        candidates = []
        for o in r.near(r.xy[tip], "O", 0.52):
            delta = r.xy[o] - r.xy[tip]
            if (
                not r.nodes[o].edges
                and r.nodes[o].spelling == "O"
                and 0.22 < delta @ v < 0.50
                and abs(delta @ perp(v)) < 0.205
            ):
                candidates.append(o)
        if len(candidates) == 1:
            o = candidates[0]
            r.remove(center, tip)
            r.connect(
                center,
                o,
                double=e.double,
                min_ink=0.57,
                proof="Printed O along a short terminal double bond",
            )
            r.reset()


def _axial(r, ix, front, base, rim):
    h = _alone(j for j, _ in r.nodes[front].edges if r.nodes[j].label == "H")
    if h is None:
        return None
    axis = unit(r.xy[front] - r.xy[h])
    candidates = []
    for lab in ("O", "OMs"):
        for o in r.near(r.xy[front], lab, 1.95):
            v = r.xy[o] - r.xy[front]
            if (
                not 1.26 < norm(v) < 1.95
                or unit(v) @ axis < 0.62
                or len(r.nodes[o].edges) > 1
                or r.profile(r.xy[front], r.xy[o], 0.045)[:36].mean() < 0.93
            ):
                continue
            for j in ix:
                if r.nodes[j].label != "C" or len(r.nodes[j].edges) < 2:
                    continue
                top = _gap(r, j, rim, front, o)
                lower = _gap(r, j, base, front, o)
                if top and lower:
                    candidates.append((o, top, lower))
    return _alone(candidates)


def _peroxide(r, oxygen):
    if r.nodes[oxygen].spelling != "O":
        return
    # For two short labels the bond itself may occupy only one third
    # of their centre-to-centre distance. It must be visible on its own.
    joined = []
    for j in r.near(r.xy[oxygen], "Ot-Bu", 1.30):
        delta = r.xy[j] - r.xy[oxygen]
        if r.nodes[j].edges or norm(delta) < 0.80:
            continue
        t = unit(delta)
        for p in r.parts:
            if norm(p.mid / r.bond - r.xy[oxygen] - 0.5 * delta) > 0.12:
                continue
            vec = p.coords() / r.bond
            if (
                0.28 < np.ptp(vec @ t) < 0.58
                and np.ptp(vec @ perp(t)) < 0.116
                and r.profile(r.xy[oxygen], r.xy[j], 0.05)[18:30].all()
            ):
                joined.append((j, p.idx))
    if len(joined) == 1:
        j, index = joined[0]
        r.connect(
            oxygen,
            j,
            proof="Short stroke between two printed oxygen anchors",
            ink=float(r.profile(r.xy[oxygen], r.xy[j], 0.05)[18:30].mean()),
            parts=[index],
        )


def _minus(r, ix, trace):
    for j in ix:
        a = r.nodes[j]
        if a.spelling != "O" or a.charge or len(a.edges) != 1 or a.edges[0][1].double:
            continue
        size = r.tokens[a.glyph].chars[0].mark.ext[1]
        hits = [
            p
            for p in r.parts
            if 0.41 < p.ext[0] / size < 0.80
            and 0.07 < p.ext[1] / size < 0.19
            and p.density > 0.84
            and norm((p.mid - r.xy[j] * r.bond) / size - (0.7, -0.69)) < 0.19
        ]
        if len(hits) == 1:
            a.charge = -1
            r.tokens[a.glyph].spelling = "O-"
            trace.setdefault("printed_charges", []).append(
                dict(vertex=j, mark=hits[0].idx, charge=-1)
            )


def _repair_fan(r, ix, fan, trace):
    pivot, front, crown, end, turn, base, rim, down, up = fan
    # An edgeless group above a vertical arm needs the printed H at the
    # opposite end plus two separate continuations behind that arm.
    vertical = _axial(r, ix, front, base, rim)
    if vertical:
        o, top, lower = vertical
        dangling = _dangling(r, ix, [top, lower, (front, o)])
        for t in _adj(r, front):
            if (
                t != o
                and not r.nodes[t].glyph
                and _inside(r, t, front, o)
                and set(_adj(r, t)) <= {front, rim, base, top[0]}
            ):
                dangling.add(t)
        r.drop(dangling)
        r.remove(front, o)
        r.connect(front, o, min_ink=0.73, proof="Axial stroke crossing two separated rear bonds")
        _peroxide(r, o)
        for cut in (top, lower):
            _back(r, cut, "Two intercepted back edges at the same printed substituent", trace)
        r.reset()
    # Where a width change created a short false vertex require a fully
    # inked straight path across it and an uninterrupted broad neighbour.
    for j, e in list(r.nodes[front].edges):
        if (
            len(r.nodes[j].edges) != 2
            or r.nodes[j].glyph
            or e.double
            or e.length > 0.43
            or e.kind not in ("bold", "wedge")
        ):
            continue
        k = _alone(_adj(r, j, [front]))
        if k is None or _edge(r, j, k).kind != "bold" or not _inside(r, j, front, k, 0.12):
            continue
        if r.coverage(front, k) < 0.98 or not 0.82 < norm(r.xy[front] - r.xy[k]) < 1.31:
            continue
        r.drop([j])
        r.connect(k, front, kind="bold", proof="Width break on a continuous heavy stroke")
        r.reset()
    _doubletip(r, turn)
    r.drop(_dangling(r, ix, [down, up]))
    _back(r, down, "Interrupted ring behind a continuous heavy edge", trace)
    _back(r, up, "Interrupted substituent aligned with a printed label", trace)
    r.reset()
    for j in (end, crown):
        _bend(r, pivot, j)
    edge = _edge(r, turn, end)
    if edge.kind == "wedge":
        edge.kind = "plain"
        r.details[edge.ids[0]]["projection"] = "Continuation of a tapered ring edge"
    for j, e in r.nodes[front].edges:
        if j == pivot or r.nodes[j].glyph or e.double:
            continue
        if e.kind in ("wedge", "bold") and len(r.nodes[j].edges) > 1:
            _bend(r, front, j)
    if any(r.nodes[j].label in ("O", "OMs") and not e.double for j, e in r.nodes[front].edges):
        r.nodes[front].perspective = "raised_substituent"
    _minus(r, ix, trace)
    _review(r, ix)


def _paired(r, ix, edges):
    """Two aligned ends in a compact polycycle with a heavy front circuit."""
    if len(edges) - len(ix) < 2:
        return
    strong = [
        (i, j)
        for i, j, e in edges
        if e.kind in ("wedge", "bold")
        and len(r.nodes[i].edges) >= 2
        and len(r.nodes[j].edges) >= 2
        and not e.double
    ]
    if len(strong) < 3:
        return
    tips = [j for j in ix if _tip(r, j) and 0.19 < r.nodes[j].edges[0][1].length < 0.91]
    for i, j in combinations(tips, 2):
        a, b = (_adj(r, k)[0] for k in (i, j))
        if a == b or min(len(r.nodes[k].edges) for k in (a, b)) != 4:
            continue
        v = unit(r.xy[b] - r.xy[a])
        if min(unit(r.xy[i] - r.xy[a]) @ v, unit(r.xy[b] - r.xy[j]) @ v) < 0.93:
            continue
        if not 0.16 < (r.xy[j] - r.xy[i]) @ v < 0.56:
            continue
        if not any(any(r.nodes[k].label == "Me" for k in _adj(r, t)) for t in (a, b)):
            continue
        for p, q, e in edges:
            if e.double or not set((p, q)).intersection(u for pair in strong for u in pair):
                continue
            if not _inside(r, i, a, b, 0.14) or not _inside(r, j, a, b, 0.14):
                continue
            cut = _gap(r, a, b, p, q)
            if cut:
                yield cut, strong, {i, j}


def recover(nodes, links, details, tokens, parts, mask, bond, trace):
    r = Repair(nodes, links, details, tokens, parts, mask, bond)
    for ix, edges in list(groups(nodes, links)):
        if not 11 <= len(ix) <= 46 or any(nodes[j].perspective for j in ix):
            continue
        if any(e.rear or e.kind == "wavy" for a, b, e in edges):
            continue
        if sum(e.kind in ("wedge", "bold") for _, _, e in edges) < 3:
            continue
        r.components = sorted({p for a, b, e in edges for p in details[e.ids[0]]["components"]})
        fan = _alone(_fan(r, ix))
        pair = _alone(_paired(r, ix, edges))
        if fan and not pair:
            _repair_fan(r, ix, fan, trace)
        elif pair and not fan:
            cut, strong, tips = pair
            r.drop(tips)
            _back(r, cut, "Paired tails behind a projected ring edge", trace)
            r.reset()
            for i, j in strong:
                _bend(r, i, j)
            # A broad stroke may have been split into a wedge and
            # a bold segment at their thickness transition. Collapse it
            # only between two flared corners of a visible triangle.
            for v in ix:
                arms = _adj(r, v)
                if len(arms) != 2 or r.nodes[v].glyph:
                    continue
                a, b = arms
                if any(_edge(r, v, x).kind != "bold" for x in arms):
                    continue
                if not min(_edge(r, v, x).length for x in arms) < 0.52:
                    continue
                if not _inside(r, v, a, b, 0.14) or not 1.08 < norm(r.xy[a] - r.xy[b]) < 1.55:
                    continue
                if r.coverage(a, b) < 0.98:
                    continue
                if not any(
                    _edge(r, k, a).kind == _edge(r, k, b).kind == "bold"
                    for k in (set(_adj(r, a)) & set(_adj(r, b))) - {v}
                ):
                    continue
                r.drop({v})
                r.connect(
                    a,
                    b,
                    kind="bold",
                    min_ink=0.98,
                    proof="Width change in a continuous triangular front edge",
                )
                r.reset()
            _review(r, ix)
        else:
            continue
        trace.setdefault("warnings", []).append(
            "Provisional ring perspective from interrupted ink. Verify ring closures and every inferred configuration against independent evidence."
        )
