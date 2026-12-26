"""Expand explicit horizontal numeric repeats in a vector skeleton.

Conservative subset only. Two unambiguous single-bond crossings and a
translational hydrocarbon unit are mandatory. Never assume a polymer length.
"""

from dataclasses import replace

import numpy as np

from .glyphs import identify


def pairs(marks, gray, bond, scale, fs):
    stems = [
        p.scaled(bond)
        for p in marks
        if p.curved
        and p.width > 0
        and len(p.xy) == 2
        and p.ext[0] < 0.06 * bond
        and 0.58 * bond < p.ext[1] < 6 * bond
    ]
    if len(stems) > 128:
        raise ValueError("Too many possible repeat brackets. Choose a smaller crop.")
    for left in stems:
        if left.xy[0, 1] >= left.xy[1, 1]:
            continue
        choices = [
            p
            for p in stems
            if p.mid[0] > left.mid[0] + 0.16
            and p.xy[0, 1] > p.xy[1, 1]
            and abs(p.mid[1] - left.mid[1]) < 0.13
            and abs(p.ext[1] - left.ext[1]) < 0.1
        ]
        if not choices:
            continue
        right = min(choices, key=lambda p: p.mid[0])
        t = right.hi
        counts = []
        for m in marks:
            x, y = m.mid / bond - t
            if not (0.04 < x < 0.86 and -0.29 < y < 0.38 and 0.22 * fs < m.ext[1] < 0.88 * fs):
                continue
            g = identify(m.scaled(bond), gray, scale, fs / bond)
            if g and g.char.isdigit() and g.score < 0.15:
                counts.append((m.idx, g.char))
        if left.ext[1] < 1.12 and not (
            left.bow < 0 < right.bow and right.mid[0] - left.mid[0] < 1.2
        ):
            continue
        yield left, right, counts


def typography(repeat, marks, bond):
    """Retain source bows and the numeral footprint separately from chemistry."""
    paths = {m.idx: m for m in marks}
    for unit in [repeat, *repeat.get("additional", [])]:
        a, b, n = map(paths.get, unit["paths"])
        if a is not None and b is not None and n is not None:
            unit["bows"] = [round(q.bow / bond, 6) for q in (a, b)]
            unit["number_box"] = (np.r_[n.lo, n.hi] / bond).round(6).tolist()


def _cut(sk, p, direction):
    x = p.mid[0] + direction * 0.128 * p.ext[1]
    result = []
    for a, b, e in sk.links:
        if sk.nodes[a].xy[0] > sk.nodes[b].xy[0]:
            a, b = b, a
        u, v = sk.nodes[a].xy, sk.nodes[b].xy
        if not u[0] < x < v[0]:
            continue
        y = u[1] + (v[1] - u[1]) * (x - u[0]) / (v[0] - u[0])
        if p.lo[1] - 0.06 < y < p.hi[1] + 0.06:
            result.append((a, b, e))
    return result


def expand(sk, brackets, rec, *, extended=False):
    matched = []
    for left, right, counts in brackets:
        incoming = _cut(sk, left, -1)
        outgoing = _cut(sk, right, 1)
        if not incoming and not outgoing:
            continue
        if len(incoming) != 1 or len(outgoing) != 1:
            raise ValueError("Ambiguous repeat crossings. Review the parenthesized structure.")
        matched.append((left, right, counts, incoming[0], outgoing[0]))
    if not matched:
        return set()
    if len(matched) > 1:
        if not extended or len(matched) > 6:
            raise ValueError("Nested or multiple bracketed units require review.")
        # Preserve stereo and attachment points. Only isolated, non-touching
        # methylene units qualify for multiple expansions on a single drawing.
        seen = set()
        for _, _, _, (a, start, _), (end, b, _) in matched:
            if start != end or seen.intersection({a, start, b}):
                raise ValueError("Nested or adjacent repeat groups require review.")
            seen.update({a, start, b})
    consumed = set()
    repeats = []
    for unit in matched:
        temp = {}
        used = _expand_unit(sk, unit, temp, extended)
        if used & consumed:
            raise ValueError("A repeat bracket or count cannot serve two units.")
        consumed.update(used)
        repeats.append(temp["expanded_repeat"])
    rec["expanded_repeat"] = repeats[0]
    if len(repeats) > 1:
        rec["expanded_repeat"]["additional"] = repeats[1:]
    return consumed


def _expand_unit(sk, unit, rec, extended):
    left, right, counts, (a, first, enter), (r, b, leave) = unit
    choices = set("23456789") if extended and first == r else set("234")
    if len(counts) != 1 or counts[0][1] not in choices:
        raise ValueError("Could not confirm one safe repeat count. Check the brackets.")
    count = int(counts[0][1])
    marked = [(ea, eb, e) for ea, eb, e in [(a, first, enter), (b, r, leave)] if e.kind != "plain"]
    if (
        len({a, first, r, b}) != (3 if first == r else 4)
        or any(e.double for e in [enter, leave])
        or (
            marked
            and not (
                extended
                and first == r
                and len(marked) == 1
                and marked[0][2].kind in {"wedge", "hash", "bars"}
                and any(
                    i == marked[0][0] and j == r and edge is marked[0][2] for i, j, edge in sk.links
                )
                and len(sk.nodes[marked[0][0]].edges) in (3, 4)
            )
        )
    ):
        raise ValueError("Repeats must have two separate single-bond crossings.")
    if marked:
        rec["exterior_stereobond"] = {
            "site": marked[0][0],
            "path": marked[0][2].ids[0],
            "kind": marked[0][2].kind,
            "policy": "Keep the original wedge at the outer centre only.",
        }
    # Remove the two crossings and traverse the complete interior, including
    # branches higher than the tops of the parentheses.
    nodes = sk.nodes
    inside = set()
    stack = [first]
    while stack:
        i = stack.pop()
        if i in inside:
            continue
        inside.add(i)
        stack.extend(j for j, e in nodes[i].edges if e is not enter and e is not leave)
    if r not in inside or {a, b} & inside or not 1 <= len(inside) <= 32:
        raise ValueError("The bracket does not isolate one connected unit.")
    inner = [(i, j, e) for i, j, e in sk.links if i in inside and j in inside]
    if len(inner) != len(inside) - 1 or any(
        e.kind != "plain" or e.dot is not None for _, _, e in inner
    ):
        raise ValueError("Ring, stereobond or complex repeat. Expand it manually.")
    if any(nodes[i].label != "C" or nodes[i].glyph is not None for i in inside):
        raise ValueError("Only unlabelled hydrocarbon repeats can be expanded automatically.")
    if any(
        nodes[i].xy[0] < left.mid[0] - 0.24 or nodes[i].xy[0] > right.mid[0] + 0.24 for i in inside
    ):
        raise ValueError("A branch crosses the repeat bracket. Confirm the repeating atoms.")
    start = nodes[a].xy
    end = nodes[b].xy
    shift = nodes[r].xy - start
    single = first == r and len(inside) == 1
    if single and (
        end[0] - start[0] < 1.24 or abs(end[1] - start[1]) > 0.32 or not 0.21 < abs(shift[1]) < 0.77
    ):
        raise ValueError("Single-carbon repeat has ambiguous geometry.")
    if not single and (
        shift[0] < 0.85
        or abs(shift[1]) > 0.14
        or np.linalg.norm(end - nodes[first].xy - shift) > 0.18
    ):
        raise ValueError("Non-translational repeat. Supply an expanded structure.")
    if len(nodes) + (count - 1) * len(inside) > 240:
        raise ValueError("Expanded repeat exceeds the atom limit.")
    # Keep exterior atoms fixed. Match the x compression with a softer
    # y adjustment so each pair of parallel strokes stays legible.
    ratio = (end[0] - start[0]) / (end[0] - start[0] + (count - 1) * shift[0])
    coords = {i: nodes[i].xy.copy() for i in inside}
    copies = [{i: i for i in sorted(inside)}]
    for _ in range(1, count):
        ids = {}
        for i in sorted(inside):
            ids[i] = len(nodes)
            nodes.append(replace(nodes[i], edges=[]))
        copies.append(ids)
    for k, ids in enumerate(copies):
        for i, j in ids.items():
            x, y = coords[i] + k * shift
            mid = (end[1] + start[1]) / 2
            if single:
                center = start + (end - start) * (k + 1) / (count + 1)
                h = (coords[i][1] - mid) * (1 if k % 2 == 0 else -1) * 0.60
                nodes[j].xy = center + np.array([0.0, h])
            else:
                nodes[j].xy = np.array(
                    [start[0] + ratio * (x - start[0]), mid + (y - mid) * max(0.74, ratio)]
                )
    links = [z for z in sk.links if z[2] is not leave]
    last = r
    for ids in copies[1:]:
        links.extend((ids[i], ids[j], replace(e)) for i, j, e in inner)
        # Do not repeat a stereobond when inserting internal methylenes.
        links.append((last, ids[first], replace(leave if leave.kind == "plain" else enter)))
        last = ids[r]
    links.append((last, b, leave) if leave.kind == "plain" else (b, last, leave))
    for node in nodes:
        node.edges = []
    sk.links = []
    for i, j, e in links:
        # Direction of stereobonds outside this repeat must not be reversed.
        if i in inside or j in inside or max(i, j) >= len(nodes) - (count - 1) * len(inside):
            e = replace(e, a=nodes[i].xy, b=nodes[j].xy)
        sk.links.append((i, j, e))
        nodes[i].edges.append((j, e))
        nodes[j].edges.append((i, e))
    rec["expanded_repeat"] = {
        "count": count,
        "paths": [left.idx, right.idx, counts[0][0]],
        "brackets": [[float(p.mid[0]), float(p.lo[1]), float(p.hi[1])] for p in (left, right)],
        "original_vertices": sorted(inside),
        "added_vertices": [list(d.values()) for d in copies[1:]],
        "crossings": [[a, first], [r, b]],
        "horizontal_scale": round(float(ratio), 5),
    }
    sk.notes.append(
        f"Expanded a printed {count}-fold unit. Check the carbon count and alkene geometry."
    )
    return {left.idx, right.idx, counts[0][0]}
