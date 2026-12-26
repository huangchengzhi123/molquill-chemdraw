"""Explicit pairs of alternate, dashed alkene positions in an outlined figure."""

import re

import numpy as np

from .ink import norm, outline, perp


def _candidate_strokes(marks, bond, used):
    strokes = [
        s.scaled(bond)
        for p in marks
        if p.idx not in used
        and not p.curved
        and (s := outline(p))
        and min(s.w0, s.w1) / bond > 0.021
        and max(s.w0, s.w1) / bond < 0.073
    ]
    short = [e for e in strokes if 0.065 < e.length < 0.25]
    if len(short) < 6:
        return []
    hits = []
    for e in strokes:
        if not 0.88 < e.length < 1.15:
            continue
        nearby = []
        for q in short:
            if q.color != e.color or abs(q.u @ e.u) < 0.998:
                continue
            x = (q.mid - e.mid) @ e.u
            y = (q.mid - e.mid) @ perp(e.u)
            if abs(x) < 0.55 and 0.125 < abs(y) < 0.24:
                nearby.append((x, y, q))
        if not 3 <= len(nearby) <= 6:
            continue
        nearby.sort(key=lambda t: t[0])
        gaps = np.diff([x for x, _, _ in nearby])
        if not (
            0.195 < min(gaps) <= max(gaps) < 0.425
            and np.ptp(gaps) < 0.084
            and 0.54 < sum(gaps) < 1.09
            and np.ptp([y for _, y, _ in nearby]) < 0.018
        ):
            continue
        hits.append((e, [q.ids[0] for _, _, q in nearby], float(nearby[0][1])))
    return hits


def positional_evidence(marks, used, bond, fs, dims, gray, factor):
    """Do not interpret a single aromatic indicator or equilibrium sign as variants."""
    from .inktext import read_captions

    hits = _candidate_strokes(marks, bond, used)
    if len(hits) != 2:
        return None
    a, b = (e for e, _, _ in hits)
    joints = [(x + y) / 2 for x in (a.a, a.b) for y in (b.a, b.b) if norm(x - y) < 0.155]
    if len(joints) != 1 or abs(a.u @ b.u) > 0.85:
        return None
    j = joints[0] * bond
    local = [
        p
        for p in marks
        if p.idx not in used
        and abs(p.mid[0] - j[0]) < 4.1 * bond
        and 1.17 * bond < p.mid[1] - j[1] < 4.5 * bond
        and max(p.ext) < 1.28 * fs
    ]
    labels = []
    for caption, info in read_captions(local, gray, factor, fs, dims, local=True):
        text = re.sub(r"[~*{}\s]", "", caption.text)
        match = re.fullmatch(r"(\d{1,3})a/b", text)
        if match and info.get("worst_error", 1) < 0.15:
            labels.append((match[1], info["origin"]))
    if len(labels) != 1:
        return None
    dashes = [i for _, ids, _ in hits for i in ids]
    if len(dashes) != len(set(dashes)):
        return None
    used.update(dashes)
    return dict(
        number=labels[0][0],
        origin=labels[0][1],
        dashes=dashes,
        bonds=[s.ids[0] for s, _, _ in hits],
    )


def apply_position(sketch, ev, rec, trace, choice):
    """One endocyclic and one exocyclic alkene. No assignment of a/b to either."""
    if not ev:
        return
    edges = [(i, j, e) for i, j, e in sketch.links if set(e.ids) & set(ev["bonds"])]
    if not edges:
        return
    error = "Ambiguous alternate alkene positions. Review the dashed lines and paired labels."
    if len(edges) != 2 or any(e.double or e.kind != "plain" for _, _, e in edges):
        raise ValueError(error)
    shared = set(edges[0][:2]) & set(edges[1][:2])
    if len(shared) != 1:
        raise ValueError(error)
    centre = shared.pop()
    nodes = sketch.nodes
    if len(nodes[centre].edges) != 3 or any(e.double for _, e in nodes[centre].edges):
        raise ValueError(error)
    ends = {len(nodes[i + j - centre].edges): (i + j - centre, e) for i, j, e in edges}
    if set(ends) != {1, 2} or any(nodes[i].label != "C" for i in (centre, ends[1][0], ends[2][0])):
        raise ValueError(error)
    # Confirm a cycle by a second route back to the common atom.
    stack = [ends[2][0]]
    seen = set()
    while stack:
        i = stack.pop()
        if i in seen:
            continue
        seen.add(i)
        stack.extend(j for j, e in nodes[i].edges if e is not ends[2][1])
    if centre not in seen:
        raise ValueError(error)
    i, e = ends[1 if choice else 2]
    e.double = (
        "center"
        if choice
        else (
            "left"
            if float((np.mean([nodes[z].xy for z in seen], axis=0) - e.mid) @ perp(e.u)) > 0
            else "right"
        )
    )
    # Keep printed positions on both sheets. Avoid giving a loose dash a chemical identity.
    rows = [{"compound": ev["number"] + suffix} for suffix in ("-endo", "-exo")]
    row = dict(
        **ev,
        kind="positional_alkenes",
        active_row=choice + 1,
        rows=rows,
        compound=rows[choice]["compound"],
        vertices=[centre, i],
    )
    rec["variant"] = row
    trace.setdefault("variant_tables", []).append(row)
    trace.setdefault("warnings", []).append(
        "Dashed alternates expanded as endo and exo. The a/b correspondence and proportions have not been assigned. Other structures repeat on both sheets."
    )


def highlight_position(read, trace, choice):
    for table in trace.get("variant_tables", []):
        if table.get("kind") != "positional_alkenes":
            continue
        indices = [
            i for i, (caption, info) in enumerate(read) if info.get("origin") == table["origin"]
        ]
        if len(indices) != 1:
            raise ValueError("Cannot associate the a/b identifier with its structures.")
        i = indices[0]
        cap, info = read[i]
        caption = cap.model_copy(
            update={
                "text": cap.text + (" (exo)" if choice else " (endo)"),
                "color": "#00776D",
                "at": [cap.at[0] - 0.036, cap.at[1]],
            }
        )
        read[i] = caption, info
