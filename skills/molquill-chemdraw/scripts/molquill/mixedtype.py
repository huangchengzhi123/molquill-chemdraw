"""Re-read changes of type size on a scanned scheme.

A caption row has many matching characters at one baseline. An isolated
letter may belong to a molecule and is never sufficient to declare a title.
"""

import numpy as np

from .glyphs import identify
from .ink import norm


def mixed_type(parts, gray, fs, bond, lines, small, chars, trace):
    # Work on dense consecutive rows of type, including fused letters
    # which otherwise look like short zig-zag carbon chains.
    available = [
        p
        for p in parts
        if 0.44 * fs < p.ext[1] < 1.29 * fs
        and 0.085 * fs < p.ext[0] < 1.56 * fs
        and p.density > 0.205
    ]
    if len(available) < 10:
        return
    mids = np.array([p.mid for p in available])
    dims = np.array([p.ext for p in available])
    done = set()
    headings = []
    for j, p in enumerate(available):
        if j in done or p.ext[1] < 0.795 * fs or p.density < 0.29:
            continue
        near = np.flatnonzero((abs(mids[:, 1] - p.mid[1]) < 0.21 * fs) & (dims[:, 1] > 0.485 * fs))
        if len(near) < 10:
            continue
        indices = sorted(near, key=lambda k: mids[k, 0])
        for group in np.split(indices, np.flatnonzero(np.diff(mids[indices, 0]) > 1.64 * fs) + 1):
            if j not in group or len(group) < 7:
                continue
            done.update(group)
            height = 1.32 * np.percentile(dims[group, 1], 86)
            if height < 1.105 * fs or height > 1.59 * fs:
                continue
            glyphs = [identify(available[i].mark(), gray, 1, height) for i in group]
            found = [g for g in glyphs if g and g.score < 0.302 and g.char.isalpha()]
            if len(found) < 7 or len(found) < 0.65 * len(group):
                continue
            if np.median([g.score for g in found]) > 0.246:
                continue
            headings.append([available[i].idx for i in group])
    if headings:
        skip = set().union(*map(set, headings))
        for p in available:
            if p.idx in skip:
                continue
            neighbours = [
                q
                for q in available
                if q.idx in skip
                and abs(q.mid[1] - p.mid[1]) < 0.28 * fs
                and abs(q.mid[0] - p.mid[0]) < 2.8 * fs
            ]
            if len(neighbours) < 3:
                continue
            g = identify(p.mark(), gray, 1, fs * 1.22)
            if g and g.score < 0.28 and g.char.isalpha():
                skip.add(p.idx)
        lines[:] = [e for e in lines if skip.isdisjoint(e.ids)]
        small[:] = [p for p in small if p.idx not in skip]
        trace["large_type"] = headings
    # Smaller legend, e.g. a complete reagent drawn as an inset. Require
    # a cluster with at least two O-H pairs, not a single candidate O.
    candidates = [
        p
        for p in available
        if 0.512 * fs < p.ext[1] < 0.638 * fs
        and 0.399 * fs < p.ext[0] < 0.626 * fs
        and 0.40 < p.density < 0.8
    ]
    if len(candidates) < 5:
        return
    readings = []
    for p in candidates:
        g = identify(p.mark(), gray, 1, 0.822 * fs)
        if g and g.char in "OHN" and g.score < 0.274:
            readings.append(g)
    pairs = []
    for a in readings:
        if a.char != "O":
            continue
        options = [
            g
            for g in readings
            if g.char == "H"
            and abs(g.pos[1] - a.pos[1]) < 0.062 * fs
            and 0.46 * fs < abs(g.pos[0] - a.pos[0]) < 0.71 * fs
        ]
        if len(options) == 1:
            pairs.append([a, options[0]])
    if len(pairs) < 2:
        return
    replacements = {}
    for n in readings:
        if n.char != "N":
            continue
        close = [pair for pair in pairs if norm(n.pos - pair[0].pos) < 3.4 * bond]
        if len(close) < 2:
            continue
        # Only update OCR at the new scale. The normal stroke matcher
        # must still find every bond.
        for g in [n, *sum(close, [])]:
            replacements[g.mark.idx] = g
    if replacements:
        chars[:] = [g for g in chars if g.mark.idx not in replacements] + list(
            replacements.values()
        )
        small[:] = [p for p in small if p.idx not in replacements]
        lines[:] = [e for e in lines if replacements.keys().isdisjoint(e.ids)]
        trace["smaller_type"] = list(replacements)


def uniform_tree(nodes, indices, edges, details, glyphs):
    """A small inset often uses a thicker pen than the surrounding scheme.
    Only relax an absolute width threshold in a uniform acyclic tree with
    no carbon stereocentre, order marks, or wedges.
    """
    if len(edges) < 6 or len(edges) != len(indices) - 1:
        return
    if sum(nodes[i].glyph in glyphs for i in indices) < 4:
        return
    if any(
        nodes[i].label not in ("C", "O", "N")
        or len(nodes[i].edges) > (3 if nodes[i].label == "N" else 2)
        for i in indices
    ):
        return
    widths = []
    for _, _, e in edges:
        info = details[e.ids[0]]
        if (
            e.double
            or e.kind not in ("plain", "bold")
            or info.get("review") not in (None, "broad solid stroke")
        ):
            return
        widths.extend(info["widths"])
    if min(widths) < 0.087 or max(widths) > 1.19 * min(widths):
        return
    for _, _, e in edges:
        if e.kind == "bold":
            e.kind = "plain"
            info = details[e.ids[0]]
            info.pop("review", None)
            info.update(candidate="single", recovered="Uniform line width in a small acyclic inset")


def headers(parts, gray, fs, bond, factor, trace, omit):
    """Read reversed type inside a coloured header as editable dark text."""
    from .pixels import components
    from .rastertext import read_raster_text
    from .schema import Vector

    dims = np.asarray(gray.shape[::-1])
    rects = [
        p
        for p in parts
        if p.idx not in omit
        and p.density > 0.719
        and p.ext[0] > 3.9 * fs
        and 1.18 * fs < p.ext[1] < 2.78 * fs
    ]
    captions = []
    borders = []
    for p in rects:
        group = [
            q
            for q in rects
            if q is not p
            and abs(q.mid[1] - p.mid[1]) < 0.128 * fs
            and abs(q.ext[1] - p.ext[1]) < 0.11 * fs
            and min(abs(q.lo[0] - p.hi[0]), abs(q.hi[0] - p.lo[0])) < 0.33 * fs
        ]
        if not group:
            continue
        x, y = p.lo.astype(int)
        w, h = p.ext.astype(int)
        patch = 255 - gray[y : y + h, x : x + w]
        ink = components(patch)
        marks = []
        for part in ink:
            if not (
                0.03 * fs < part.ext[1] < 1.26 * fs
                and part.ext[0] < 1.38 * fs
                and part.lo.min() > 0
            ):
                continue
            if part.lo[1] < 0.14 * fs or part.hi[1] > h - 0.104 * fs:
                continue
            part.idx = -10000 * p.idx - part.idx
            marks.append(part.mark().scaled(factor))
        if len(marks) > 80:
            continue
        if len(marks) >= 2:
            found = read_raster_text(
                marks, patch, factor, fs * 0.96 / factor, np.array([w, h]) / factor
            )
            if not found:
                continue
            for label, info in found:
                at = ((np.array(label.at) * p.ext + p.lo) / dims).round(7).tolist()
                captions.append(
                    (
                        label.model_copy(update=dict(at=at, color="#075778")),
                        dict(info, source_panel=p.idx),
                    )
                )
        elif p.density < 0.96:
            continue
        borders.append(
            Vector(
                kind="frame",
                start=(p.lo / dims).clip(0, 1).round(7).tolist(),
                end=(p.hi / dims).clip(0, 1).round(7).tolist(),
                color="#55778D",
                line_width=max(0.1, round(0.047 * bond / factor, 4)),
            )
        )
        omit.add(p.idx)
        trace.setdefault("reversed_table_headers", []).append(p.idx)
    return captions, borders


def large_rows(free, gray, factor, fs, dims, trace):
    import re

    from .rastertext import read_raster_text

    out = []
    for keys in sorted(trace.get("large_type", []), key=len, reverse=True):
        group = [m for m in free if m.idx in keys]
        if len(group) < 6:
            continue
        xy = np.asarray([p.mid for p in group])
        low, high = xy.min(0), xy.max(0)
        row = [
            m
            for m in free
            if low[0] - 0.56 * fs < m.mid[0] < high[0] + 0.74 * fs
            and abs(m.mid[1] - np.median(xy[:, 1])) < 0.544 * fs
        ]
        from dataclasses import replace

        colors = np.array([[int(m.color[i : i + 2], 16) for i in [1, 3, 5]] for m in group])
        if np.max(np.ptp(colors, axis=0)) <= 56:
            common = "#" + "".join(f"{round(a):02X}" for a in np.median(colors, axis=0))
            row = [replace(m, color=common) for m in row]
        # A few tall parentheses can trigger a display-size proposal in a
        # line of ordinary reaction conditions. Compare the median size of
        # the detected letters. Do not enlarge an ordinary line or convert
        # its capitals to x-height letters.
        from .rastertext import _join

        letters = [g for g in _join(row, gray, factor, fs) if g.char.isalpha() and g.score < 0.27]
        if len(letters) >= 5 and np.median([g.size for g in letters]) < 1.085 * fs:
            continue
        titles = read_raster_text(row, gray, factor, 1.236 * fs, dims)
        if sum(len(c.text) for c, _ in titles) < 0.76 * len(group):
            continue
        for c, info in titles:
            text = re.sub(r"\*\{([^{}]+)\}", r"\1", c.text)
            text = re.sub(r"^([a-zA-Z])· ", r"\1. ", text)
            out.append(
                (c.model_copy(update=dict(text=text, bold=True)), dict(info, display_type=True))
            )
        excluded = {p.idx for p in row}
        free[:] = [p for p in free if p.idx not in excluded]
    return out
