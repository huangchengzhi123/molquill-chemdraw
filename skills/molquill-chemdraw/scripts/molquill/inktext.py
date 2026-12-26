"""Arrow geometry and editable caption candidates in vector drawings."""

from dataclasses import replace

import numpy as np

from .ink import norm, outline, perp, unit
from .schema import Caption, Vector


def arrows(marks, dims, bond):
    shafts = [
        e
        for m in marks
        if (e := outline(m)) and e.length > (0.62 if len(m.xy) == 9 else 1.0) * bond
    ]
    result = []
    for m in marks:
        if len(m.xy) != 4 or m.color == "#FFFFFF":
            continue
        tip, wing, notch, r = m.xy
        axis = tip - (wing + r) * 0.5
        size = norm(axis)
        if not 0.12 * bond < size < 1.8 * bond:
            continue
        u = unit(axis)
        w = norm(wing - r) / 2
        if abs(u @ (wing - r)) > 0.07 * size or not 0.08 * size < w < 0.86 * size:
            continue
        if (
            not 0.40 * size < (tip - notch) @ u < 1.12 * size
            or abs((tip - notch) @ perp(u)) > 0.07 * size
        ):
            continue
        for e in shafts:
            if e.color != m.color or abs(e.u @ u) < 0.999 or e.ids[0] == m.idx:
                continue
            tail, end = (e.a, e.b) if e.u @ u > 0 else (e.b, e.a)
            if norm(end - notch) > 0.17 * bond:
                continue
            arrow = Vector(
                start=(tail / dims).round(7).tolist(),
                end=(tip / dims).round(7).tolist(),
                color=e.color,
                line_width=round((e.w0 + e.w1) / 2, 4),
                head_length=round(size, 4),
                head_halfwidth=round(w, 4),
            )
            result.append((arrow, {m.idx, e.ids[0]}))
            break
    seen = {i for _, ids in result for i in ids}
    result.extend(_correlations([m for m in marks if m.idx not in seen], dims, bond))
    return sorted(result, key=lambda x: (x[0].start[1], x[0].start[0]))


def elbow_arrows(marks, dims, bond, occupied):
    """Collect connected right-angle turns under a short terminal shaft."""
    strokes = []
    for p in marks:
        if p.idx in occupied or p.curved or len(p.xy) > 9:
            continue
        e = outline(p)
        if (
            e
            and 0.27 * bond < e.length < 33 * bond
            and 0.016 * bond < min(e.w0, e.w1)
            and max(e.w0, e.w1) < 0.094 * bond
            and min(abs(e.u)) < 0.082
        ):
            strokes.append(e)
    for p in marks:
        if p.idx in occupied or len(p.xy) != 4:
            continue
        tip, wing, notch, right = p.xy
        axis = tip - (wing + right) / 2
        u = unit(axis)
        size = norm(axis)
        width = norm(wing - right) / 2
        if not (
            0.24 * bond < size < 0.94 * bond
            and 0.105 * size < width < 0.48 * size
            and abs(u @ (wing - right)) < 0.052 * size
            and 0.52 * size < (tip - notch) @ u < 1.05 * size
            and abs((tip - notch) @ perp(u)) < 0.075 * size
        ):
            continue
        chain = []
        pos = notch
        for _ in range(4):
            options = []
            for e in strokes:
                if (
                    e.ids[0] == p.idx
                    or e.color != p.color
                    or e.ids[0] in occupied
                    or any(h.ids == e.ids for _, _, h in chain)
                ):
                    continue
                for a, b in [(e.a, e.b), (e.b, e.a)]:
                    if norm(b - pos) > 0.056 * bond:
                        continue
                    if not chain:
                        if unit(b - a) @ u < 0.997:
                            continue
                    elif abs(unit(b - a) @ chain[-1][2].u) > 0.095:
                        continue
                    options.append((a, b, e))
            if len(options) != 1:
                break
            chain.append(options[0])
            pos = options[0][0]
        if len(chain) not in (2, 3) or max(e.length for _, _, e in chain) < 1.5 * bond:
            continue
        for j, (a, b, e) in enumerate(chain):
            style = dict(kind="rule")
            if not j:
                b = tip
                style = dict(
                    kind="forward", head_length=round(size, 4), head_halfwidth=round(width, 4)
                )
            yield (
                Vector(
                    start=(a / dims).round(7).tolist(),
                    end=(b / dims).round(7).tolist(),
                    color=p.color,
                    line_width=round((e.w0 + e.w1) / 2, 4),
                    **style,
                ),
                {e.ids[0]} if j else {p.idx, e.ids[0]},
            )


def _correlations(marks, dims, bond):
    """Outlined, paired arrowheads joined by two thin curved paths (e.g. NOE).

    These are annotations only. Do not treat the ends as reaction roles.
    """
    heads = []
    curves = [
        m for m in marks if m.curved and len(m.xy) >= 9 and 0.25 * bond < max(m.ext) < 2.7 * bond
    ]
    for m in marks:
        if len(m.xy) != 4 or m.color == "#FFFFFF":
            continue
        tip, wing, notch, r = m.xy
        axis = tip - (wing + r) * 0.5
        size = norm(axis)
        if not 0.21 * bond < size < 1.45 * bond:
            continue
        u = unit(axis)
        w = norm(wing - r) / 2
        if abs(u @ (wing - r)) > 0.11 * size or not 0.11 * size < w < 0.52 * size:
            continue
        if (
            not 0.45 * size < (tip - notch) @ u < 0.98 * size
            or abs((tip - notch) @ perp(u)) > 0.09 * size
        ):
            continue
        contact = [
            c
            for c in curves
            if c.color == m.color
            and max(abs(c.mid - notch)) < 1.5 * bond
            and min(np.linalg.norm(c.xy - notch, axis=1)) < 0.08 * bond
        ]
        if 1 <= len(contact) <= 2:
            edge = min(contact, key=lambda c: min(np.linalg.norm(c.xy - notch, axis=1)))
            heads.append((m, edge, size, w))
    used = set()
    for i, (m, c, size, w) in enumerate(heads):
        if m.idx in used:
            continue
        for n, d, sz, half in heads[:i]:
            if (
                n.idx in used
                or c.idx == d.idx
                or n.color != m.color
                or abs(sz - size) > 0.15 * size
            ):
                continue
            start, end = sorted([m.xy[0], n.xy[0]], key=lambda p: p[0])
            chord = end - start
            if not 1.8 * size < norm(chord) < 5.2 * bond:
                continue
            distances = np.linalg.norm(c.xy[:, None, :] - d.xy[None, :, :], axis=-1)
            if distances.min() > 0.11 * bond:
                continue
            mid = (start + end) / 2
            heights = (np.vstack([c.xy, d.xy]) - mid) @ perp(unit(chord))
            h = heights[np.argmax(np.abs(heights))]
            if abs(h) < 0.12 * bond or np.min(heights * np.sign(h)) < -0.07 * bond:
                continue
            width = 0.045 * bond
            h -= np.sign(h) * width / 2
            sweep = float(np.degrees(4 * np.arctan2(2 * h, norm(chord))))
            if not 35 < abs(sweep) < 245:
                continue
            # On a compact two-headed legend the heads can consume almost
            # the entire shaft. A semicircle avoids ChemDraw treating a
            # shallow legend as another reaction step. Preserve its apex.
            if norm(chord) < 2.25 * max(size, sz) and 105 < abs(sweep) < 159:
                radius = min(norm(chord) * 0.5, max(abs(h), norm(chord) * 0.405))
                mid = mid + (h - np.sign(h) * radius) * perp(unit(chord))
                start, end = mid - radius * unit(chord), mid + radius * unit(chord)
                sweep = float(np.sign(sweep) * 180)
                size = sz = min(size, sz, radius)
                w = half = min(w, half, radius * 0.28)
            ids = {m.idx, n.idx, c.idx, d.idx}
            if ids & used:
                continue
            result = Vector(
                kind="correlation",
                start=(start / dims).round(7).tolist(),
                end=(end / dims).round(7).tolist(),
                sweep=round(sweep, 3),
                color=m.color,
                head_length=round((size + sz) / 2, 4),
                head_halfwidth=round((w + half) / 2, 4),
                line_width=round(width, 4),
            )
            used.update(ids)
            yield result, ids
            break


def in_box(point, box):
    return box[0] <= point[0] <= box[2] and box[1] <= point[1] <= box[3]


def subset(marks, region, dims):
    result = []
    for p in marks:
        xy = p.mid / dims
        if in_box(xy, region.box) and not any(in_box(xy, r) for r in region.exclude):
            result.append(p)
    return result


def illustrative_marks(marks, dims, bond):
    """Large square brackets and coloured dashed relationships, without graph edges."""
    strokes = []

    def draw(p, a, b, w):
        strokes.append(
            (
                Vector(
                    kind="rule",
                    start=(a / dims).round(7).tolist(),
                    end=(b / dims).round(7).tolist(),
                    line_width=round(float(w), 4),
                    color=p.color,
                ),
                {p.idx},
            )
        )

    sides = []
    for p in marks:
        if p.curved or not 0.05 <= p.width <= 9 or len(p.xy) != 4 or p.ext[1] < 3.25 * bond:
            continue
        if not 0.12 * bond < p.ext[0] < 0.77 * bond:
            continue
        a, b, c, d = p.xy
        if (
            max(abs(b[0] - c[0]), abs(a[0] - d[0]), abs(a[1] - b[1]), abs(c[1] - d[1]))
            > 0.015 * bond
        ):
            continue
        sides.append(p)
    used = set()
    for p in sides:
        if p.xy[0, 0] < p.xy[1, 0]:
            continue
        options = [
            q
            for q in sides
            if q.idx not in used
            and q.xy[0, 0] < q.xy[1, 0]
            and q.color == p.color
            and q.lo[0] > p.hi[0] + 1.6 * bond
            and abs(q.mid[1] - p.mid[1]) < 0.18 * bond
            and np.max(abs(p.ext - q.ext)) < 0.08 * bond
        ]
        if len(options) != 1:
            continue
        q = options[0]
        used.add(q.idx)
        for s in (p, q):
            for a, b in zip(s.xy[:-1], s.xy[1:], strict=True):
                draw(s, a, b, s.width)
    parts = []
    for p in marks:
        if not p.curved or len(p.xy) != 5 or p.width or p.color in ("#000000", "#FFFFFF"):
            continue
        a, b, c, d, e = p.xy
        if norm(a - b) > 0.006 * bond:
            continue
        v, w = (a + e) / 2, (c + d) / 2
        if (
            not 0.16 * bond < norm(w - v) < 0.50 * bond
            or not 0.018 * bond < norm(c - d) < 0.073 * bond
        ):
            continue
        if abs(norm(a - e) - norm(c - d)) > 0.009 * bond:
            continue
        parts.append((p, v, w, norm(c - d)))
    if len(parts) > 512:
        return strokes
    for p, a, b, width in parts:
        length = norm(a - b)
        nearby = [
            q
            for q, u, v, h in parts
            if q.color == p.color
            and abs(norm(u - v) - length) < 0.05 * length
            and norm(p.mid - q.mid) < 6.9 * length
            and abs(h - width) < width * 0.12
        ]
        if len(nearby) >= 4:
            draw(p, a, b, width)
    return strokes


def decorations(marks, dims, bond):
    """Outlined rounded frames and long, regularly spaced dashed separators."""
    result = []
    frames = {}
    # Wide visual parentheses often surround an inset. Numeric repeat
    # brackets are handled separately by the topology reader.
    sides = [
        p
        for p in marks
        if p.curved
        and p.width > 0
        and len(p.xy) == 2
        and p.ext[0] < 0.08
        and p.ext[1] > 3.25 * bond
        and 0.045 < abs(p.bow) / p.ext[1] < 0.28
    ]
    taken = set()
    for left in sides:
        if left.bow >= 0:
            continue
        right = min(
            (
                q
                for q in sides
                if q.bow > 0
                and q.color == left.color
                and q.idx not in taken
                and q.mid[0] - left.mid[0] > 7 * bond
                and abs(q.bow + left.bow) < 0.08 * bond
                and np.max(abs(q.xy[:, 1] - left.xy[::-1, 1])) < 0.12 * bond
            ),
            key=lambda q: q.mid[0],
            default=None,
        )
        if right is None:
            continue
        taken.add(right.idx)
        for p in (left, right):
            angle = float(np.degrees(4 * np.arctan2(-2 * p.bow, p.ext[1])))
            if abs(angle) < 8:
                continue
            result.append(
                (
                    Vector(
                        kind="arc",
                        start=(p.lo / dims).round(7).tolist(),
                        end=(p.hi / dims).round(7).tolist(),
                        sweep=round(angle, 3),
                        color=p.color,
                        line_width=round(p.width, 4),
                    ),
                    {p.idx},
                )
            )
    candidates = []
    for m in marks:
        if m.curved and m.width > 0 and len(m.xy) in (12, 13, 14) and min(m.ext) > 2 * bond:
            key = tuple(m.lo.round(3)) + tuple(m.hi.round(3))
            if key not in frames:
                v = Vector(
                    kind="frame",
                    start=(m.lo / dims).round(7).tolist(),
                    end=(m.hi / dims).round(7).tolist(),
                    corner_radius=round(min(m.ext) * 0.095, 4),
                    line_width=round(m.width, 4),
                    color=m.color,
                )
                frames[key] = (v, set())
            frames[key][1].add(m.idx)
        e = outline(m)
        if (
            e
            and 0.07 * bond < e.length < 0.57 * bond
            and min(abs(e.u)) < 0.003
            and e.w0 < 0.09 * bond
        ):
            candidates.append(e)
    result.extend(frames.values())
    used = set()
    if len(candidates) > 500:
        return result
    for e in candidates:
        if e.ids[0] in used:
            continue
        group = [
            z
            for z in candidates
            if z.ids[0] not in used
            and z.color == e.color
            and abs((z.mid - e.mid) @ perp(e.u)) < 0.02 * bond
            and abs(z.u @ e.u) > 0.999
            and abs(z.w0 - e.w0) < 0.006 * bond
        ]
        if len(group) < 5:
            continue
        group.sort(key=lambda z: z.mid @ e.u)
        gaps = np.diff([z.mid @ e.u for z in group])
        step = float(np.median(gaps))
        if step < 0.25 * bond or max(abs(gaps - step)) > 0.23 * step or gaps.sum() < 2 * bond:
            continue
        for z in group:
            rule = Vector(
                kind="rule",
                start=(z.a / dims).round(7).tolist(),
                end=(z.b / dims).round(7).tolist(),
                color=z.color,
                line_width=round(z.w0, 4),
            )
            result.append((rule, set(z.ids)))
            used.update(z.ids)
    return result


def _letter_marks(marks, fs):
    """Rejoin counters, dots, and split percent signs before matching letters."""
    pool = [
        m
        for m in marks
        if 0.033 * fs < max(m.ext) < 1.55 * fs and min(m.ext) > 0.012 * fs and m.color != "#FFFFFF"
    ]
    if not pool:
        return []
    if len(pool) > 2400:
        raise ValueError("Too many glyph paths. Use a smaller crop or provide captions.")
    lo = np.array([m.lo for m in pool])
    hi = np.array([m.hi for m in pool])
    pool = [
        m
        for m in pool
        if not (
            (lo <= m.lo + 1e-6).all(1)
            & (hi >= m.hi - 1e-6).all(1)
            & ((hi - lo) > m.ext + 0.01).any(1)
        ).any()
    ]
    mids = np.array([m.mid for m in pool])
    merged = {}
    used = set()
    for m in pool:
        if m.idx in used:
            continue
        w, h = m.ext / fs
        close = [
            pool[i]
            for i in np.where((np.abs(mids - m.mid) < 0.69 * fs).all(axis=1))[0]
            if pool[i].idx != m.idx and pool[i].idx not in used and pool[i].color == m.color
        ]
        match = []
        if not m.curved and 0.32 < w < 0.55 and 0.64 < h < 0.9:
            # Slash with two small circles to the upper left and lower right.
            match = [
                p
                for p in close
                if p.curved
                and 0.2 * fs < p.ext[1] < 0.46 * fs
                and max(abs((p.mid - m.mid) / fs)) < 0.31
                and np.prod(p.mid - m.mid) > 0
            ]
            if len(match) != 2:
                continue
        elif w < 0.19 and 0.20 <= h < 0.29 and m.curved:
            match = [
                p
                for p in close
                if abs(p.mid[0] - m.mid[0]) < 0.06 * fs
                and 0.35 * fs < m.mid[1] - p.mid[1] < 0.62 * fs
                and max(p.ext) < 0.16 * fs
            ]
            if len(match) != 1:
                continue
        elif w < 0.31 and h < 0.20:
            match = [
                p
                for p in close
                if abs(p.mid[0] - m.mid[0]) < 0.103 * fs
                and 0.22 * fs < m.mid[1] - p.mid[1] < 0.52 * fs
                and max(p.ext) < 0.22 * fs
            ]
            if len(match) != 1:
                continue
        elif w < 0.4 and 0.42 < h < 0.8:
            match = [
                p
                for p in close
                if abs(p.mid[0] - m.mid[0]) < 0.165 * fs
                and 0.02 * fs < m.lo[1] - p.hi[1] < 0.21 * fs
                and max(p.ext) < 0.2 * fs
            ]
            if len(match) != 1:
                continue
        if match:
            used.update(p.idx for p in match)
            merged[m.idx] = replace(m, xy=np.vstack([m.xy] + [p.xy for p in match]))
    return [merged.get(p.idx, p) for p in pool if p.idx not in used]


def read_captions(marks, gray, factor, fs, dims, *, local=False, panel=False):
    from .glyphs import identify

    chars = []
    for mark in _letter_marks(marks, fs):
        g = identify(mark, gray, factor, fs)
        if panel and g and not mark.curved and 0.68 * fs < mark.ext[1] < 0.77 * fs:
            # Thin stems in outlined, low-contrast prose. Require the dot
            # (second contour) to read i. Never apply to atom labels.
            if 0.074 * fs < mark.ext[0] < 0.17 * fs and g.char in ("i", "I", "l"):
                g.char = "i" if len(mark.xy) == 8 else "l"
                g.score = min(g.score, 0.33)
                g.base = mark.hi[1]
                g.size = fs
            elif len(mark.xy) == 8 and g.char == "/" and mark.ext[0] < 0.39 * fs:
                g.char = "i"
                g.face = 2
                g.base = mark.hi[1]
        if (
            not g
            or g.score > 0.34
            and not (
                g.char in ("·", ".")
                and g.score < 0.385
                and mark.curved
                and 0.095 * fs < min(mark.ext) <= max(mark.ext) < 0.125 * fs
            )
        ):
            continue
        if g.char in ("·", "."):
            g.char = "."
            g.base = g.mark.hi[1]
        if (
            g.char in ("I", "l")
            and not g.mark.curved
            and 0.67 < g.mark.ext[1] / fs < 0.77
            and 0.078 < g.mark.ext[0] / fs < 0.112
        ):
            g.char = "l" if g.mark.ext[0] / g.mark.ext[1] < 0.128 else "I"
        chars.append(g)
    ignored = set()
    for g in chars:
        if g.char != "+":
            continue
        below = [
            m
            for m in marks
            if not m.curved
            and len(m.xy) == 4
            and 0.055 * fs < m.ext[1] < 0.11 * fs
            and abs(g.pos[0] - m.mid[0]) < 0.027 * fs
            and 0.20 * fs < m.mid[1] - g.pos[1] < 0.44 * fs
            and abs(g.mark.ext[0] - m.ext[0]) < 0.045 * fs
        ]
        if len(below) == 1:
            g.char = "±"
            ignored.add(below[0].idx)
    chars = [h for h in chars if h.mark.idx not in ignored]
    # A thin typeset mathematical minus can fall between raster rows at
    # scan resolution. Only recover it beside a baseline-aligned numeral.
    from .glyphs import Glyph

    for m in marks:
        if (
            m.curved
            or len(m.xy) != 4
            or not (0.43 * fs < m.ext[0] < 0.65 * fs and 0.019 * fs < m.ext[1] < 0.059 * fs)
        ):
            continue
        digits = [
            g
            for g in chars
            if g.char.isdigit()
            and g.mark.color == m.color
            and 0 <= g.mark.lo[0] - m.hi[0] < 0.16 * fs
            and 0.15 * fs < g.base - m.mid[1] < 0.41 * fs
        ]
        if digits:
            chars = [g for g in chars if g.mark.idx != m.idx]
            chars.append(
                Glyph("−", 0, m, 0.07, fs, digits[0].base, m.lo[0] - 0.02 * fs, m.hi[0] + 0.02 * fs)
            )
    # A clipping mask may cut off a glyph in a raster. A clear identical path
    # elsewhere in the same crop is independent evidence for its printed shape.
    signatures = {}
    for g in chars:
        if g.score < 0.096 and g.mark.curved:
            signatures.setdefault(len(g.mark.xy), []).append(g)
    for g in chars:
        if not g.mark.curved or g.score < 0.121:
            continue
        matches = [
            h
            for h in signatures.get(len(g.mark.xy), [])
            if np.max(np.abs((h.mark.xy - h.pos) - (g.mark.xy - g.pos))) < 0.009 * fs
        ]
        if matches and len({h.char for h in matches}) == 1:
            h = min(matches, key=lambda c: c.score)
            g.char, g.face, g.size = h.char, h.face, h.size
            g.base = h.base + g.pos[1] - h.pos[1]
            g.left = h.left + g.pos[0] - h.pos[0]
            g.right = h.right + g.pos[0] - h.pos[0]
    return caption_layout(chars, fs, dims, local=local, panel=panel)


def caption_layout(chars, fs, dims, *, local=False, raster=False, panel=False):
    # Attach symbols to a row by their glyph extent, not just baseline.
    # This keeps subscripts, primes and degree signs in the same text object.
    rows = []
    for g in sorted(chars, key=lambda z: (-min(z.mark.ext[1] / fs, 0.68), z.mark.lo[0])):
        picks = []
        for k, row in enumerate(rows):
            near = min(row, key=lambda h: abs(g.pos[0] - h.pos[0]))
            dx = abs(g.pos[0] - near.pos[0]) - (g.mark.ext[0] + near.mark.ext[0]) / 2
            dy = abs(g.pos[1] - row[0].pos[1])
            if dx > 0.95 * fs or dy > 0.52 * fs:
                continue
            picks.append((dx + dy, k))
        if picks:
            rows[min(picks)[1]].append(g)
        else:
            rows.append([g])
    lines = []
    for row in rows:
        row.sort(key=lambda g: g.pos[0])
        main = [g for g in row if g.char not in "·.,-+°−:;" and 0.83 < g.size / fs < 1.24]
        base = float(np.median([g.base for g in main or row]))
        lines.append((base, row))
    merged = []
    for base, row in sorted(lines, key=lambda p: (p[0], p[1][0].pos[0])):
        found = False
        for other, group in merged:
            if abs(base - other) > 0.355 * fs:
                continue
            if (
                min(
                    abs(g.pos[0] - h.pos[0]) - (g.mark.ext[0] + h.mark.ext[0]) / 2
                    for h in group
                    for g in row
                )
                > 0.69 * fs
            ):
                continue
            group.extend(row)
            group.sort(key=lambda g: g.pos[0])
            found = True
            break
        if not found:
            merged.append((base, row))
    # Join fragments split at punctuation by the first baseline pass.
    grouped = []
    for base, row in merged:
        main = [g for g in row if g.char not in "·.,-+°−:;" and 0.83 < g.size / fs < 1.24]
        base = float(np.median([g.base for g in main or row]))
        for other, group in grouped:
            if (
                abs(base - other) < 0.09 * fs
                and min(
                    abs(h.pos[0] - g.pos[0]) - (g.mark.ext[0] + h.mark.ext[0]) / 2
                    for g in row
                    for h in group
                )
                < 0.62 * fs
            ):
                group.extend(row)
                group.sort(key=lambda c: c.pos[0])
                break
        else:
            grouped.append((base, row))
    result = []
    split = []
    for base, row in grouped:
        for j, g in enumerate(row):
            if (
                not j
                or g.mark.color != row[j - 1].mark.color
                or panel
                and g.left - row[j - 1].right > 0.42 * fs
                or (
                    local
                    and g.char.isalpha()
                    and row[j - 1].char.isalpha()
                    and abs(g.base - row[j - 1].base) > 0.21 * fs
                )
            ):
                split.append((base, []))
            split[-1][1].append(g)
    for base, row in split:
        main = [g for g in row if g.char not in "·.,-+°−:;" and 0.83 < g.size / fs < 1.24]
        base = float(np.median([g.base for g in main or row]))
        # A whole row may use a smaller type size, e.g. numbered carbohydrate
        # positions. Infer it from full-height letters/digits, not prime marks.
        sized = main or [g for g in row if g.char.isalnum() and 0.5 < g.size / fs < 1.5]
        size = float(np.median([g.size for g in sized])) if sized else fs
        if abs(size - fs) < 0.058 * fs:
            size = fs
        if raster:
            from .rastertext import adjust_row

            adjust_row(row, base, fs)
            if 0.89 * fs < size < 1.12 * fs:
                size = fs
        tokens = []
        for j, g in enumerate(row):
            ch = g.char
            if (
                ch in ("Y", "T", "7")
                and g.mark.curved
                and g.score > 0.205
                and 0.13 * size < g.mark.hi[1] - base < 0.3 * size
            ):
                # A curved, descending Greek gamma can resemble a Latin capital.
                ch = "γ"
                g.face = 0
                g.base = base
            if ch == "." and base - g.pos[1] > 0.18 * fs:
                ch = "·"
            if (
                j
                and (g.left - row[j - 1].right) > (0.175 if raster else 0.147) * fs
                and not (ch == ")" and row[j - 1].char == "−")
            ):
                tokens.append((" ", ""))
            shift = g.base - base
            face = ""
            if g.size / size < 0.91 and ch not in "·.,-+°−:;":
                if shift > 0.095 * size:
                    face = "_"
                elif shift < -0.14 * size:
                    face = "^"
            if not face and ch not in "·.,-+°−:;%" and g.face:
                face = "*" if g.face == 1 else "~"
            tokens.append((ch, face))
        runs = []
        for ch, face in tokens:
            if not runs or runs[-1][0] != face:
                runs.append([face, ""])
            runs[-1][1] += ch
        text = "".join(f + "{" + v + "}" if f else v for f, v in runs)
        at = np.array([row[0].left, base]) / dims
        if not min(at) > 0.0 or max(at) >= 1.0 or len(text) > 200:
            continue
        result.append(
            (
                Caption(
                    at=at.round(7).tolist(),
                    text=text,
                    size=round(size, 3),
                    left=True,
                    markup=True,
                    color=row[0].mark.color,
                ),
                {
                    "origin": row[0].mark.idx,
                    "worst_error": round(max(g.score for g in row), 4),
                    "x0": round(row[0].mark.lo[0], 4),
                    "x1": round(row[-1].mark.hi[0], 4),
                },
            )
        )
    return sorted(result, key=lambda r: (r[0].at[1], r[0].at[0]))

def converging_tails(marks,dims,bond,found):
    """A branched rule connected to a forward arrow, with two long input arms.

    Require a T junction, two separate feeds and constant stroke width.
    Short pieces in its stem would otherwise become spurious carbon chains.
    """
    occupied={i for _,ids in found for i in ids}
    strokes=[e for p in marks if p.idx not in occupied and not p.curved and len(p.xy)<10
             and (e:=outline(p)) and 0.50*bond<e.length<28*bond
             and min(abs(e.u))<0.03 and 0.022*bond<min(e.w0,e.w1)
             and max(e.w0,e.w1)<0.081*bond]
    for arrow,_ in found:
        if arrow.kind!="forward": continue
        origin=np.array(arrow.start)*dims
        u=unit(np.array(arrow.end)*dims-origin)
        if abs(u[1])>0.025:continue
        pos=origin
        arms=[]
        stem=[]
        for _ in range(10):
            selected={e.ids for e in stem+arms}
            pieces=[]
            tips=[]
            for s in strokes:
                if s.ids in selected or s.color!=arrow.color or s.ids[0] in occupied:continue
                if arrow.line_width and abs((s.w0+s.w1)/2-arrow.line_width)>0.012*bond:continue
                for a,b in [(s.a,s.b),(s.b,s.a)]:
                    if norm(a-pos)>0.09*bond:continue
                    if abs(s.u@u)<0.04:
                        if not stem or (unit(b-a)@(pos-origin))>0:pieces.append((s,b))
                    elif (a-b)@u>1.85*bond:
                        tips.append(s)
            if len(tips)>1 or len(pieces)>1:break
            if tips:arms.append(tips[0])
            if not pieces:
                if len(arms)==2 and tips and len(stem)>=2 and norm(pos-origin)>3.8*bond:
                    for s in stem+arms:
                        occupied.update(s.ids)
                        yield Vector(kind="rule",start=(s.a/dims).round(7).tolist(),
                              end=(s.b/dims).round(7).tolist(),color=s.color,
                              line_width=round((s.w0+s.w1)/2,4)),set(s.ids)
                break
            s,pos=pieces[0]
            stem.append(s)
