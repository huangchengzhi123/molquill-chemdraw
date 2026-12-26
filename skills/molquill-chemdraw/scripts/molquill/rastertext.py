"""Read raster conditions without treating dots, counters or stereo hatches as atoms."""

from dataclasses import replace

import numpy as np

from .glyphs import Glyph, identify
from .inktext import caption_layout


def _bounds(p, gray, factor):
    x, y = np.floor(p.lo * factor + 0.09).astype(int)
    r, b = np.ceil(p.hi * factor - 0.09).astype(int)
    return x, y, gray[y:b, x:r]


def _split_pair(p, gray, factor, fs):
    """For touching letters, require a valley and two independently good matches."""
    x, y, patch = _bounds(p, gray, factor)
    ink = patch > 126
    h, w = ink.shape
    if h < 22 or w < 20:
        return []
    cols = ink.mean(0)
    candidates = [
        i
        for i in range(max(2, int(w * 0.20)), int(w * 0.80))
        if max(min(cols[i], cols[i - 1]), 0) < 0.175
    ]
    choices = []
    for cut in sorted(candidates, key=lambda z: cols[z] + cols[z - 1])[:7]:
        letters = []
        for start, stop in ((0, cut), (cut, w)):
            iy, ix = np.nonzero(ink[:, start:stop])
            if not len(ix) or np.ptp(iy) < 0.69 * h or np.ptp(ix) < 0.157 * fs * factor:
                break
            mark = replace(
                p,
                xy=np.array(
                    [
                        [x + start + ix.min(), y + iy.min()],
                        [x + start + ix.max() + 1, y + iy.max() + 1],
                    ],
                    float,
                )
                / factor,
            )
            g = identify(mark, gray, factor, fs)
            if (
                not g
                or not g.char.isalpha()
                or g.score > 0.255
                or not 0.82 * fs < g.size < 1.18 * fs
            ):
                break
            letters.append(g)
        if len(letters) == 2:
            a, b = letters
            if abs(a.base - b.base) > 0.08 * fs or abs(a.right - b.left) > 0.18 * fs:
                continue
            choices.append((a.score + b.score, letters))
    if not choices:
        return []
    score, pair = min(choices, key=lambda p: p[0])
    if score > 0.405 or any(
        s < score + 0.024 and tuple(g.char for g in pair) != tuple(g.char for g in gs)
        for s, gs in choices
    ):
        return []
    return pair


def _raised_pair(p, gray, factor, fs):
    """Two touching caption glyphs with a raised footnote after a lowercase letter."""
    x, y, patch = _bounds(p, gray, factor)
    ink = patch > 126
    h, w = ink.shape
    if h < 22 or w < 20:
        return []
    choices = []
    for cut in range(int(w * 0.4), int(w * 0.715)):
        if ink[:, cut - 1 : cut + 1].mean() > 0.29:
            continue
        letters = []
        for start, stop, ratio in ((0, cut, 1), (cut, w, 0.74)):
            iy, ix = np.nonzero(ink[:, start:stop])
            if len(ix) < 4:
                break
            mark = replace(
                p,
                xy=np.array(
                    [
                        [x + start + ix.min(), y + iy.min()],
                        [x + start + ix.max() + 1, y + iy.max() + 1],
                    ],
                    float,
                )
                / factor,
            )
            g = identify(mark, gray, factor, ratio * fs, captions=True)
            if not g or g.score > 0.286 or not g.char.isascii() or not g.char.islower():
                break
            letters.append(g)
        if len(letters) != 2:
            continue
        a, b = letters
        if (
            0.89 * fs < a.size < 1.13 * fs
            and 0.65 * fs < b.size < 0.83 * fs
            and 0.27 * fs < a.base - b.base < 0.47 * fs
            and abs(a.right - b.left) < 0.15 * fs
        ):
            choices.append((a.score + b.score, letters))
    if not choices:
        return []
    score, pair = min(choices, key=lambda v: v[0])
    if score > 0.51 or any(
        s < score + 0.04 and [g.char for g in z] != [g.char for g in pair] for s, z in choices
    ):
        return []
    return pair


def _triangle(p, gray, factor):
    _, _, patch = _bounds(p, gray, factor)
    mask = patch > 126
    h, w = mask.shape
    if min(h, w) < 14:
        return False
    return (
        mask[int(0.89 * h) :].mean(1).max() > 0.83
        and mask[: int(0.18 * h)].mean(1).max() < 0.41
        and mask[int(0.4 * h) : int(0.7 * h), int(0.43 * w) : int(0.57 * w)].mean() < 0.05
        and mask[int(0.46 * h) : int(0.73 * h)].mean(1).max() < 0.46
    )


def _retouch_parenthesis(g, p, gray, factor, fs):
    """On darkened paper require the same bracket in both contrast ranges."""
    if g.char not in "()" or not 0.255 < g.score < 0.48 or p.ext[1] < 0.74 * fs:
        return g
    _, _, patch = _bounds(p, gray, factor)
    if min(patch.shape) < 6:
        return g
    base = float(np.percentile(patch, 9))
    if not 58 < base < 136 or patch.max() < 200:
        return g
    clean = np.clip((patch.astype(float) - base) * 255 / (255 - base), 0, 255).astype("uint8")
    match = identify(replace(p, xy=p.xy - p.lo), clean, factor, fs, captions=True)
    if match and match.char == g.char and match.score < min(0.31, g.score - 0.045):
        return replace(g, score=match.score, face=match.face)
    return g


def _join(marks, gray, factor, fs):
    if len(marks) > 1800:
        raise ValueError("Too many text candidates. Use a tighter crop.")
    used = set()
    mids = np.array([p.mid for p in marks])
    # Look for multipart punctuation, detached dots and broken bowls.
    for p in sorted(marks, key=lambda m: -m.ext[1]):
        if p.idx in used:
            continue
        w, h = p.ext / fs
        near = [
            marks[k]
            for k in np.flatnonzero((np.abs(mids - p.mid) < 0.71 * fs).all(1))
            if marks[k].idx != p.idx and marks[k].idx not in used
        ]
        tests = []
        if 0.29 < w < 0.59 and 0.58 < h < 0.94:
            pairs = [
                a
                for a in near
                if 0.22 * fs < a.ext[1] < 0.48 * fs
                and max(abs(a.mid - p.mid)) < 0.325 * fs
                and np.prod(a.mid - p.mid) > 0
            ]
            if len(pairs) == 2:
                tests.append(("%", pairs))
        if w < 0.43 and 0.37 < h < 1.06:
            tests.extend(
                ("ij", [a])
                for a in near
                if max(a.ext) < 0.19 * fs
                and abs(a.mid[0] - p.mid[0]) < 0.19 * fs
                and 0 <= p.lo[1] - a.hi[1] < 0.24 * fs
            )
            tests.extend(
                ("βα", [a])
                for a in near
                if 0.43 * fs < a.ext[1] < 0.88 * fs
                and a.ext[0] < 0.34 * fs
                and w < 0.267
                and abs(a.lo[0] - p.hi[0]) < 0.075 * fs
                and abs(a.lo[1] - p.lo[1]) < 0.085 * fs
            )
        if w < 0.2 and h < 0.33:
            tests.extend(
                (":;", [a])
                for a in near
                if max(a.ext) < 0.185 * fs
                and abs(a.mid[0] - p.mid[0]) < 0.063 * fs
                and 0.23 * fs < abs(p.mid[1] - a.mid[1]) < 0.59 * fs
                and (p.mid[1] > a.mid[1] or h < 0.155)
            )
        if 0.33 < w < 0.68 and h < 0.175:
            tests.extend(
                ("=", [a])
                for a in near
                if abs(p.ext[0] - a.ext[0]) < 0.08 * fs
                and a.ext[1] < 0.16 * fs
                and abs(p.mid[0] - a.mid[0]) < 0.06 * fs
                and 0.11 * fs < abs(p.mid[1] - a.mid[1]) < 0.39 * fs
            )
        for allowed, others in tests:
            m = replace(p, xy=np.vstack([p.xy] + [a.xy for a in others]))
            g = identify(m, gray, factor, fs, captions=True)
            if allowed == ":;" and max(p.ext[1], others[0].ext[1]) < 0.154 * fs:
                g = Glyph(":", 0, m, 0.18, fs, m.hi[1], m.lo[0] - 0.08 * fs, m.hi[0] + 0.08 * fs)
            if g and g.char in allowed and g.score < 0.49:
                used.update(a.idx for a in others)
                yield g
                break
        else:
            g = identify(p, gray, factor, fs, captions=True)
            if not g:
                continue
            g = _retouch_parenthesis(g, p, gray, factor, fs)
            # A horizontal frame dash can project into an adjacent
            # parenthesis. Trim only a thin, low-coverage side fringe.
            if 0.80 < h < 1.10 and 0.22 < w < 0.54 and g.score > 0.255:
                x, _, tile = _bounds(p, gray, factor)
                strong = np.flatnonzero((tile > 126).mean(0) > 0.12)
                strong = max(np.split(strong, np.flatnonzero(np.diff(strong) > 1) + 1), key=len)
                if len(strong) and 0.14 * fs * factor < np.ptp(strong) < 0.31 * fs * factor:
                    xy = np.array(
                        [
                            [(x + strong[0]) / factor, p.lo[1]],
                            [(x + strong[-1] + 1) / factor, p.hi[1]],
                        ]
                    )
                    core = identify(replace(p, xy=xy), gray, factor, fs, captions=True)
                    if core and core.char in "()" and core.score < min(0.23, g.score - 0.06):
                        g = core
            from .ligatures import joined

            g = joined(p, gray, factor, fs, g)
            if 0.7 < w < 1.42 and 0.54 < h < 0.98 and g.score > 0.332:
                pair = _split_pair(p, gray, factor, fs)
                if pair:
                    yield from pair
                    used.add(p.idx)
                    continue
                if g.score > 0.385 and w < 1.13 and h > 0.715:
                    raised = _raised_pair(p, gray, factor, fs)
                    if raised:
                        yield from raised
                        used.add(p.idx)
                        continue
            if (
                g.char in ("A", "Λ")
                and 0.49 < w < 0.9
                and 0.56 < h < 0.87
                and _triangle(p, gray, factor)
            ):
                g = replace(g, char="Δ", size=fs, base=p.hi[1], face=0)
            if w < 0.182 and 0.157 < h < 0.30 and g.char in ",.·'":
                g = Glyph(
                    ",",
                    0,
                    p,
                    g.score,
                    fs,
                    p.hi[1] - 0.14 * fs,
                    p.lo[0] - 0.08 * fs,
                    p.hi[0] + 0.08 * fs,
                )
            elif 0.049 < w < 0.163 and 0.045 < h < 0.151:
                g = Glyph(
                    ".", 0, p, g.score, fs, p.hi[1], p.lo[0] - 0.084 * fs, p.hi[0] + 0.084 * fs
                )
            elif 0.185 < w < 0.315 and 0.175 < h < 0.316 and abs(w - h) < 0.064 and g.score > 0.22:
                g = Glyph(
                    "·",
                    0,
                    p,
                    g.score,
                    fs,
                    p.mid[1] + 0.34 * fs,
                    p.lo[0] - 0.04 * fs,
                    p.hi[0] + 0.04 * fs,
                )
            elif 0.21 < w < 0.40 and 0.043 < h < 0.147:
                g = Glyph(
                    "-",
                    0,
                    p,
                    g.score,
                    fs,
                    p.mid[1] + 0.24 * fs,
                    p.lo[0] - 0.018 * fs,
                    p.hi[0] + 0.018 * fs,
                )
            elif (
                0.415 < w < 0.7
                and 0.036 < h < 0.142
                and g.char in ("−", "-")
                and any(
                    0.16 * fs < abs(q.mid[0] - p.mid[0]) < 0.78 * fs
                    and q.ext[1] > 0.58 * fs
                    and abs(q.mid[1] - p.mid[1]) < 0.23 * fs
                    for q in marks
                )
            ):
                # A wide, fine minus between parentheses can otherwise
                # disappear, reversing the meaning of an optical label.
                g = Glyph(
                    "−",
                    0,
                    p,
                    max(0.25, min(g.score, 0.48)),
                    fs,
                    p.mid[1] + 0.26 * fs,
                    p.lo[0] - 0.03 * fs,
                    p.hi[0] + 0.03 * fs,
                )
            elif g.score > 0.368:
                continue
            yield g
        used.add(p.idx)


def adjust_row(row, base, fs):
    """Resolve x-height vs capitals using their baseline, not the word."""
    for j, g in enumerate(row):
        h = g.mark.ext[1] / fs
        aligned = abs(g.mark.hi[1] - base) < 0.08 * fs
        if 0.46 < h < 0.615 and aligned and g.char in "COSUVWXZ":
            g.char = g.char.lower()
            g.size = fs
            g.base = base
        if g.char == "," and base - g.mark.hi[1] > 0.31 * fs:
            g.char = "'"
            g.base = base
        if (
            g.char in (".", "·")
            and 0.46 * fs < base - g.pos[1] < 0.77 * fs
            and j + 1 < len(row)
            and row[j + 1].char in ("C", "F")
            and row[j + 1].pos[0] - g.pos[0] < 0.78 * fs
        ):
            g.char = "°"
            g.base = base
            g.face = 0
        if g.char in ("l", "I") and 0.63 < h < 0.83:
            before = row[j - 1].char if j else ""
            after = row[j + 1].char if j + 1 < len(row) else ""
            # In sans-serif faces the two letters can be identical. Keep
            # an explicit ambiguity score instead of posting a certainty.
            g.char = (
                "l"
                if before == "C" or (before.islower() and not after.isdigit()) or after.islower()
                else "I"
            )
            if before == "A" and after == "H":
                g.char = "l"
            if j >= 2 and row[j - 2].char == "M" and before == "e" and not after.isalpha():
                g.char = "I"
            if (
                g.face == 3
                and j
                and g.left - row[j - 1].right > 0.18 * fs
                and len(row) - j > 3
                and all(v.char.islower() for v in row[j + 1 : j + 4])
            ):
                g.char = "I"
            g.score = max(0.3, g.score)
        if (
            g.face in (1, 2, 3)
            and g.char in ("l", "I")
            and j
            and row[j - 1].char in ("L", "g")
            and "".join(h.char for h in row[j + 1 : j + 4]) in ("min", "h")
            and g.mark.ext[0] > 0.18 * fs
        ):
            # The sloped stroke between flow-rate units is a slash.
            g.char = "/"
            g.face = 0
        if g.face == 1 and (
            any(t.char == "%" and t.pos[0] > g.pos[0] for t in row)
            or g.char.islower()
            or g.char in ".,;-:=/·%"
            or (
                g.score > 0.19
                and g.char.isdigit()
                and any(a.char == "%" or a.char.isalpha() and a.face != 1 for a in row)
            )
        ):
            g.face = 0
        if g.char in "-.,·;:=/%":
            g.face = 0
        if g.char == "." and j and row[j - 1].face == 2:
            g.left -= 0.032 * fs


def read_raster_text(marks, gray, factor, fs, dims):
    chars = list(_join(marks, gray, factor, fs))
    return [
        (caption, info)
        for caption, info in caption_layout(chars, fs, dims, raster=True)
        if any(ch.isalnum() for ch in caption.text)
        or caption.text.strip() in {"+", "−", "±", "=", "Δ", "(", ")", "(−)", "(+)", "(±)"}
    ]


def frame_marks(p, bond, fs, gray):
    """Separate a descender incident to a printed frame, e.g. g or y."""
    from .pixels import components

    if min(p.ext) < 2.3 * bond or p.density > 0.26:
        return
    clean = p.mask.copy()
    for axis in (0, 1):
        idx = np.flatnonzero(clean.mean(axis=axis) > 0.75)
        if len(idx) < 2 or np.min(idx) > 0.06 * bond or np.max(idx) < p.ext[axis] - 0.06 * bond:
            return
        if any(0.17 * bond < i < p.ext[axis] - 0.17 * bond for i in idx):
            return
        if not axis:
            clean[:, idx] = False
        else:
            clean[idx, :] = False
    if not clean.any() or clean.sum() > fs**2 * 4:
        return
    for i, part in enumerate(components(clean.astype(np.uint8) * 255)):
        if not 0.16 * fs < part.ext[0] < 1.1 * fs or not 0.39 * fs < part.ext[1] < 1.14 * fs:
            continue
        part.lo += p.lo
        part.idx = -(p.idx * 10000 + i + 1)
        g = identify(part.mark(), gray, 1, fs)
        if g and g.score < 0.255 and g.char.isalpha():
            yield part.mark()
