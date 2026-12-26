"""Compare outlined PDF labels with local typographic shapes. No network or font redistribution."""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from string import ascii_letters, digits

import numpy as np
from PIL import Image, ImageDraw, ImageFont

SYMBOLS = ascii_letters + digits + "%()[].,;=:γαβδµ°·+−-/∗*<>'"
FONTSETS = (
    ("arial.ttf", "arialbd.ttf", "ariali.ttf"),
    ("Arial.ttf", "Arial Bold.ttf", "Arial Italic.ttf"),
    ("LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf", "LiberationSans-Italic.ttf"),
    ("DejaVuSans.ttf", "DejaVuSans-Bold.ttf", "DejaVuSans-Oblique.ttf"),
)


def _feature(arr):
    import cv2

    y, x = np.where(arr > 76)
    if not len(x):
        return None
    t, b, left, r = y.min(), y.max() + 1, x.min(), x.max() + 1
    box = arr[t:b, left:r]
    mask = cv2.resize(box, (28, 28), interpolation=cv2.INTER_AREA)
    return (mask.flatten() / 255.0).astype(np.float32), math.log((r - left) / (b - t))


_BOLD_ITALIC = (
    "arialbi.ttf",
    "Arial Bold Italic.ttf",
    "LiberationSans-BoldItalic.ttf",
    "DejaVuSans-BoldOblique.ttf",
)


@lru_cache(maxsize=2)
def templates(captions=False):
    labels = []
    features = []
    info = []
    for index, family in enumerate(FONTSETS):
        if captions:
            family = (*family, _BOLD_ITALIC[index])
        try:
            ImageFont.truetype(family[0], 128)
        except OSError:
            continue
        for face, name in enumerate(family):
            try:
                font = ImageFont.truetype(name, 128)
            except OSError:
                continue
            for char in SYMBOLS + ("#" if captions else ""):
                im = Image.new("L", (224, 224))
                ImageDraw.Draw(im).text((32, 160), char, font=font, fill=255, anchor="ls")
                f = _feature(np.asarray(im))
                if f is None:
                    continue
                x, y, r, b = im.getbbox()
                labels.append((char, face))
                features.append(f[0])
                info.append(
                    (
                        f[1],
                        (b - y) / 128,
                        (b - 160) / 128,
                        (x - 32) / 128,
                        (r - x) / 128,
                        font.getlength(char) / 128,
                    )
                )
        if labels:
            break
    if not labels:
        raise ValueError(
            "A local Arial, Liberation Sans or DejaVu Sans font is needed for outlined labels."
        )
    return labels, np.stack(features), np.array(info)


@dataclass
class Glyph:
    char: str
    face: int
    mark: object
    score: float
    size: float
    base: float
    left: float
    right: float

    @property
    def pos(self):
        return self.mark.mid


def identify(mark, gray, factor, fs, *, letters=False, captions=False):
    x, y = np.floor(mark.lo * factor + 0.09).astype(int)
    a, b = np.ceil(mark.hi * factor - 0.09).astype(int)
    if a - x < 1 or b - y < 1 or x < 0 or y < 0:
        return None
    part = gray[y:b, x:a]
    if captions and mark.color not in ("#000000", "#FFFFFF"):
        # Remove the soft coloured fringe left by print compression.
        part = np.clip((part.astype(np.float32) - 64) * 2, 0, 255).astype(np.uint8)
    feat = _feature(part)
    if feat is None:
        return None
    labels, samples, props = templates(captions)
    err = np.mean(np.abs(samples - feat[0]), axis=1)
    err += 0.19 * np.minimum(1.6, abs(props[:, 0] - feat[1]))
    ratio = mark.ext[1] / props[:, 1] / fs
    deviation = np.minimum(abs(ratio - 1), abs(ratio - 0.75) + 0.04)
    if captions:
        # Numbering and display type are frequently larger and bold italic.
        # Keep this alternate size out of the chemical atom reader.
        deviation = np.minimum(deviation, abs(ratio - 1.22) + 0.056)
    err += np.minimum(0.35, 0.7 * deviation)
    if letters:
        err += np.array([0 if char.isalnum() or char == "-" else 0.15 for char, _ in labels])
    idx = int(np.argmin(err))
    char, face = labels[idx]
    if captions and char == "P" and face in (0, 1) and err[idx] > 0.15:
        # A nearly vertical lower leg of a sans-serif R may deviate
        # from the local template. A P has no second stroke at its foot.
        feet = feat[0].reshape(28, 28)[22:]
        matches = [j for j, label in enumerate(labels) if label == ("R", face)]
        if (
            matches
            and err[matches[0]] < err[idx] + 0.087
            and feet[:, 17:].mean() > 0.34
            and feet[:, :10].mean() > 0.35
            and feet[:, 10:15].mean() < 0.19
        ):
            idx = matches[0]
            char, face = labels[idx]
    _, _, bottom, left, _, advance = props[idx]
    size = ratio[idx] * fs
    baseline = mark.hi[1] - bottom * size
    start = mark.lo[0] - left * size
    return Glyph(char, face, mark, float(err[idx]), size, baseline, start, start + advance * size)


def glyphs(marks, gray, factor, fs, *, letters=True):
    """Read outer glyph contours. Exclude holes and usually bond-shaped rectangles."""
    out = []
    small = []
    for m in marks:
        w, h = m.ext / fs
        if m.color == "#FFFFFF":
            continue
        if not (0.045 < w < 1.19 and 0.06 < h < 1.16):
            continue
        if letters and not (0.13 < h < 0.87 and h > 0.29 or 0.048 < h < 0.13 and w > 0.20):
            continue
        if not m.curved and len(m.xy) < 7 and not (0.06 < w < 0.18 and 0.43 < h < 0.84):
            if letters and not (0.2 < w < 0.47 and 0.048 < h < 0.125):
                continue
            if not letters and (w > 0.62 or h > 0.9):
                continue
            if not letters and h > 0.19 and w > 0.19:
                continue
        small.append(m)
    if len(small) > 1800:
        raise ValueError("Too many candidate glyphs. Use a tighter PDF crop.")
    if not small:
        return []
    lo = np.array([m.lo for m in small])
    hi = np.array([m.hi for m in small])
    for m in small:
        enclosed = (
            (lo <= m.lo + 1e-6).all(1)
            & (hi >= m.hi - 1e-6).all(1)
            & ((hi - lo) > m.ext + 0.01).any(1)
        )
        if enclosed.any():
            continue
        if (
            not m.curved
            and len(m.xy) < 7
            and 0.22 < m.ext[0] / fs < 0.42
            and 0.05 < m.ext[1] / fs < 0.125
        ) and any(
            p.curved
            and 0.1 * fs < m.mid[0] - p.mid[0] < 0.55 * fs
            and abs(m.mid[1] - p.mid[1]) < 0.19 * fs
            and p.color == m.color
            for p in small
        ):
            out.append(
                Glyph(
                    "-",
                    0,
                    m,
                    0.055,
                    fs,
                    m.mid[1] + 0.24 * fs,
                    m.lo[0] - 0.02 * fs,
                    m.hi[0] + 0.02 * fs,
                )
            )
            continue
        if (
            not m.curved
            and len(m.xy) < 7
            and 0.056 < m.ext[0] / fs < 0.17
            and 0.43 < m.ext[1] / fs < 0.60
        ):
            if any(
                abs(y.mid[0] - m.mid[0]) < 0.023 * fs
                and 0.06 * fs < m.lo[1] - y.hi[1] < 0.18 * fs
                and 0.055 * fs < y.ext[1] < 0.2 * fs
                for y in marks
            ):
                out.append(
                    Glyph("i", 0, m, 0.07, fs, m.hi[1], m.lo[0] - 0.06 * fs, m.hi[0] + 0.06 * fs)
                )
            continue
        g = identify(m, gray, factor, fs, letters=letters)
        if g and g.score < 0.225:
            if letters and len(m.xy) < 7 and not m.curved:
                if g.char in "Il1" and 0.666 < m.ext[1] / fs < 0.78:
                    g.char = "I"
                elif g.char != "-":
                    continue
            out.append(g)
    return out


def words(glyphs, fs, *, gap=0.155):
    groups = []
    for g in sorted(glyphs, key=lambda c: c.pos[0]):
        picks = []
        for k, grp in enumerate(groups):
            h = grp[-1]
            offset = g.left - h.right
            if not -0.18 * fs < offset < gap * fs:
                continue
            if abs(g.base - h.base) > 0.34 * fs:
                continue
            picks.append((abs(g.base - h.base) + abs(offset), k))
        if picks:
            groups[min(picks)[1]].append(g)
        else:
            groups.append([g])
    return groups
