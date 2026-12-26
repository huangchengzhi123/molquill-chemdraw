"""Resolve frequent pairs touching at the image threshold, only in captions."""

from functools import lru_cache

import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageFont

from .glyphs import FONTSETS, Glyph, _feature


@lru_cache(maxsize=1)
def _pairs():
    info = []
    samples = []
    for family in FONTSETS:
        for i, name in enumerate(family):
            try:
                font = ImageFont.truetype(name, 128)
            except OSError:
                continue
            for token in (
                "rt",
                "fl",
                "fi",
                "ff",
                "ft",
                "tt",
                "st",
                "f)",
                "Tf",
                "Tf)",
                "ry",
                "rl",
                "ti",
                "ri",
                "Th",
                "Cl",
                "lt",
                "rn",
                "en",
                "ly",
                "yl",
                "il",
                "it",
                "ct",
                "nt",
                "Pr",
                "Ph",
                "Bn",
                "Me",
                "Al",
                "Br",
                "or",
                "α-",
                "β-",
                "xy",
            ):
                im = Image.new("L", (384, 230))
                ImageDraw.Draw(im).text((24, 160), token, fill=255, font=font, anchor="ls")
                x, y, r, b = im.getbbox()
                f = _feature(np.asarray(im.filter(ImageFilter.GaussianBlur(3.0))))
                samples.append(f[0])
                info.append(
                    (
                        token,
                        i,
                        (b - y) / 128,
                        (b - 160) / 128,
                        (x - 24) / 128,
                        font.getlength(token) / 128,
                        f[1],
                    )
                )
        if samples:
            break
    return info, np.stack(samples)


def joined(p, gray, factor, fs, g):
    w, h = p.ext / fs
    if not (0.31 < w < 1.37 and 0.52 < h < 1.14 and g.score > 0.245):
        return g
    x, y = np.floor(p.lo * factor + 0.09).astype(int)
    r, b = np.ceil(p.hi * factor - 0.09).astype(int)
    f = _feature(gray[y:b, x:r])
    if f is None:
        return g
    info, samples = _pairs()
    err = np.mean(abs(samples - f[0]), axis=1) + np.array(
        [0.15 * abs(t[-1] - f[1]) + 0.55 * abs(h / t[2] - 1) for t in info]
    )
    i = int(np.argmin(err))
    token, face, height, descent, left, advance, _ = info[i]
    if err[i] > min(0.276, g.score - 0.061):
        return g
    if min((s for s, u in zip(err, info, strict=True) if u[0] != token), default=1) - err[i] < (
        0.011 if err[i] < 0.16 else 0.018
    ):
        return g
    size = p.ext[1] / height
    x = p.lo[0] - left * size
    return Glyph(
        token, face, p, float(err[i]), size, p.hi[1] - descent * size, x, x + advance * size
    )
