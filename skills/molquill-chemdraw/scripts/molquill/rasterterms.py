"""Condensed labels with a raised i/t or a chlorine stem in raster drawings."""

import numpy as np

from .glyphs import Glyph, words
from .rastergraph import Token


def condensed_terms(parts, chars, tokens, fs, bond):
    rows = words(chars, fs, gap=0.14)

    def text(row):
        return "".join(g.char for g in row)

    centers = np.asarray([p.mid for p in parts])

    def glyph(p, letter, scale=0.72):
        return Glyph(letter, 0, p.mark(), 0.19, fs * scale, p.hi[1], p.lo[0], p.hi[0])

    def add(row, s, locations):
        term = Token(row, s, s, [np.asarray(p) / bond for p in locations])
        tokens[:] = [q for q in tokens if not set(q.ids).intersection(term.ids)]
        tokens.append(term)

    for row in rows:
        label = text(row)
        if label in ("OLl", "OLI", "OLi"):
            stem = row[2].mark
            dots = [
                p
                for p in parts
                if max(p.ext) < 0.158 * fs
                and min(p.ext) > 0.046 * fs
                and abs(p.mid[0] - stem.mid[0]) < 0.055 * fs
                and 0.047 * fs < stem.lo[1] - p.mid[1] < 0.23 * fs
            ]
            if (
                len(dots) == 1
                and 0.37 * fs < stem.ext[1] < 0.60 * fs
                and stem.ext[0] < 0.15 * fs
                and max(g.score for g in row) < 0.30
            ):
                add([*row, glyph(dots[0], ".", 0.28)], "O", [row[0].pos])
                tokens[-1].spelling = "OLi"
        if label == "B(9":
            last = row[-1]
            nearby = [
                q
                for q in rows
                if text(q) == "BBN)"
                and 0.83 * fs < q[0].pos[0] - last.pos[0] < 1.21 * fs
                and abs(q[0].pos[1] - last.pos[1]) < 0.105 * fs
            ]
            if len(nearby) == 1:
                q = nearby[0]
                dash = [
                    p
                    for p in parts
                    if 0.15 * fs < p.ext[0] < 0.39 * fs
                    and 0.036 * fs < p.ext[1] < 0.139 * fs
                    and last.pos[0] < p.mid[0] < q[0].pos[0]
                    and abs(p.mid[1] - last.pos[1]) < 0.17 * fs
                ]
                if len(dash) == 1 and max(g.score for g in row + q) < 0.246:
                    add([*row, glyph(dash[0], "-"), *q], "B(9-BBN)", [row[0].pos])
        if label in {"COCI", "COCl"} and row[-1].mark.ext[0] < 0.15 * fs:
            add(row, "COCl", [row[0].pos])
        if label == "BuO":
            prev = [
                q[0]
                for q in rows
                if text(q) == "t"
                and 0.43 * fs < row[0].pos[0] - q[0].pos[0] < 0.98 * fs
                and abs(q[0].pos[1] - row[0].pos[1]) < 0.17 * fs
            ]
            dashes = [
                p
                for p in parts
                if 0.15 * fs < p.ext[0] < 0.38 * fs
                and p.ext[1] < 0.13 * fs
                and 0.25 * fs < row[0].pos[0] - p.mid[0] < 0.63 * fs
                and abs(row[0].pos[1] - p.mid[1]) < 0.17 * fs
            ]
            if len(prev) == 1 and len(dashes) == 1:
                add([prev[0], glyph(dashes[0], "-"), *row], "Ot-Bu", [row[-1].pos])
                tokens[-1].spelling = "t-BuO"
        if label == "Pr":
            # Require both parts of a raised i, even at the page margin.
            x, y = row[0].pos
            stems = [
                parts[i]
                for i in np.flatnonzero(
                    (centers[:, 0] > x - 0.65 * fs)
                    & (centers[:, 0] < x - 0.32 * fs)
                    & (centers[:, 1] > y - 0.43 * fs)
                    & (centers[:, 1] < y - 0.08 * fs)
                )
                if 0.050 < parts[i].ext[0] / fs < 0.21 and 0.26 < parts[i].ext[1] / fs < 0.51
            ]
            if len(stems) != 1:
                continue
            stem = stems[0]
            dots = [
                p
                for p in parts
                if -0.078 * fs < p.mid[0] - stem.mid[0] < 0.175 * fs
                and 0.04 * fs < stem.lo[1] - p.mid[1] < 0.228 * fs
                and max(p.ext) < 0.145 * fs
            ]
            if len(dots) != 1:
                continue
            add(
                [glyph(stem, "i"), *row, glyph(dots[0], ".", 0.3)],
                "iPr",
                [[stem.mid[0], y], [row[-1].pos[0], y]],
            )
        if label != "CO2":
            continue
        # Require the printed carbonyl count, raised t, and complete Bu.
        t = [
            r[0]
            for r in rows
            if text(r) == "t"
            and 0.155 * fs < r[0].pos[0] - row[-1].pos[0] < 0.59 * fs
            and 0.113 * fs < row[0].pos[1] - r[0].pos[1] < 0.49 * fs
        ]
        if len(t) != 1:
            continue
        bu = [
            r
            for r in rows
            if text(r) == "Bu"
            and 0.2 * fs < r[0].pos[0] - t[0].pos[0] < 0.74 * fs
            and abs(r[0].pos[1] - row[0].pos[1]) < 0.17 * fs
        ]
        if len(bu) == 1:
            add([*row, *t, *bu[0]], "CO2tBu", [row[0].pos])
