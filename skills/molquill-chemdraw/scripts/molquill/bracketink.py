"""Separate bracketed non-molecular material, with a recorded bounding box."""

import re

import numpy as np

from .ink import norm
from .schema import Caption


def panel_signals(parts, rows, vectors, vertical, rgb, fs, bond, factor, omit, trace):
    dims = np.array(rgb.shape[1::-1])
    captions = []
    panels = []

    def text(row):
        return "".join(g.char for g in row)

    # An organometallic suffix is ambiguous in an ordinary valence graph.
    # Only classify a terminal magnesium halide with a single adjacent stub.
    for row in rows:
        suffix = re.fullmatch(r"(MgBr|MgCl|MgI)\(\d+[a-z]?\)", text(row))
        if suffix:
            row = row[: len(suffix[1])]
        if text(row) not in ("MgBr", "MgCl", "MgI"):
            continue
        last = row[0]
        ends = [
            p
            for p in parts
            if 0.115 * fs < last.left - p.hi[0] < 0.5 * fs
            and 1.06 * bond < p.ext[0] < 4.3 * bond
            and 0.4 * bond < p.ext[1] < 2.7 * bond
            and p.lo[1] < last.pos[1] < p.hi[1] + 0.14 * bond
            and p.density < 0.3
        ]
        if len(ends) != 1:
            continue
        p = ends[0]
        q = p.coords()
        if abs(q[q[:, 0] > p.hi[0] - 0.076 * bond, 1] - last.pos[1]).min() > 0.31 * bond:
            continue
        panels.append(
            (
                p.lo - 0.34 * bond,
                p.hi + [0.08 * bond, 0.32 * bond],
                "Organomagnesium reagent. Check the coordination and bond convention separately.",
            )
        )
        omit.update(g.mark.idx for g in row)
        captions.append(
            (
                Caption(
                    text=text(row),
                    at=(np.array([last.left, last.base]) / dims).clip(0, 1).round(7).tolist(),
                    size=round(fs / factor, 4),
                    left=True,
                ),
                dict(annotation=True),
            )
        )

    # Two tall opposed brackets must have inward feet at BOTH ends.
    def check(leg, sign):
        for y in leg[1:]:
            if not any(
                v.kind == "rule"
                and abs((v.start[1] - v.end[1]) * dims[1]) < 0.04 * bond
                and abs(y - v.start[1] * dims[1]) < 0.12 * bond
                and min(abs(leg[0] - t[0] * dims[0]) for t in (v.start, v.end)) < 0.12 * bond
                and 0.2 * bond
                < ((v.start[0] + v.end[0]) * dims[0] - 2 * leg[0]) * sign
                < 0.93 * bond
                for v in vectors
            ):
                return False
        return True

    for left in vertical:
        if not check(left, 1):
            continue
        options = [
            r
            for r in vertical
            if 4 * bond < r[0] - left[0] < 18 * bond
            and abs(r[1] - left[1]) < 0.19 * bond
            and abs(r[2] - left[2]) < 0.19 * bond
            and check(r, -1)
        ]
        if not options:
            continue
        right = min(options, key=lambda r: r[0])
        lo = np.array([left[0], min(left[1], right[1])])
        hi = np.array([right[0], max(left[2], right[2])])

        def within(pos, lo=lo, hi=hi):
            return (pos > lo).all() and (pos < hi).all()

        selected = [p for p in parts if p.idx not in omit and within(p.mid)]
        # Multiple standalone metal placeholders plus an electron-flow mark.
        marks = [r[0].pos for r in rows if text(r) == "M" and within(r[0].pos)]
        if len(marks) >= 2:
            coloured = False
            for p in selected:
                if max(p.ext) < 0.9 * bond or p.density > 0.28:
                    continue
                x, y = p.coords().astype(int).T
                if (
                    np.mean(np.ptp(rgb[y, x], axis=1) > 32) > 0.35
                    and min(norm(p.mid - m) for m in marks) < 1.8 * bond
                ):
                    coloured = True
            if coloured:
                panels.append(
                    (
                        lo,
                        hi,
                        "Unspecified metal and electron-flow drawing in brackets. Check electronic state and metal identity.",
                    )
                )
                continue
        # Repeated wavy cuts with a continuation stub are open fragments,
        # distinct from a wavy stereobond at an ordinary stereocentre.
        cuts = []
        for p in selected:
            if not (
                0.18 * bond < p.ext[0] < 0.61 * bond
                and 0.8 * bond < p.ext[1] < 1.5 * bond
                and 0.19 < p.density < 0.48
            ):
                continue
            x, y = p.coords().T
            mids = np.array(
                [
                    x[(y >= a) & (y < a + p.ext[1] / 14)].mean()
                    for a in np.linspace(y.min(), y.max(), 14, endpoint=False)
                ]
            )
            slopes = np.diff(mids)
            slopes = slopes[abs(slopes) > 0.012 * bond]
            if np.count_nonzero(slopes[1:] * slopes[:-1] < 0) < 3:
                continue
            if any(
                0.1 * bond < q.mid[0] - p.mid[0] < 0.58 * bond
                and abs(q.mid[1] - p.mid[1]) < 0.18 * bond
                and 0.135 * bond < q.ext[0] < 0.41 * bond
                and q.ext[1] < 0.25 * bond
                for q in selected
            ):
                cuts.append(p)
        if len(cuts) > 1 and np.ptp([p.mid[0] for p in cuts]) > 3.1 * bond:
            panels.append(
                (
                    lo,
                    hi,
                    "Repeated wavy fragment cuts in a bracket. No complete molecular graph assumed.",
                )
            )
    return panels, captions
