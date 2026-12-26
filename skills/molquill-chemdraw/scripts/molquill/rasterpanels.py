"""Keep metal reagents and unsupported, bracketed electron-flow models
as editable drawing annotations. Do not infer a metal or valence model."""

import numpy as np

from .glyphs import words
from .ink import norm, perp, unit
from .rasterink import colour
from .schema import Caption, Vector
from .skeleton import segments


def _paint(p, bond, dims, factor, rgb, kind="rule"):
    points = p.coords()
    x, y = points.astype(int).T
    fill = colour(rgb[y, x])
    size = np.max(p.ext)
    if size < 0.065 * bond:
        return

    def line(a, b, width, style="rule", **args):
        return Vector(
            start=(a / dims).clip(0, 1).round(7).tolist(),
            end=(b / dims).clip(0, 1).round(7).tolist(),
            kind=style,
            color=fill,
            line_width=float(np.clip(width / factor, 0.09, 3.0)),
            **args,
        )

    if kind == "correlation" or fill != "#000000" or size < 0.49 * bond:
        direction = np.linalg.svd(points - p.mid, full_matrices=False)[2][0]
        d = points @ direction
        if np.ptp(d) < 0.055 * bond:
            return
        a, c = points[np.argmin(d)], points[np.argmax(d)]
        s = (d - d.min()) / np.ptp(d)
        if (s < 0.26).sum() > (s > 0.74).sum():
            a, c, s = c, a, 1 - s
        length = norm(c - a)
        width = float(p.area / length)
        if size > 0.50 * bond:
            mid = points[(s > 0.34) & (s < 0.66)]
            if len(mid) > 2:
                h = float(np.median((mid - a) @ perp(unit(c - a))))
                angle = float(np.degrees(4 * np.arctan2(2 * h, length)))
                if 28 < abs(angle) < 198:
                    yield line(
                        a,
                        c,
                        0.057 * bond,
                        kind if kind == "correlation" else "curved_arrow",
                        sweep=round(angle, 3),
                        head_length=round(min(length * 0.32, 0.37 * bond) / factor, 4),
                        head_halfwidth=round(0.113 * bond / factor, 4),
                    )
                    return
        yield line(a, c, min(width, 0.11 * bond))
        return
    if max(p.ext) < 0.62 * bond and min(p.ext) > 0.50 * bond and 0.19 < p.density < 0.49:
        a, c = p.mid - [p.ext[0] / 2, 0], p.mid + [p.ext[0] / 2, 0]
        for angle in (180, -180):
            yield line(a, c, 0.05 * bond, "arc", sweep=angle)
        return
    for a, c in segments(p.mask, p.lo, bond):
        if norm(a - c) < 0.19 * bond:
            continue
        yield line(a, c, 0.073 * bond)


def separate(parts, chars, tokens, rgb, fs, bond, factor, vectors, omit, trace):
    dims = np.array(rgb.shape[1::-1])
    letters = {g.mark.idx for g in chars}
    panels = []
    captions = []
    data = words(chars, fs, gap=0.15)

    def word(row):
        return "".join(h.char for h in row)

    for row in data:
        s = word(row)
        if s == "n" and len(row) == 1:
            x, y = row[0].pos
            second = [
                z
                for z in data
                if word(z) == "O"
                and 0.78 * fs < z[0].pos[0] - x < 1.25 * fs
                and abs(z[0].pos[1] - y) < 0.25 * fs
            ]
            last = [
                z
                for z in data
                if word(z) == "e"
                and 1.62 * fs < z[0].pos[0] - x < 2.24 * fs
                and abs(z[0].pos[1] - y) < 0.16 * fs
            ]
            if second and last:
                for p in parts:
                    dx, dy = p.mid - [x, y]
                    if not (
                        1.3 * bond < max(p.ext) < 4.5 * bond
                        and p.density < 0.23
                        and 0 < dx < 2.7 * bond
                        and 0 < dy < 1.77 * bond
                    ):
                        continue
                    i, j = p.coords().astype(int).T
                    if np.mean(np.ptp(rgb[j, i], axis=1) > 68) > 0.85:
                        vectors.extend(_paint(p, bond, dims, factor, rgb, "correlation"))
                        omit.add(p.idx)
                        trace.setdefault("correlation_marks", []).append(p.idx)
        if s == "NOE":
            p0 = row[0].pos
            near = [
                p
                for p in parts
                if 1.10 * bond < p.ext[1] < 2.16 * bond
                and 0.28 * bond < p.ext[0] < 0.90 * bond
                and 0.30 * bond < p0[0] - p.mid[0] < 0.93 * bond
                and abs(p0[1] - p.mid[1]) < 0.23 * bond
            ]
            if len(near) == 1:
                p = near[0]
                x, y = p.coords().astype(int).T
                if np.mean(np.ptp(rgb[y, x], axis=1) > 72) > 0.78:
                    vectors.extend(_paint(p, bond, dims, factor, rgb, "correlation"))
                    omit.add(p.idx)
                    trace.setdefault("correlation_marks", []).append(p.idx)
        # Confusable upper/lower case stems. Demand the complete
        # parenthesized ligand spelling, a subscript and a bonded stub.
        if s.replace("I", "i").replace("l", "i") != "Ti(OiPr)3":
            continue
        at = row[0].pos
        if row[-1].pos[1] - at[1] < 0.13 * fs:
            continue
        target = [
            p
            for p in parts
            if 0.21 * fs < at[0] - p.hi[0] < 0.79 * fs
            and p.lo[1] < at[1] < p.hi[1]
            and min(p.ext) > 1.19 * bond
            and max(p.ext) < 5.2 * bond
        ]
        if len(target) != 1:
            continue
        mol = target[0]
        if not np.any(
            abs(mol.coords()[mol.coords()[:, 0] > mol.hi[0] - 0.073 * bond, 1] - at[1])
            < 0.18 * bond
        ):
            continue
        low = mol.lo - 0.30 * bond
        high = mol.hi + [0.16 * bond, 0.08 * bond]
        panels.append((low, high, "Organotitanium reagent. No assumed metal bonding."))
        omit.update(g.mark.idx for g in row)
        captions.append(
            (
                Caption(
                    text="Ti(O~{i}Pr)_{3}",
                    at=(np.array([row[0].left, row[0].pos[1] + 0.34 * fs]) / dims)
                    .round(7)
                    .tolist(),
                    size=round(fs / factor, 4),
                    left=True,
                    markup=True,
                ),
                {"annotation": True},
            )
        )
    vertical = [
        (v.start[0] * dims[0], *sorted([v.start[1] * dims[1], v.end[1] * dims[1]]))
        for v in vectors
        if v.kind == "rule"
        and abs(v.start[0] - v.end[0]) * dims[0] < 0.06 * bond
        and abs(v.start[1] - v.end[1]) * dims[1] > 4.2 * bond
    ]
    from .bracketink import panel_signals

    extra, names = panel_signals(parts, data, vectors, vertical, rgb, fs, bond, factor, omit, trace)
    panels.extend(extra)
    captions.extend(names)
    for hal in tokens:
        if hal.label != "Cl":
            continue
        pt = hal.centres[0] * bond
        pair = [
            (west, east)
            for west in vertical
            for east in vertical
            if west[0] < pt[0] < east[0]
            and abs(west[1] - east[1]) < 0.21 * bond
            and abs(west[2] - east[2]) < 0.21 * bond
            and west[1] < pt[1] < west[2]
            and west[2] - pt[1] < 2.6 * bond
        ]
        if len(pair) != 1:
            continue
        left, right = pair[0]
        nearby = [
            m for m in tokens if m.label == "O" and norm(m.centres[0] * bond - pt) < 2.2 * bond
        ]
        if len(nearby) < 2:
            continue
        # Require several curved, saturated arrows around the chlorine.
        # A chloro group or black-and-white bracket on its own is insufficient.
        signals = []
        for p in parts:
            if not (
                0.49 * bond < max(p.ext) < 2.7 * bond
                and p.density < 0.32
                and norm(p.mid - pt) < 2.76 * bond
            ):
                continue
            x, y = p.coords().astype(int).T
            if np.mean(np.ptp(rgb[y, x], axis=1) > 76) > 0.52:
                signals.append(p)
        if len(signals) < 2:
            continue
        body = [
            p
            for p in parts
            if 2.6 * bond < p.ext[1] < 9.2 * bond
            and 1.76 * bond < p.ext[0] < 7.2 * bond
            and abs(p.mid[0] - pt[0]) < 1.84 * bond
            and p.hi[1] < pt[1] + 0.32 * bond
            and pt[1] - p.hi[1] < 1.3 * bond
        ]
        if len(body) != 1:
            continue
        p = body[0]
        low = np.array([max(left[0] + 0.12 * bond, p.lo[0] - 0.97 * bond), left[1]])
        high = np.array(
            [min(right[0] - 0.12 * bond, p.hi[0] + 1.42 * bond), left[2] + 0.018 * bond]
        )
        panels.append(
            (
                low,
                high,
                "Bracketed chlorine/oxygen electron-flow drawing. No presumed hypervalent graph.",
            )
        )
        omit.update(hal.ids)
        captions.append(
            (
                Caption(
                    text="Cl",
                    at=(np.array([hal.chars[0].left, hal.chars[0].pos[1] + 0.34 * fs]) / dims)
                    .round(7)
                    .tolist(),
                    size=round(fs / factor, 4),
                    left=True,
                ),
                {"annotation": True},
            )
        )
    for lo, hi, reason in panels:
        consumed = letters | omit
        # Descending panels can include the dot of an i/j in the line
        # immediately below. Keep it with the stem in ordinary text.
        stems = [p for p in parts if 0.36 * fs < p.ext[1] < 0.68 * fs and p.ext[0] < 0.235 * fs]

        def dot(p, stems=stems, hi=hi):
            return max(p.ext) < 0.19 * fs and any(
                abs(q.mid[0] - p.mid[0]) < 0.075 * fs
                and 0 <= q.lo[1] - p.hi[1] < 0.21 * fs
                and q.mid[1] > hi[1]
                for q in stems
            )

        selected = [
            p
            for p in parts
            if p.idx not in consumed
            and not dot(p)
            and np.all(p.mid > lo)
            and np.all(p.mid < hi)
            and max(p.ext) < max(hi - lo) + 0.1 * bond
        ]
        ids = {p.idx for p in selected}
        if not ids:
            continue
        for p in selected:
            vectors.extend(_paint(p, bond, dims, factor, rgb))
        omit.update(ids)
        trace.setdefault("annotation_only", []).append(
            {
                "box": (np.r_[lo, hi] / np.tile(dims, 2)).clip(0, 1).round(7).tolist(),
                "components": sorted(ids),
                "reason": reason,
            }
        )
        trace["warnings"].append(
            reason + " Approximate editable strokes only. Review the original panel."
        )
    return captions
