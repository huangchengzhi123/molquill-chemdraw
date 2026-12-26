"""Rectilinear reaction arrows touching one another or a panel border."""

import numpy as np

from .elbows import _join, _runs
from .schema import Vector


def _bands(mask, bond, axis, clean):
    groups = []
    for row in np.flatnonzero(mask.sum(1) > 0.71 * bond):
        for run in _runs(np.flatnonzero(mask[row])):
            if len(run) < 0.707 * bond:
                continue
            lo, hi = float(run[0]), float(run[-1] + 1)
            last = next(
                (
                    t
                    for t in groups
                    if row == t[-1][0] + 1
                    and min(hi, t[-1][2]) - max(lo, t[-1][1])
                    > 0.7 * max(hi - lo, t[-1][2] - t[-1][1])
                ),
                None,
            )
            if last is None:
                last = []
                groups.append(last)
            last.append((row, lo, hi))
            if len(groups) > 36:
                return []
    result = []
    for group in groups:
        if len(group) < 0.014 * bond or len(group) > 0.137 * bond:
            continue
        coord, lo, hi = np.asarray(group).T
        mid = (coord[0] + coord[-1] + 1) / 2
        width = len(coord)
        if max(np.ptp(lo), np.ptp(hi)) > 0.32 * bond:
            core = (np.abs(lo - np.median(lo)) < 0.117 * bond) & (
                np.abs(hi - np.median(hi)) < 0.117 * bond
            )
            if core.mean() < 0.60 or core.sum() < 3:
                continue
            lo = lo[core]
            hi = hi[core]
        result.append((axis, mid, float(np.median(lo)), float(np.median(hi)), width))
        for row, left, right in group:
            clean[max(0, row - 1) : row + 2, int(left) : int(right)] = False
    return [
        s
        for s in result
        if not any(
            t[4] > s[4]
            and abs(t[1] - s[1]) < t[4] * 0.6 + 1.15
            and t[2] < s[2] + 0.07 * bond
            and t[3] > s[3] - 0.07 * bond
            for t in result
        )
    ]


def _arrow(pts, axis, offset, tip, sign, w, bond):
    x = (pts[:, axis] - tip) * sign
    y = pts[:, 1 - axis] - offset
    nearby = (-0.13 * bond < x) & (x < 1.14 * bond) & (abs(y) < 0.352 * bond)
    if nearby.sum() < 0.025 * bond**2:
        return None
    a = x[nearby]
    b = y[nearby]
    length = a.max() + 0.5
    if not (
        0.32 * bond < length < 1.12 * bond
        and min(b.max(), -b.min()) > max(0.075 * bond, w * 0.97)
        and abs(b.min() + b.max()) < 0.052 * bond
        and 1.38 < length / np.ptp(b) < 2.6
    ):
        return None
    for side in (b > 0, b < 0):
        if not side.any() or not (0.21 * bond < np.ptp(a[side]) < 1.11 * bond):
            return None
        if np.max(a[side]) < 0.91 * length:
            return None
        if np.mean(a[side]) < 0.42 * length or abs(b[side][np.argmin(a[side])]) > 0.18 * bond:
            return None
        if np.mean(abs(b[side][a[side] > 0.71 * length])) < 0.44 * np.max(abs(b)):
            return None
    return nearby, length, (np.ptp(b) + 1) / 2


def routes(p, bond, dims, factor):
    if (
        max(p.ext) < 1.42 * bond
        or p.density > 0.43
        or p.area > 28 * bond * bond
        or min(p.ext) < 0.32 * bond
    ):
        return []
    clean = p.mask.copy()
    strokes = _bands(p.mask, bond, 0, clean) + _bands(p.mask.T, bond, 1, clean.T)
    if not 1 <= len(strokes) <= 18:
        return []
    items, _ = _join(strokes, bond)
    if not items:
        if min(p.ext) > 18 * bond:
            from .elbows import _shafts

            clean = p.mask.copy()
            aux = [*_shafts(p.mask, bond, 0, clean), *_shafts(p.mask.T, bond, 1, clean.T)]
            if 2 <= len(aux) <= 8:
                items, _ = _join(aux, bond)
        if not items:
            return []
    pts = np.argwhere(clean)[:, ::-1] + 0.5
    if len(pts) > 1.46 * bond * bond:
        return []
    used = np.zeros(len(pts), bool)
    result = []
    for axis, mid, lo, hi, w in items:
        a = np.array([lo, mid])[:: 1 if not axis else -1]
        b = np.array([hi, mid])[:: 1 if not axis else -1]
        opts = dict(kind="rule", line_width=round(w / factor, 5))
        if not 0.05 <= w / factor <= 9:
            return []
        for tip, direction in [(lo, 1), (hi, -1)]:
            head = _arrow(pts, axis, mid, tip, direction, w, bond)
            if head is None:
                continue
            hit, length, half = head
            if (
                used[hit].any()
                or opts["kind"] != "rule"
                or hi - lo < 1.02 * bond
                or length > 0.72 * (hi - lo)
            ):
                return []
            if not (0.25 <= length / factor <= 50 and 0.1 <= half / factor <= 25):
                return []
            used |= hit
            if direction == 1:
                a, b = b, a
            opts.update(
                kind="forward",
                head_length=round(length / factor, 5),
                head_halfwidth=round(half / factor, 5),
            )
        result.append(
            Vector(
                start=((a + p.lo) / dims).clip(0, 1).round(7).tolist(),
                end=((b + p.lo) / dims).clip(0, 1).round(7).tolist(),
                **opts,
            )
        )
    if (~used).sum() > max(9, 0.011 * bond * bond):
        return []
    if not used.any() and not (
        min(p.ext) > 18 * bond and len(items) >= 2 and all(k[3] - k[2] > 10 * bond for k in items)
    ):
        return []
    return result
