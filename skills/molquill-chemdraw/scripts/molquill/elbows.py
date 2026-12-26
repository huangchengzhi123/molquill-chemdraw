"""Raster reaction arrows which turn a corner or share a bracket.

Require a single isolated, orthogonal system of long, straight shafts
with a compact, bilateral head at an endpoint. A molecular line, cross,
underline or open bracket is insufficient evidence of an arrow.
"""

import numpy as np

from .schema import Vector


def _runs(ids):
    if len(ids):
        yield from np.split(ids, np.flatnonzero(np.diff(ids) > 1) + 1)


def _shafts(mask, bond, axis, remainder):
    # Rows with substantial horizontal coverage. Transpose for vertical.
    minimum = 0.46 * bond
    counts = mask.sum(1)
    for band in _runs(np.flatnonzero(counts > minimum)):
        band = band[counts[band] >= 0.67 * counts[band].max()]
        if np.ptp(band) + 1 != len(band):
            continue
        if not 0.013 * bond <= len(band) <= 0.122 * bond:
            return
        for run in _runs(np.flatnonzero(mask[band].mean(0) >= 0.5)):
            if len(run) < minimum:
                continue
            if mask[band[0] : band[-1] + 1, run[0] : run[-1] + 1].mean() < 0.83:
                continue
            pad = 1
            remainder[
                max(0, band[0] - pad) : band[-1] + pad + 1,
                max(0, run[0] - pad) : run[-1] + pad + 1,
            ] = False
            yield (axis, band.mean() + 0.5, float(run[0]), float(run[-1] + 1), len(band))


def _join(shafts, bond):
    hits = [set() for s in shafts]
    junctions = []
    lines = []
    for i, (axis, center, lo, hi, width) in enumerate(shafts):
        for j, (a, c, left, right, _) in enumerate(shafts):
            if axis == a or not (
                left - width <= center <= right + width and lo - width <= c <= hi + width
            ):
                continue
            hits[i].add(j)
            if abs(lo - c) <= width:
                lo = c
            elif abs(hi - c) <= width:
                hi = c
            elif min(c - lo, hi - c) > 0.32 * bond:
                junctions.append(i)
        lines.append((axis, center, lo, hi, width))
    reached = {0}
    for _ in lines:
        reached.update(set().union(*(hits[j] for j in reached)))
    if len(reached) != len(lines):
        return [], []
    return lines, junctions


def _head(pts, axis, center, tip, sign, width, bond):
    along = (pts[:, axis] - tip) * sign
    across = pts[:, 1 - axis] - center
    near = (along > -0.076 * bond) & (along < 0.66 * bond) & (abs(across) < 0.275 * bond)
    if near.sum() < max(3, 0.006 * bond**2):
        return None
    a = along[near]
    w = across[near]
    if not (
        0.12 * bond < a.max() < 0.64 * bond
        and w.min() < -0.042 * bond
        and w.max() > 0.042 * bond
        and abs(w.min() + w.max()) < max(0.042 * bond, width * 0.86)
        and np.ptp(w) > 1.85 * width
        and np.mean(abs(w[a > a.max() * 0.6])) > 0.8 * width
    ):
        return None
    return near, a.max() + 0.5, (np.ptp(w) + 1) / 2


def elbows(p, bond, dims, factor):
    if min(p.ext) < 1.2 * bond or max(p.ext) < 2.8 * bond or p.density > 0.139:
        return []
    if p.area > 11 * bond**2:
        return []
    clean = p.mask.copy()
    shafts = [*_shafts(p.mask, bond, 0, clean), *_shafts(p.mask.T, bond, 1, clean.T)]
    if not 2 <= len(shafts) <= 10:
        return []
    lines, junctions = _join(shafts, bond)
    if not lines:
        return []
    pts = np.argwhere(clean)[:, ::-1] + 0.5
    used = np.zeros(len(pts), dtype=bool)
    arrows = 0
    result = []
    for axis, center, lo, hi, width in lines:
        a = np.array([lo, center])[:: 1 if axis == 0 else -1]
        b = np.array([hi, center])[:: 1 if axis == 0 else -1]
        if not 0.05 <= width / factor <= 9:
            return []
        style = dict(kind="rule", line_width=round(width / factor, 4))
        for left in (False, True):
            head = _head(pts, axis, center, lo if left else hi, 1 if left else -1, width, bond)
            if head is not None:
                mask, length, half = head
                if used[mask].any() or hi - lo < 1.08 * bond or style["kind"] != "rule":
                    return []
                if not 0.25 <= length / factor <= 50 or not 0.1 <= half / factor <= 25:
                    return []
                if left:
                    a, b = b, a
                arrows += 1
                used |= mask
                style.update(
                    kind="forward",
                    head_length=round(length / factor, 4),
                    head_halfwidth=round(half / factor, 4),
                )
        result.append(
            Vector(
                start=((a + p.lo) / dims).round(7).tolist(),
                end=((b + p.lo) / dims).round(7).tolist(),
                **style,
            )
        )
    # A fork that collects two reagents sometimes ends just before the
    # outgoing arrows. It must have three arms meeting a single trunk.
    collector = (
        len(lines) == 4
        and len(junctions) == 1
        and len({x[0] for i, x in enumerate(lines) if i != junctions[0]}) == 1
        and lines[junctions[0]][3] - lines[junctions[0]][2] > 2.3 * bond
    )
    if (not arrows and not collector) or (~used).sum() > max(6, 0.006 * bond**2):
        return []
    return result
