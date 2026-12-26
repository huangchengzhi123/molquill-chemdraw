"""Centrelines from isolated printed marks. All coordinates are pixel centres."""

from functools import lru_cache

import numpy as np

from .ink import norm, perp, unit


@lru_cache(maxsize=1)
def _lookup():
    # Zhang & Suen (1984) parallel thinning, in two alternating phases.
    b = (np.arange(256)[:, None] >> np.arange(8)) & 1
    steps = (np.diff(np.column_stack((b, b[:, 0])), axis=1) == 1).sum(axis=1)
    mask = (steps == 1) & (b.sum(1) >= 2) & (b.sum(1) <= 6)
    n, e, s, w = b[:, ::2].T
    return [
        (1 - (mask & (n * e * s == 0) & (e * s * w == 0))).astype("uint8"),
        (1 - (mask & (n * e * w == 0) & (n * s * w == 0))).astype("uint8"),
    ]


@lru_cache(maxsize=1)
def _diagonal_lookup():
    """Guo–Hall two-subiteration thinning preserves even-width diagonal rays."""
    n, ne, e, se, s, sw, w, nw = ((np.arange(256)[:, None] >> np.arange(8)) & 1).T
    c = ((1 - n) & (ne | e)) + ((1 - e) & (se | s)) + ((1 - s) & (sw | w)) + ((1 - w) & (nw | n))
    pairs = np.minimum(
        (nw | n) + (ne | e) + (se | s) + (sw | w), (n | ne) + (e | se) + (s | sw) + (w | nw)
    )
    centre = (c == 1) & (pairs >= 2) & (pairs <= 3)
    return [
        (1 - (centre & (stop == 0))).astype("uint8")
        for stop in ((s | sw | (1 - nw)) & w, (n | ne | (1 - se)) & e)
    ]


def thin(component):
    import cv2

    kernel = np.array([[128, 1, 2], [64, 0, 4], [32, 16, 8]], dtype=np.float32)
    mask = np.pad(component.astype("uint8"), 1)
    # A two-pixel diagonal can be erased from the free end one pixel at
    # a time in the first algorithm. Restart on the original ink with
    # Guo–Hall if a ray is disappearing, or convergence is unusually slow.
    for pass_no, lookups in enumerate((_lookup(), _diagonal_lookup())):
        if pass_no:
            mask = np.pad(component.astype("uint8"), 1)
        slow = 0
        for iteration in range(64):
            old = mask.copy()
            for lut in lookups:
                mask &= cv2.LUT(cv2.filter2D(mask, -1, kernel, borderType=cv2.BORDER_CONSTANT), lut)
            changes = cv2.countNonZero(mask ^ old)
            if not changes:
                return mask[1:-1, 1:-1]
            if not pass_no and iteration >= 5:
                slow = slow + 1 if changes <= 8 else 0
                if slow >= 4:
                    break
    raise ValueError("A filled region does not resemble chemical strokes. Review the crop.")


def chains(mask):
    # Use 8-connectivity but do not count both a diagonal and the two
    # shorter links around an orthogonal elbow.
    y, x = np.nonzero(mask)
    if len(x) > 90000:
        raise ValueError("Too many skeleton pixels. Use a smaller scheme.")
    xy = set(zip(x.tolist(), y.tolist(), strict=True))
    links = {}
    for a, b in xy:
        n = [(a + i, b + j) for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1)) if (a + i, b + j) in xy]
        n.extend(
            (a + i, b + j)
            for i, j in ((1, 1), (1, -1), (-1, 1), (-1, -1))
            if (a + i, b + j) in xy and (a + i, b) not in xy and (a, b + j) not in xy
        )
        if n:
            links[a, b] = n
    visited = set()
    for p in sorted(links, key=lambda p: (len(links[p]) == 2, p)):
        for q in links[p]:
            if (p, q) in visited:
                continue
            row = [p]
            a, b = p, q
            while (a, b) not in visited:
                row.append(b)
                visited.add((a, b))
                visited.add((b, a))
                if len(links[b]) != 2:
                    break
                a, b = b, next(r for r in links[b] if r != a)
            if len(row) > 2:
                yield np.array(row, dtype=np.float32) + 0.5


def segments(mask, offset, bond):
    import cv2

    for chain in chains(thin(mask)):
        nodes = cv2.approxPolyDP(chain, bond * 0.061, False).reshape(-1, 2).astype(float)
        if len(nodes) >= 5 and 0.41 * bond < norm(chain[-1] - chain[0]) < 1.25 * bond:
            direction = unit(chain[-1] - chain[0])
            if np.max(abs((chain - chain[0]) @ perp(direction))) < 0.165 * bond:
                # Do not split a wavy bond into several fictitious carbons.
                # Its transverse profile will be classified later.
                nodes = nodes[[0, -1]]
        if len(nodes) > 2:
            for j in reversed(range(1, len(nodes) - 1)):
                a, c, d = nodes[j - 1 : j + 2]
                if (
                    norm(d - a) < 1.20 * bond
                    and min(norm(d - c), norm(c - a)) < 0.57 * bond
                    and unit(d - c) @ unit(c - a) > 0.844
                ):
                    nodes = np.delete(nodes, j, 0)
        if len(nodes) < 2:
            continue
        for a, b in zip(nodes, nodes[1:], strict=False):
            if norm(b - a) < 0.225 * bond:
                continue
            yield (a + offset, b + offset)
