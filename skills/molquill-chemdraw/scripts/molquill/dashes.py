"""Independent evidence from separate bars of a hashed wedge."""

import numpy as np

from .ink import norm, perp, unit
from .inkgraph import Node


def _measure(p, bond, axis):
    pts = p.coords() / bond
    width = np.ptp(pts @ perp(axis)) + 1 / bond
    along = np.ptp(pts @ axis) + 1 / bond
    return float(width), float(along)


def _sequence(hits, origin, target, bond, *, terminal):
    delta = target - origin
    d = norm(delta)
    axis = unit(delta)
    entries = []
    for p in hits:
        offset = p.mid / bond - origin
        x, y = offset @ axis, offset @ perp(axis)
        if not 0.047 < x < d + (0.086 if terminal else -0.11) or abs(y) > 0.105:
            continue
        width, length = _measure(p, bond, axis)
        if (
            length > 0.156
            or not 0.026 < width < 0.369
            or width < length * (0.33 if terminal and x < 0.26 else 0.64)
        ):
            continue
        entries.append((x, y, width, length, p.idx))
    if not 2 <= len(entries) <= 11 or terminal and len(entries) < 4:
        return None
    entries.sort()
    x, y, width, length, num = np.array(entries).T
    gaps = np.diff(x)
    if x[0] > 0.34 or not 0.068 < np.mean(gaps) < 0.37 or np.std(gaps) > 0.255 * np.mean(gaps):
        return None
    if terminal and (
        x[-1] < 0.78
        or width[-1] < width[0] + 0.043
        and not (0.143 < min(width) < 0.285 and np.ptp(width) < 0.032)
    ):
        return None
    if not terminal and not 0.307 < d - x[-1] < 0.63 and not 0.36 < x[-1] < d - 0.12:
        return None
    # Require consistent centreline and measured lengths, especially
    # when only two broad marks survive next to a printed heteroatom.
    if len(x) == 2 and (
        abs(width[1] - width[0]) < 0.041
        or abs(y[0] - y[1]) > 0.06
        or np.max(abs(y)) > 0.078
        or max(width) < 0.16
        or x[-1] < 0.349
    ):
        return None
    if len(x) > 2 and np.max(abs(y - np.polyval(np.polyfit(x, y, 1), x))) > 0.035:
        return None
    uniform = len(width) >= 3 and 0.143 < min(width) < 0.285 and np.ptp(width) < 0.032
    if np.std(length) > (0.046 if terminal and len(x) >= 5 else 0.04) or (
        not uniform and (width.max() - width.min()) < 0.034
    ):
        return None
    slope = np.polyfit(x, width, 1)[0]
    if (
        not uniform
        and abs(slope) < 0.064
        or np.max(abs(width - np.polyval(np.polyfit(x, width, 1), x))) > 0.063
    ):
        return None
    return {
        "bars": int(len(x)),
        "components": num.astype(int).tolist(),
        "pitch": round(float(np.mean(gaps)), 4),
        "reverse": bool(slope < 0),
        "uniform": bool(uniform),
        "bar_widths": width.round(4).tolist(),
        "along": x.round(4).tolist(),
        "axis": unit(
            np.average(np.array([p.mid / bond - origin for p in hits if p.idx in num]), axis=0)
        ),
    }


def hatch_evidence(nodes, small, bond):
    """Measure a hatch even where one cap interferes with a nearby stroke."""
    pool = [p for p in small if 0.028 * bond <= max(p.ext) < 0.325 * bond]
    result = {}
    if len(pool) < 2:
        return result
    mids = np.array([p.mid for p in pool]) / bond
    known = np.array([n.xy for n in nodes])
    for i, n in enumerate(nodes[:]):
        if n.glyph is not None:
            continue
        rel = mids - n.xy
        ds = np.linalg.norm(rel, axis=1)
        near = np.flatnonzero((ds > 0.046) & (ds < 1.13))
        if len(near) < 2:
            continue
        hits = [pool[j] for j in near]
        distances = np.linalg.norm(known - n.xy, axis=1)
        for j in np.flatnonzero((distances > 0.755) & (distances < 1.305)):
            j = int(j)
            if nodes[j].glyph is None and j < i:
                continue
            if z := _sequence(hits, n.xy, nodes[j].xy, bond, terminal=False):
                if distances[j] > 1.247 and (
                    not z["uniform"] or z["bars"] < 4 or z["along"][-1] < 0.86
                ):
                    continue
                if j < i:
                    z["reverse"] = not z["reverse"]
                z.pop("axis")
                result[tuple(sorted((i, j)))] = z
        # A dashed methyl may end in blank space. Extrapolate only when
        # there are four or more collinear components growing wider.
        for end in near[(ds[near] > 0.775) & (ds[near] < 1.082)]:
            axis = unit(rel[end])
            if any(norm(p.xy - (n.xy + axis)) < 0.36 for p in nodes):
                continue
            z = _sequence(hits, n.xy, n.xy + axis, bond, terminal=True)
            if not z:
                continue
            direction = z.pop("axis")
            k = len(nodes)
            nodes.append(Node(n.xy + direction))
            result[i, k] = z
    return result
