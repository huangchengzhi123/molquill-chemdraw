"""A long foreground bond crossing two aligned, deliberately separated strokes."""

from itertools import combinations

import numpy as np

from .ink import norm, perp, unit
from .skeleton import segments


def _behind(front, lines):
    center = front.mid
    options = []
    for e in lines:
        if not (
            0.25 < e.length < 0.94 and norm(e.mid - center) < 1.12 and abs(e.u @ front.u) < 0.85
        ):
            continue
        p, q = sorted((e.a, e.b), key=lambda pt: abs((pt - center) @ perp(front.u)))
        options.append((e, p, q))
    matches = []
    for (left, p, a), (right, q, d) in combinations(options, 2):
        if not (
            0.18 < norm(p - q) < 0.56
            and 0.83 < norm(a - d) < 1.69
            and abs(left.u @ right.u) > 0.981
        ):
            continue
        v = unit(d - a)
        if max(abs((z - a) @ perp(v)) for z in (p, q)) > 0.056:
            continue
        if (q - p) @ v < 0.17 or abs(v @ front.u) > 0.82:
            continue
        t, s = np.linalg.solve(np.stack([v, -front.u], axis=1), center - p)
        if not (0.16 * norm(p - q) < t < 0.84 * norm(p - q) and abs(s) < 0.36 * front.length):
            continue
        # Both cap vertices are disconnected, both distal vertices join
        # other strokes. Never splice a printed junction or two free dashes.
        other = [pt for z in lines if z is not left and z is not right for pt in (z.a, z.b)]
        if not other or any(min(norm(z - r) for r in other) < 0.14 for z in (p, q)):
            continue
        if any(min(norm(z - r) for r in other) > 0.205 for z in (a, d)):
            continue
        matches.append((left, right, a, d, p, q))
    return matches[0] if len(matches) == 1 else None


def find_overpasses(lines, bad, parts, bond, trace):
    from .ink import Stroke

    confirmed = []
    large = {e.ids[0] for e in lines if 1.31 < e.length < 1.65}
    for idx in sorted(set(bad) | large):
        group = [e for e in lines if idx in e.ids]
        if not 7 <= len(group) <= 180:
            continue
        p = parts[idx]
        candidates = [
            (xa / bond, xb / bond, [])
            for xa, xb in segments(p.mask, p.lo, bond)
            if 1.65 < norm(xa - xb) / bond < 2.25
        ]
        if not candidates:
            # A bevel where a wedge meets a long stroke can introduce
            # a short nearly collinear spur at one end of the foreground.
            for first in group:
                if first.length < 1.31:
                    continue
                for s in group:
                    if s.length > 0.52 or abs(s.u @ first.u) < 0.96:
                        continue
                    a, b = sorted([first.a, first.b], key=lambda t: -norm(t - s.mid))
                    x, y = sorted([s.a, s.b], key=lambda t: norm(t - b))
                    if (
                        norm(b - x) < 0.036
                        and 1.67 < norm(a - y) < 2.14
                        and norm(a - y) > first.length + s.length - 0.025
                    ):
                        candidates.append((a, y, [s, first]))
        for xa, xb, replace in candidates:
            e = Stroke((idx,), xa, xb, "#000000", 0.05, 0.05)
            if any(
                min(norm(q - pt) for edge in group for q in (edge.a, edge.b)) > 0.239
                for pt in (e.a, e.b)
            ):
                continue
            pair = _behind(e, group)
            if pair is None:
                continue
            left, right, a, d, cap1, cap2 = pair
            lines[:] = [
                x
                for x in lines
                if x is not left and x is not right and all(x is not z for z in replace)
            ]
            lines.extend([e, Stroke((idx,), a, d, e.color, 0.05, 0.05)])
            confirmed.append((idx, e.a, e.b, a, d))
            trace.setdefault("overpasses", []).append(
                dict(
                    component=idx,
                    front=np.array([e.a, e.b]).round(4).tolist(),
                    back=np.array([a, d]).round(4).tolist(),
                    gap=np.array([cap1, cap2]).round(4).tolist(),
                )
            )
            if idx in bad:
                bad.remove(idx)
            break
    return confirmed


def validate(nodes, links, details, confirmed):
    """Resolve length warnings only at a measured gap and its foreground."""
    for index, p, q, x, y in confirmed:

        def agrees(e, u, v):
            return min(max(norm(e.a - u), norm(e.b - v)), max(norm(e.a - v), norm(e.b - u))) < 0.173

        found = []
        for a, b, e in links:
            info = details[e.ids[0]]
            if index not in info["components"]:
                continue
            front = agrees(e, p, q)
            if front or agrees(e, x, y):
                if e.kind != "plain" or e.double or front and info.get("coverage", 0) < 0.86:
                    raise ValueError("Unexpected bond profile at a projected crossing.")
                found.extend((a, b))
                info.pop("review", None)
                info["recovered"] = (
                    "continuous foreground"
                    if front
                    else "two collinear segments separated by a crossing"
                )
            elif (
                e.kind == "wedge"
                and 1.22 < e.length < 1.46
                and info.get("coverage", 0) > 0.92
                and min(norm(nodes[b].xy - z) for z in (p, q)) < 0.18
                and info.get("review") == "unusual intervertex distance"
            ):
                info.pop("review")
                info["recovered"] = "flared bond ending at a foreground corner"
        if len(set(found)) != 4:
            raise ValueError(
                "Overlapping strokes could not be resolved into two independent bonds."
            )
