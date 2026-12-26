"""Refine carbon positions against the interior of actual printed strokes."""

import numpy as np

from .ink import norm, perp, unit


def _line(gray, bond, a, b, edge):
    """Fit a straight line to the central stroke, ignoring junction blobs."""
    import cv2

    if edge.kind in ("hash", "bars", "wavy") or not 0.78 < edge.length < 1.22:
        return None
    single = edge.double != "center"
    u = unit(b.xy - a.xy)
    v = perp(u)
    t = np.linspace(0.20 if not a.spelling else 0.43, 0.80 if not b.spelling else 0.57, 25)
    if np.ptp(t) < 0.25:
        return None
    hw = 0.102 if edge.double and single else 0.182 if single else 0.228
    offsets = np.linspace(-hw, hw, 55)
    xy = a.xy + t[:, None, None] * (b.xy - a.xy) + offsets[None, :, None] * v
    z = xy.astype(np.float32) * bond - 0.5
    sample = cv2.remap(gray, z[:, :, 0], z[:, :, 1], cv2.INTER_LINEAR).astype(float) / 255
    mass = sample.sum(1)
    centres = (sample @ offsets) / np.maximum(mass, 0.01)
    core = (mass > 0.55 * np.median(mass)) & (mass < 1.55 * np.median(mass)) & (mass > 1.0)
    if core.sum() < 14:
        return None
    fit = np.polyfit(t[core], centres[core], 1)
    good = core & (abs(np.polyval(fit, t) - centres) < 0.018)
    if good.sum() < 13 or np.ptp(t[good]) < 0.208:
        return None
    slope, delta = np.polyfit(t[good], centres[good], 1)
    if max(abs(delta), abs(delta + slope)) > 0.126:
        return None
    return a.xy + delta * v, b.xy + (delta + slope) * v


def skewed_doubles(sk, observations, gray, bond):
    """Look again where an oblique sampling path blurred both ridges.

    Require two uninterrupted parallel centres separated by whitespace.
    Thinning and stroke fitting alone never justify a double bond.
    """
    import cv2

    for (i, j, e), info in zip(sk.links, observations, strict=True):
        if e.kind != "plain" or e.double or not 0.89 < e.length < 1.125:
            continue
        a, b = sk.nodes[i], sk.nodes[j]
        if a.spelling or b.spelling or (info.get("ridges") and min(len(a.edges), len(b.edges)) < 2):
            continue
        u = unit(b.xy - a.xy)
        v = perp(u)
        t = np.linspace(-0.292, 0.292, 31)
        x = np.arange(-34, 35) * 0.01
        slopes = np.arange(-0.20, 0.202, 0.01)
        origin = 0.5 * (a.xy + b.xy)
        pts = (
            origin
            + t[:, None, None, None] * u
            + (x[None, None, :, None] + t[:, None, None, None] * slopes[None, :, None, None]) * v
        )
        coords = (pts.reshape(-1, len(x), 2) * bond - 0.5).astype("float32")
        ink = cv2.remap(gray, coords[:, :, 0], coords[:, :, 1], cv2.INTER_LINEAR).reshape(
            len(t), len(slopes), len(x)
        )
        profiles = np.mean(ink > 136, axis=0)
        votes = []
        for p in profiles:
            central = int(np.argmax(p[24:45])) + 24
            if p[central] < 0.91 or abs(x[central]) > 0.085:
                continue
            for sign in (-1, 1):
                candidates = np.flatnonzero(
                    ((x - x[central]) * sign > 0.128) & ((x - x[central]) * sign < 0.246)
                )
                side = candidates[np.argmax(p[candidates])]
                if p[side] < 0.89 or p[(side + central) // 2] > 0.074 or abs(x[side]) < 0.108:
                    continue
                votes.append(sign)
        if len(votes) >= 3 and len(set(votes)) == 1:
            e.double = "left" if votes[0] > 0 else "right"
            info.update(candidate="double-" + e.double, parallel_profiles=len(votes))
            sk.notes.append(f"Check parallel strokes at {i}–{j} after angle refinement.")


def detached_doubles(sk, observations, parts, gray, bond):
    """Locate an isolated inset after a midpoint fit through two ink bands.

    For unlettered images, require that both strokes are straight, parallel
    and continuously separated. A nearby underline is not a second bond.
    """
    import cv2

    for (i, j, e), obs in zip(sk.links, observations, strict=True):
        a, b = sk.nodes[i], sk.nodes[j]
        if e.kind != "plain" or e.double or min(len(a.edges), len(b.edges)) < 2:
            continue
        u = unit(b.xy - a.xy)
        mid = (a.xy + b.xy) / 2
        votes = []
        for p in parts:
            if not 0.37 * bond < max(p.ext) < 1.01 * bond or norm(p.mid / bond - mid) > 0.29:
                continue
            xy = p.coords() / bond
            local = xy - mid
            along, across = local @ u, local @ perp(u)
            offset = across.mean()
            if (
                not 0.53 < np.ptp(along) < 0.92
                or np.ptp(across) > 0.12
                or abs(along.mean()) > 0.13
                or not 0.04 < abs(offset) < 0.25
            ):
                continue
            axis = np.linalg.svd(xy - xy.mean(0), full_matrices=False)[2][0]
            if abs(axis @ u) < 0.992 or np.ptp(local @ perp(axis)) > 0.083:
                continue
            axis *= np.sign(axis @ u)
            side = perp(axis) * np.sign(offset)
            t = np.linspace(-0.26, 0.26, 25)
            x = np.arange(-8, 31) * 0.01
            z = (
                (xy.mean(0) + t[:, None, None] * axis - x[None, :, None] * side) * bond - 0.5
            ).astype("float32")
            profiles = cv2.remap(gray, z[:, :, 0], z[:, :, 1], cv2.INTER_LINEAR)
            solid = np.mean(profiles > 124, axis=0)
            second = int(np.argmax(solid[20:34])) + 20
            if solid[8] < 0.90 or solid[second] < 0.90 or solid[(8 + second) // 2] > 0.06:
                continue
            votes.append((p.idx, "left" if offset > 0 else "right"))
        if len(votes) > 1:
            raise ValueError("Several parallel insets. Check for a triple bond.")
        if votes:
            idx, e.double = votes[0]
            obs.update(candidate="double-" + e.double, inset_component=idx)
            sk.notes.append(f"Check independent parallel inset at vertices {i}–{j}.")


def fit(sk, gray, bond):
    """Small, bounded adjustments only. Never change topology or stereo marks."""
    pts = np.array([n.xy for n in sk.nodes])
    system = [(0.10 * np.eye(2), 0.10 * np.eye(2) @ p) for p in pts]
    for i, j, e in sk.links:
        line = _line(gray, bond, sk.nodes[i], sk.nodes[j], e)
        if not line:
            continue
        a, b = line
        v = perp(unit(b - a))
        A = np.outer(v, v)
        for k in (i, j):
            h, u = system[k]
            system[k] = (h + A, u + A @ a)
    fitted = pts.copy()
    for i, (h, u) in enumerate(system):
        if sk.nodes[i].spelling:
            continue
        p = np.linalg.solve(h, u)
        if norm(p - pts[i]) <= 0.104:
            fitted[i] = p
    for i, n in enumerate(sk.nodes):
        if len(n.edges) != 1 or n.spelling:
            continue
        j, e = n.edges[0]
        if not 0.886 < norm(fitted[i] - fitted[j]) < 1.089:
            continue
        new = fitted[j] + unit(fitted[i] - fitted[j])
        if norm(new - pts[i]) < 0.091:
            fitted[i] = new
    # An adjustment may never reverse the angular order of bonds.
    from itertools import combinations

    for i, n in enumerate(sk.nodes):
        for (j, _), (k, _) in combinations(n.edges, 2):
            signs = [(p[j] - p[i]) @ perp(p[k] - p[i]) for p in (pts, fitted)]
            if signs[0] * signs[1] <= 0:
                return
    for n, p in zip(sk.nodes, fitted, strict=True):
        n.xy = p
