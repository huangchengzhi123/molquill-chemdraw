"""Recognise labelled flow hardware as illustration, never as an organic graph."""

import numpy as np

from .glyphs import words
from .schema import Vector


def _hue(p, rgb):
    x, y = p.lo.astype(int)
    w, h = p.ext.astype(int)
    return np.mean(np.ptp(rgb[y : y + h, x : x + w, :3][p.mask], axis=1) > 24)


def _pumps(parts, rgb, bond):
    """Detect paired round ports, three parallel slashes and an enclosing ring.

    Two letters 'O' are insufficient evidence for removing a chemical label.
    Test complete symbols only after the outer apparatus gate.
    """
    candidates = [p for p in parts if 0.24 * bond < min(p.ext) and max(p.ext) < 1.15 * bond]
    ports = [
        p
        for p in candidates
        if abs(np.diff(p.ext).item()) < 0.065 * bond
        and 0.37 * bond < max(p.ext) < 0.7 * bond
        and 0.14 < p.density < 0.35
    ]
    angles = np.arange(96) * np.pi / 48
    rays = np.column_stack((np.cos(angles), np.sin(angles)))
    result = []
    for i, first in enumerate(ports):
        for second in ports[i + 1 :]:
            gap = second.mid - first.mid
            if min(abs(gap)) > 0.055 * bond or np.max(abs(second.ext - first.ext)) > 0.05 * bond:
                continue
            axis = int(np.argmax(abs(gap)))
            distance = abs(gap[axis])
            if not 0.95 * bond < distance < 1.54 * bond:
                continue
            mid = (first.mid + second.mid) * 0.5
            radius = distance * np.arange(0.69, 0.89, 0.005)
            coords = np.rint(mid + radius[:, None, None] * rays[None]).astype(int)
            if np.any(coords < 0) or np.any(coords >= np.array(rgb.shape[1::-1])):
                continue
            profile = (rgb[coords[:, :, 1], coords[:, :, 0], :3].max(2) < 161).mean(1)
            valid = radius[profile > 0.57]
            if len(valid) < 2 or np.ptp(valid) > 0.13 * bond:
                continue
            drawn = []
            for target, lo, hi in (
                (mid, 0.73, 1.12),
                (mid + gap[::-1] * 0.5, 0.24, 0.52),
                (mid - gap[::-1] * 0.5, 0.24, 0.52),
            ):
                marks = [
                    p
                    for p in candidates
                    if np.linalg.norm(p.mid - target) < 0.095 * bond
                    and lo * bond < max(p.ext) < hi * bond
                    and p.density < 0.23
                ]
                if len(marks) != 1:
                    break
                part = marks[0]
                line = np.column_stack(np.nonzero(part.mask))[:, ::-1] + part.lo
                vals, vecs = np.linalg.eigh(np.cov(line.T))
                direction = vecs[:, 1]
                if vals[0] > 0.045 * vals[1] or min(abs(direction)) < 0.55:
                    break
                if drawn and abs(direction @ drawn[0][2]) < 0.98:
                    break
                dist = (line - line.mean(0)) @ direction
                segment = line.mean(0) + np.outer([min(dist), max(dist)], direction)
                drawn.append((part.idx, segment, direction))
            if len(drawn) != 3:
                continue
            thickness = max(float(np.ptp(valid) + 0.005 * distance), 0.025 * bond)
            loops = [(mid, float(np.median(valid)))]
            for p in (first, second):
                loops.append((p.mid, (float(np.mean(p.ext)) - thickness) * 0.5))
            result.append(
                (
                    {first.idx, second.idx, *(d[0] for d in drawn)},
                    loops,
                    [d[1] for d in drawn],
                    thickness,
                )
            )
    return result if len(result) >= 2 else []


def _oval(rule, center, a, b, pen, tone):
    # Four tangent arcs with a common pair of radii approximate an ellipse.
    gap = a - b
    t = gap * (a + 2 * b) / (a + b)
    s = gap + gap * (a + b) / (2 * b)
    theta = np.degrees(np.arctan2(t, s))
    u = t + (a - t) * np.sin(np.radians(theta))
    v = (a - t) * np.cos(np.radians(theta))
    for sign in (1, -1):
        rule(center + [-u, sign * v], center + [u, sign * v], pen, tone, sign * 2 * theta)
        rule(center + [sign * u, -v], center + [sign * u, v], pen, tone, -sign * (180 - 2 * theta))


def _coils(mask, bond):
    """Locate trains of equal-width curved strokes. Reject gradients and packed beds."""
    import cv2

    horizontal = cv2.morphologyEx(mask, cv2.MORPH_OPEN, np.ones((1, round(1.12 * bond)), np.uint8))
    dense = cv2.morphologyEx(
        horizontal, cv2.MORPH_CLOSE, np.ones((round(0.69 * bond), 1), np.uint8)
    )
    _, _, areas, _ = cv2.connectedComponentsWithStats(dense)
    for x, y, w, h, _ in areas[1:]:
        if not 1.4 * bond < w < 4.2 * bond or not 2.2 * bond < h < 5.1 * bond:
            continue
        xmid = x + w // 2
        margin = round(0.15 * bond)
        top = max(0, y - margin)
        column = mask[top : y + h + margin, xmid]
        runs = np.flatnonzero(np.diff(np.r_[0, column, 0])).reshape(-1, 2) + top
        if not 6 <= len(runs) <= 16 or len(runs) % 2:
            continue
        thickness = np.diff(runs).ravel()
        pen = float(np.median(thickness))
        if not 0.046 * bond < pen < 0.20 * bond or max(thickness) > 1.83 * pen:
            continue
        centres = runs.mean(1)
        pitch = np.median(np.diff(centres))
        count = len(centres) // 2
        # Middle lobes can interleave. Fit both trains and test the entire profile.
        offsets = np.arange(count) * pitch
        ys = centres[0] + offsets
        lower = centres[-1] - offsets[::-1]
        if np.max(abs(np.sort(np.r_[ys, lower]) - centres)) > 0.19 * pitch:
            continue
        half_height = (lower[0] - ys[0]) * 0.5
        left = max(0, x - round(1.25 * bond))
        zone = mask[y : y + h, left : x + w + round(1.25 * bond)]
        col = np.flatnonzero(zone.mean(0) > 0.124)
        if len(col) < 2.4 * bond or len(col) < 0.93 * (col[-1] - col[0]):
            continue
        lo, hi = left + col[[0, -1]]
        half_width = (hi - lo + 1 - pen) * 0.5
        if not 0.37 < half_height / half_width < 0.80 or abs((lo + hi) / 2 - xmid) > 0.19 * bond:
            continue
        yield (int(lo), int(hi), y, y + h, half_width, half_height, ys + half_height, pen)


def _plumbing(rgb, dims, bond, factor, vectors, pumps, trace):
    """Approximate long coloured tubes. The symbols carry no molecular identity."""
    import cv2

    pix = rgb[:, :, :3]
    saturated = (np.ptp(pix, 2) > 16) & (pix.min(2) < 193)
    limit = min(254, len(vectors) + 205)

    def rule(a, b, width, tone, angle=None):
        if (
            len(vectors) >= limit
            or np.any(np.asarray([a, b]) < 0)
            or np.any(np.asarray([a, b]) > dims)
        ):
            return
        vectors.append(
            Vector(
                kind="arc" if angle else "rule",
                start=(np.asarray(a) / dims).round(6).tolist(),
                end=(np.asarray(b) / dims).round(6).tolist(),
                line_width=round(float(np.clip(width / factor, 0.07, 6)), 4),
                color="#" + "".join(f"{int(v):02X}" for v in tone),
                sweep=angle,
            )
        )

    black = (0, 0, 0)
    for _, loops, segments, pen in pumps:
        for point, r in loops:
            for sign in (1, -1):
                rule(point - [r, 0], point + [r, 0], pen, black, sign * 180)
        for a, b in segments:
            rule(a, b, pen, black)
    coils = []
    for lo, hi, top, bot, a, b, cy, pen in _coils(saturated.astype(np.uint8), bond):
        zone = saturated[top:bot, lo : hi + 1]
        tone = np.median(pix[top:bot, lo : hi + 1][zone], axis=0)
        for y in cy:
            _oval(rule, np.array([0.5 * (lo + hi), y]), a, b, pen, tone)
        coils.append(len(cy))
        zone[:, max(1, round(1.7 * pen)) :] = False
    trace["flow_symbols"] = {"pumps": len(pumps), "coil_loops": coils, "kind": "illustration"}
    for axis in (0, 1):
        extent = round(1.06 * bond)
        kernel = np.ones((1, extent) if axis == 0 else (extent, 1), np.uint8)
        opened = cv2.morphologyEx(saturated.astype(np.uint8), cv2.MORPH_OPEN, kernel)
        _, _, areas, _ = cv2.connectedComponentsWithStats(opened)
        for x, y, w, h, _ in areas[1:]:
            if min(w, h) > 0.19 * bond:
                continue
            tile = pix[y : y + h, x : x + w]
            tone = np.median(tile[opened[y : y + h, x : x + w] > 0], axis=0)
            a = np.array([x, y], float)
            b = a + [w, h]
            a[1 - axis] = b[1 - axis] = (a[1 - axis] + b[1 - axis]) * 0.5
            rule(a, b, min(w, h), tone)


def _channel_titles(rgb, fs, factor):
    """Read a repeated title family, including pale ink missed at the atom threshold."""
    import re

    from .pixels import components
    from .rastertext import read_raster_text

    area = rgb[: round(fs * 1.55), :, :3]
    crop = np.clip((255 - area.min(2)) * 1.94, 0, 255).astype(np.uint8)
    parts = [
        p
        for p in components(crop)
        if 0.52 * fs < p.ext[1] < 1.31 * fs and 0.16 * fs < p.ext[0] < 1.36 * fs
    ]
    if len(parts) < 9:
        return []
    size = float(np.percentile([p.ext[1] for p in parts], 75)) / 0.75
    if not 1.08 * fs < size < 1.64 * fs:
        return []
    dims = np.array(rgb.shape[1::-1])
    read = read_raster_text([p.mark() for p in parts], crop, 1, size, dims)
    groups = {}
    for cap, info in read:
        value = re.sub(r"[~*{}]", "", cap.text).strip()
        m = re.fullmatch(r"([A-Za-z]{2,12})\s+(\d{1,2})", value)
        if not m or info["worst_error"] > 0.302:
            continue
        lo, hi = int(info["x0"]), int(info["x1"])
        tones = area[:, lo:hi, :][crop[:, lo:hi] > 175]
        if len(tones) < 15:
            continue
        tone = np.median(tones, axis=0)
        color = "#" + "".join(f"{round(v):02X}" for v in tone)
        updated = cap.model_copy(update={"size": round(cap.size / factor, 4), "color": color})
        groups.setdefault(m[1], []).append((int(m[2]), updated, info))
    for rows in groups.values():
        rows.sort(key=lambda x: x[1].at[0])
        if len(rows) >= 3 and all(b[0] - a[0] == 1 for a, b in zip(rows, rows[1:], strict=False)):
            return [(cap, dict(info, channel_heading=True)) for _, cap, info in rows]
    return []


def apparatus(parts, chars, rgb, bond, fs, factor, omit, vectors, trace):
    if len(chars) < 24:
        return []
    rows = words(chars, fs, gap=0.2)

    def name(row):
        return "".join(g.char for g in row).lower().replace("l", "i")

    cues = [
        r
        for r in rows
        if name(r) in ("pump", "reactors", "mixer", "tubing", "reactor", "injection")
    ]
    if len(set(map(name, cues))) < 3:
        return []
    dims = np.array(rgb.shape[1::-1])
    # Distinguish large pipes from a coloured ring system: a long narrow
    # stroke and at least two disconnected, strongly coloured assemblies.
    pipes = [
        p
        for p in parts
        if max(p.ext) > 6 * bond
        and min(p.ext) > 2 * bond
        and p.density < 0.175
        and _hue(p, rgb) > 0.05
    ]
    if len(pipes) < 2:
        return []
    symbols = [
        p
        for p in parts
        if 2.35 * bond < p.ext[0] < 3.7 * bond
        and 1.31 < p.ext[0] / p.ext[1] < 1.67
        and 0.043 < p.density < 0.115
    ]
    if len(symbols) < 2:
        return []
    # Require duplicate injection symbols with the same dimensions.
    symbols = [
        p
        for p in symbols
        if any(p.idx != q.idx and np.max(abs(p.ext - q.ext)) < 0.15 * bond for q in symbols)
    ]
    if not symbols:
        return []
    excluded = set(p.idx for p in pipes + symbols)
    for p in parts:
        if any(np.all(p.lo >= s.lo) and np.all(p.hi <= s.hi) for s in symbols):
            excluded.add(p.idx)
            continue
        if any(
            abs(p.mid[0] - g[0].pos[0]) < 2.4 * fs
            and 0.87 * fs < g[0].pos[1] - p.mid[1] < 5 * fs
            and max(p.ext) > 1.3 * fs
            and p.density > 0.31
            for g in cues
        ):
            excluded.add(p.idx)
        if min(p.ext) > 1.71 * bond and p.density > 0.22 and _hue(p, rgb) > 0.21:
            excluded.add(p.idx)
        if min(p.ext) > 2.84 * fs:
            continue
        if p.mid[1] < 1.55 * fs and p.ext[1] > 0.54 * fs and _hue(p, rgb) > 0.7:
            excluded.add(p.idx)
    # Repeated colour-coded headings can include a low-saturation shade.
    tops = [
        p for p in parts if p.mid[1] < 1.55 * fs and p.ext[1] > 0.53 * fs and p.ext[0] < 1.35 * fs
    ]
    if sum(p.idx in excluded for p in tops) >= 5:
        excluded.update(p.idx for p in tops)
    pumps = _pumps(parts, rgb, bond)
    for ids, _, _, _ in pumps:
        excluded.update(ids)
    omit.update(excluded)
    trace.setdefault("annotation_only", []).append(
        dict(
            components=sorted(excluded),
            reason="Flow apparatus, including pump symbols. The molecular inventory excludes equipment. Tubing is approximate. See source for the process schematic.",
        )
    )
    trace.setdefault("warnings", []).append(
        "Partial flow diagram. Only the chemical graphs are targets. Verify all equipment, captions and units against the original. Do not use the transcription as a protocol."
    )
    _plumbing(rgb, dims, bond, factor, vectors, pumps, trace)
    titles = _channel_titles(rgb, fs, factor)
    trace["flow_symbols"]["channel_headings"] = len(titles)
    return titles
