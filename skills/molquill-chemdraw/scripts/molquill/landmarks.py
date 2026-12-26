"""Assisted raster tracing from reviewed visible atom and group anchors.

Every link is estimated from the original pixels. A user can record corrections
to individual links, and the measured result is retained alongside each edit.
"""

from __future__ import annotations

from itertools import combinations

import numpy as np

from .abbreviations import PATTERNS
from .ink import Stroke, norm, perp, unit
from .inkgraph import ATOMS, REVERSED, Node, Sketch


def scale_for_hints(c, recipe):
    """Estimate the modal nearest-neighbour spacing from the annotated atoms."""
    sizes = np.array(c.image.size, dtype=float)
    nearest = []
    for reg in recipe.molecules:
        coords = np.array([n.at for n in reg.landmarks]) * sizes
        distances = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=2)
        np.fill_diagonal(distances, np.inf)
        nearest.extend(distances.min(axis=0).tolist())
    px = float(np.median(nearest))
    if min(nearest) < 0.22 * px:
        raise ValueError("Two landmarks are too close to distinguish. Check the positions.")
    if c.width_pt:
        factor = c.image.width / c.width_pt
        bond = recipe.bond or px / factor
        px = factor * bond
    else:
        bond = recipe.bond or 14.4
        factor = px / bond
    if not 3 <= bond <= 80 or px < 16:
        raise ValueError("Landmarks need at least 16 pixels per bond and a 3–80 pt drawing scale")
    return sizes / factor, round(float(bond), 5), px


def _runs(truth):
    delta = np.diff(np.r_[0, truth, 0].astype(int))
    return [
        (i, j)
        for i, j in zip(np.flatnonzero(delta > 0), np.flatnonzero(delta < 0), strict=True)
        if j - i >= 2
    ]


def _isolate_ridge(r, t, a, b, report):
    """Measure the continuous central strip only. A second nearby bond
    can otherwise widen the profile or reverse its apparent taper."""
    inside = r > 0.397
    side = np.arange(inside.shape[1])
    centre = inside.shape[1] // 2
    anchor = np.argmin(np.where(inside, abs(side - centre), 100), axis=1)[:, None]
    left = np.max(np.where((side < anchor) & ~inside, side, -1), axis=1)
    right = np.min(np.where((side > anchor) & ~inside, side, len(side)), axis=1)
    widths = np.where(abs(anchor[:, 0] - centre) <= 4, (right - left - 1) * 0.01, 0)
    terminal = {"H", "Br", "Cl", "F", "I", "Me", "Et"}
    if a.spelling in ("OH", "HO") or b.spelling in ("OH", "HO"):
        terminal.add("O")
    if a.label in terminal and b.label == "C" or b.label in terminal and a.label == "C":
        rev = a.label in terminal
        w = widths[::-1] if rev else widths
        # Exclude the junction and stop before the broad end is
        # clipped by the gap at the printed atom.
        start = int(0.21 * len(w))
        end = np.flatnonzero(w[start:] <= 0.078)
        stop = min(len(w) - 2, start + int(end[0]) - 2 if len(end) else len(w) - 2)
        valid = w[start:stop]
        if len(valid) >= 0.39 * len(w):
            x = np.arange(len(valid))
            fit = np.polyfit(x, valid, 1)
            if (
                np.median(valid[-5:]) > 0.138
                and fit[0] * len(valid) > 0.023
                and np.median(abs(np.polyval(fit, x) - valid)) < 0.013
                and np.ptp(valid) < 0.153
            ):
                report["isolated_taper"] = round(float(fit[0] * len(valid)), 4)
                return "wedge", rev, report
    if a.label == b.label == "C":
        core = widths[9:-9]
        if (
            np.quantile(core, 0.95) < 0.109
            and np.quantile(core, 0.06) > 0.027
            and np.std(core) < 0.013
            and np.mean(r[9:-9].sum(1) * 0.01 - core) > 0.018
        ):
            report["isolated_ridge"] = round(float(np.median(core)), 4)
            return "single", False, report
    return None


def _measure_pair(gray, a, b, scale, *, raster=False):
    """Inspect parallel profiles, continuity, taper and regular transverse dashes."""
    import cv2

    p, q = a.xy * scale, b.xy * scale
    # A facing condensed label can entirely occupy a short inter-anchor gap.
    # Its crossbar (notably the H in O···HO) is not bond evidence.
    if a.label != "C" and b.label != "C" and abs(unit(q - p)[0]) > 0.84:
        left, right = (a, b) if p[0] < q[0] else (b, a)
        if (len(right.spelling) > 1 and REVERSED.get(right.spelling, ("", 0))[1] < 0) or (
            len(left.spelling) > 1 and REVERSED.get(left.spelling, ("", -1))[1] == 0
        ):
            return None, False, {"review": "text between two labels", "widths": [0.0, 0.0]}
    v = perp(unit(q - p))
    # Leave a margin for the labels at both ends, without hiding a short bond.
    t0 = 0.12 if a.label == "C" else 0.34
    t1 = 0.88 if b.label == "C" else 0.66
    t = np.linspace(t0, t1, 67)
    off = np.linspace(-0.31, 0.31, 63)
    grid = p + t[:, None, None] * (q - p) + off[None, :, None] * v * scale
    r = (
        cv2.remap(
            gray,
            grid[:, :, 0].astype("float32") - 0.5,
            grid[:, :, 1].astype("float32") - 0.5,
            cv2.INTER_LINEAR,
            borderMode=cv2.BORDER_CONSTANT,
            borderValue=0,
        ).astype(float)
        / 255
    )
    central = r[:, 21:42].max(1)
    dark = central > 0.40
    fill = float(np.mean(dark))
    bars = _runs(dark)
    if len(bars) > 3:
        typical = np.median([j - i for i, j in bars])
        bars = [(i, j) for i, j in bars if (i > 0 and j < len(dark)) or j - i > 0.4 * typical]
    ink = r[:, 15:48].sum(1) * 0.01
    bar_sizes = [float(ink[i:j].max()) for i, j in bars]
    centers = (r[:, 16:47] @ off[16:47]) / np.maximum(0.001, r[:, 16:47].sum(1))
    variation = np.std(centers)
    density = r.mean(0)
    peaks = [
        float(off[i + np.argmax(density[i:j])])
        for i, j in _runs(density > 0.42)
        if density[i:j].max() > 0.55
    ]
    # A wedge grows wider towards the broad end. Fit in the interior to avoid
    # overestimating width at the intersection with a neighbouring bond.
    mass = r[:, 18:45].sum(1) * 0.01
    left = float(np.median(mass[5:19]))
    right = float(np.median(mass[-19:-5]))
    taper = abs(left - right)
    report = {
        "coverage": round(fill, 3),
        "widths": [round(left, 3), round(right, 3)],
        "ridges": [round(k, 3) for k in peaks],
        "bars": len(bars),
    }
    if 0.15 <= fill < 0.80 and len(bars) >= 3:
        gap = np.diff([(i + j) / 2 for i, j in bars])
        if np.std(gap) < 0.26 * np.mean(gap) and variation < 0.046:
            sizes = np.array(bar_sizes)
            rev = bool(sizes[0] > sizes[-1])
            if abs(sizes[-1] - sizes[0]) < 0.022:
                report["review"] = "uncertain hatch direction"
            return "hash", rev, report
    if raster and 0.60 < fill < 0.90 and (a.label == "C") != (b.label == "C") and len(bars) == 1:
        # A printed label can shorten a solid wedge so that the broad
        # end lies *before* the fixed sampling window. Fit the visible
        # part, excluding the junction and the tip at the glyph.
        reverse = a.label != "C"
        profile = r[:, 10:53].sum(1) * 0.01
        if reverse:
            profile = profile[::-1]
        seen = dark[::-1] if reverse else dark
        last = int((len(seen) - bars[0][0] if reverse else bars[0][1]) - 1)
        if seen[: last + 1].all() and 39 <= last <= 60:
            y = profile[5 : last - 4]
            x = np.arange(len(y))
            line = np.polyfit(x, y, 1)
            change = line[0] * (len(y) - 1)
            if (
                0.043 < y[0] < 0.148
                and 0.143 < y[-1] < 0.30
                and change > 0.054
                and np.std(y - np.polyval(line, x)) < 0.013
                and np.ptp(y) < 0.24
            ):
                report["short_taper"] = round(float(change), 4)
                return "wedge", reverse, report
    if raster and 0.685 < fill < 0.79 and max(left, right) > 0.108 and len(bars) == 1:
        ridge = _isolate_ridge(r, t, a, b, report)
        if ridge is not None and ridge[0] == "wedge":
            return ridge
    if fill < 0.79:
        return None, False, report
    if len(peaks) == 3 and min(np.diff(peaks)) > 0.075 and abs(peaks[1]) < 0.053:
        return "triple", False, report
    if (
        raster
        and len(peaks) == 2
        and 0.275 <= peaks[1] - peaks[0] < 0.318
        and abs(sum(peaks)) < 0.045
        and density[len(off) // 2] < 0.115
        and (a.spelling in ("O", "S") or b.spelling in ("O", "S"))
    ):
        report["wide_pair"] = True
        return "double", False, report
    if len(peaks) == 2 and 0.105 < peaks[1] - peaks[0] < 0.275:
        side = "double"
        if min(map(abs, peaks)) < 0.056 and max(map(abs, peaks)) > 0.13:
            side = "double-left" if sum(peaks) > 0 else "double-right"
        return side, False, report
    oscillating = variation > 0.029 and np.ptp(centers) > 0.087 and np.max(mass) < 0.20
    if raster:
        # A skewed endpoint or neighbouring digit may move the centroid
        # monotonically. A wave must change sides several times.
        residual = centers - np.polyval(np.polyfit(t, centers, 1), t)
        extrema = residual[abs(residual) > 0.024]
        oscillating = (
            np.std(residual) > 0.025
            and np.max(mass) < 0.217
            and np.count_nonzero(np.diff(np.sign(extrema))) >= 3
        )
    if oscillating:
        report["review"] = "possible wavy bond"
        return "wavy", False, report
    if raster and max(left, right) > 0.111 and fill > 0.79:
        ridge = _isolate_ridge(r, t, a, b, report)
        if ridge is not None:
            return ridge
    if max(left, right) > 0.13 and taper > 0.025 and max(left, right) > min(left, right) * 1.19:
        return "wedge", left > right, report
    if raster and min(left, right) > 0.097 and max(left, right) > 0.122:
        # Explicitly printed H and OH shorten the available wedge. Use
        # more of its width and length, but require a reproducible taper.
        cross = r[:, 10:53].sum(1) * 0.01
        head, tail = np.median(cross[4:15]), np.median(cross[-15:-4])
        trend = float(np.polyfit(t[4:-4], cross[4:-4], 1)[0])
        if (
            max(head, tail) > 0.154
            and abs(head - tail) > 0.031
            and abs(trend) > 0.062
            and trend * (tail - head) > 0
        ):
            report["profile_taper"] = round(trend, 4)
            return "wedge", bool(trend < 0), report
    if min(left, right) > 0.132:
        report["review"] = "broad solid stroke"
        return "bold", False, report
    return "single", False, report


def read_landmarks(region, gray, scale, record):
    """Use carbon vertices and labelled anchor positions supplied by the caller."""
    nodes = []
    for i, hint in enumerate(region.landmarks):
        spelling = hint.label
        label = REVERSED.get(spelling, (spelling, 0))[0]
        if label not in ATOMS and label not in PATTERNS:
            raise ValueError(f"Unknown landmark label {spelling} at vertex {i}")
        nodes.append(
            Node(np.array(hint.at) * gray.shape[::-1] / scale, label, hint.color, None, spelling)
        )
    reviews = {frozenset(v.atoms): v for v in region.reviewed_links}
    observations = []
    record["landmark_measurements"] = observations
    links = []
    notes = []
    for i, j in combinations(range(len(nodes)), 2):
        override = reviews.get(frozenset([i, j]))
        distance = norm(nodes[j].xy - nodes[i].xy)
        if not 0.63 < distance < 1.31 and not override:
            continue
        if len(observations) >= 1200:
            raise ValueError("Too many candidate pairs in the region")
        mark, reverse, detail = _measure_pair(gray, nodes[i], nodes[j], scale)
        a, b = (j, i) if reverse else (i, j)
        detail.update(atoms=[a, b], candidate=mark or "omit", length=round(distance, 4))
        observations.append(detail)
        if override:
            a, b = override.atoms
            mark = override.kind
            detail["reviewed"] = override.model_dump()
        elif "review" in detail:
            notes.append(f"Check landmarks {a} and {b}: {detail['review']}.")
        if mark in (None, "omit"):
            continue
        kind = "plain" if mark.startswith("double") or mark == "single" else mark
        side = {"double": "center", "double-left": "left", "double-right": "right"}.get(mark)
        w0, w1 = detail["widths"]
        if a > b:
            w0, w1 = w1, w0
        color = nodes[a].color if nodes[a].color == nodes[b].color else "#000000"
        edge = Stroke((len(observations) - 1,), nodes[a].xy, nodes[b].xy, color, w0, w1, kind, side)
        nodes[a].edges.append((b, edge))
        nodes[b].edges.append((a, edge))
        links.append((a, b, edge))
    if not links or len(links) > 320:
        raise ValueError("Invalid number of detected bonds. Check landmarks.")
    widths = [min(e.w0, e.w1) for a, b, e in links if e.kind == "plain" and not e.double]
    width = float(np.median(widths)) if widths else 0.044
    return Sketch(nodes, links, notes, [], [], max(0.018, min(width, 0.115)))
