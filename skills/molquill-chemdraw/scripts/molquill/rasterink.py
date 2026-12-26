"""Collect editable colour, rule, and branching-arrow evidence from raster ink."""

from dataclasses import replace

import numpy as np

from .ink import norm, perp, unit
from .schema import Vector


def colour(pixels):
    """Keep unambiguous strong ink colours. Avoid tinting antialiased black text."""
    if len(pixels) < 3:
        return "#000000"
    deep = pixels[np.min(pixels, axis=1) < 96]
    if len(deep) < 3:
        return "#000000"
    rgb = np.median(deep.astype(float), axis=0)
    if np.ptp(rgb) < 94 or np.max(rgb) < 115:
        return "#000000"
    # Snap to process colours only where the chromatic signal is clear.
    if np.max(rgb) > 160 and not np.any((rgb > 92) & (rgb < 160)):
        rgb = np.where(rgb > 150, 255.0, 0.0)
    else:
        rgb = np.clip(np.round(rgb / 17) * 17, 0, 255)
    return "#" + "".join(f"{int(c):02X}" for c in rgb)


def caption_palette(rgb, marks, factor):
    """Group the dark, saturated cores of antialiased lettering.

    Work only on free caption candidates, after chemical perception. A
    JPEG can give the same blue heading ten subtly different colours,
    which would break the row into ten disconnected text objects.
    """
    samples = []
    for j, m in enumerate(marks):
        x, y = np.floor(m.lo * factor + 0.09).astype(int)
        r, b = np.ceil(m.hi * factor - 0.09).astype(int)
        pix = rgb[y:b, x:r, :3].reshape(-1, 3)
        if len(pix) < 4 or np.max(np.ptp(pix, axis=1)) < 55:
            continue
        dark = pix.min(axis=1)
        core = pix[dark <= float(np.percentile(dark, 16)) + 2]
        if len(core) < 3:
            continue
        tone = np.median(core, axis=0)
        if np.ptp(tone) >= 55 and tone.min() < 122:
            samples.append((j, tone))
    if not samples:
        return marks
    colors = np.array([p for _, p in samples])
    result = list(marks)
    remaining = np.ones(len(colors), dtype=bool)
    order = np.argsort(-np.ptp(colors, axis=1), kind="stable")
    for i in order:
        if not remaining[i]:
            continue
        group = remaining & (np.linalg.norm(colors - colors[i], axis=1) <= 46)
        center = np.median(colors[group], axis=0)
        group = remaining & (np.linalg.norm(colors - center, axis=1) <= 46)
        if np.count_nonzero(group) >= 2:
            value = "#" + "".join(f"{round(v):02X}" for v in np.median(colors[group], axis=0))
            for k in np.flatnonzero(group):
                j = samples[k][0]
                result[j] = replace(result[j], color=value)
        remaining[group] = False
        remaining[i] = False
    return result


def colour_mark(rgb, p, mark):
    x, y = p.lo.astype(int)
    w, h = p.ext.astype(int)
    return replace(mark, color=colour(rgb[y : y + h, x : x + w][p.mask]))


def background_spill(rgb, p, fs):
    """Is this free caption blob indistinguishable from a bright gradient?"""
    if max(p.ext) > 2.4 * fs:
        return False
    x, y = p.lo.astype(int)
    w, h = p.ext.astype(int)
    pix = rgb[y : y + h, x : x + w, :3][p.mask]
    if not len(pix) or pix.min() < 105:
        return False
    center = np.median(pix, axis=0)
    if np.ptp(center) < 85 or np.median(center) < 214:
        return False
    pad = max(4, round(fs * 0.18))
    area = rgb[max(0, y - pad) : y + h + pad, max(0, x - pad) : x + w + pad, :3].reshape(-1, 3)
    same = np.max(abs(area - center), axis=1) < 20
    return np.count_nonzero(same) - len(pix) > 0.39 * (len(area) - len(pix))


def _companion_tint(pixels):
    """Return a dominant channel only if even the thin ink has stable hue."""
    ink = pixels[np.min(pixels, axis=1) < 96].astype(float)
    if len(ink) < 9:
        return None
    rgb = np.median(ink, axis=0)
    channel = int(np.argmax(rgb))
    if rgb[channel] < 145 or np.ptp(rgb) < 56:
        return None
    lead = ink[:, channel] - np.delete(ink, channel, axis=1).max(axis=1)
    if (lead > 42).mean() < 0.84:
        return None
    return ("#FF0000", "#00FF00", "#0000FF")[channel]


def tint(sk, rgb, parts, bond):
    for v in sk.nodes:
        if v.glyph is not None:
            p = parts[v.glyph]
            v.color = colour_mark(rgb, p, p.mark()).color
    weak = []
    anchors = set()
    for i, j, e in sk.links:
        a = sk.nodes[i].xy * bond
        b = sk.nodes[j].xy * bond
        if norm(b - a) < 1:
            continue
        t = np.linspace(0.23, 0.76, 40)
        offset = np.linspace(-0.088, 0.088, 11)
        xy = (
            a + (b - a) * t[:, None, None] + perp(unit(b - a)) * offset[None, :, None] * bond
        ).reshape(-1, 2)
        xy = xy.astype(int).clip(0, np.array(rgb.shape[1::-1]) - 1)
        pixels = rgb[xy[:, 1], xy[:, 0]]
        e.color = colour(pixels)
        if e.kind == "wedge":
            anchors.add(e.color)
        elif e.kind == "hash" and e.color == "#000000":
            weak.append((e, _companion_tint(pixels)))
    # Thin hatches are easily desaturated by printing. Use only a strong
    # hue already visible in a solid wedge of this same drawing.
    for e, tone in weak:
        if tone and tone in anchors:
            e.color = tone


def paired_arrows(p, bond, dims, factor):
    """Detect an orthogonal tee with a head at both ends of the cross stroke."""
    if min(p.ext) < 3.4 * bond or p.density > 0.095:
        return []
    x = np.flatnonzero(p.mask.mean(axis=0) > 0.83)
    y = np.flatnonzero(p.mask.mean(axis=1) > 0.83)
    if not (0 < len(x) < 0.115 * bond and 0 < len(y) < 0.115 * bond):
        return []
    if np.ptp(x) > len(x) + 1 or np.ptp(y) > len(y) + 1:
        return []
    w, h = p.ext.astype(int)
    if not (0.905 * w < x.mean() < w or 0 < x.mean() < 0.095 * w):
        return []
    if not 0.2 * h < y.mean() < 0.8 * h:
        return []
    # There must be no other signal off the shafts and their terminal heads.
    pad = int(0.66 * bond)
    clean = p.mask.copy()
    clean[:, max(0, x.min() - 2) : x.max() + 3] = False
    clean[y.min() - 2 : y.max() + 3, :] = False
    if np.count_nonzero(clean[pad:-pad]) > 0.004 * bond**2:
        return []
    cross = p.lo + np.array([x.mean(), y.mean()]) + 0.5
    branch = p.lo[0] if x.mean() > w / 2 else p.hi[0]
    line = round(len(y) / factor, 4)
    result = [
        Vector(
            kind="rule",
            start=([branch / dims[0], cross[1] / dims[1]]),
            end=(cross / dims).round(7).tolist(),
            line_width=line,
        )
    ]
    for reverse in (False, True):
        yy, xx = np.nonzero((clean[::-1] if reverse else clean)[:pad])
        if len(yy) < 0.010 * bond**2 or len(yy) > 0.2 * bond**2:
            return []
        if not (
            xx.min() < x.mean() - 0.05 * bond
            and xx.max() > x.mean() + 0.05 * bond
            and 0.17 * bond < yy.max() < 0.65 * bond
            and np.ptp(xx) < 0.52 * bond
        ):
            return []
        end = [cross[0], p.hi[1] if reverse else p.lo[1]]
        result.append(
            Vector(
                start=(cross / dims).round(7).tolist(),
                end=(end / dims).round(7).tolist(),
                line_width=round(len(x) / factor, 4),
                head_length=round((yy.max() + 1) / factor, 4),
                head_halfwidth=round((np.ptp(xx) + 1) * 0.5 / factor, 4),
            )
        )
    return result


def dashed_frames(parts, bond, dims, factor):
    """Reassemble four complete rows of regular dashes into a frame."""
    from itertools import combinations

    if len(parts) < 104:
        return

    def clusters(axis):
        # Project the almost collinear runs onto the frame normal.
        bars = sorted(
            (
                p
                for p in parts
                if 0.093 * bond < p.ext[axis] < 0.32 * bond
                and 0.027 * bond < p.ext[1 - axis] < 0.135 * bond
                and p.ext[axis] > p.ext[1 - axis] * 1.22
                and p.density > 0.54
            ),
            key=lambda p: p.mid[1 - axis],
        )
        runs = []
        for p in bars:
            if not runs or abs(runs[-1][0].mid[1 - axis] - p.mid[1 - axis]) > 0.052 * bond:
                runs.append([])
            runs[-1].append(p)

        def valid(seg):
            if len(seg) < (12 if axis == 0 else 8):
                return False
            x = np.array([p.mid[axis] for p in seg])
            step = np.diff(x)
            pitch = np.median(step)
            # Letter descenders can obscure a few dashes. Require
            # the remaining ink to be in phase on both sides.
            strides = np.maximum(1, np.rint(step / max(pitch, 1e-6)))
            return (
                np.ptp(x) > (3.5 if axis == 0 else 2.35) * bond
                and 0.102 * bond < np.median(np.diff(x)) < 0.64 * bond
                and strides.sum() <= 1.12 * len(x)
                and np.std(step / strides) < 0.16 * pitch
            )

        for r in runs:
            if len(r) < (12 if axis == 0 else 8):
                continue
            seg = []
            for p in sorted(r, key=lambda p: p.mid[axis]):
                if seg and p.mid[axis] - seg[-1].mid[axis] > (1.58 if not axis else 0.56) * bond:
                    if valid(seg):
                        yield seg
                    seg = []
                seg.append(p)
            if valid(seg):
                yield seg

    hor = list(clusters(0))
    vert = list(clusters(1))
    if len(hor) + len(vert) > 100:
        return
    for top, btm in combinations(hor, 2):
        y0, y1 = top[0].mid[1], btm[0].mid[1]
        if (
            not y1 - y0 > 2.9 * bond
            or max(abs(top[j].mid[0] - btm[j].mid[0]) for j in (0, -1)) > 0.39 * bond
        ):
            continue
        matches = [
            [
                s
                for s in vert
                if abs(s[0].mid[0] - top[j].mid[0]) < 0.56 * bond
                and abs(s[0].mid[1] - y0) < 0.68 * bond
                and abs(s[-1].mid[1] - y1) < 0.68 * bond
            ]
            for j in (0, -1)
        ]
        if any(len(m) != 1 for m in matches):
            continue
        side1, side2 = matches[0][0], matches[1][0]
        ids = {p.idx for col in (top, btm, side1, side2) for p in col}
        yield (
            ids,
            Vector(
                kind="frame",
                dashed=True,
                start=(np.asarray([side1[0].mid[0], y0]) / dims).round(7).tolist(),
                end=(np.asarray([side2[0].mid[0], y1]) / dims).round(7).tolist(),
                line_width=round(float(np.median([p.ext[1] for p in top])) / factor, 4),
            ),
        )


def micro_arrows(parts, rgb, bond, factor):
    """Short coloured electron-flow arrows. Require a bent shaft and
    a head with substantially more ink than the rest of the stroke."""
    for p in parts:
        if not (
            0.49 < max(p.ext) / bond < 1.04 and min(p.ext) > 0.27 * bond and 0.09 < p.density < 0.27
        ):
            continue
        pts = p.coords()
        x, y = pts.astype(int).T
        ink = rgb[y, x]
        if np.mean(np.ptp(ink, axis=1) > 63) < 0.92:
            continue
        axis = np.linalg.svd(pts - pts.mean(0), full_matrices=False)[2][0]
        d = pts @ axis
        a, c = pts[d.argmin()], pts[d.argmax()]
        length = norm(c - a)
        if not 0.60 < length / bond < 1.13:
            continue
        s = (d - d.min()) / np.ptp(d)
        if (s < 0.40).sum() > (s > 0.6).sum():
            s, a, c = 1 - s, c, a
        mid = (s > 0.37) & (s < 0.63)
        if not mid.any() or (s > 0.60).sum() < 1.52 * (s < 0.40).sum():
            continue
        t = (pts - a) @ perp(unit(c - a))
        height = np.median(t[mid])
        width = mid.sum() / (0.26 * length)
        sweep = float(np.degrees(4 * np.arctan2(2 * height, length)))
        if not (
            65 < abs(sweep) < 134
            and 0.022 < width / bond < 0.09
            and np.ptp(t[mid]) < 0.14 * bond
            and np.min(t * np.sign(height)) > -0.09 * bond
        ):
            continue
        dims = np.array(rgb.shape[1::-1])
        yield (
            p.idx,
            Vector(
                start=(a / dims).round(7).tolist(),
                end=(c / dims).round(7).tolist(),
                kind="curved_arrow",
                sweep=round(sweep, 3),
                color=colour(ink),
                head_length=round(0.29 * bond / factor, 4),
                head_halfwidth=round(0.096 * bond / factor, 4),
                line_width=round(float(width) / factor, 4),
            ),
        )


def small_arrows(nodes, links, details, partmap, vectors, rgb, bond, factor, trace):
    """Detect short, coloured curved heads and a shorter return shaft.

    Only consider isolated strokes that have no element or condensed label.
    Require a change in width and a curved path or a parallel opposing arrow.
    """
    from .rastergraph import groups

    dims = np.array(rgb.shape[1::-1])
    omit = set()
    for ix, ee in groups(nodes, links):
        if not 3 <= len(ix) <= 6 or len(ee) != len(ix) - 1:
            continue
        if any(nodes[i].glyph is not None or len(nodes[i].edges) > 2 for i in ix):
            continue
        ids = {c for a, b, e in ee for c in details[e.ids[0]]["components"]}
        if len(ids) != 1 or any(e.double for a, b, e in ee):
            continue
        p = partmap[next(iter(ids))]
        long, short = sorted(p.ext / bond, reverse=True)
        if not 0.84 < long < 1.93 or not 0.14 < short < 0.85:
            continue
        pts = p.coords()
        ends = [nodes[i].xy * bond for i in ix if len(nodes[i].edges) == 1]
        if len(ends) != 2:
            continue
        a, b = ends
        length = norm(a - b)
        if length < 0.86 * bond:
            continue
        direction = unit(b - a)
        s = (pts - a) @ direction / length
        t = (pts - a) @ perp(direction)
        widths = [np.ptp(t[region]) if np.any(region) else 0 for region in (s < 0.41, s > 0.59)]
        if max(widths) < 0.14 * bond:
            continue
        if widths[0] > widths[1]:
            a, b = b, a
            s, t = 1 - s, -t
            direction = -direction
        colour_code = colour_mark(rgb, p, p.mark()).color
        s0 = s < 0.19
        half = (s > 0.34) & (s < 0.66)
        head = s > 0.6
        if not (s0.any() and head.any() and half.any()):
            continue
        sweep = 0
        if colour_code != "#000000" and 0.07 < p.density < 0.31 and short > 0.29:
            height = np.median(t[half])
            sweep = float(np.degrees(4 * np.arctan2(2 * height, length)))
            if not 31 < abs(sweep) < 117:
                continue
            if not any(e.kind == "wedge" for a0, b0, e in ee):
                continue
            # Check the head along its own local tangent.
            tangent = unit(
                b
                - next(
                    nodes[i].xy * bond
                    for i in ix
                    if len(nodes[i].edges) == 2
                    and any(norm(nodes[j].xy * bond - b) < 1 for j, e in nodes[i].edges)
                )
            )
            lateral = (pts - b) @ perp(tangent)
            if np.ptp(lateral[head]) < 0.19 * bond:
                continue
        elif short < 0.29 and 0.18 < p.density < 0.61:
            paired = False
            for line in vectors:
                if line.kind != "forward":
                    continue
                v, w = np.array(line.start) * dims, np.array(line.end) * dims
                if unit(w - v) @ direction > -0.968:
                    continue
                offset = (a + b - v - w) / 2
                if (
                    0.104 * bond < abs(offset @ perp(direction)) < 0.4 * bond
                    and abs(offset @ direction) < 0.55 * bond
                ):
                    paired = True
                    break
            if not paired or np.ptp(t[s0]) > 0.117 * bond or np.ptp(t[head]) < 0.13 * bond:
                continue
        else:
            continue
        width = np.clip(np.sum(s0) / (0.19 * length), 0.036 * bond, 0.08 * bond) / factor
        vectors.append(
            Vector(
                start=(a / dims).clip(0, 1).round(7).tolist(),
                end=(b / dims).clip(0, 1).round(7).tolist(),
                kind="curved_arrow" if sweep else "forward",
                sweep=round(sweep, 2) if sweep else None,
                line_width=round(float(width), 4),
                head_length=round(0.43 * bond / factor, 4),
                head_halfwidth=round(0.107 * bond / factor, 4),
                color=colour_code,
            )
        )
        omit.add(p.idx)
        trace.setdefault("short_arrow_components", []).append(p.idx)
    if omit:
        links[:] = [
            (a, b, e) for a, b, e in links if not omit.intersection(details[e.ids[0]]["components"])
        ]
        for n in nodes:
            n.edges[:] = [
                (j, e) for j, e in n.edges if not omit.intersection(details[e.ids[0]]["components"])
            ]
    return omit


def equivalence_rules(parts, bond):
    """Three isolated equal bars, aligned horizontally or vertically."""
    result = set()
    for j in (0, 1):
        bars = [
            p
            for p in parts
            if 0.78 * bond < p.ext[j] < 1.52 * bond
            and p.ext[1 - j] < 0.097 * bond
            and p.density > 0.67
        ]
        for p in bars:
            seq = [
                q
                for q in bars
                if abs(p.mid[j] - q.mid[j]) < 0.05 * bond
                and abs(q.ext[j] - p.ext[j]) < 0.08 * bond
                and norm(q.mid - p.mid) < 0.28 * bond
            ]
            if len(seq) != 3:
                continue
            d = np.diff(sorted(q.mid[1 - j] for q in seq)) / bond
            if min(d) < 0.117 or abs(d[0] - d[1]) > 0.055:
                continue
            ids = {q.idx for q in seq}
            if any(
                q.idx not in ids
                and np.all(q.hi >= p.lo - 0.28 * bond)
                and np.all(q.lo <= p.hi + 0.28 * bond)
                for q in parts
            ):
                continue
            result.update(ids)
    return result
