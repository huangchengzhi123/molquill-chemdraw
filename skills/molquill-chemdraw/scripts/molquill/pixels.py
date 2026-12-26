"""Isolate printed strokes, reaction arrows and local type on a light background."""

from dataclasses import dataclass

import numpy as np

from .glyphs import identify
from .ink import PathMark, Stroke, norm, perp, unit
from .schema import Vector
from .skeleton import segments


@dataclass
class Part:
    idx: int
    lo: np.ndarray
    ext: np.ndarray
    area: int
    mask: np.ndarray

    @property
    def mid(self):
        return self.lo + self.ext / 2

    @property
    def hi(self):
        return self.lo + self.ext

    @property
    def density(self):
        return self.area / float(np.prod(self.ext))

    def mark(self):
        x, y = self.lo
        a, b = self.hi
        return PathMark(
            self.idx,
            np.array([[x, y], [a, y], [a, b], [x, b]], float),
            "#000000",
            self.density < 0.83,
            0,
        )

    def coords(self):
        y, x = np.nonzero(self.mask)
        return self.lo + np.column_stack((x, y)) + 0.5


def components(gray):
    import cv2

    n, cc, stats, _ = cv2.connectedComponentsWithStats((gray > 126).astype("uint8"))
    if n > 14000 or (stats[1:, 2].astype(float) @ stats[1:, 3]) > 140_000_000:
        raise ValueError("Too much texture or noise for automatic stroke tracing.")
    return [
        Part(
            i,
            np.array([x, y], float),
            np.array([w, h], float),
            int(area),
            cc[y : y + h, x : x + w] == i,
        )
        for i, (x, y, w, h, area) in enumerate(stats)
        if i and area > 1
    ]


def _mode(values, width):
    v = np.array(values)
    if len(v) == 0:
        return None
    values, counts = np.unique(np.rint(v).astype(int), return_counts=True)
    proximity = abs(values[:, None] - values)
    support = (np.maximum(1 - proximity / width, 0) @ counts) * values**0.34
    peak = values[np.argmax(support)]
    return float(np.median(v[abs(v - peak) <= width * 0.83]))


def scales(parts, *, font=None):
    """Independent cap-height and long-chain histograms, in pixels."""
    caps = [
        p.ext[1]
        for p in parts
        if 0.18 < p.ext[0] / p.ext[1] < 1.49 and 0.15 < p.density < 0.84 and 8 <= p.ext[1] <= 234
    ]
    if len(caps) < 3:
        raise ValueError("Insufficient clear lettering to estimate a raster scale.")
    fs = font or _mode(caps, 3.5) / 0.727
    lens = []
    for p in parts:
        if max(p.ext) > 2 * fs and min(p.ext) > fs and p.density < 0.28:
            lens.extend(
                norm(b - a)
                for a, b in segments(p.mask, p.lo, fs * 1.6)
                if 1.13 * fs < norm(b - a) < 2.36 * fs
            )
    if len(lens) < 3:
        raise ValueError(
            "No consistent molecular skeleton. Use a tighter or higher resolution crop."
        )
    bond = _mode(lens, 0.12 * fs)
    if not 22 <= bond <= 390:
        raise ValueError("Automatic tracing needs 22 to 390 pixels per bond. Change the DPI.")
    return fs, bond


def skeletal_scale(parts):
    """Estimate a bond length only from repeated turns in sparse two-dimensional ink.

    A crop of a hydrocarbon may lack *any* type. A long horizontal line or a
    page of isolated characters is not a scale. The second check below requires
    an explanation for the rest of the ink before allowing such a draft.
    """
    candidates = []
    for p in sorted(parts, key=lambda r: -r.area)[:40]:
        if max(p.ext) < 41 or min(p.ext) < 11 or p.density > 0.21:
            continue
        probe = float(np.clip(max(p.ext) / 3, 22, 210))
        edges = list(segments(p.mask, p.lo, probe))
        if not 3 <= len(edges) <= 700:
            continue
        # Each smooth corner of a skeletal zigzag typically turns by 60
        # degrees. Require a pair of adjacent, similarly long strokes.
        starts = {}
        for a, b in edges:
            size = norm(b - a)
            if 19.5 <= size <= 405:
                for u, v in [(a, b), (b, a)]:
                    starts.setdefault(tuple(u), []).append((size, (v - u) / size))
        for arms in starts.values():
            for i, (la, ua) in enumerate(arms):
                for lb, ub in arms[i + 1 :]:
                    if 0.80 <= la / lb <= 1.25 and -0.79 < ua @ ub < -0.20:
                        candidates.append((la + lb) / 2)
    if len(candidates) < 3:
        return None
    lengths = np.array(candidates)
    median = np.median(lengths)
    cluster = lengths[abs(lengths - median) < 0.12 * median]
    if len(cluster) < max(3, 0.78 * len(lengths)):
        return None
    size = float(np.median(cluster))
    return size if 22 <= size <= 390 else None


def check_skeletal_ink(gray, sketches, bond):
    """Do not turn a stray label or a lost wedge into implicit carbon or hydrogen."""
    import cv2

    # Thinning shortens a flat end. Allow a small extension only
    # along the final bond, never sideways toward another branch.
    def endpoint(sk, a, b):
        v = sk.nodes[a]
        extension = 0.06 * unit(v.xy - sk.nodes[b].xy) if len(v.edges) == 1 else 0
        return tuple(np.rint((v.xy + extension) * bond - 0.5).astype(int))

    mask = np.zeros_like(gray)
    for sk in sketches:
        if sk.labels:
            raise ValueError("Unconfirmed raster label scale. Check the letter at the bond end.")
        for i, j, e in sk.links:
            if not 0.74 <= e.length <= 1.26 or e.kind not in {"plain", "wedge", "hash", "bars"}:
                raise ValueError(
                    "Irregular unlabelled skeleton. Check bond lengths and projections."
                )
            # Only give a wide envelope to an actually recognized double
            # bond or taper. A plain line cannot explain a missing hatch.
            radius = 0.245 if e.double else 0.155 if e.kind != "plain" else 0.078

            start, end = endpoint(sk, i, j), endpoint(sk, j, i)
            cv2.line(mask, start, end, 255, max(2, round(2 * radius * bond)))
    missed = (gray > 126) & (mask == 0)
    if np.count_nonzero(missed) > max(9, round(0.007 * bond**2)) or any(
        p.area > max(3, round(0.0018 * bond**2)) for p in components(missed.astype("uint8") * 255)
    ):
        raise ValueError(
            "Unexplained ink on a skeleton without clear lettering. Review labels, short branches and hatches."
        )


def _linear(p, bond, dims, factor):
    """Return an arrow only with evidence of a head. Unheaded rules stay rules."""
    if max(p.ext) < 1.85 * bond or p.area > bond**2 * 4:
        return None
    pts = p.coords()
    centre = pts.mean(0)
    v, n = np.linalg.svd(pts - centre, full_matrices=False)[2]
    along, across = (pts - centre) @ v, (pts - centre) @ n
    if np.ptp(across) > 0.58 * bond:
        return None
    left, right = along.min(), along.max()
    pad = min(1.12 * bond, (right - left) * 0.426)
    core = (along > left + pad) & (along < right - pad)
    if core.sum() < 12:
        return None
    # Correct the shaft inclination using the interior pixels only.
    core_pts = pts[core]
    centre = core_pts.mean(0)
    v, n = np.linalg.svd(core_pts - centre, full_matrices=False)[2]
    along, across = (pts - centre) @ v, (pts - centre) @ n
    length = np.ptp(along) + 1
    width = len(core_pts) / (length - 2 * pad)
    if width > 0.17 * bond or np.percentile(abs(across[core]), 99) > width * 0.8 + 1:
        return None
    left, right = along.min(), along.max()
    a = centre + left * v
    b = centre + right * v
    widths = [np.ptp(across[z]) for z in (along < left + 1.12 * bond, along > right - 1.12 * bond)]
    style = {}
    kind = "rule"
    if min(widths) < width * 1.8 and max(widths) > width * 2.2:
        kind = "forward"
        if widths[0] > widths[1]:
            a, b = b, a
        dist = (pts - b) @ unit(a - b)
        expanded = dist[(abs(across) > width * 0.86) & (dist < 1.2 * bond)]
        if not len(expanded):
            return None
        style.update(
            head_length=round(max(0.26, float(expanded.max()) / factor), 4),
            head_halfwidth=round(max(0.11, float(max(widths)) / (2 * factor)), 4),
        )
    elif max(widths) > 1.7 * width:
        return None
    return Vector(
        kind=kind,
        start=(a / dims).round(7).tolist(),
        end=(b / dims).round(7).tolist(),
        line_width=round(width / factor, 4),
        **style,
    )


def _frame(p, bond, dims, factor):
    if min(p.ext) < 0.92 * bond or p.density > 0.43:
        return None
    # A rectangular label border can contain type and cast a pale shadow.
    m = p.mask
    if min(m.mean(axis=0).max(), m.mean(axis=1).max()) < 0.84:
        return None
    x, y = (np.flatnonzero(m.mean(axis=axis) > 0.75) for axis in (0, 1))
    if (
        len(x) < 2
        or len(y) < 2
        or x[0] > 0.05 * bond
        or y[0] > 0.05 * bond
        or np.min([x[-1] / p.ext[0], y[-1] / p.ext[1]]) < 0.92
    ):
        return None
    w = (len(x) + len(y)) / 4
    return Vector(
        kind="frame",
        start=((p.lo + w / 2) / dims).round(7).tolist(),
        end=((p.hi - w / 2) / dims).round(7).tolist(),
        corner_radius=0.0,
        line_width=round(w / factor, 4),
    )


def extract_parts(parts, gray, bond, fs, factor):
    dims = np.array(gray.shape[::-1])
    drawings = []
    small = []
    glyphs = []
    lines = []
    defects = []
    bounds = {}
    ids = []
    from .elbows import elbows
    from .rasterink import paired_arrows
    from .schemelines import routes

    for p in parts:
        w, h = p.ext
        tee = paired_arrows(p, bond, dims, factor) or elbows(p, bond, dims, factor)
        if not tee and max(w, h) > 1.42 * bond:
            tee = routes(p, bond, dims, factor)
        if tee:
            ids.append(p.idx)
            lines.extend(tee)
            continue
        if max(w, h) < 0.27 * bond:
            small.append(p)
            continue
        line = _linear(p, bond, dims, factor) or _frame(p, bond, dims, factor)
        if line:
            lines.append(line)
            ids.append(p.idx)
            continue
        if max(w, h) < 1.38 * fs and 0.32 * fs < h < 1.14 * fs and p.density > 0.182:
            g = identify(p.mark(), gray, 1, fs)
            if g and (
                g.score < 0.302 or g.char == "e" and g.score < 0.352 and 0.44 * fs < h < 0.64 * fs
            ):
                # A low-resolution O can resemble a Q. A Q has ink in the
                # lower-right corner, lacks 180 degree symmetry and descends.
                if (
                    g.char == "Q"
                    and 0.81 < w / h < 1.05
                    and 0.65 * fs < h < 0.82 * fs
                    and (p.mask != p.mask[::-1, ::-1]).mean() < 0.205
                    and not p.mask[round(0.87 * h) :, round(0.89 * w) :].any()
                ):
                    g.char = "O"
                    g.base = p.hi[1] - 0.012 * fs
                    g.size = h / 0.75
                if g.char in "Il" and h >= 0.62 * fs:
                    g.char = "I"
                glyphs.append(g)
                continue
        if max(w, h) < 0.62 * bond and p.density > 0.28:
            small.append(p)
            continue
        if p.density > 0.33 and max(p.ext) > 1.32 * bond:
            defects.append(p.idx)
            continue
        active = False
        for a, b in segments(p.mask, p.lo, bond):
            if norm(a - b) > 1.65 * bond:
                defects.append(p.idx)
                continue
            active = True
            drawings.append(Stroke((p.idx,), a / bond, b / bond, "#000000", 0.05, 0.05))
        if active:
            bounds[p.idx] = p
        else:
            small.append(p)
    return drawings, small, glyphs, lines, ids, bounds, defects


def remove_insets(lines):
    """An inset parallel line in a ring is order evidence, not two more atoms."""
    if len(lines) > 1400:
        raise ValueError("Too many stroke candidates. Provide a smaller diagram.")
    if not lines:
        return []
    mid = np.array([e.mid for e in lines])
    lengths = np.array([e.length for e in lines])
    out = []
    for e in lines:
        if e.length < 0.90:
            near = np.flatnonzero(
                (np.max(abs(mid - e.mid), axis=1) < 0.32) & (lengths > e.length + 0.13)
            )
            if any(
                abs(lines[j].u @ e.u) > 0.983
                and 0.10 < abs((mid[j] - e.mid) @ perp(e.u)) < 0.275
                and abs((mid[j] - e.mid) @ e.u) < 0.255
                for j in near
            ):
                continue
        out.append(e)
    return out
