"""Read vector *evidence* from a PDF. No molecular identities are assumed here.

Coordinates are top-left physical points until a crop is normalised to one
typical printed bond. Filled outlines, partial strokes, and tiny hatch marks
are retained separately. Nothing is copied to a ChemDraw file as artwork.
"""

from __future__ import annotations

import io
import math
from dataclasses import dataclass, replace

import numpy as np


def norm(v):
    return math.hypot(*v)


def unit(v):
    return v / max(1e-9, norm(v))


def perp(u):
    return np.array([-u[1], u[0]])


@dataclass
class PathMark:
    idx: int
    xy: np.ndarray
    color: str
    curved: bool
    width: float
    bow: float = 0.0
    dashed: bool = False
    spline: np.ndarray | None = None

    def __post_init__(self):
        self.lo = self.xy.min(0)
        self.hi = self.xy.max(0)
        self.ext = self.hi - self.lo
        self.mid = (self.hi + self.lo) / 2

    def scaled(self, bond):
        return replace(
            self,
            xy=self.xy / bond,
            width=self.width / bond,
            bow=self.bow / bond,
            spline=None if self.spline is None else self.spline / bond,
        )


@dataclass
class Stroke:
    ids: tuple[int, ...]
    a: np.ndarray
    b: np.ndarray
    color: str
    w0: float
    w1: float
    kind: str = "plain"
    double: str | None = None
    dot: tuple[float, float] | None = None
    pitch: float | None = None
    obscured_by: int | None = None
    rear: bool = False
    overpass: bool = False
    split_outline: int | None = None

    def __post_init__(self):
        self.u = unit(self.b - self.a)
        self.length = norm(self.b - self.a)
        self.mid = (self.a + self.b) / 2

    def scaled(self, bond):
        return replace(self, a=self.a / bond, b=self.b / bond, w0=self.w0 / bond, w1=self.w1 / bond)


def _rgb(x):
    if not isinstance(x, (list, tuple)):
        x = (x or 0,) * 3
    if len(x) == 4:
        x = [(1 - v) * (1 - x[3]) for v in x[:3]]
    if len(x) != 3 or not all(isinstance(v, (int, float)) for v in x):
        return "#000000"
    return "#" + "".join(f"{round(255 * max(0, min(1, v))):02X}" for v in x)


def _short_curve(commands, origin, colour):
    """Sample three contiguous PDF cubics only for coloured annotation shafts."""
    if (
        colour in ("#000000", "#FFFFFF")
        or len(commands) != 4
        or commands[0][0] != "m"
        or not all(len(c) == 4 and c[0] == "c" for c in commands[1:])
    ):
        return None
    p = np.asarray(commands[0][1], float) - origin
    points = [p]
    for _, a, b, c in commands[1:]:
        q, r, s = np.asarray([a, b, c], float) - origin
        for t in (0.2, 0.4, 0.6, 0.8, 1.0):
            w = 1 - t
            points.append(w**3 * p + 3 * w * w * t * q + 3 * w * t * t * r + t**3 * s)
        p = s
    xy = np.asarray(points)
    return xy if np.isfinite(xy).all() else None


def read_paths(data, page, box, size, *, insets=None):
    import pdfplumber

    out = []
    with pdfplumber.open(io.BytesIO(data), pages=[page]) as doc:
        p = doc.pages[0]
        origin = np.array(p.bbox[:2])
        if p.rotation or max(abs(p.width - size[0]), abs(p.height - size[1])) > 0.5:
            raise ValueError(
                "Rotated or offset PDF page. Use optical replication or manual points."
            )
        start = np.array(box[:2]) * size + origin
        end = np.array(box[2:]) * size + origin

        def overlaps(v):
            return (
                min(v["x1"], end[0]) - max(v["x0"], start[0]) > 0.1
                and min(v["bottom"], end[1]) - max(v["top"], start[1]) > 0.1
            )

        embedded = [obj for obj in p.images if overlaps(obj)]
        if insets is not None:
            for obj in embedded:
                low = np.array([obj["x0"], obj["top"]])
                high = np.array([obj["x1"], obj["bottom"]])
                if (
                    np.any(low < start - 0.1)
                    or np.any(high > end + 0.1)
                    or np.prod(high - low) > 0.135 * np.prod(end - start)
                ):
                    raise ValueError(
                        "Large or clipped embedded image. Review raster and vector parts separately."
                    )
                insets.append((low - start, high - start))
        elif embedded:
            raise ValueError(
                "This crop contains an embedded image. Isolate the vector artwork or use landmarks or optical recognition."
            )
        if any(v.get("text", "").strip() and overlaps(v) for v in p.chars):
            raise ValueError(
                "This crop contains live PDF text. Vector recognition requires outlined labels. Crop more tightly or use optical recognition."
            )
        for v in p.curves + p.lines + p.rects:
            if (
                v["x0"] < start[0]
                or v["top"] < start[1]
                or v["x1"] > end[0]
                or v["bottom"] > end[1]
            ):
                continue
            pts = v.get("pts", [])
            if len(pts) < 2 or len(pts) > 256:
                continue
            if len(out) >= 10000:
                raise ValueError("Too much vector detail. Choose a tighter crop.")
            if pts[0] == pts[-1]:
                pts = pts[:-1]
            if len(pts) < 2:
                continue
            curved = any(i[0] not in ("m", "l", "h", "re") for i in v.get("path", []))
            col = _rgb(v["non_stroking_color"] if v["fill"] else v["stroking_color"])
            xy = np.asarray(pts, dtype=float) - start
            if not np.isfinite(xy).all():
                continue
            # PDF v/y abbreviate a cubic by repeating one endpoint. Use
            # the actual horizontal excursion, not just the chord bounds.
            bow = 0.0
            cmds = v.get("path", [])
            if len(xy) == 2 and len(cmds) == 2 and abs(xy[1, 0] - xy[0, 0]) < 0.08:
                kind, *ctrl = cmds[1]
                if kind in ("v", "y", "c") and len(ctrl) == (3 if kind == "c" else 2):
                    xs = [float(pt[0]) - start[0] - xy[0, 0] for pt in ctrl[:-1]]
                    u, w = [0] + xs if kind == "v" else xs + [0] if kind == "y" else xs
                    t = np.arange(1, 60) / 60
                    vals = 3 * t * (1 - t) * ((1 - t) * u + t * w)
                    bow = float(vals[np.argmax(abs(vals))])
            out.append(
                PathMark(
                    len(out),
                    xy,
                    col,
                    curved,
                    float(v["linewidth"] or 0) if v["stroke"] else 0.0,
                    bow,
                    bool(v.get("dash") and v["dash"][0]),
                    _short_curve(cmds, start, col)
                    if len(xy) == 4 and curved and v["stroke"]
                    else None,
                )
            )
    return out


def outline(mark):
    """Opposing long sides locate the centre of a path, even with mitred joints."""
    p = mark.xy
    if mark.curved or len(p) > 14 or mark.color == "#FFFFFF":
        return None
    if len(p) == 2:
        if mark.width > 0 and norm(p[0] - p[1]) > 1e-6:
            return Stroke((mark.idx,), p[0], p[1], mark.color, mark.width, mark.width)
        return None
    edges = np.roll(p, -1, axis=0) - p
    lengths = np.sqrt((edges**2).sum(axis=1))
    i, j = np.argsort(-lengths)[:2]
    a, b = p[i], p[(i + 1) % len(p)]
    d, c = p[j], p[(j + 1) % len(p)]
    if lengths[j] < 0.52 * lengths[i] or lengths[j] < 1e-5 or unit(b - a) @ unit(d - c) < 0.87:
        return None
    x, y = (a + c) / 2, (b + d) / 2
    t = perp(unit(y - x))
    w0, w1 = abs((a - c) @ t), abs((b - d) @ t)
    if max(w0, w1) > 0.51 * norm(y - x) or max(w0, w1) < 1e-6:
        return None
    if max(norm(a - c), norm(b - d)) > 0.63 * norm(y - x):
        return None
    if np.ptp((p - x) @ t) > max(w0, w1) * 1.32 + 1e-6:
        return None
    return Stroke((mark.idx,), x, y, mark.color, w0, w1)


def estimate(marks):
    """Return the dominant full bond scale. Short secondary strokes get less weight."""
    lengths = []
    for p in marks:
        e = outline(p)
        if e is not None and 3 <= e.length <= 80 and 0.013 < min(e.w0, e.w1) / e.length < 0.085:
            lengths.append(e.length)
    if len(lengths) < 3:
        raise ValueError("Cannot measure a bond scale. Supply bond in PDF points.")
    a = np.asarray(lengths)
    bins = np.arange(math.log(3), math.log(80) + 0.012, 0.012)
    hist = np.histogram(np.log(a), bins)[0]
    peak = np.argmax(np.convolve(hist, np.ones(9), "same") * np.exp(bins[:-1] * 0.25))
    accepted = a[abs(np.log(a) - bins[peak]) <= 0.074]
    return max(3.0, min(80.0, float(np.median(accepted))))


def classify(e, width):
    if e is None or e.length < 0.105 or e.length > 2.15:
        return None
    thin, thick = sorted((e.w0, e.w1))
    if thick > 0.315 or thin > 0.239:
        return None
    # ChemDraw wedges can be very slender. A heavy uniform line is NOT a wedge.
    if (
        thick >= 1.34 * width
        and thick - thin >= 0.40 * width
        and thin < width * 1.3
        and e.length >= 0.36
    ):
        if e.w0 > e.w1:
            e = replace(e, a=e.b, b=e.a, w0=e.w1, w1=e.w0)
        return replace(e, kind="wedge")
    if thin < 0.34 * width or thick > max(2.0 * width, 0.12) and thin < 1.48 * width:
        return None
    if thin >= 1.58 * width:
        return replace(e, kind="bold")
    return e


def full_hatches(marks):
    """Read either PDF draw order. A shorter suffix cannot replace an
    otherwise valid full ramp. Do not reverse flat chair/bridge strokes by
    sorting their nearly equal widths.
    """
    forward, used = hatch(marks)
    backward, others = hatch(marks[::-1])
    if others <= used and len(forward) == len(backward):
        return forward, used
    result = []
    taken = set()
    for e in sorted(forward + backward, key=lambda e: -len(e.ids)):
        if not taken.intersection(e.ids):
            result.append(e)
            taken.update(e.ids)
    return result, taken


def hatch(marks):
    """Recover the narrow end by measuring a monotone row of transverse marks."""
    small = [k for k in marks if not k.curved and len(k.xy) in (2, 4) and 0.026 < max(k.ext) < 0.30]
    if len(small) > 650:
        raise ValueError("Too many hatch candidates in one region")
    centers = np.array([p.mid for p in small])
    used = set()
    result = []
    for p in small:
        if p.idx in used:
            continue
        dist = np.linalg.norm(centers - p.mid, axis=1)
        for j in np.argsort(dist):
            if dist[j] > 0.242:
                break
            if dist[j] < 0.065 or small[j].idx in used:
                continue
            u = unit(centers[j] - p.mid)
            v = perp(u)
            dxy = centers - p.mid
            t = dxy @ u
            ids = np.where((abs(dxy @ v) < 0.037) & (t >= -0.025) & (t < 2.04))[0]
            ids = ids[np.argsort(t[ids])]
            group = []
            for z in ids:
                seg = small[z]
                if seg.idx in used or seg.color != p.color:
                    break
                if group and abs(t[z] - t[group[-1]] - dist[j]) > 0.036:
                    break
                group.append(z)
            if len(group) < 2:
                continue
            pts = [small[z] for z in group]
            widths = np.array([np.ptp(z.xy @ v) for z in pts])
            heights = [max(np.ptp(z.xy @ u), z.width) for z in pts]
            if t[group[-1]] >= 1.25:
                # A long stereobond can go well beyond a median ring edge.
                # Keep its distal dashes only for one continuous linear ramp.
                # A second ramp, a flat run or a stray glyph cannot extend it.
                rise = widths[-1] - widths[0]
                if (
                    len(group) < 6
                    or rise < 0.062
                    or min(np.diff(widths)) < -0.006
                    or np.ptp(heights) > 0.018
                    or max(abs(widths - np.linspace(widths[0], widths[-1], len(group)))) > 0.016
                    or max(abs(np.diff(t[group]) - dist[j])) > 0.018
                ):
                    size = sum(t[z] < 1.25 for z in group)
                    group, pts = group[:size], pts[:size]
                    widths, heights = widths[:size], heights[:size]
            if min(widths) < 0.015 or max(heights) > 0.125 or max(widths) < 0.063:
                continue
            if len(group) == 2 and not (
                0.13 < dist[j] < 0.225
                and widths[-1] - widths[0] > 0.046
                and max(heights) < 0.077
                and min(widths) > 0.067
                and widths[-1] > 0.143
            ):
                continue
            if min(np.diff(widths)) < -0.012 or widths[-1] < widths[0] - 0.004:
                continue
            flat = abs(widths[-1] - widths[0]) < 0.010
            if flat and (len(pts) < 4 or max(widths) - min(widths) > 0.012):
                continue
            ids = tuple(z.idx for z in pts)
            # The last dash ends at the visible extremity. The first is inset.
            spacing = (t[group[-1]] - t[group[0]]) / (len(group) - 1)
            start = pts[0].mid - u * (spacing + heights[0] * 0.5)
            end = pts[-1].mid + u * (heights[-1] * 0.5)
            result.append(
                Stroke(
                    ids,
                    start,
                    end,
                    p.color,
                    float(widths[0]),
                    float(widths[-1]),
                    "bars" if flat else "hash",
                    pitch=float(spacing),
                )
            )
            used.update(ids)
            break
    return result, used


def join_gaps(lines, notes, *, discovery=False):
    """Bridge a white gap only when a third, continuous stroke actually crosses it."""
    if len(lines) > (900 if discovery else 500):
        raise ValueError("Too many stroke candidates")
    taken = set()
    result = []
    small = [e for e in lines if e.kind == "plain" and 0.105 < e.length < 0.96]
    centers = np.array([p.mid for p in small])
    for j, p in enumerate(small):
        if p.ids in taken:
            continue
        near = np.flatnonzero((np.abs(centers[j + 1 :] - p.mid) < 1.32).all(1))
        for index in near:
            q = small[j + 1 + index]
            if q.ids in taken or p.color != q.color or abs(p.u @ q.u) < 0.999:
                continue
            u = unit(q.mid - p.mid)
            if abs(u @ p.u) < 0.9993 or abs(u @ q.u) < 0.9993:
                continue
            a, b = (p.a, p.b) if p.u @ u > 0 else (p.b, p.a)
            c, d = (q.a, q.b) if q.u @ u > 0 else (q.b, q.a)
            gap = (c - b) @ u
            if not (0.085 < gap < 0.46 and 0.56 < norm(d - a) < 1.31):
                continue
            across = []
            for other in lines:
                if abs(other.u @ u) > 0.91 or norm(other.mid - (b + c) / 2) > 0.75:
                    continue
                dt, ds = np.linalg.solve(np.stack([u, -other.u], axis=1), other.a - b)
                if 0.14 * gap < dt < 0.86 * gap and 0.04 < ds < other.length - 0.04:
                    across.append(other.ids[0])
            if len(across) != 1:
                continue
            result.append(replace(p, a=a, b=d, ids=p.ids + q.ids, obscured_by=across[0]))
            taken.update([p.ids, q.ids])
            notes.append(f"Review gap between paths {p.ids[0]} and {q.ids[0]} behind {across[0]}.")
            break
    return result + [e for e in lines if e.ids not in taken]


def triples(lines):
    """The middle stroke must be flanked by two equidistant, coextensive strokes."""
    used = set()
    result = []
    for e in lines:
        if e.kind != "plain" or e.ids in used or e.length < 0.6:
            continue
        opts = []
        for z in lines:
            if z.kind != "plain" or z.ids in used or z.color != e.color or abs(e.u @ z.u) < 0.999:
                continue
            shift = z.mid - e.mid
            offset = shift @ perp(e.u)
            if not 0.11 < abs(offset) < 0.245:
                continue
            if abs(shift @ e.u) > 0.07 or abs(z.length - e.length) > 0.115:
                continue
            opts.append((offset, z))
        if len(opts) == 2 and abs(opts[0][0] + opts[1][0]) < 0.027:
            ids = e.ids
            used.add(e.ids)
            for _, z in opts:
                used.add(z.ids)
                ids += z.ids
            result.append(replace(e, ids=ids, kind="triple"))
    return result + [e for e in lines if e.ids not in used]


def cumulenes(lines, marks, notes):
    """Two collinear C=C strokes can stop at a printed allene centre dot."""
    doubles = [(j, e) for j, e in enumerate(lines) if e.double]
    for dot in marks:
        if not (
            dot.curved
            and min(dot.ext) > 0.075
            and max(dot.ext) < 0.21
            and min(dot.ext) > 0.87 * max(dot.ext)
        ):
            continue
        ends = []
        for j, e in doubles:
            for k, q in enumerate((e.a, e.b)):
                if norm(q - dot.mid) < 0.27 and abs((q - dot.mid) @ perp(e.u)) < 0.136:
                    ends.append((j, k, e.u * (1 if not k else -1)))
        if len(ends) != 2 or ends[0][0] == ends[1][0] or ends[0][2] @ ends[1][2] > -0.99:
            continue
        for j, k, u in ends:
            e = lines[j]
            other = e.a if k else e.b
            directly = dot.mid + u
            if norm(other - directly) > 0.38:
                break
        else:
            for j, k, u in ends:
                e = lines[j]
                # The outer ends are clipped independently by the substituents.
                other = dot.mid + u
                lines[j] = replace(
                    e,
                    a=other if k else dot.mid,
                    b=dot.mid if k else other,
                    double="center",
                    dot=tuple(dot.mid),
                )
            notes.append(f"Allene dot {dot.idx}. Review axial projection separately.")
    return lines


def merge_orders(lines):
    """Merge only corroborating parallel strokes. Keep ring placement information."""
    pairs = []
    centers = np.array([p.mid for p in lines])
    for i, r in enumerate(lines):
        if r.kind not in ("plain", "bold"):
            continue
        near = np.flatnonzero((np.abs(centers[i + 1 :] - r.mid) < 0.39).all(1))
        for index in near:
            j = i + 1 + int(index)
            s = lines[j]
            if s.kind not in ("plain", "bold") or abs(r.u @ s.u) < 0.995 or s.color != r.color:
                continue
            v = perp(r.u)
            dx = s.mid - r.mid
            delta = abs(dx @ v)
            offset = abs(dx @ r.u)
            anchored = (
                {r.kind, s.kind} == {"bold", "plain"}
                and 0.165 < offset < 0.214
                and abs(offset - abs(r.length - s.length) * 0.5) < 0.037
                and (r.length > s.length) == (r.kind == "bold")
                and 0.16 < delta < 0.297
            )
            if not 0.093 < delta < 0.315 or offset > 0.165 and not anchored:
                continue
            # Two explicit element labels can leave just the middle quarter
            # of a double bond visible (especially P=O). Insist on a
            # coextensive pair of plain strokes with normal spacing.
            short_centered = (
                min(r.length, s.length) >= 0.20
                and max(r.length, s.length) < 0.33
                and r.kind == s.kind == "plain"
                and abs(r.u @ s.u) > 0.999
                and 0.13 < delta < 0.225
                and offset < 0.032
                and abs(r.length - s.length) < 0.04
            )
            short_centered = short_centered or (
                min(r.length, s.length) >= 0.26
                and max(r.length, s.length) < 0.40
                and abs(r.length - s.length) < 0.09
                and r.kind == s.kind == "plain"
                and abs(r.u @ s.u) > 0.999
                and 0.11 < delta < 0.19
                and offset < 0.056
            )
            if (min(r.length, s.length) < 0.295 and not short_centered) or abs(
                r.length - s.length
            ) > 0.45:
                continue
            pairs.append((abs(delta - 0.18) + abs(dx @ r.u) * 0.3, i, j))
    out = []
    used = set()
    for _, i, j in sorted(pairs):
        if i in used or j in used:
            continue
        r, s = lines[i], lines[j]
        if r.length < s.length and r.kind != "bold" or s.kind == "bold":
            r, s = s, r
        if r.u @ s.u < 0:
            s = replace(s, a=s.b, b=s.a)
        ids = r.ids + s.ids
        if abs(r.length - s.length) < 0.095 and r.kind != "bold":
            z = replace(r, ids=ids, a=(r.a + s.a) / 2, b=(r.b + s.b) / 2, double="center")
        else:
            # CDXML left/right is read looking from the end back to the begin atom.
            side = "left" if (s.mid - r.mid) @ perp(r.u) > 0 else "right"
            z = replace(r, ids=ids, double=side)
        used.update((i, j))
        out.append(z)
    return [e for i, e in enumerate(lines) if i not in used] + out
