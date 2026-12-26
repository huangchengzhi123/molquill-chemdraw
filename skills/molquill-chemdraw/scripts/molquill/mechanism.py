"""Separate non-molecular mechanism annotations from the molecular layer.

Uncertain double-bond geometry must survive export. Paths inside explicitly
labelled transition-state brackets stay editable but are never counted in an
SDF. Rules are only used for this annotation layer, never for real molecules.
"""

from dataclasses import replace

import numpy as np

from .ink import Stroke, norm, outline, perp, unit
from .schema import Caption, Vector


def wave(p, width):
    """Look for two oscillating contours with an axis, caps and several lobes."""
    if not p.curved or p.width or not 20 <= len(p.xy) <= 108 or not 0.39 < max(p.ext) < 1.4:
        return None
    offset = p.xy - p.xy.mean(axis=0)
    u, v = np.linalg.svd(offset, full_matrices=False)[2]
    along, across = offset @ u, offset @ v
    if not 0.46 < np.ptp(along) < 1.36 or not 0.105 < np.ptp(across) < 0.28:
        return None
    i, j = sorted([int(along.argmin()), int(along.argmax())])
    if min(j - i, len(along) + i - j) < 8:
        return None
    edges = [np.arange(i, j + 1), np.arange(j, len(along) + i + 1) % len(along)]
    for side in edges:
        x, y = along[side], across[side]
        if np.sum(abs(np.diff(x))) > 1.31 * np.ptp(along):
            return None
        y = y - y.mean()
        high = np.sign(y[abs(y) > 0.024])
        if len(high) < 4 or np.count_nonzero(np.diff(high)) < 3:
            return None
    pts = p.xy.mean(axis=0) + along[[i, j], None] * u
    return Stroke((p.idx,), *pts, p.color, width, width, kind="wavy")


def centred_ends(lines, labels, raw, notes):
    """Recognise an unequal-length, centred pair by its label and junction.

    In a narrow bond angle one parallel line can overrun the vertex by a
    substantial distance. Require the midpoint axis to pass through BOTH
    the explicit heteroatom and a separate two-stroke junction.
    """
    tips = [(z, p) for z in lines for p in (z.a, z.b)]
    for k, e in enumerate(lines):
        if e.double not in ("left", "right", "center") or len(e.ids) != 2 or e.kind != "plain":
            continue
        r, s = (raw[i] for i in e.ids)
        if r is None or s is None:
            continue
        normal = perp(e.u)
        centre = (r.mid + s.mid) * 0.5
        for rev in (False, True):
            a, b, d = (e.b, e.a, -e.u) if rev else (e.a, e.b, e.u)
            if any(z is not e and norm(p - a) < 0.125 for z, p in tips):
                continue
            aligned = [
                n
                for n in labels
                if n.label in ("N", "O", "S")
                and 0 < (n.xy - b) @ d < 0.56
                and abs((n.xy - centre) @ normal) < 0.054
            ]
            if len(aligned) != 1:
                continue
            junctions = [
                p
                for z, p in tips
                if z is not e
                and norm(p - a) < 0.42
                and abs((p - centre) @ normal) < 0.044
                and 0.83 < norm(aligned[0].xy - p) < 1.17
            ]
            if len(junctions) < 2 or max(norm(p - junctions[0]) for p in junctions) > 0.09:
                continue
            start = np.mean(junctions, axis=0)
            end = b + normal * ((centre - b) @ normal)
            if rev:
                start, end = end, start
            lines[k] = replace(e, a=start, b=end, double="center")
            notes.append(
                f"Centred overlapping bond {e.ids[0]} using a label and two adjacent strokes."
            )
            break


def _long_arc(xy, tip, bond):
    """Fit an outlined circular arrow when the endpoint is past the
    diameter. The farthest contour point is then inside the shaft."""
    x = (xy - xy[0]) / bond
    if len(x) < 18 or max(np.ptp(x, axis=0)) < 3:
        return None
    system = np.c_[2 * x, np.ones(len(x))]
    solution, _, rank, _ = np.linalg.lstsq(system, (x * x).sum(axis=1), rcond=None)
    if rank != 3:
        return None
    delta = x - solution[:2]
    rho = np.linalg.norm(delta, axis=1)
    width = np.ptp(rho)
    if not 0.017 < width < 0.095 or min(rho) < 1.48:
        return None
    angles = np.degrees(np.unwrap(np.arctan2(delta[:, 1], delta[:, 0])))
    j = int(np.argmax(abs(angles - angles[0])))
    if not 173 < abs(angles[j] - angles[0]) < 299 or abs(angles[0] - angles[-1]) > 2.5:
        return None
    center = xy[0] + solution[:2] * bond
    radius = np.mean([min(rho), max(rho)]) * bond
    if abs(norm(tip - center) - radius) > 0.10 * bond:
        return None
    a = angles[j]
    t = np.degrees(np.arctan2(*(tip - center)[::-1]))
    sweep = a - t + 360 * round((t - angles[0]) / 360)
    if not 175 < abs(sweep) <= 300 or (a - angles[0]) * sweep < 0:
        return None
    return center + radius * unit(delta[j]), width * bond, sweep


def _bent(marks, dims, bond):
    heads = [
        p
        for p in marks
        if p.curved and len(p.xy) == 4 and not p.width and 0.29 * bond < max(p.ext) < 1.12 * bond
    ]
    tails = [
        p
        for p in marks
        if p.curved
        and 15 <= len(p.xy) <= 96
        and not p.width
        and max(p.ext) > 0.42 * bond
        and norm(p.xy[0] - p.xy[3]) < 0.01 * bond
    ]
    used = set()
    for h in heads:
        tip, left, n, r = h.xy
        # ChemDraw full arrowhead: a concave notch near the wing midpoint.
        if norm(n - (left + r) / 2) > 0.14 * bond or abs(unit(tip - n) @ unit(left - r)) > 0.10:
            continue
        matches = [
            p
            for p in tails
            if p.idx not in used and p.color == h.color and norm(p.xy[0] - n) < 0.09 * bond
        ]
        if len(matches) != 1:
            continue
        p = matches[0]
        i = int(np.argmax(np.linalg.norm(p.xy - n, axis=1)))
        j = min(
            ((i + s) % len(p.xy) for s in (-1, 1)),
            key=lambda j: abs(unit(p.xy[i] - p.xy[j]) @ unit(p.xy[i] - n)),
        )
        start = (p.xy[i] + p.xy[j]) * 0.5
        width = norm(p.xy[i] - p.xy[j])
        major = _long_arc(p.xy, tip, bond)
        if major:
            start, width, _ = major
        if not 0.012 * bond < width < 0.095 * bond or norm(tip - start) < 0.6 * bond:
            continue
        # The notch is on the circular centreline. The angle between
        # consecutive chords is half the sweep, with y positive downward.
        u, v = unit(n - start), unit(tip - n)
        sweep = -2 * np.degrees(np.arctan2(perp(u) @ v, u @ v))
        if major:
            sweep = major[2]
        if not 12 < abs(sweep) <= 300:
            continue
        used.add(p.idx)
        yield (
            Vector(
                start=(start / dims).round(7).tolist(),
                end=(tip / dims).round(7).tolist(),
                kind="curved_arrow",
                sweep=round(sweep, 3),
                head_length=round(norm(tip - n), 4),
                head_halfwidth=round(norm(left - r) / 2, 4),
                color=p.color,
                line_width=round(width, 4),
            ),
            {h.idx, p.idx},
        )


def _brackets(marks, bond):
    brackets = [
        p
        for p in marks
        if len(p.xy) == 4
        and not p.curved
        and p.width > 0
        and p.ext[1] > 2 * bond
        and 0.12 * bond < p.ext[0] < 0.8 * bond
        and abs(p.xy[1, 0] - p.xy[2, 0]) < 0.02 * bond
        and abs(p.xy[0, 0] - p.xy[3, 0]) < 0.02 * bond
    ]
    for left in brackets:
        if left.xy[0, 0] < left.xy[1, 0]:
            continue
        r = min(
            (
                p
                for p in brackets
                if p.xy[0, 0] < p.xy[1, 0]
                and p.color == left.color
                and p.mid[0] - left.mid[0] > 3 * bond
                and norm(p.ext - left.ext) < 0.1 * bond
                and abs(p.mid[1] - left.mid[1]) < 0.1 * bond
            ),
            key=lambda p: p.mid[0],
            default=None,
        )
        if r is not None:
            yield left, r


def mechanism(marks, dims, gray, factor, fs, bond, used, trace):
    from .inktext import read_captions

    found = list(_bent(marks, dims, bond))
    # Long orthogonal connectors in branched and returning arrows.
    for p in marks:
        if p.idx in used or p.curved or len(p.xy) != 9:
            continue
        e = outline(p)
        if (
            e
            and min(abs(e.u)) < 0.002
            and e.length > 1.28 * bond
            and 0.015 * bond < e.w0 < 0.10 * bond
        ):
            found.append(
                (
                    Vector(
                        kind="rule",
                        start=(e.a / dims).round(7).tolist(),
                        end=(e.b / dims).round(7).tolist(),
                        line_width=round(e.w0, 4),
                        color=p.color,
                    ),
                    {p.idx},
                )
            )
    used.update(i for _, ids in found for i in ids)
    captions = []

    def rule(a, b, color, w, i):
        found.append(
            (
                Vector(
                    kind="rule",
                    start=(a / dims).round(7).tolist(),
                    end=(b / dims).round(7).tolist(),
                    line_width=round(w, 4),
                    color=color,
                ),
                {i},
            )
        )

    def text(p, char, size, y=0.34):
        at = (p.mid + np.array([0, y * size])) / dims
        captions.append(
            (
                Caption(at=at.round(7).tolist(), text=char, color=p.color, size=round(size, 3)),
                {"origin": p.idx, "annotation": True},
            )
        )

    from .inkfeatures import equivalents

    for bars in equivalents(marks, bond, used):
        trace.setdefault("equivalence_marks", []).append([e.ids[0] for e in bars])
        trace.setdefault("equivalence_centers_pt", []).append(bars[0].mid.round(5).tolist())
        for e in bars:
            rule(e.a, e.b, e.color, e.w0, e.ids[0])
    for left, right in _brackets(marks, bond):
        group = [
            p
            for p in marks
            if p.idx not in used
            and np.all(p.mid >= left.lo - 0.25 * bond)
            and np.all(p.mid <= right.hi + np.array([0.25, 0.055]) * bond)
        ]
        label_marks = []
        rules = []
        dots = []
        for p in group:
            if p.idx in (left.idx, right.idx):
                continue
            e = outline(p)
            if (
                e
                and not (
                    0.045 * bond < max(e.w0, e.w1) < 0.104 * bond
                    and abs(e.u[0]) < 0.04
                    and e.length < 0.57 * bond
                    and any(
                        abs(other.mid[0] - p.mid[0]) < 0.03 * bond
                        and 0.035 * bond < p.lo[1] - other.hi[1] < 0.16 * bond
                        and max(other.ext) < 0.18 * bond
                        for other in group
                    )
                )
                and (
                    p.width
                    or (
                        max(e.w0, e.w1)
                        < (0.24 if len(p.xy) <= 6 and e.length > 0.87 * bond else 0.063) * bond
                        and e.length > 0.28 * bond
                    )
                )
            ):
                rules.append(e)
            elif p.curved and max(p.ext) < 0.14 * bond and len(p.xy) == 4:
                if not any(norm(p.mid - q.mid) < 0.015 * bond for q in dots):
                    dots.append(p)
            else:
                label_marks.append(p)
        words = read_captions(label_marks, gray, factor, fs, dims, local=True)
        coordination = any("Co" in c.text and "CO" in c.text for c, _ in words)
        conformation = any(
            "conformation" in c.text.casefold().replace("·", "i") for c, _ in words
        ) and any(c.text.strip().replace("^{+}", "+") == "H+" for c, _ in words)
        if (
            not conformation
            and not coordination
            and not any(c.text.upper().replace(".", "").strip() == "TS" for c, _ in words)
        ):
            continue
        used.update(p.idx for p in group)
        field = {
            "box": (np.r_[left.lo, right.hi] / np.tile(dims, 2)).round(7).tolist(),
            "paths": sorted(p.idx for p in group),
            "reason": "Bracketed protonation conformation with electron-flow marks. Editable annotation only."
            if conformation
            else "Bracketed metal carbonyl cluster. Editable annotation only. Excluded from molecular exchange."
            if coordination
            else "TS label inside a matched pair of brackets. Editable annotation only. Excluded from molecular exchange.",
        }
        trace.setdefault("annotation_only", []).append(field)
        for p in (left, right):
            for a, b in zip(p.xy, p.xy[1:], strict=False):
                rule(a, b, p.color, p.width, p.idx)
        for e in rules:
            rule(e.a, e.b, e.color, e.w0, e.ids[0])
        if coordination:
            for p in label_marks:
                if (
                    len(p.xy) == 4
                    and not p.curved
                    and 0.045 * bond < min(p.ext)
                    and max(p.ext) < 0.19 * bond
                ):
                    a, b = sorted([p.xy[j] - p.xy[0] for j in (1, 3)], key=norm)
                    rule(p.mid - b / 2, p.mid + b / 2, p.color, norm(a), p.idx)
        for p in dots:
            text(p, "•", 0.48 * fs)
        captions.extend(words)
    for p in marks:
        if not (
            p.curved
            and len(p.xy) == 4
            and p.width
            and 0.3 * bond < p.ext[0] < 0.75 * bond
            and abs(p.ext[0] - p.ext[1]) < 0.02 * bond
            and p.idx not in used
        ):
            continue
        bars = [
            q
            for q in marks
            if len(q.xy) == 2
            and q.width
            and q.idx not in used
            and norm(q.mid - p.mid) < 0.02 * bond
            and 0.34 < q.ext[0] / p.ext[0] < 0.7
            and q.ext[1] < 0.02 * bond
        ]
        if len(bars) == 1:
            text(p, "⊖", 1.19 * p.ext[1])
            used.update((p.idx, bars[0].idx))
    return found, captions
