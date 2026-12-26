"""Isolate explicit catalyst diagrams and identify secondary carbon radical marks."""

import re

import numpy as np

from .ink import norm, outline, perp, unit
from .schema import Caption, Vector


def _island(marks, start, bond):
    # Use the distance between ink extents, not between atom centres.
    lo = np.array([p.lo for p in marks])
    hi = np.array([p.hi for p in marks])
    used = np.zeros(len(marks), dtype=bool)
    todo = [i for i, p in enumerate(marks) if p.idx == start]
    while todo:
        i = todo.pop()
        if used[i]:
            continue
        used[i] = True
        delta = np.maximum(0, np.maximum(lo - hi[i], lo[i] - hi))
        todo.extend(np.flatnonzero((np.sum(delta**2, axis=1) < (0.40 * bond) ** 2) & ~used))
        if np.count_nonzero(used) > 340:
            return []
    return [m for i, m in enumerate(marks) if used[i]]


def _label(text):
    return re.sub(r"[\s~*{}]", "", text).casefold()


def catalyst_layer(marks, gray, factor, fs, bond, dims, used, trace):
    """An explicitly captioned isolated organometallic drawing is not an ordinary graph."""
    from .glyphs import glyphs, words
    from .inktext import read_captions

    found = []
    labels = []
    candidates = [
        p
        for p in marks
        if p.idx not in used
        and 0.34 * fs < p.ext[1] < 1.15 * fs
        and 0.15 * fs < p.ext[0] < 1.19 * fs
        and len(p.xy) >= 7
    ]
    if not candidates:
        return found, labels
    metals = {"Ru", "Pd", "Rh", "Ir", "Pt", "Ni", "Os", "Fe", "Co", "Cu", "Au"}
    for token in words(glyphs(candidates, gray, factor, fs), fs):
        name = "".join(g.char for g in token)
        if name not in metals or any(g.score > 0.13 for g in token):
            continue
        source = token[0].mark
        loc = np.mean([p.pos for p in token], axis=0)
        below = [
            p
            for p in marks
            if p.idx not in used
            and abs(p.mid[0] - loc[0]) < 4.5 * bond
            and 1.89 * bond < p.mid[1] - loc[1] < 6.6 * bond
            and max(p.ext) < 1.22 * fs
        ]
        if not below:
            continue
        cap = [
            (c, v)
            for c, v in read_captions(below, gray, factor, fs, dims, local=True)
            if re.fullmatch(name.casefold() + r"(?:-[a-z0-9]+)?-?cat(?:alyst)?\.?", _label(c.text))
            and abs((v["x0"] + v["x1"]) / 2 - loc[0]) < 1.4 * bond
        ]
        if len(cap) != 1:
            continue
        ceiling = cap[0][0].at[1] * dims[1] - 0.91 * cap[0][0].size
        group = _island(
            [
                p
                for p in marks
                if p.idx not in used and p.mid[1] < ceiling and max(p.ext) < 2.6 * bond
            ],
            source.idx,
            bond,
        )
        if not 14 < len(group) < 340:
            continue
        lo = np.min([p.lo for p in group], axis=0)
        hi = np.max([p.hi for p in group], axis=0)
        if not (
            abs(ceiling - hi[1]) < 1.5 * bond
            and max(hi - lo) < 18 * bond
            and np.all(np.minimum(loc - lo, hi - loc) > 0.83 * bond)
        ):
            continue
        edges = []
        chars = []
        for p in group:
            e = outline(p)
            if e and (
                p.width
                or 0.015 * bond < min(e.w0, e.w1) < 0.065 * bond
                or (not p.curved and e.length > 0.60 * bond and max(e.w0, e.w1) < 0.26 * bond)
            ):
                edges.append((e.a, e.b, max(0.014 * bond, (e.w0 + e.w1) / 2), p))
            elif p.curved and len(p.xy) == 4 and max(p.ext) < 0.26 * bond:
                for j in (1, 3):
                    edges.append((p.xy[0], p.xy[j], 0.047 * bond, p))
            elif p.curved and max(p.ext) < 0.45 * bond and len(p.xy) < 6:
                edges.append((p.xy[0], p.xy[-2], 0.045 * bond, p))
            else:
                chars.append(p)
        if (
            sum(
                0.29 * bond < min(norm(a - loc), norm(b - loc)) < 0.85 * bond
                for a, b, _, p in edges
            )
            < 4
        ):
            continue
        read = read_captions(chars, gray, factor, fs, dims, local=True)
        if not any(c.text == name for c, _ in read):
            continue
        for a, b, w, p in edges:
            if norm(a - b) < 0.04 * bond:
                continue
            found.append(
                (
                    Vector(
                        kind="rule",
                        start=(a / dims).round(7).tolist(),
                        end=(b / dims).round(7).tolist(),
                        line_width=round(float(w), 4),
                        color=p.color,
                    ),
                    {p.idx},
                )
            )
        labels.extend(read)
        used.update(p.idx for p in group)
        trace.setdefault("annotation_only", []).append(
            dict(
                box=(np.r_[lo, hi] / np.tile(dims, 2)).round(7).tolist(),
                paths=sorted(p.idx for p in group),
                metal=name,
                reason="Isolated metal catalyst with a printed catalyst caption. Editable marks only. No coordination, valence or stereochemistry asserted.",
            )
        )
        trace.setdefault("warnings", []).append(
            f"{name} catalyst retained as separate marks only. Excluded from molecular exchange."
        )
    return found, labels


def single_electrons(marks, bond, dims, used, trace):
    """Require both contours of the electron and a neighbouring single-barb arrow."""
    dots = [
        p
        for p in marks
        if p.idx not in used
        and p.curved
        and len(p.xy) == 4
        and 0.112 * bond < min(p.ext)
        and max(p.ext) < 0.23 * bond
        and abs(p.ext[0] - p.ext[1]) < 0.024 * bond
    ]
    signals = []
    drawing = []
    for dot in dots:
        if dot.width:
            continue
        contours = [
            p
            for p in dots
            if 0.022 * bond < p.width < 0.073 * bond
            and p.color == dot.color
            and np.max(abs(p.xy - dot.xy)) < 0.016 * bond
        ]
        if len(contours) != 1:
            continue
        paths = [
            p
            for p in marks
            if p.idx not in used
            and p.curved
            and p.color == dot.color
            and 19 < len(p.xy) < 110
            and max(p.ext) > 0.61 * bond
            and 0.22 * bond < np.linalg.norm(p.xy - dot.mid, axis=1).min() < 0.70 * bond
        ]
        for tail in paths:
            heads = [
                p
                for p in marks
                if p.color == dot.color
                and p.curved
                and len(p.xy) == 3
                and 0.32 * bond < max(p.ext) < 0.87 * bond
                and norm(p.xy[2] - tail.xy[0]) < 0.06 * bond
            ]
            if len(heads) != 1:
                continue
            head = heads[0]
            tip, wing, notch = head.xy
            start = tail.xy[np.argmin(np.linalg.norm(tail.xy - dot.mid, axis=1))]
            if norm(tip - start) < 0.77 * bond:
                continue
            u, v = unit(notch - start), unit(tip - notch)
            sweep = -2 * np.degrees(np.arctan2(perp(u) @ v, u @ v))
            if not 12 < abs(sweep) < 232:
                continue
            signals.append((dot.mid / bond, [dot.idx, contours[0].idx, tail.idx, head.idx]))
            used.update(signals[-1][1])
            # Preserve a half head. A normal full curved arrow would
            # incorrectly suggest an electron pair.
            drawing.append(
                (
                    Vector(
                        kind="arc",
                        start=(start / dims).round(7).tolist(),
                        end=(tip / dims).round(7).tolist(),
                        sweep=round(sweep, 3),
                        line_width=round(0.042 * bond, 4),
                        color=dot.color,
                    ),
                    {tail.idx},
                )
            )
            drawing.append(
                (
                    Vector(
                        kind="rule",
                        start=(tip / dims).round(7).tolist(),
                        end=(wing / dims).round(7).tolist(),
                        line_width=round(0.067 * bond, 4),
                        color=dot.color,
                    ),
                    {head.idx},
                )
            )
            break
    if signals:
        trace["single_electron_candidates"] = [dict(xy=p.tolist(), paths=ids) for p, ids in signals]
    return signals, drawing


def assign_electrons(sketch, signals, record):
    for position, ids in signals:
        sites = [
            i
            for i, n in enumerate(sketch.nodes)
            if n.label == "C"
            and len(n.edges) == 2
            and 0.158 < norm(n.xy - position) < 0.424
            and all(e.kind == "plain" and not e.double for _, e in n.edges)
        ]
        if not sites:
            continue
        if len(sites) != 1 or sketch.nodes[sites[0]].radical:
            raise ValueError(
                "Ambiguous single electron location. Review the printed carbon radical."
            )
        site = sites[0]
        sketch.nodes[site].radical = True
        record.setdefault("single_electrons", []).append(dict(vertex=site, paths=ids))
        sketch.notes.append(
            "Secondary carbon radical from a dot and a fishhook. Check the mechanism."
        )


def lone_pairs(marks, bond, fs, dims, used):
    small = [
        p
        for p in marks
        if p.idx not in used
        and p.curved
        and len(p.xy) == 4
        and 0.045 * bond < min(p.ext)
        and max(p.ext) < 0.10 * bond
        and abs(p.ext[0] - p.ext[1]) < 0.01 * bond
    ]
    dots = []
    for p in small:
        if p.width:
            continue
        copies = [q for q in small if q is not p and q.width and norm(p.mid - q.mid) < 0.01 * bond]
        neighbors = [
            q
            for q in small
            if not q.width
            and q.color == p.color
            and 0.157 * bond < norm(p.mid - q.mid) < 0.33 * bond
        ]
        if len(copies) == len(neighbors) == 1:
            dots.append(
                (
                    Caption(
                        at=((p.mid + [0, 0.12 * fs]) / dims).round(7).tolist(),
                        text="•",
                        color=p.color,
                        size=round(0.34 * fs, 3),
                    ),
                    dict(origin=p.idx, annotation=True),
                )
            )
            used.update([p.idx, copies[0].idx])
    return dots
