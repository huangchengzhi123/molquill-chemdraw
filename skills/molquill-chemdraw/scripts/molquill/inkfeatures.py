"""Extra evidence in outline artwork. Do not silently infer atom charges."""

import re
from dataclasses import replace

import numpy as np

from .ink import norm, outline, perp, unit


def isolate_insets(insets, marks, gray, factor, fs, dims, bond, trace):
    from .inktext import read_captions
    from .schema import Caption

    result = []
    for lo, hi in insets:
        if any(np.all(p.lo < hi - 0.07 * bond) and np.all(p.hi > lo + 0.07 * bond) for p in marks):
            raise ValueError("Embedded image overlaps vector artwork. Isolate the two layers.")
        part = [
            p for p in marks if hi[1] < p.mid[1] < hi[1] + 1.8 * bond and lo[0] < p.mid[0] < hi[0]
        ]
        label = " ".join(c.text for c, _ in read_captions(part, gray, factor, fs, dims, local=True))
        identified = "CCDC" in label and any(ch.isdigit() for ch in label)
        name = re.sub(r"[~*{}\s]", "", label).casefold()
        if name in ("x-raycrystalstructure", "x-raystructure", "crystalstructure", "ortep"):
            identified = True
        if not identified:
            # A textured raster paired with a separate drawing through an
            # explicit equivalence sign, still subject to manual review.
            adjacent = [np.asarray(s) for s in trace.get("equivalence_centers_pt", [])]
            x0, y0 = np.rint(lo * factor).astype(int)
            x1, y1 = np.rint(hi * factor).astype(int)
            tile = gray[max(0, y0) : y1, max(0, x0) : x1]
            beside = any(
                0.14 < (s[1] - lo[1]) / max(hi[1] - lo[1], 0.01) < 0.86
                and (0.45 < (lo[0] - s[0]) / bond < 3.5 or 0.45 < (s[0] - hi[0]) / bond < 3.5)
                for s in adjacent
            )
            wash = tile[(tile > 25) & (tile < 200)]
            if not (
                beside
                and min(hi - lo) > 2.8 * bond
                and len(wash) > 0.033 * tile.size
                and len(np.unique(wash)) > 110
            ):
                raise ValueError(
                    "Unidentified embedded image. Review it separately before tracing."
                )
        info = {
            "box": (np.r_[lo, hi] / np.tile(dims, 2)).round(7).tolist(),
            "reason": "Crystallographic illustration omitted. See the source and any deposition identifier."
            if identified
            else "Textured raster beside an equivalence sign. Check the omitted inset against its adjacent drawing.",
            "caption": label,
        }
        trace.setdefault("annotation_only", []).append(info)
        result.append(
            (
                Caption(
                    at=((lo + hi) / 2 / dims).round(7).tolist(),
                    text="X-ray: see source" if identified else "Inset · see source",
                    color="#64748B",
                    size=round(0.88 * fs, 3),
                ),
                {"annotation": True},
            )
        )
    return result


def isolated_cyanide(marks, gray, factor, fs, bond, dims, used):
    """Expand a freestanding CN⁻ reagent only with an actual circled minus."""
    from .glyphs import identify
    from .ink import Stroke
    from .inkgraph import Node, Sketch
    from .replica import Region

    for p in marks:
        if not (
            p.curved
            and p.width
            and len(p.xy) == 4
            and 0.25 * bond < p.ext[0] < 0.65 * bond
            and abs(p.ext[0] - p.ext[1]) < 0.025 * bond
            and p.idx not in used
        ):
            continue
        bars = [
            q for q in marks if len(q.xy) == 2 and norm(q.mid - p.mid) < 0.02 * bond and q.width
        ]
        if len(bars) != 1 or not (
            0.34 < bars[0].ext[0] / p.ext[0] < 0.72 and bars[0].ext[1] < 0.02 * bond
        ):
            continue
        near = [
            q
            for q in marks
            if q.idx not in used
            and 0.21 * fs < q.mid[0] - p.mid[0] < 1.94 * fs
            and 0.39 * fs < q.mid[1] - p.mid[1] < 1.00 * fs
            and q.ext[1] > 0.44 * fs
        ]
        if len(near) != 2:
            continue
        c, n = sorted(near, key=lambda q: q.mid[0])
        if not (
            0.52 * fs < n.mid[0] - c.mid[0] < 0.84 * fs and abs(c.mid[1] - n.mid[1]) < 0.048 * fs
        ):
            continue
        letters = [identify(q, gray, factor, fs) for q in (c, n)]
        if (
            not all(t and t.score < 0.105 for t in letters)
            or "".join(t.char for t in letters) != "CN"
        ):
            continue
        ids = (p.idx, bars[0].idx, c.idx, n.idx)
        if any(
            q.idx not in ids
            and q.idx not in used
            and np.all(q.hi >= c.lo - 0.31 * bond)
            and np.all(q.lo <= n.hi + 0.36 * bond)
            for q in marks
        ):
            continue
        used.update(ids)
        mid = (c.mid + n.mid) * 0.5 / bond
        a = Node(mid - [0.48, 0], "C", c.color, c.idx, "C", charge=-1)
        b = Node(mid + [0.48, 0], "N", n.color, n.idx, "N")
        e = Stroke(ids, a.xy, b.xy, c.color, p.width / bond, p.width / bond, kind="triple")
        a.edges.append((1, e))
        b.edges.append((0, e))
        bounds = np.r_[p.lo, n.hi] / np.tile(dims, 2)
        yield (
            Region(box=bounds.round(7).tolist()),
            Sketch(
                [a, b],
                [(0, 1, e)],
                ["Expanded a separate, explicitly charged CN reagent. Verify charge."],
                [],
                [],
                p.width / bond,
            ),
        )


def charge_pairs(marks, gray, factor, fs, bond, used, trace):
    """Recognise two circled signs next to the glyphs in a printed N-oxide."""
    from .glyphs import identify

    candidates = []
    for p in marks:
        if not (
            p.curved
            and p.width
            and len(p.xy) == 4
            and 0.22 * bond < p.ext[0] < 0.6 * bond
            and abs(p.ext[0] - p.ext[1]) < 0.025 * bond
            and p.idx not in used
        ):
            continue
        cross = [
            q
            for q in marks
            if q.idx not in used
            and len(q.xy) == 2
            and q.width
            and norm(q.mid - p.mid) < 0.02 * bond
            and 0.34 < max(q.ext) / p.ext[0] < 0.72
            and min(q.ext) < 0.015 * bond
        ]
        if sum(q.ext[0] > q.ext[1] for q in cross) != 1 or len(cross) not in (1, 2):
            continue
        sign = 1 if len(cross) == 2 else -1
        nearby = []
        for q in marks:
            if q.idx in used or not (
                0.58 * fs < q.ext[1] < 0.91 * fs
                and 0.4 * fs < q.ext[0] < 0.94 * fs
                and 0.32 * fs < norm(q.mid - p.mid) < 0.94 * fs
            ):
                continue
            token = identify(q, gray, factor, fs)
            if token and token.score < 0.155 and token.char == ("O" if sign < 0 else "N"):
                nearby.append(q)
        if len(nearby) == 1:
            candidates.append((nearby[0], sign, [p.idx, *[q.idx for q in cross]]))
    result = {}
    for n, sign, ids in candidates:
        if sign != 1:
            continue
        oxygen = [
            (q, paths)
            for q, s, paths in candidates
            if s == -1 and 0.78 * bond < norm(q.mid - n.mid) < 1.26 * bond
        ]
        if len(oxygen) != 1:
            continue
        o, paths = oxygen[0]
        if n.idx in result or o.idx in result:
            raise ValueError("Conflicting circled charge assignments.")
        result[n.idx] = (1, o.idx)
        result[o.idx] = (-1, n.idx)
        used.update(ids + paths)
        trace.setdefault("charge_symbols", []).append(
            {"nitrogen": n.idx, "oxygen": o.idx, "paths": ids + paths}
        )
    # A short perpendicular pair above the N, without a circle, also
    # occurs on aromatic iminium ions. Require four valences downstream.
    bars = [
        p
        for p in marks
        if p.idx not in used
        and len(p.xy) == 2
        and not p.curved
        and 0 < p.width < 0.085 * bond
        and min(p.ext) < 0.022 * bond
        and 0.15 * bond < max(p.ext) < 0.41 * bond
    ]
    for h in bars:
        if h.ext[0] < h.ext[1] or h.idx in used:
            continue
        upright = [
            v
            for v in bars
            if v.idx not in used
            and v.ext[1] > v.ext[0]
            and norm(v.mid - h.mid) < 0.026 * bond
            and abs(v.ext[1] - h.ext[0]) < 0.05 * bond
        ]
        if len(upright) != 1:
            continue
        opts = []
        for q in marks:
            if q.idx in used or q.idx in result:
                continue
            x, y = (q.mid - h.mid) / fs
            if not (-0.73 < x < 0.28 and 0.49 < y < 1.06 and 0.53 < q.ext[1] / fs < 0.94):
                continue
            gl = identify(q, gray, factor, fs)
            if gl and gl.char == "N" and gl.score < 0.122:
                opts.append(q)
        if len(opts) != 1:
            continue
        glyph = opts[0].idx
        result[glyph] = (1, None)
        ids = [h.idx, upright[0].idx]
        used.update(ids)
        trace.setdefault("charge_symbols", []).append({"nitrogen": glyph, "paths": ids})
    return result


def apply_charges(sk, charges):
    for i, node in enumerate(sk.nodes):
        if node.glyph not in charges:
            continue
        sign, partner = charges[node.glyph]
        if partner is None:
            if node.label != "N" or sum(1 + int(bool(e.double)) for _, e in node.edges) != 4:
                raise ValueError(f"Printed plus lacks a tetravalent nitrogen at vertex {i}.")
            node.charge = sign
            continue
        if (node.label, len(node.edges)) != (("N", 4) if sign > 0 else ("O", 1)) or not any(
            sk.nodes[j].glyph == partner and not e.double for j, e in node.edges
        ):
            raise ValueError(f"Charge signs inconsistent with the N–O connection at vertex {i}.")
        node.charge = sign


def equivalents(marks, bond, used):
    """Three equally long, equally spaced isolated rules with two clear ends."""
    strokes = []
    for p in marks:
        if p.curved or p.idx in used:
            continue
        e = outline(p)
        if e and 0.50 * bond < e.length < 1.24 * bond and 0.02 * bond < e.w0 < 0.078 * bond:
            strokes.append(e)
    for e in strokes:
        if e.ids[0] in used:
            continue
        near = [
            ((k.mid - e.mid) @ perp(e.u) / bond, k)
            for k in strokes
            if abs(k.u @ e.u) > 0.999
            and abs((k.mid - e.mid) @ e.u) < 0.025 * bond
            and abs(e.length - k.length) < 0.035 * bond
            and 0.11 * bond < norm(k.mid - e.mid) < 0.26 * bond
        ]
        if len(near) != 2 or abs(sum(d for d, _ in near)) > 0.016:
            continue
        lines = [e, *[k for _, k in near]]
        ids = {s.ids[0] for s in lines}
        if any(
            q.idx not in ids
            and any(
                np.all(pt >= q.lo - 0.28 * bond) and np.all(pt <= q.hi + 0.28 * bond)
                for pt in (e.a, e.b)
            )
            for q in marks
        ):
            continue
        used.update(ids)
        yield lines


def caption_hyphens(marks, fs, gray, factor):
    """Protect short horizontal dashes surrounded by a run of lowercase lettering."""
    from .glyphs import identify

    skip = set()
    for p in marks:
        if p.curved or not (0.16 * fs < p.ext[0] < 0.39 * fs and 0.08 * fs < p.ext[1] < 0.18 * fs):
            continue
        tokens = []
        for q in marks:
            if not (
                0.37 * fs < q.ext[1] < 0.86 * fs
                and abs(p.mid[1] - q.mid[1]) < 0.19 * fs
                and 0.12 * fs < abs(p.mid[0] - q.mid[0]) < 1.75 * fs
            ):
                continue
            h = identify(q, gray, factor, fs)
            if h and h.score < 0.21 and h.char.isalpha():
                tokens.append(h)
        if (
            len(tokens) >= 3
            and sum(h.char.islower() for h in tokens) >= 2
            and (min(h.pos[0] for h in tokens) < p.mid[0] < max(h.pos[0] for h in tokens))
        ):
            skip.add(p.idx)
    return skip


def occluded_hydrogens(lines, part, labels, width, notes):
    """Bridge the white break in a C–H only with a remnant beyond the crossing."""
    hydrogens = [n for n in labels if n.label == "H"]
    if not hydrogens:
        return
    dots = [
        p for p in part if not p.curved and 0.57 * width < min(p.ext) and max(p.ext) < 1.65 * width
    ]
    for ix, e in enumerate(lines):
        if not (
            0.21 < e.length < 0.44 and abs(e.u[0]) < 0.04 and e.kind == "plain" and not e.double
        ):
            continue
        for start, end in ((e.a, e.b), (e.b, e.a)):
            u = (end - start) / e.length
            matches = [
                n
                for n in hydrogens
                if 0.88 < (n.xy - start) @ u < 1.14 and abs((n.xy - start) @ perp(u)) < 0.04
            ]
            if len(matches) != 1:
                continue
            tips = [
                p
                for p in dots
                if 0.52 < (p.mid - start) @ u < 0.77 and abs((p.mid - start) @ perp(u)) < 0.025
            ]
            if len(tips) != 1:
                continue
            tip = tips[0]
            if not any(
                abs(k.u @ u) < 0.64
                and abs((k.mid - (tip.mid + end) / 2) @ perp(k.u)) < 0.09
                and abs((k.mid - (tip.mid + end) / 2) @ k.u) < k.length / 2
                for k in lines
            ):
                continue
            lines[ix] = replace(e, a=start, b=tip.mid, ids=(*e.ids, tip.idx))
            notes.append(f"Check interrupted axial H at path {e.ids[0]} and tip {tip.idx}.")
            break


def centre_terminal_pairs(lines, labels, raw, notes):
    """Recover a terminal C=C when one offset flank extends into a tight ring angle.

    Two untouched bonds must already define the joint on the centre line.
    The distal tips must be flush and free of labels and other inked bonds.
    """
    for i, e in enumerate(lines):
        if e.kind != "plain" or e.double not in ("left", "right") or len(e.ids) != 2:
            continue
        r, s = (raw.get(k) for k in e.ids)
        if (
            not r
            or not s
            or not (0.92 < s.length < r.length < 1.53 and 0.095 < r.length - s.length < 0.31)
        ):
            continue
        if abs(r.u @ s.u) < 0.9996 or not 0.13 < abs((s.mid - r.mid) @ perp(r.u)) < 0.23:
            continue
        for base, tip in ((r.a, r.b), (r.b, r.a)):
            u = unit(tip - base)
            far = max((s.a, s.b), key=lambda a: a @ u)
            if abs((far - tip) @ u) > 0.025:
                continue
            end = (tip + far) / 2
            if any(norm(n.xy - end) < 0.52 for n in labels):
                continue
            candidates = []
            occupied = False
            for q in lines:
                if e is q:
                    continue
                for pt in (q.a, q.b):
                    if norm(pt - end) < 0.24:
                        occupied = True
                    if (
                        norm(pt - base) < 0.43
                        and 0.83 < (end - pt) @ u < 1.31
                        and abs((end - pt) @ perp(u)) < 0.055
                    ):
                        candidates.append((q, pt))
            if occupied or len(candidates) != 2:
                continue
            (p, x), (q, y) = candidates
            if p is q or norm(x - y) > 0.10 or abs(p.u @ q.u) > 0.98:
                continue
            lines[i] = replace(e, a=(x + y) / 2, b=end, double="center")
            notes.append(f"Review terminal double bond {e.ids[0]} at the acute joint.")
            break


def overrun(lines, labels, notes):
    """Trim a mitred carbonyl where one flank runs along an existing bond."""
    for i, e in enumerate(lines):
        if not (e.kind == "plain" and 1.32 < e.length < 2.0):
            continue
        for q in lines:
            if not (
                0.32 < q.length < 0.78
                and q.kind == "plain"
                and q.color == e.color
                and abs(e.u @ q.u) > 0.999
                and 0.12 < abs((e.mid - q.mid) @ perp(q.u)) < 0.22
            ):
                continue
            start, end = (e.a, e.b) if (e.b - e.a) @ (q.mid - e.mid) > 0 else (e.b, e.a)
            tail, tip = (q.a, q.b) if norm(q.b - end) < norm(q.a - end) else (q.b, q.a)
            v = (end - start) / e.length
            mid = (tip + end) / 2
            if abs(v @ (tip - end)) > 0.028 or not any(
                n.label == "O"
                and 0.24 < (n.xy - mid) @ v < 0.50
                and abs((n.xy - mid) @ perp(v)) < 0.05
                for n in labels
            ):
                continue
            joint = tail + (end - tip) / 2
            # Both a preceding edge under the long flank and a second ring edge are required.
            matches = [
                (k, x, y)
                for k in lines
                if k is not e and k is not q
                for x, y in ((k.a, k.b), (k.b, k.a))
                if norm(x - joint) < 0.16 and abs((x - mid) @ perp(v)) < 0.06
            ]
            if (
                len(matches) != 2
                or not any(norm(y - start) < 0.13 for _, _, y in matches)
                or norm(matches[0][1] - matches[1][1]) > 0.095
            ):
                continue
            lines[i] = replace(e, a=tail + end - tip, b=end)
            notes.append(f"Review overlapping carbonyl stroke {e.ids[0]} at a narrow ring angle.")
            break


def split_mitres(part, raw, width, notes):
    """Undo outlines sharing a split, mitred end in a straight chain."""
    from .ink import Stroke

    # A short bond leaving the thick edge of a perspective drawing may
    # have a bevel at the wide junction. Require a square free end and
    # both a bold edge and a flared edge meeting at the far end.
    heavy = [
        e for e in raw.values() if e and max(e.w0, e.w1) > 2.4 * width and 0.75 < e.length < 1.2
    ]
    if len(heavy) >= 2:
        for p in part:
            if p.curved or len(p.xy) != 5 or raw.get(p.idx) is not None:
                continue
            for k in range(5):
                c, d, _, _, _ = np.roll(p.xy, -k, axis=0)
                if not 0.8 * width < norm(c - d) < 1.2 * width:
                    continue
                a = (c + d) / 2
                far = p.xy[np.argmax(np.linalg.norm(p.xy - a, axis=1))]
                if not 0.42 < norm(a - far) < 0.90 or abs(unit(d - c) @ unit(a - far)) > 0.24:
                    continue
                tips = [(e, t) for e in heavy for t in (e.a, e.b) if norm(t - far) < 0.265]
                if len(tips) == 1:
                    # A bevel can also overhang a single bold alkene
                    # endpoint. Require an orthogonal second bond at the
                    # exact thickness of the bevel, with a shared corner.
                    edge, end = tips[0]
                    other = [
                        t
                        for t in heavy
                        if t is not edge and min(norm(end - x) for x in (t.a, t.b)) < 0.16
                    ]
                    if (
                        len(other) == 1
                        and min(edge.w0, edge.w1) > 1.75 * width
                        and min(other[0].w0, other[0].w1) > 1.75 * width
                        and abs(unit(a - end) @ edge.u) < 0.3
                        and abs(unit(a - end) @ unit(d - c)) < 0.259
                        and norm(a - end) > 0.25
                        and norm(a - end) < 0.62
                        and abs(unit(a - end) @ other[0].u) > 0.85
                    ):
                        # Keep both branches at their existing joint.
                        raw[p.idx] = Stroke((p.idx,), a, end, p.color, width, width)
                        notes.append(f"Review short beveled stem at path {p.idx}.")
                        break
                if len(tips) != 2 or norm(tips[0][1] - tips[1][1]) > 0.18:
                    continue
                if sum(min(e.w0, e.w1) > 1.8 * width for e, _ in tips) != 1:
                    continue
                end = (tips[0][1] + tips[1][1]) * 0.5
                if abs(unit(d - c) @ unit(a - end)) < 0.15:
                    raw[p.idx] = Stroke((p.idx,), a, end, p.color, width, width)
                    notes.append(f"Review bevel at the heavy edge, path {p.idx}.")
                    break
    strokes = {
        i: e
        for i, e in raw.items()
        if e
        and 0.55 < e.length < 1.35
        and 0.44 * width < min(e.w0, e.w1)
        and 0.72 * width < max(e.w0, e.w1) < 1.36 * width
    }
    tips = [(i, e, p) for i, e in strokes.items() for p in (e.a, e.b)]
    for p in part:
        if p.curved or len(p.xy) != 5 or raw.get(p.idx) is not None:
            continue
        ds = np.linalg.norm(np.roll(p.xy, -1, axis=0) - p.xy, axis=1)
        if not (1.69 < max(ds) < 2.2 and sum(ds > 0.66) == 3 and sum(ds < 0.09) == 2):
            continue
        # At one end a cap coincides with a bond end. At the other the
        # extra tail overlays an adjacent edge all the way to its far tip.
        v = np.roll(p.xy, -int(ds.argmax()) - 1, axis=0)
        for q in (v, v[::-1]):
            tail, j, inner, c, d = q
            a = (c + d) / 2
            if not (
                0.72 < norm(tail - j) < 1.16
                and norm(inner - j) < 0.06
                and 0.83 < norm(j - a) < 1.15
                and 0.78 * width < norm(c - d) < 1.7 * width
            ):
                continue
            if not any(norm(a - pt) < 0.034 for _, _, pt in tips):
                continue
            other = [
                (e, pt)
                for _, e, pt in tips
                if norm(pt - j) < 0.056
                and norm(2 * e.mid - pt - tail) < 0.083
                and abs(e.u @ (a - j)) / norm(a - j) > 0.995
            ]
            if len(other) != 1:
                continue
            raw[p.idx] = Stroke((p.idx,), a, j, p.color, width, width)
            notes.append(f"Review shared contour {p.idx} along the neighbouring bond.")
            break
    # Two collinear paths occasionally share a cut displaced from the
    # incoming branch. Require equal recovered lengths and a visible
    # junction across the opposite side of a three-membered ring.
    for i, e, p in tips:
        if not (1.135 < e.length < 1.32):
            continue
        pairs = [
            (j, r, q)
            for j, r, q in tips
            if 0.67 < r.length < 0.87
            and norm(p - q) < 0.063
            and (e.mid - p) @ (r.mid - q) < 0
            and abs(e.u @ r.u) > 0.999
        ]
        if len(pairs) != 1:
            continue
        j, r, q = pairs[0]
        a, b = 2 * e.mid - p, 2 * r.mid - q
        joints = [
            (k, o, t)
            for k, o, t in tips
            if len({i, j, k}) == 3
            and 0.11 < norm(t - p) < 0.32
            and abs((t - p) @ perp(e.u)) < 0.042
            and 0.91 < norm(a - t) < 1.09
            and 0.91 < norm(b - t) < 1.09
        ]
        if len(joints) != 1:
            continue
        k, o, t = joints[0]
        far = o.mid * 2 - t
        if not any(
            norm(v - b) < 0.058 and norm(h.mid * 2 - v - far) < 0.083
            for n, h, v in tips
            if n not in (i, j, k)
        ):
            continue
        joint = t + (perp(e.u) @ (p - t)) * perp(e.u)
        raw[i] = replace(e, a=a, b=joint)
        raw[j] = replace(r, a=joint, b=b)
        notes.append(f"Shared junction of ring bonds {i} and {j} checked against the third edge.")


def clipped_hetero(lines, labels, notes):
    """A short bond clipped near a narrow tetrahedral wedge.

    Require an exact second shaft at the visible tip, a uniquely aligned
    remnant, and a unique printed O or N at the expected distance.
    """
    groups = [n for n in labels if n.label in {"N", "O"}]
    for wedge in lines:
        if wedge.kind != "wedge":
            continue
        site = wedge.a
        if sum(min(norm(t - site) for t in (e.a, e.b)) < 0.056 for e in lines) != 2:
            continue
        options = []
        for i, e in enumerate(lines):
            if e.kind != "plain" or e.double or not 0.246 < e.length < 0.59:
                continue
            for start, end in ((e.a, e.b), (e.b, e.a)):
                if not 0.184 < norm(start - site) < 0.365:
                    continue
                u = unit(end - start)
                if (start - site) @ u < 0.174 or abs((site - start) @ perp(u)) > 0.046:
                    continue
                if any(
                    min(norm(pt - start) for pt in (z.a, z.b)) < 0.18 for z in lines if z is not e
                ):
                    continue
                for n in groups:
                    if (
                        0.914 < norm(n.xy - site) < 1.093
                        and 0.22 < (n.xy - end) @ u < 0.52
                        and abs((n.xy - site) @ perp(u)) < 0.056
                    ):
                        options.append((i, e, end))
        if len(options) == 1:
            i, e, end = options[0]
            lines[i] = replace(e, a=site.copy(), b=end)
            notes.append(
                f"Check clipped heteroatom bond at path {e.ids[0]} beside wedge {wedge.ids[0]}."
            )


def coincident_ends(lines):
    """Explicit joints in overlapping line art take precedence over nearby labels."""
    tips = [
        (e.ids, j, p)
        for e in lines
        if e.kind == "plain" and not e.double and e.length > 0.43
        for j, p in enumerate((e.a, e.b))
    ]
    if not tips:
        return set()
    xy = np.asarray([p for _, _, p in tips])
    return {
        (ids, j)
        for ids, j, p in tips
        if np.count_nonzero(np.sum((xy - p) ** 2, axis=1) < 0.058**2) > 1
    }
