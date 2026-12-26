"""Separate a charge-marked alkoxyborohydride from a hydride-transfer arrow."""

import numpy as np

from .cageink import Repair
from .ink import norm, perp, unit
from .schema import Vector


def _minus(parts, bond, xy):
    for p in parts:
        if not 0.34 < norm(p.mid / bond - xy) < 0.93:
            continue
        if not 0.41 < min(p.ext) / bond < max(p.ext) / bond + 0.01 < 0.78:
            continue
        if min(p.ext) < 0.85 * max(p.ext) or not 0.18 < p.density < 0.52:
            continue
        for m in parts:
            if (
                m.density > 0.78
                and 0.31 < m.ext[0] / p.ext[0] < 0.69
                and m.ext[1] < 0.18 * p.ext[1]
                and norm(p.mid - m.mid) < 0.06 * bond
            ):
                yield p.idx, m.idx


def _ink(parts, bond, a, b):
    axis = unit(b - a)
    for p in parts:
        v = p.mid / bond - a
        if (
            0.19 < v @ axis < norm(b - a) - 0.18
            and abs(v @ perp(axis)) < 0.075
            and 0.059 < max(p.ext) / bond < 0.52
        ):
            yield p


def _arc(p, rgb, dims, bond, factor):
    x, y = p.lo.astype(int)
    w, h = p.ext.astype(int)
    tone = rgb[y : y + h, x : x + w][p.mask]
    if not (
        0.53 * bond < min(w, h) < max(w, h) < 2.36 * bond
        and np.mean(np.ptp(tone, axis=1) > 59) > 0.58
    ):
        return None
    points = p.coords()
    v = np.linalg.svd(points - p.mid, full_matrices=False)[2][0]
    u = points @ v
    if (u - u.min() < bond * 0.22).sum() > (u.max() - u < bond * 0.22).sum():
        u = -u
    start, end = points[u.argmin()], points[u.argmax()]
    side = (points - start) @ perp(unit(end - start))
    height = np.percentile(side, 97) if np.median(side) > 0 else np.percentile(side, 3)
    if abs(height) < 0.12 * bond:
        return None
    sweep = 4 * np.degrees(np.arctan2(2 * height, norm(end - start)))
    if not 28 < abs(sweep) < 190:
        return None
    color = "#" + "".join(f"{int(z):02X}" for z in np.median(tone, axis=0))
    return Vector(
        kind="curved_arrow",
        start=(start / dims).tolist(),
        end=(end / dims).tolist(),
        color=color,
        sweep=float(sweep),
        head_length=0.34 * bond / factor,
        head_halfwidth=0.136 * bond / factor,
        line_width=0.064 * bond / factor,
    )


def borates(nodes, links, details, tokens, parts, mask, bond, rgb, factor, omit, vectors, trace):
    for i, n in enumerate(nodes):
        if n.label != "B" or n.charge or len(n.edges) > 2:
            continue
        a = n.xy
        signs = list(_minus(parts, bond, a))
        if len(signs) != 1:
            continue
        ligands = [
            j
            for j, q in enumerate(nodes)
            if q.label in ("O", "H", "OMe", "OEt")
            and q.glyph not in signs[0]
            and 0.82 < norm(q.xy - a) < 1.2
        ]
        if len(ligands) != 4 or sorted(nodes[j].label for j in ligands)[:2] != ["H", "O"]:
            continue
        attachments = {}
        for j in ligands:
            t = nodes[j]
            bars = list(_ink(parts, bond, a, t.xy))
            if t.label == "H":
                if len(bars) != 2 or max(max(p.ext) / bond for p in bars) > 0.22:
                    break
            elif len(bars) != 1 or np.ptp((bars[0].coords() / bond) @ unit(t.xy - a)) < 0.18:
                break
            attachments[j] = bars
        if len(attachments) != 4:
            continue
        h = next(j for j in ligands if nodes[j].label == "H")
        o = next(j for j in ligands if nodes[j].label == "O")
        if n.edges and any(j not in ligands for j, e in n.edges):
            continue
        repair = Repair(nodes, links, details, tokens, parts, mask, bond)
        arrows = []
        for p in parts:
            if norm(p.mid / bond - nodes[h].xy) > 0.965:
                continue
            vec = _arc(p, rgb, np.array(rgb.shape[1::-1]), bond, factor)
            if vec:
                arrows.append((p, vec))
        if len(arrows) != 1:
            continue
        p, vec = arrows[0]
        links[:] = [(j, k, e) for j, k, e in links if p.idx not in details[e.ids[0]]["components"]]
        omit.update(signs[0])
        omit.add(p.idx)
        vectors.append(vec)
        n.charge = -1
        repair.reset()
        for j, bars in attachments.items():
            repair.remove(i, j)
            repair.connect(
                i,
                j,
                ink=float(sum(np.ptp((t.coords() / bond) @ unit(nodes[j].xy - a)) for t in bars)),
                min_ink=0.12,
                parts=[q.idx for q in bars],
                proof="Bond strokes between printed borate ligands",
            )
        repair.reset()
        if len(nodes[o].edges) == 1:
            candidates = []
            for j, q in enumerate(nodes):
                if q.label != "C" or len(q.edges) != 2 or not 0.9 < norm(q.xy - nodes[o].xy) < 1.34:
                    continue
                bars = sorted(
                    _ink(parts, bond, q.xy, nodes[o].xy), key=lambda x: norm(x.mid / bond - q.xy)
                )
                if 3 <= len(bars) <= 7 and max(bars[-1].ext) > 1.18 * max(bars[0].ext):
                    candidates.append((j, bars))
            if len(candidates) != 1:
                raise ValueError("Unresolved attachment next to a borate.")
            j, bars = candidates[0]
            repair.connect(
                j,
                o,
                kind="hash",
                ink=repair.coverage(j, o),
                min_ink=0.28,
                parts=[t.idx for t in bars],
                proof="Progressively widening bars towards the alkoxy oxygen",
            )
            details[-1]["bars"] = len(bars)
            repair.reset()
        trace.setdefault("warnings", []).append(
            "Proposed borate. The broken B-H is treated as the pre-transfer bond. Check the original arrow and formal charge."
        )
        trace.setdefault("borate_hypotheses", []).append(
            dict(charge=list(signs[0]), boron=n.glyph, hydrogen=nodes[h].glyph, arrow=p.idx)
        )
