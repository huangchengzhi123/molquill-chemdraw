"""Use corroborating PDF linework for placement, never for assigning chemical identity."""

from collections import defaultdict

import numpy as np

from .abbreviations import groups
from .chemistry import resolve


def letter_scale(image, item, coords, bond, *, centers=None):
    """Estimate cap height at known label anchors, ignoring subscripts and the rest of the page."""
    import cv2

    if not bond or bond < 18:
        return None
    image = image.convert("L")
    original = max(image.size)
    image.thumbnail((1800, 1800))
    ratio = max(image.size) / original
    b = bond * ratio
    if b < 18:
        return None
    binary = (np.asarray(image) < 145).astype(np.uint8)
    _, _, stats, centres = cv2.connectedComponentsWithStats(binary)
    keep = np.flatnonzero(
        (stats[:, 3] > 0.16 * b)
        & (stats[:, 3] < 0.84 * b)
        & (stats[:, 2] < 0.8 * b)
        & (stats[:, 2] > 0.065 * b)
    )
    if len(keep) == 0 or len(keep) > 1800:
        return None
    m = resolve(item).mol
    fragments = groups(m, item.abbreviate)
    hidden = {i for group in fragments for i in group.members}
    labels = {group.anchor: group.label[:1] for group in fragments}
    observations = []
    for atom in m.GetAtoms():
        i = atom.GetIdx()
        element = labels.get(i, "" if i in hidden else atom.GetSymbol())
        if element not in ("N", "O", "F", "S", "P", "B") and not (i in labels and element == "C"):
            continue
        distance = np.linalg.norm(centres[keep] - coords[i] * ratio, axis=1) / b
        k = np.argmin(distance)
        if distance[k] > 0.22:
            continue
        x, y, w, h, area = stats[keep[k]]
        if not (0.36 < w / h < 1.37 and 0.075 < area / (w * h) < 0.79):
            continue
        cap = 0.75 if element in ("C", "O", "S") else 0.725
        value = h / (cap * b)
        if 0.24 <= value <= 1.05:
            observations.append(value)
            if (
                centers is not None
                and i not in hidden
                and atom.GetDegree() == 1
                and not atom.GetFormalCharge()
                and not atom.GetIsotope()
                and element in ("O", "N", "F")
            ):
                measured = np.array([x + w / 2, y + h / 2]) / ratio
                delta = np.linalg.norm(measured - coords[i]) / bond
                if 0.035 < delta < 0.12:
                    centers[i] = measured
    if not observations:
        return None
    return round(float(np.median(observations)), 5)


def _anchors(lines, xy, bond, mol, blocked):
    starts, ends = lines[:, 0], lines[:, 1]
    estimates = defaultdict(list)
    widths = []
    n = 0
    for edge in mol.GetBonds():
        a, b = edge.GetBeginAtomIdx(), edge.GetEndAtomIdx()
        if a in blocked or b in blocked:
            continue
        d = xy[b] - xy[a]
        length = np.linalg.norm(d)
        if not 0.84 * bond < length < 1.16 * bond:
            continue
        u = d / length
        v = np.array([-u[1], u[0]])
        # Only accept long strokes with both endpoints at unlabelled carbon atoms.
        delta = np.stack((starts - xy[a], ends - xy[b]), axis=1)
        offset = delta @ v
        ok = (
            (np.max(np.abs(delta @ u), axis=1) < 0.145 * bond)
            & (np.max(np.abs(offset), axis=1) < 0.115 * bond)
            & (np.abs(offset[:, 0] - offset[:, 1]) < 0.055 * bond)
        )
        ids = np.flatnonzero(ok)
        if len(ids) not in (1, 2):
            continue
        selected = lines[ids]
        if len(ids) == 2:
            # Some PDFs express a stroked path as a filled outline. Recover its centre.
            width = abs(np.diff(offset[ids].mean(axis=1))[0]) / bond
            if not 0.012 <= width <= 0.095:
                continue
            widths.append(width)
        p, q = selected.mean(axis=0)
        estimates[a].append(p)
        estimates[b].append(q)
        n += 1
    return n, estimates, widths


def refine(part, source):
    """Return measured locations only when several unambiguous strokes support them."""
    item, xy, bond, wedges, doubles = part
    segments = source.info.get("pdf", {}).get("segments", [])
    if len(segments) < 3 or not bond:
        return part, {}
    lines = np.asarray(segments).reshape((-1, 2, 2))
    # PDFium rounds each page and crop edge outwards separately. Normalized
    # PDF coordinates therefore need the full-page scale, especially on tiny crops.
    origin = np.array(source.info["box"][:2])
    span = np.array(source.info["box"][2:]) - origin
    raw = np.array(source.info["page_size_pt"]) * (source.info["dpi"] / 72)
    lines = (origin + lines * span) * np.ceil(raw) - np.ceil(origin * raw)
    lengths = np.linalg.norm(lines[:, 0] - lines[:, 1], axis=1)
    lines = lines[(lengths > 0.86 * bond) & (lengths < 1.14 * bond)]
    if len(lines) < 3:
        return part, {}
    lines = np.concatenate((lines, lines[:, ::-1, :]))
    mol = resolve(item).mol
    labels = groups(mol, item.abbreviate)
    blocked = {idx for g in labels for idx in g.members}
    blocked.update(
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetAtomicNum() != 6 or a.GetFormalCharge() or a.GetIsotope()
    )
    n, estimates, widths = _anchors(lines, xy, bond, mol, blocked)
    if n < 3 or len(estimates) < 4:
        return part, {}
    indices = list(estimates)
    known = np.array([np.mean(v, axis=0) for v in estimates.values()])
    old = xy[indices]
    a, b = old.mean(axis=0), known.mean(axis=0)
    scale = np.sum((known - b) * (old - a)) / max(1.0e-9, np.sum((old - a) ** 2))
    fit = (xy - a) * scale + b
    residual = np.linalg.norm(known - fit[indices], axis=1) / bond
    if not 0.93 <= scale <= 1.07 or max(residual) > 0.064 or np.median(residual) > 0.032:
        return part, {}
    fit[indices] = known
    length = scale * bond
    # For a truncation against a label, the original bond direction is available
    # from the neighbouring ring vertices. A bisector is used only when the
    # observed third bond already agrees and the vertex is trigonal.
    for i in indices:
        atom = mol.GetAtomWithIdx(i)
        if not atom.GetIsAromatic() or atom.GetDegree() != 3:
            continue
        neighbours = [x.GetIdx() for x in atom.GetNeighbors()]
        measured = [k for k in neighbours if k in estimates]
        if len(measured) != 2:
            continue
        j = next(k for k in neighbours if k not in estimates)
        vector = fit[i] - np.mean(fit[measured], axis=0)
        target = fit[i] + vector * length / max(1.0e-9, np.linalg.norm(vector))
        if np.linalg.norm(fit[j] - target) < 0.072 * length and j in blocked:
            fit[j] = target
    info = {
        "matched_strokes": n,
        "located_carbons": len(indices),
        "median_residual_in_bonds": round(float(np.median(residual)), 5),
    }
    if len(widths) >= 3:
        info["outline_width_in_bonds"] = round(float(np.median(widths)) / scale, 5)
    return (item, fit, float(length), wedges, doubles), info
