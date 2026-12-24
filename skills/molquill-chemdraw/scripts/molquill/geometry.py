"""Choose a compact 2D drawing. Keep one physical bond scale across an entire figure."""

from collections.abc import Iterator

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdCoordGen, rdDepictor

from .chemistry import Entry, canonical, check_scope, parse_smiles


def _rotate(xy, radians):
    c, s = np.cos(radians), np.sin(radians)
    return xy @ np.array([[c, s], [-s, c]])


def _orient(xy, edges):
    # Snap the dominant family of sp2 / zigzag directions onto a 30-degree grid.
    if len(edges) == 0:
        return xy
    d = xy[edges[:, 0]] - xy[edges[:, 1]]
    phase = np.angle(np.mean(np.exp(12j * np.arctan2(d[:, 1], d[:, 0])))) / 12
    if len(edges) == 1:
        phase = np.arctan2(d[0, 1], d[0, 0])
    options = []
    for k in range(6):
        trial = _rotate(xy, k * np.pi / 6 - phase)
        w, h = np.ptp(trial, axis=0)
        # Prefer a horizontal long axis. Avoid letting near-linear structures stand on end.
        penalty = 0.24 * w + 0.53 * h + 0.065 * w * h
        delta = trial[edges[:, 0]] - trial[edges[:, 1]]
        penalty += 0.15 * np.mean(abs(delta[:, 0]) < 0.015)
        options.append((penalty, trial))
    return min(options, key=lambda t: round(t[0], 5))[1]


def _edges(mol):
    return np.array(
        [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()], dtype=int
    ).reshape(-1, 2)


def _cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def _quality(points, edges, hetero):
    dist = np.linalg.norm(points[:, None] - points, axis=2)
    np.fill_diagonal(dist, np.inf)
    if len(edges):
        a, b = points[edges[:, 0]], points[edges[:, 1]]
        d = b - a
        length = np.linalg.norm(d, axis=1)
        if length.min() < 0.25 or length.max() > 3:
            raise ValueError("Degenerate bond coordinates")
        separated = (
            _cross(d[:, None], a[None] - a[:, None]) * _cross(d[:, None], b[None] - a[:, None])
        ) < -1e-7
        crossings = int(np.triu(separated & separated.T, 1).sum())
        t = np.sum((points[:, None] - a) * d, axis=2) / length**2
        gaps = np.linalg.norm(points[:, None] - a - t.clip(0, 1)[:, :, None] * d, axis=2)
        gaps[edges[:, 0], np.arange(len(edges))] = np.inf
        gaps[edges[:, 1], np.arange(len(edges))] = np.inf
        short = float(np.maximum(0, 0.55 - gaps).sum())
        strain = float(np.sum(abs(length - 1)))
        dist[edges[:, 0], edges[:, 1]] = np.inf
        dist[edges[:, 1], edges[:, 0]] = np.inf
    else:
        crossings = 0
        short = strain = 0.0
    spacing = 0.72 + 0.20 * hetero[:, None] + 0.20 * hetero
    crowding = float(np.triu(np.maximum(0, spacing - dist), 1).sum())
    w, h = np.ptp(points, axis=0)
    score = (
        1000 * crossings
        + 130 * short
        + 65 * crowding
        + 1.3 * strain
        + 0.12 * w
        + 0.19 * h
        + 0.018 * w * h
    )
    gap = float(dist.min())
    return score, {
        "crossings": crossings,
        "min_nonbonded_distance": round(gap, 2) if np.isfinite(gap) else None,
        "crowding": round(crowding, 3),
        "bond_proximity": round(short, 3),
    }


def _options(mol, keep, core) -> Iterator[tuple[str, Chem.Mol, np.ndarray]]:
    if keep:
        yield "source-2d", Chem.Mol(mol), np.zeros(2)
        return
    if core is not None:
        match = mol.GetSubstructMatch(core, useChirality=True)
        if not match:
            raise ValueError("Shared scaffold does not match every molecule")
        trial = Chem.Mol(mol)
        pairs = list(enumerate(match))
        rdDepictor.GenerateDepictionMatching2DStructure(trial, core, pairs)
        anchor = trial.GetConformer().GetPositions()[list(match), :2].mean(axis=0)
        yield "scaffold", trial, anchor
        return
    for mode in ["rings", "coordgen", "sampled"]:
        if mode == "coordgen" and (mol.GetNumAtoms() > 140 or mol.GetNumBonds() < 2):
            continue
        if mode == "sampled" and mol.GetNumBonds() < 8:
            continue
        trial = Chem.Mol(mol)
        try:
            if mode == "coordgen":
                rdCoordGen.AddCoords(trial)
            elif mode == "sampled":
                rdDepictor.Compute2DCoords(
                    trial,
                    forceRDKit=True,
                    nFlipsPerSample=3,
                    nSample=40,
                    sampleSeed=619,
                    permuteDeg4Nodes=True,
                )
            else:
                rdDepictor.Compute2DCoords(trial, forceRDKit=True, useRingTemplates=True)
        except (ValueError, RuntimeError):
            continue
        yield mode, trial, np.zeros(2)


def _normalise(trial, edges, mode, anchor, angle):
    xy = trial.GetConformer().GetPositions()[:, :2].copy()
    if not np.isfinite(xy).all():
        raise ValueError("Non-finite coordinates")
    if len(edges):
        lengths = np.linalg.norm(xy[edges[:, 0]] - xy[edges[:, 1]], axis=1)
        scale = np.median(lengths)
        if scale < 1e-5:
            raise ValueError("Missing 2D coordinates")
        xy = (xy - anchor) / scale
    if mode != "scaffold":
        xy -= (xy.max(axis=0) + xy.min(axis=0)) / 2
        if mode != "source-2d":
            xy = _orient(xy, edges)
        xy = _rotate(xy, np.deg2rad(angle))
        xy -= (xy.max(axis=0) + xy.min(axis=0)) / 2
    if np.max(np.abs(xy)) > 180:
        raise ValueError("Drawing is outside reasonable page bounds")
    return xy


def _pack_salt(mol, angle):
    """Give disconnected counterions and solvate molecules explicit label clearance."""
    indices = []
    parts = Chem.GetMolFrags(mol, asMols=True, fragsMolAtomMapping=indices)
    if len(parts) > 24:
        raise ValueError("Too many disconnected components. Consider a typeset formula.")
    blocks = []
    for part, ids in zip(parts, indices, strict=True):
        placed, _ = depict(part)
        coords = placed.GetConformer().GetPositions()[:, :2] / 1.5
        span = np.ptp(coords, axis=0) + np.array([2.45, 1.75])
        blocks.append((ids, coords, span))
    blocks.sort(key=lambda item: -len(item[0]))
    choices = []
    for cols in range(1, len(blocks) + 1):
        rows = [blocks[i : i + cols] for i in range(0, len(blocks), cols)]
        widths = [sum(x[2][0] for x in row) for row in rows]
        heights = [max(x[2][1] for x in row) for row in rows]
        w, h = max(widths), sum(heights)
        choices.append((w * h + 0.46 * (w - 1.85 * h) ** 2, rows, widths, heights))
    _, rows, widths, heights = min(choices, key=lambda c: c[0])
    xy = np.zeros((mol.GetNumAtoms(), 2))
    top = sum(heights) / 2
    for row, w, h in zip(rows, widths, heights, strict=True):
        x = -w / 2
        for ids, pts, span in row:
            xy[list(ids)] = pts + [x + span[0] / 2, top - h / 2]
            x += span[0]
        top -= h
    xy = _rotate(xy, np.deg2rad(angle))
    xy -= (xy.max(axis=0) + xy.min(axis=0)) / 2
    result = Chem.Mol(mol)
    result.RemoveAllConformers()
    conf = Chem.Conformer(len(xy))
    conf.Set3D(False)
    for i, (x, y) in enumerate(xy):
        conf.SetAtomPosition(i, (x * 1.5, y * 1.5, 0))
    result.AddConformer(conf)
    _, metrics = _quality(
        xy, _edges(mol), np.array([a.GetAtomicNum() != 6 for a in mol.GetAtoms()])
    )
    return result, {"layout": "components", **metrics}


def depict(mol, *, keep=False, core=None, angle=0):
    if not keep and len(Chem.GetMolFrags(mol)) > 1:
        if core is not None:
            raise ValueError("Scaffold alignment requires one connected molecule per cell")
        return _pack_salt(mol, angle)
    edges = _edges(mol)
    hetero = np.array([a.GetAtomicNum() != 6 for a in mol.GetAtoms()])
    candidates = []
    identity = canonical(mol)
    for mode, trial, anchor in _options(mol, keep, core):
        try:
            xy = _normalise(trial, edges, mode, anchor, angle)
            score, metrics = _quality(xy, edges, hetero)
            if canonical(trial) != identity:
                continue
            conf = trial.GetConformer()
            conf.Set3D(False)
            for idx, (x, y) in enumerate(xy):
                conf.SetAtomPosition(idx, (1.5 * x, 1.5 * y, 0))
            # Reject candidates that draw specified E/Z on the wrong side.
            if any(
                b.GetStereo() not in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY)
                for b in mol.GetBonds()
            ):
                chk = Chem.MolFromMolBlock(Chem.MolToMolBlock(trial))
                if chk is None or canonical(chk) != identity:
                    continue
            candidates.append((score, trial, {"layout": mode, **metrics}))
        except (ValueError, RuntimeError):
            continue
    if not candidates:
        raise ValueError("No valid 2D layout. Try a reviewed 2D molblock or remove the constraint.")
    _, result, report = min(candidates, key=lambda c: round(c[0], 4))
    return result, report


def _match_bond_pattern(mol, core):
    """Use equivalent Kekulé drawings only if no atom changes its total bond order."""
    match = mol.GetSubstructMatch(core, useChirality=True)
    template = Chem.Mol(core)
    target = Chem.Mol(mol)
    Chem.Kekulize(template, clearAromaticFlags=True)
    Chem.Kekulize(target, clearAromaticFlags=True)
    changes = [0] * mol.GetNumAtoms()
    fixed = {}
    for bond in core.GetBonds():
        if not bond.GetIsAromatic():
            continue
        i, j = match[bond.GetBeginAtomIdx()], match[bond.GetEndAtomIdx()]
        link = mol.GetBondBetweenAtoms(i, j)
        if not link.GetIsAromatic():
            return
        wanted = int(template.GetBondWithIdx(bond.GetIdx()).GetBondTypeAsDouble())
        diff = wanted - int(target.GetBondWithIdx(link.GetIdx()).GetBondTypeAsDouble())
        changes[i] += diff
        changes[j] += diff
        fixed[link.GetIdx()] = wanted
    if not any(changes):
        for idx, order in fixed.items():
            mol.GetBondWithIdx(idx).SetIntProp("_mqDrawOrder", order)


def arrange(entries: list[Entry], scaffold: str | None, *, scheme=False, highlight_changes=False):
    core = None
    if scaffold:
        mol = parse_smiles(scaffold)
        check_scope(mol)
        if mol.GetNumAtoms() < 2 or len(Chem.GetMolFrags(mol)) != 1:
            raise ValueError("Use one connected scaffold with at least two atoms")
        core, _ = depict(mol)
        if (
            scheme
            and sum(
                e.mol is not None and e.mol.HasSubstructMatch(core, useChirality=True)
                for e in entries
            )
            < 2
        ):
            raise ValueError("Reaction scaffold must match at least two structures")
    for index, e in enumerate(entries, 1):
        if e.mol is None:
            continue
        try:
            ref = core
            if scheme and core is not None and not e.mol.HasSubstructMatch(core, useChirality=True):
                ref = None
            e.mol, e.geometry = depict(e.mol, keep=e.item.keep_2d, core=ref, angle=e.item.rotate)
            if ref is not None:
                _match_bond_pattern(e.mol, ref)
                if highlight_changes:
                    shared = set(e.mol.GetSubstructMatch(ref, useChirality=True))
                    e.marks.update(set(range(e.mol.GetNumAtoms())) - shared)
                    e.marked_bonds.update(
                        b.GetIdx()
                        for b in e.mol.GetBonds()
                        if b.GetBeginAtomIdx() not in shared or b.GetEndAtomIdx() not in shared
                    )
        except (ValueError, RuntimeError) as exc:
            raise ValueError(f"Item {index}: {exc}") from exc
        g = e.geometry
        if g["crossings"] or g["crowding"] > 0.08 or g["bond_proximity"] > 0.06:
            e.warnings.append("Review crowded atoms or crossing bonds in the preview.")
