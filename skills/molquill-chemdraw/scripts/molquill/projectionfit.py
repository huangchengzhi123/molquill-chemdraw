"""Stereochemical hypotheses for compact cages with visible overpasses.

Only run after the stroke reader has recovered the missing portions of
crossing bonds. A projection alone admits a mirror image. Require
consistent depth at every explicit overpass, repeated geometries, and
agreement with separately printed stereomarks. Never propagate a proposed
configuration to an acyclic centre or one with a wavy bond.
"""

from collections import defaultdict

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdDistGeom

from .parity import wedge_sign


def intersection(a, b, c, d):
    m = np.column_stack((b - a, c - d))
    if abs(np.linalg.det(m)) < 0.055:
        return None
    t = np.linalg.solve(m, c - a)
    if t.min() <= 0.041 or t.max() >= 0.959:
        return None
    return t


def _fits(m, xy, cross, sites, *, trials=18, arms=(), triangle=()):
    near = {i for r in m.GetRingInfo().AtomRings() if set(r).intersection(sites) for i in r}
    anchor = near | {
        a.GetIdx()
        for i in near
        for a in m.GetAtomWithIdx(i).GetNeighbors()
        if a.GetAtomicNum() != 1
    }
    # Do not fit the camera to a substituent and then use its direction
    # as an independent test. Axial bonds are often drawn extra long.
    ix = sorted(anchor - {j for i, j in arms})
    if max(ix) >= len(xy) or len(ix) < 7:
        return
    weights = np.array([1.0 if a in near else 0.56 for a in ix])
    target = xy[ix] * np.array([1.0, -1.0])
    target -= np.average(target, axis=0, weights=weights)
    fixed = {
        a.GetIdx(): int(a.GetChiralTag())
        for a in m.GetAtoms()
        if a.GetIdx() in near and a.GetChiralTag()
    }
    t = Chem.Mol(m)
    t.RemoveAllConformers()
    for bond in t.GetBonds():
        bond.SetBondDir(Chem.BondDir.NONE)
    t = Chem.AddHs(t)
    p = rdDistGeom.ETKDGv3()
    p.randomSeed = 68423
    p.maxIterations = 40
    p.numThreads = 1
    p.useSmallRingTorsions = True
    with rdBase.BlockLogs():
        seeds = list(rdDistGeom.EmbedMultipleConfs(t, trials, p))
    for seed in seeds:
        xyz = t.GetConformer(seed).GetPositions()
        xyz -= np.average(xyz[ix], axis=0, weights=weights)
        # Estimate two orthogonal camera axes by taking the polar factor
        # of the least-squares transform. Fit one common positive scale.
        x = xyz[ix]
        transform = np.linalg.lstsq(x * weights[:, None], target * weights[:, None], rcond=None)[0]
        u, s, v = np.linalg.svd(transform, full_matrices=False)
        if s[-1] < 0.12 * s[0]:
            continue
        axes = u @ v
        face = xyz @ axes
        scale = ((face[ix] * target).sum(1) @ weights) / ((face[ix] ** 2).sum(1) @ weights)
        err = np.sqrt(np.average(((scale * face[ix] - target) ** 2).sum(1), weights=weights))
        if not 0 < scale < 1.86 or not err < 0.43:
            continue
        z = xyz @ np.cross(*axes.T) * scale
        gaps = []
        for i, j, rear_start, h in cross:
            ts = intersection(xy[i], xy[j], xy[rear_start], xy[h])
            if ts is None:
                break
            a, b = ts
            gaps.append(z[i] + a * (z[j] - z[i]) - z[rear_start] - b * (z[h] - z[rear_start]))
        if len(gaps) != len(cross) or min(gaps) < 0.24:
            continue
        if triangle and min(z[i] for i in triangle) < np.median(z[list(near)]) + 0.21:
            continue
        # Match the direction of each *visible* arm independently. A
        # foreshortened, nearly end-on ligand cannot choose an epimer.
        if any(not _direction(face[j] - face[i], xy[j] - xy[i], scale) for i, j in arms):
            continue
        Chem.AssignStereochemistryFrom3D(t, seed)
        if any(int(t.GetAtomWithIdx(i).GetChiralTag()) != tag for i, tag in fixed.items()):
            continue
        marks = tuple(int(t.GetAtomWithIdx(i).GetChiralTag()) for i in sites)
        if set(marks) <= {1, 2}:
            yield marks, float(err), list(map(float, gaps))


def _choose_bonds(mol, sketch, xy, sites):
    reserved = {frozenset((i, j)) for i, j, e in sketch.links if e.kind in ("hash", "wedge")}
    options = {}
    for i in sites:
        choices = []
        for j, e in sketch.nodes[i].edges:
            if e.double or e.kind not in ("plain", "bold") or frozenset((i, j)) in reserved:
                continue
            area = abs(wedge_sign(mol, xy, i, j, "wedge"))
            if area < 0.22:
                continue
            score = (
                area + 0.5 * (j not in sites) + 0.48 * (e.kind != "bold") + 0.33 * min(e.length, 1)
            )
            choices.append((score, j))
        options[i] = sorted(choices, reverse=True)
    selected = {}

    def visit(order):
        if not order:
            return True
        i = order[0]
        for _, j in options[i]:
            if selected.get(j) == i:
                continue
            selected[i] = j
            if visit(order[1:]):
                return True
            del selected[i]
        return False

    if not visit(sorted(sites, key=lambda i: len(options[i]))):
        raise ValueError("Ambiguous wedge placement on projected cage.")
    return selected


def _direction(predicted, observed, scale):
    d = np.linalg.norm(predicted)
    p = observed * np.array([1.0, -1.0])
    return d * scale > 0.16 and predicted @ p > 0.56 * d * np.linalg.norm(p)


def _raised_arms(sketch):
    arms = []
    for i, n in enumerate(sketch.nodes):
        if n.perspective != "raised_substituent":
            continue
        side = [
            (i, j)
            for j, e in n.edges
            if not e.double and sketch.nodes[j].label in ("O", "OMs", "H")
        ]
        if (
            not side
            or sum(e.kind == "bold" for j, e in n.edges) != 2
            or len(n.edges) != 2 + len(side)
        ):
            raise ValueError("Missing foreground neighbours at an axial substituent.")
        arms.extend(side)
    return arms


def _depth_check(m, sketch, cross, sites):
    if len(cross) >= 2 and len({(i, j) for i, j, a, b in cross}) >= 2:
        return ()
    # One interrupted bond alone cannot determine a cage. Additionally
    # require a printed stereocentre on this polycycle, or a heavy triangular
    # face whose three atoms must project in front of the other rings.
    rings = m.GetRingInfo().AtomRings()
    foreground = {frozenset((a, b)) for a, b, e in sketch.links if e.kind == "bold"}
    if (
        len(cross) == 1
        and len(rings) >= 4
        and len(sites) >= 4
        and len(foreground) >= 3
        and any(e.overpass for _, _, e in sketch.links)
    ):
        anchors = {i for r in rings if set(r).intersection(sites) for i in r}
        if any(m.GetAtomWithIdx(i).GetChiralTag() for i in anchors):
            return ()
        triangles = [
            r
            for r in rings
            if len(r) == 3
            and set(r).intersection(cross[0][:2])
            and all(frozenset((r[k - 1], r[k])) in foreground for k in range(3))
        ]
        if len(triangles) == 1:
            return triangles[0]
    raise ValueError("Insufficient depth constraints for an automatic cage assignment.")


def infer(mol, sketch):
    xy = np.array([n.xy for n in sketch.nodes])
    cross = []
    arms = _raised_arms(sketch)
    for a, b, e in sketch.links:
        if not e.rear:
            continue
        under = [
            (i, j, a, b)
            for i, j, f in sketch.links
            if (f.kind == "bold" or f.overpass)
            and len({i, j, a, b}) == 4
            and intersection(xy[i], xy[j], xy[a], xy[b]) is not None
        ]
        if len(under) != 1:
            raise ValueError("Unresolved rear stroke at a projected crossing.")
        cross.extend(under)
    if not cross or mol.GetNumAtoms() > 48:
        raise ValueError("Insufficient depth constraints for an automatic cage assignment.")
    potential = {
        int(s.centeredOn)
        for s in Chem.FindPotentialStereo(mol)
        if str(s.type) == "Atom_Tetrahedral" and str(s.specified) == "Unspecified"
    }
    sites = sorted(
        i
        for i in potential
        if i < len(xy)
        and mol.GetAtomWithIdx(i).GetAtomicNum() == 6
        and (
            sum(b.IsInRing() for b in mol.GetAtomWithIdx(i).GetBonds()) >= 3
            or any(k == i for k, _ in arms)
        )
        and not any(e.kind == "wavy" for j, e in sketch.nodes[i].edges)
    )
    if not 2 <= len(sites) <= 7:
        raise ValueError("Inspect the unresolved junctions in this cage.")
    triangle = _depth_check(mol, sketch, cross, sites)
    if any(i not in sites for i, j in arms):
        raise ValueError("Unresolved axial substituent.")
    fits = defaultdict(list)
    count = 72 if triangle else 36 if (arms or any(e.overpass for _, _, e in sketch.links)) else 18
    for marks, err, gaps in _fits(
        mol, xy, cross, sites, trials=count, arms=arms, triangle=triangle
    ):
        fits[marks].append((err, gaps))
    winners = sorted((min(rows), marks) for marks, rows in fits.items())
    if (
        not winners
        or len(fits[winners[0][1]]) < 3
        or (len(winners) > 1 and winners[1][0][0] - winners[0][0][0] < 0.13)
    ):
        raise ValueError("Crossing depths or stereomarks do not resolve one consistent cage.")
    (err, gaps), marks = winners[0]
    preferred = _choose_bonds(mol, sketch, xy, sites)
    for i, tag in zip(sites, marks, strict=True):
        mol.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.values[tag])
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if any(not mol.GetAtomWithIdx(i).GetChiralTag() for i in sites):
        raise ValueError("Lost a provisional stereocentre on the cage.")
    return [
        dict(
            vertex=i,
            outside=preferred[i],
            position="Projected bridgehead, check crossing order",
            overpasses=cross,
            projected_arms=arms,
            front_triangle=list(triangle),
            depth_gaps=np.round(gaps, 3).tolist(),
            fit_rms=round(err, 4),
            consistent_fits=len(fits[marks]),
        )
        for i in sites
    ]
