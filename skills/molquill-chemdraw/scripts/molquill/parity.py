"""Independent geometric checks for interpreted strokes, before optical export.

Check the local orientation of each source wedge individually. For a terminal
implicit H the centre is the fourth point. With four drawn ligands translate
the first three by the fourth. Use a right-handed frame (page y points down).
This tests consistency of the interpreted marks, not the correctness of OCR.
"""

from collections import defaultdict

import numpy as np
from rdkit import Chem

from .ink import perp, unit


def wedge_sign(mol, xy, center, target, sense):
    atom = mol.GetAtomWithIdx(center)
    ids = [a.GetIdx() for a in atom.GetNeighbors()]
    if target not in ids or len(ids) not in (3, 4):
        raise ValueError("Expected a three- or four-neighbour wedge centre.")
    xyz = np.zeros((4, 3))
    for i, j in enumerate(ids):
        xyz[i, :2] = unit(xy[j] - xy[center]) * [1, -1]
    xyz[ids.index(target), 2] = 1 if sense == "wedge" else -1
    return float(np.linalg.det(xyz[:3] - xyz[3]))


def check_local(mol, xy, wedges):
    points = np.array(xy)
    groups = defaultdict(list)
    issues = []
    for a, b, k, path in wedges:
        if k not in ("wedge", "hash"):
            continue
        atom = mol.GetAtomWithIdx(a)
        tag = atom.GetChiralTag()
        if tag == Chem.ChiralType.CHI_UNSPECIFIED:
            continue
        score = wedge_sign(mol, points, a, b, k)
        match = (tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW) == (score < 0)
        groups[a].append(
            dict(
                mark=k,
                path=path,
                target=b,
                oriented_volume=round(score, 5),
                consistent=bool(match) if abs(score) >= 0.065 else None,
            )
        )
    for a, group in groups.items():
        readings = [v["consistent"] for v in group if v["consistent"] is not None]
        if not readings:
            issues.append(f"Degenerate wedge geometry at vertex {a}.")
        elif not all(readings):
            issues.append(f"Conflicting stereobond directions at vertex {a}.")
    double = []
    for d in mol.GetBonds():
        style = d.GetStereo()
        if style not in (
            Chem.BondStereo.STEREOE,
            Chem.BondStereo.STEREOZ,
            Chem.BondStereo.STEREOCIS,
            Chem.BondStereo.STEREOTRANS,
        ):
            continue
        neighbors = list(d.GetStereoAtoms())
        if len(neighbors) != 2:
            raise ValueError("Unclear substituents at a specified double bond.")
        a, b = d.GetBeginAtomIdx(), d.GetEndAtomIdx()
        normal = perp(unit(points[b] - points[a]))
        sides = []
        ambiguous = False
        for end, ref in zip((a, b), neighbors, strict=True):
            branches = [
                n.GetIdx()
                for n in mol.GetAtomWithIdx(end).GetNeighbors()
                if n.GetIdx() not in (a, b)
            ]
            offsets = {i: float(normal @ unit(points[i] - points[end])) for i in branches}
            if ref not in offsets:
                raise ValueError("Double bond traversed with a disconnected ligand.")
            if (
                min(map(abs, offsets.values())) < 0.12
                or len(offsets) == 2
                and np.prod(list(offsets.values())) > 0
            ):
                ambiguous = True
            sides.append(offsets[ref])
        trans = style in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS)
        consistent = trans == (sides[0] * sides[1] < 0)
        if ambiguous or not consistent:
            issues.append(f"Inconsistent or ambiguous E/Z geometry at vertices {a}, {b}.")
        double.append(
            dict(
                atoms=[a, b],
                ligands=neighbors,
                signed_sines=[round(x, 5) for x in sides],
                consistent=bool(consistent and not ambiguous),
            )
        )
    return {
        "wedges": [{"vertex": i, "checks": items} for i, items in groups.items()],
        "double_bonds": double,
        "issues": issues,
    }
