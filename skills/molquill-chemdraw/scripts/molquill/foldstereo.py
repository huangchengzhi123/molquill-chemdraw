"""Check local depth cues in a bridged chair, including mirror drawings."""

import numpy as np
from rdkit import Chem

from .parity import wedge_sign


def centres(mol, sketch, refs):
    r = {name[5:]: i for name, i in refs.items() if name.startswith("fold_")}
    n = sketch.nodes
    xy = np.array([v.xy for v in n])
    out = []

    def impose(site, target, depth, rule, outside=None):
        i, j = r[site], r[target]
        atom = mol.GetAtomWithIdx(i)
        if any(b.GetBondType() != Chem.BondType.SINGLE for b in atom.GetBonds()):
            return
        if atom.GetDegree() not in (3, 4):
            raise ValueError("Unexpected number of neighbours in a chair.")
        if any(a.GetIdx() >= len(n) for a in atom.GetNeighbors()):
            raise ValueError("Unclear condensed group in a chair.")
        vol = wedge_sign(mol, xy, i, j, depth)
        if abs(vol) < 0.18:
            raise ValueError("Ambiguous relative depth at a chair junction.")
        tag = Chem.ChiralType.CHI_TETRAHEDRAL_CW if vol < 0 else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
        if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            if tag != atom.GetChiralTag():
                raise ValueError(f"Visible wedge disagrees with the near face at vertex {i}.")
            return
        atom.SetChiralTag(tag)
        out.append(
            dict(
                vertex=i,
                outside=j if outside is None else outside,
                position=rule,
                ligands=[a.GetIdx() for a in atom.GetNeighbors()],
                depth_target=j,
                depth=depth,
                volume=round(vol, 5),
            )
        )

    impose("joint", "near", "wedge", "Short foreground bridge")
    # In a short rigid bicycle the three connecting paths appear in
    # reverse order at the other bridgehead. A local taper towards a
    # methyl is insufficient on its own. Verify the oriented paths.
    impose("head", "axialMe", "wedge", "Printed methyl taper at the second bridgehead")
    from .chairs import _tag

    def clockwise(key, order):
        atom = mol.GetAtomWithIdx(r[key])
        indices = [r[j] for j in order]
        if set(indices) != {x.GetIdx() for x in atom.GetNeighbors()}:
            raise ValueError("Unverified bridge path.")
        return _tag(atom, indices, True) == atom.GetChiralTag()

    if clockwise("joint", ["top", "rear", "near", "hip"]) == clockwise(
        "head", ["corner", "cap", "near", "axialMe"]
    ):
        raise ValueError("The path order at the two bridgeheads is inconsistent.")
    impose("cap", "elbow", "hash", "Distal return behind the upright", r["capH"])
    crown = r["crown"]
    tips = [j for j, e in n[crown].edges if j not in (r["top"], r["turn"])]
    if len(tips) == 2:
        if all(n[j].label == "Me" for j in tips):
            pass
        else:
            me = [j for j in tips if n[j].label == "Me"]
            if len(me) != 1:
                raise ValueError("Check the two upper substituents in the folded ring.")
            impose("crown", "turn", "wedge", "Near edge of the five-ring", me[0])
    hip = r["hip"]
    turns = [j for j, e in n[hip].edges if j not in (r["joint"], r["turn"]) and n[j].label == "H"]
    if turns:
        impose("hip", "turn", "wedge", "Printed H beside the near edge of the five-ring", turns[0])
    if "pendant" in r:
        impose("near", "pendant", "hash", "Axial group on the front of a short bridge")
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    for s in [r["top"], r["head"], *[m["vertex"] for m in out]]:
        if not int(mol.GetAtomWithIdx(s).GetChiralTag()):
            raise ValueError(f"Projected stereocentre {s} did not survive assignment.")
    return out
