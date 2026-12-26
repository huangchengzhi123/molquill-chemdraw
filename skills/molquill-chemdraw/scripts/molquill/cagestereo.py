"""Provisional configuration of repeated bridged perspectives.

Use local ligand order, not CIP labels. A shared face on the near side
of the projection induces the same cyclic order round the outer circuit.
The crossed rear path lies behind that circuit. Do not propagate stereo to
an open or flattened side chain or through an unmarked ring junction.
"""

from rdkit import Chem

from .chairs import _tag


def projected_centres(mol, sketch):
    if any(e.rear for _,_,e in sketch.links):
        from .projectionfit import infer
        return infer(mol,sketch)
    n = sketch.nodes
    refs = {a.perspective: i for i, a in enumerate(n) if a.perspective}
    if not refs:
        return []
    if len(refs) != sum(bool(a.perspective) for a in n):
        raise ValueError("Overlapping perspective frames in a single structure.")
    if "fold_joint" in refs:
        from .foldstereo import centres

        return centres(mol, sketch, refs)
    if "bridgeHead" in refs:
        from .bridgeink import centres

        return centres(mol, sketch, refs)
    needed = (
        "far",
        "upper",
        "lower",
        "front",
        "flank",
        "top",
        "remote",
        "foot",
        "above",
        "below",
        "flankH",
        "substituent",
        "methyl",
    )
    if not all(k in refs for k in needed):
        raise ValueError("Fragmented perspective with missing bridge vertices.")
    far, upper, lower, front, flank, top, remote, foot, above, below, _, side, me = map(
        refs.get, needed
    )
    ring = [far, upper, lower, front, flank, top]
    forward = n[front].xy[0] > n[flank].xy[0]
    out = []

    def impose(i, order, to, same, feature):
        atom = mol.GetAtomWithIdx(i)
        actual = {a.GetIdx() for a in atom.GetNeighbors()}
        if len(order) != len(actual) or actual != set(order) or to not in actual:
            raise ValueError("Unresolved branches at a projected bridge.")
        tag = _tag(atom, order, same == forward)
        if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            if atom.GetChiralTag() != tag:
                raise ValueError(f"Printed wedge at {i} contradicts the projection.")
            return
        atom.SetChiralTag(tag)
        out.append(dict(vertex=i, outside=to, position=feature, ligands=order))

    for k, third in enumerate([remote, above, below, foot, side]):
        i = ring[k]
        h = [j for j, _ in n[i].edges if n[j].label == "H"]
        order = [ring[k - 1], ring[k + 1], third, *h]
        to = h[0] if h else top if i == far else third
        impose(i, order, to, True, "shared near face")
    if "bridgeO" in refs:
        oxygen = refs["bridgeO"]
        impose(remote, [oxygen, far, foot, me], me, False, "rear oxygen bridge")
        tail = next((j for j, _ in n[oxygen].edges if j != remote), None)
        if tail not in (above, below):
            raise ValueError("Unresolved end of an oxygen bridge.")
        paths = [
            [upper, above, j, k, below, lower]
            for j, _ in n[above].edges
            if n[j].label == "C"
            for k, _ in n[below].edges
            if n[k].label == "C" and j != upper and k != lower and mol.GetBondBetweenAtoms(j, k)
        ]
        if len(paths) != 1:
            raise ValueError("No unique outer path at a bridged ring.")
        outer = paths[0]
        k = outer.index(tail)
        ext = [v for v, _ in n[tail].edges if v not in outer and v != oxygen]
        impose(
            tail, [outer[k - 1], outer[k + 1], *ext, oxygen], oxygen, False, "oxygen return path"
        )
        # The near cap is identifiable when a broad bond crosses the
        # interrupted path. The opposite cap requires a printed H mark.
        for k in (2, 3):
            cap = outer[k]
            if abs(outer.index(tail) - k) != 1:
                continue
            if any(e.double for _, e in n[cap].edges):
                continue
            h = [j for j, e in n[cap].edges if n[j].label == "H" and e.kind == "hash"]
            if "foreground" not in refs and not h:
                continue
            other = [j for j, _ in n[cap].edges if j not in outer and j not in h]
            if len(other) != 1 or n[other[0]].label not in ("O", "N"):
                continue
            impose(
                cap, [outer[k - 1], outer[k + 1], *other, *h], other[0], False, "folded end of cap"
            )
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if any(not int(mol.GetAtomWithIdx(a["vertex"]).GetChiralTag()) for a in out):
        raise ValueError("Unvalidated stereochemical assignment in a bridged projection.")
    return out
