"""Post-export molecular audit. No reference is ever used for recognition."""

from collections import Counter

from rdkit import Chem

from .chemistry import canonical, parse_smiles


def _molecule(text):
    if not isinstance(text, str) or not 1 <= len(text) <= 4096:
        raise ValueError("Provide a nonempty SMILES with at most 4096 characters")
    mol = parse_smiles(text)
    if mol.GetNumAtoms() > 240:
        raise ValueError("Expected a valid molecule with at most 240 atoms")
    if any(
        a.GetChiralTag()
        not in (
            Chem.ChiralType.CHI_UNSPECIFIED,
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
            Chem.ChiralType.CHI_TETRAHEDRAL_CW,
        )
        for a in mol.GetAtoms()
    ):
        raise ValueError("Only tetrahedral and ordinary alkene stereochemistry are supported.")
    before = sum(int(a.GetChiralTag()) != 0 for a in mol.GetAtoms())
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    mol = Chem.RemoveHs(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if before != sum(int(a.GetChiralTag()) != 0 for a in mol.GetAtoms()):
        raise ValueError(
            "An explicit stereocentre depends on atom maps. Check the reference SMILES."
        )
    # Always compare the same ordering when there are symmetric choices.
    return parse_smiles(canonical(mol))


def _planar(m):
    copy = Chem.Mol(m)
    Chem.RemoveStereochemistry(copy)
    return copy


def positions(m, order=None):
    """Local parity in the supplied index frame, independent of RDKit bond order.

    Compare local orientation instead of descriptor strings. Remote stereo
    changes can affect CIP priorities. A diagnostic index belongs to the
    reference canonical SMILES and is not the compound number in a scheme.
    """
    order = order or list(range(m.GetNumAtoms()))
    marks = {}
    for info in Chem.FindPotentialStereo(m):
        idx = int(info.centeredOn)
        if str(info.type) == "Atom_Tetrahedral":
            centre = m.GetAtomWithIdx(idx)
            tag = centre.GetChiralTag()
            key = ("tetrahedral", order[idx])
            neighbors = [order[n.GetIdx()] for n in centre.GetNeighbors()]
            parity = sum(a > b for i, a in enumerate(neighbors) for b in neighbors[i + 1 :]) % 2
            if tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CW):
                marks[key] = int(tag == Chem.ChiralType.CHI_TETRAHEDRAL_CW) ^ parity
            else:
                marks[key] = None
        elif str(info.type) == "Bond_Double":
            d = m.GetBondWithIdx(idx)
            pair = (d.GetBeginAtomIdx(), d.GetEndAtomIdx())
            key = ("double", *sorted(order[i] for i in pair))
            stereo = d.GetStereo()
            if stereo not in (
                Chem.BondStereo.STEREOE,
                Chem.BondStereo.STEREOZ,
                Chem.BondStereo.STEREOCIS,
                Chem.BondStereo.STEREOTRANS,
            ):
                marks[key] = None
                continue
            picked = list(d.GetStereoAtoms())
            if len(picked) != 2:
                continue
            parity = int(stereo in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS))
            for k, atom in enumerate(pair):
                adjacent = [
                    order[a.GetIdx()]
                    for a in m.GetAtomWithIdx(atom).GetNeighbors()
                    if a.GetIdx() != pair[1 - k]
                ]
                parity ^= int(order[picked[k]] != min(adjacent))
            marks[key] = parity
    return marks


def _against(known, seen):
    changes = []
    counts = Counter()
    for k in sorted(set(known) | set(seen)):
        a, b = known.get(k), seen.get(k)
        if a == b:
            status = "retained_unknown" if a is None else "correct"
        elif a is None:
            status = "added"
        elif b is None:
            status = "missing"
        else:
            status = "inverted"
        counts[k[0] + "_" + status] += 1
        if a != b:
            changes.append({"type": k[0], "reference_atoms": list(k[1:]), "status": status})
    return dict(counts), changes


def _summary(m):
    return dict(
        Counter(k[0] + ("_unknown" if z is None else "_specified") for k, z in positions(m).items())
    )


def _unique_stereo_neighborhood(flat, marks):
    """Any automorphism fixes a singleton atom orbit. We need uniqueness
    only at the compared centres and their directly attached neighbours.
    Permuting remote methyls in silyl groups cannot change local parity.
    """
    centers = {i for key in marks for i in key[1:]}
    relevant = centers | {
        n.GetIdx() for i in centers for n in flat.GetAtomWithIdx(i).GetNeighbors()
    }
    classes = Chem.CanonicalRankAtoms(
        flat, breakTies=False, includeChirality=False, includeIsotopes=True
    )
    multiplicities = Counter(classes)
    return all(multiplicities[classes[i]] == 1 for i in relevant)


def _imine_hydrogens(mol):
    """Keep a terminal imine H on both sides if one input specified E/Z.

    RDKit retains an explicit N-H that carries a directional bond.
    Unspecified =NH usually has no hydrogen vertex. Add it at the end
    without shifting any original atom indices. Deuterium is distinct.
    """
    add = [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetAtomicNum() == 7
        and a.GetDegree() == 1
        and a.GetTotalNumHs() == 1
        and a.GetBonds()[0].GetBondType() == Chem.BondType.DOUBLE
    ]
    return Chem.AddHs(mol, onlyOnAtoms=add) if add else mol


def difference(reference, observed):
    """Compare whole stereo graphs first. Assignment diagnostics are secondary."""
    a, b = (_molecule(t) for t in (reference, observed))
    ref, obs = map(Chem.MolToSmiles, (a, b))
    if ref != obs and any(
        atom.GetAtomicNum() == 1 and atom.GetIsotope() == 0 for m in (a, b) for atom in m.GetAtoms()
    ):
        a, b = map(_imine_hydrogens, (a, b))
    flat_a, flat_b = map(_planar, (a, b))
    same = Chem.MolToSmiles(flat_a) == Chem.MolToSmiles(flat_b)
    out = {
        "index_basis": "zero-based atom indices in canonical expected SMILES",
        "expected": ref,
        "observed": obs,
        "exact": ref == obs,
        "skeleton": same,
        "reference_marks": _summary(a),
        "observed_marks": _summary(b),
    }
    from .bridgecheck import short_bridges

    for side, graph in (("expected", a), ("observed", b)):
        bridges = short_bridges(graph)
        if bridges:
            out[side + "_short_bridges"] = bridges
    if not same:
        out["issue"] = "connectivity, bond order, isotope or charge"
        return out
    known = positions(a)
    if ref == obs:
        out["counts"], out["changes"] = _against(known, known)
        return out
    fixed = _unique_stereo_neighborhood(flat_a, known) and _unique_stereo_neighborhood(
        flat_b, positions(b)
    )
    matches = flat_b.GetSubstructMatches(
        flat_a, uniquify=False, useChirality=False, maxMatches=1 if fixed else 513
    )
    if not matches or len(matches) > 512:
        out["issue"] = "stereochemical difference, position ambiguous by symmetry"
        return out
    alternatives = []
    for permutation in matches:
        order = [0] * len(permutation)
        for i, j in enumerate(permutation):
            order[j] = i
        counts, changes = _against(known, positions(b, order))
        alternatives.append((len(changes), counts, changes))
    n, counts, changes = min(alternatives, key=lambda row: row[0])
    if n == 0:
        out["issue"] = "stereochemical difference outside local parity audit"
        return out
    out.update(
        issue="stereochemistry",
        counts=counts,
        changes=changes,
        ambiguous_positions=any(z != changes for size, _, z in alternatives if size == n),
    )
    return out
