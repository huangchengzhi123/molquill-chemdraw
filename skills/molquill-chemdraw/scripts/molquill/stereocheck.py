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


def _mirror_match(mol, observed):
    """Reverse every assigned tetrahedron together. Alkene geometry must stay fixed."""
    flipped = Chem.Mol(mol)
    count = 0
    for atom in flipped.GetAtoms():
        if atom.GetChiralTag() in (
            Chem.ChiralType.CHI_TETRAHEDRAL_CW,
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
        ):
            atom.InvertChirality()
            count += 1
    if not count:
        return False
    Chem.AssignStereochemistry(flipped, cleanIt=True, force=True)
    return Chem.MolToSmiles(flipped) == observed


def _bond_order_check(a, b):
    """Explain a failed graph match without treating tautomers as equivalent.

    Match vertex attributes and adjacency without pi bonds. Enumerate mappings
    only on equal graphs. Refuse to localize an edit if several minimal sets tie.
    """
    from rdkit.Chem import rdMolDescriptors

    if a.GetNumAtoms() != b.GetNumAtoms() or a.GetNumBonds() != b.GetNumBonds():
        return None

    def topology(mol):
        # Isotope indices here are internal equality classes, confined to
        # this untyped copy. The source atoms and isotope data never change.
        result = Chem.RWMol()
        terminals = Counter()
        for atom in mol.GetAtoms():
            label = (
                atom.GetAtomicNum(),
                atom.GetIsotope(),
                atom.GetFormalCharge(),
                atom.GetNumRadicalElectrons(),
                atom.GetTotalValence(),
                atom.GetIsAromatic(),
            )
            if atom.GetDegree() == 1:
                parent = atom.GetNeighbors()[0]
                if parent.GetDegree() == parent.GetTotalValence():
                    # A saturated parent must have single bonds in every
                    # permitted mapping. Interchanging identical terminal
                    # neighbours (e.g. methyls on silicon) can never change
                    # an edited bond. Keep one of those permutations.
                    key = parent.GetIdx(), label
                    terminals[key] += 1
                    label += (terminals[key],)
            node = Chem.Atom(atom.GetAtomicNum())
            node.SetIsotope(classes.setdefault(label, len(classes) + 1))
            node.SetNoImplicit(True)
            result.AddAtom(node)
        for link in mol.GetBonds():
            if link.GetBondType() not in allowed:
                return None
            result.AddBond(link.GetBeginAtomIdx(), link.GetEndAtomIdx(), Chem.BondType.SINGLE)
        result.UpdatePropertyCache(strict=False)
        return result

    classes = {}
    allowed = {
        Chem.BondType.SINGLE,
        Chem.BondType.DOUBLE,
        Chem.BondType.TRIPLE,
        Chem.BondType.AROMATIC,
    }
    left, right = topology(a), topology(b)
    if left is None or right is None or Chem.MolToSmiles(left) != Chem.MolToSmiles(right):
        return None
    fits = right.GetSubstructMatches(left, uniquify=False, maxMatches=513)
    if not fits or len(fits) > 512:
        return None
    first, second = [
        {
            tuple(
                sorted((edge.GetBeginAtomIdx(), edge.GetEndAtomIdx()))
            ): edge.GetBondTypeAsDouble()
            for edge in mol.GetBonds()
        }
        for mol in (a, b)
    ]
    best = set()
    minimum = len(first) + 1
    for perm in fits:
        edits = []
        for pair, order in first.items():
            x, y = pair
            other = tuple(sorted((perm[x], perm[y])))
            value = second[other]
            if order != value:
                if 1.5 in (order, value):
                    break
                edits.append((pair, other, int(order), int(value)))
        else:
            if not edits:
                return None
            if len(edits) < minimum:
                best.clear()
                minimum = len(edits)
            if len(edits) == minimum:
                best.add(tuple(sorted(edits)))
    if not best:
        return None
    result = {
        "same_formula": rdMolDescriptors.CalcMolFormula(a) == rdMolDescriptors.CalcMolFormula(b),
        "minimum_changed_bonds": minimum,
        "ambiguous": len(best) != 1,
        "index_basis": "Zero-based atom indices in each side's own canonical SMILES.",
        "review": "Shared atom adjacency. Check bond orders, proton placement and source identity. Stereo agreement has not been established.",
    }
    if len(best) == 1:
        result["changes"] = [
            {
                "reference_atoms": list(i),
                "observed_atoms": list(j),
                "expected_order": r,
                "observed_order": s,
            }
            for i, j, r, s in next(iter(best))
        ]
    return result


def difference(reference, observed):
    """Compare whole stereo graphs first. Assignment diagnostics are secondary."""
    a, b = (_molecule(t) for t in (reference, observed))
    ref, obs = map(Chem.MolToSmiles, (a, b))
    mirror = ref != obs and _mirror_match(a, obs)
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
        if order_check := _bond_order_check(a, b):
            out["bond_order_check"] = order_check
        return out
    known = positions(a)
    if mirror:
        partial = any(q is None for q in known.values())
        out["mirror"] = {
            "assigned_tetrahedra": out["reference_marks"]["tetrahedral_specified"],
            "incomplete": partial,
            "review": (
                "Reversing every assigned tetrahedron matches the other graph. "
                "Unspecified sites remain unknown. Check the source hand and ECD model. "
                "This comparison fails absolute agreement."
            ),
        }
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
        alternatives.append((len(changes), counts, changes, permutation))
    n, counts, changes, _ = min(alternatives, key=lambda row: row[0])
    if n == 0:
        out["issue"] = "stereochemical difference outside local parity audit"
        return out
    out.update(
        issue="stereochemistry",
        counts=counts,
        changes=changes,
        ambiguous_positions=any(z != changes for size, _, z, _ in alternatives if size == n),
    )
    if not out["ambiguous_positions"]:
        # The same site on the reference can map to two different drawn
        # atoms. Never link to a single location when the fit is tied.
        for change in changes:
            possible = {
                tuple(sorted(perm[i] for i in change["reference_atoms"]))
                for size, _, _, perm in alternatives
                if size == n
            }
            if len(possible) == 1:
                change["observed_atoms"] = list(next(iter(possible)))
            else:
                change["ambiguous_observed_atoms"] = True
        changed = {c["reference_atoms"][0] for c in changes if c["type"] == "tetrahedral"}
        for bridge in out.get("expected_short_bridges", []):
            if affected := sorted(changed.intersection(bridge["ends"])):
                out.setdefault("bridge_changes", []).append(
                    {
                        "reference_ends": bridge["ends"],
                        "changed_ends": affected,
                        "review": "Check both bridgeheads by local path order. CIP priority may change with substitution.",
                    }
                )
    return out
