"""Check that isomeric SMILES can represent the intended alkene geometry."""

from rdkit import Chem, rdBase


def check_directions(text, mol):
    """A slash on a non-stereogenic or incomplete double bond is not a reference."""
    if "/" not in text and "\\" not in text:
        return
    # Read retained directions before sanitisation. Some invalid slash
    # pairs otherwise disappear silently on conversion to canonical SMILES.
    with rdBase.BlockLogs():
        raw = Chem.MolFromSmiles(text, sanitize=False)
        if raw is None:
            raise ValueError("Invalid SMILES directions")
        provided = {
            b.GetIdx()
            for b in raw.GetBonds()
            if b.GetBondDir() in (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT)
        }
        for a in raw.GetAtoms():
            a.SetAtomMapNum(0)
        Chem.SanitizeMol(raw)
        Chem.SetBondStereoFromDirections(raw)
        Chem.AssignStereochemistry(raw, cleanIt=True, force=True)

    def specified(m):
        return [
            b
            for b in m.GetBonds()
            if b.GetStereo()
            in (
                Chem.BondStereo.STEREOZ,
                Chem.BondStereo.STEREOE,
                Chem.BondStereo.STEREOCIS,
                Chem.BondStereo.STEREOTRANS,
            )
        ]

    annotated = specified(raw)
    neighboring = {
        q.GetIdx()
        for b in annotated
        for a in (b.GetBeginAtom(), b.GetEndAtom())
        for q in a.GetBonds()
        if q.GetIdx() != b.GetIdx()
    }
    if not provided or not provided <= neighboring or len(annotated) != len(specified(mol)):
        raise ValueError(
            "A direction was lost or is incomplete. Check E/Z in the reference SMILES."
        )


def _local_directions(mol, order):
    states = {}
    for bond in mol.GetBonds():
        if bond.GetBondType() != Chem.BondType.DOUBLE:
            continue
        stereo = bond.GetStereo()
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        key = tuple(sorted((order[a], order[b])))
        if stereo in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
            states[key] = None
            continue
        selected = bond.GetStereoAtoms()
        if len(selected) != 2:
            raise ValueError("Cannot verify the ligand order of a double bond.")
        opposite = stereo in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS)
        for i, (left, right) in enumerate(((a, b), (b, a))):
            options = [
                order[q.GetIdx()]
                for q in mol.GetAtomWithIdx(left).GetNeighbors()
                if q.GetIdx() != right
            ]
            if not options or order[selected[i]] not in options:
                raise ValueError("Disconnected E/Z ligand in the drawing.")
            opposite ^= order[selected[i]] != min(options)
        states[key] = opposite
    return states


def checked_smiles(mol):
    """Slashes shared by two neighbouring double bonds can silently
    specify the middle, *unknown* bond of a polyene. Check the original
    graph against the serialized molecule with the atom order restored.
    """
    return serialize_checked(Chem.RemoveHs(mol), canonical=True)


def serialize_checked(clean, *, canonical):
    """Verify the exact serialization used, including explicit H and layout order."""
    result = Chem.MolToSmiles(clean, canonical=canonical, isomericSmiles=True)
    if (
        "/" not in result
        and "\\" not in result
        and not any(
            b.GetBondType() == Chem.BondType.DOUBLE and int(b.GetStereo()) > 1
            for b in clean.GetBonds()
        )
    ):
        return result
    order = list(
        map(int, clean.GetProp("_smilesAtomOutputOrder").strip("[]").strip(",").split(","))
    )
    opts = Chem.SmilesParserParams()
    opts.removeHs = False
    restored = Chem.MolFromSmiles(result, opts)
    if (
        restored is None
        or restored.GetNumAtoms() != len(order)
        or _local_directions(clean, range(len(order))) != _local_directions(restored, order)
    ):
        raise ValueError(
            "Double-bond geometry changed during SMILES conversion. Check partial E/Z specifications in conjugated chains."
        )
    return result
