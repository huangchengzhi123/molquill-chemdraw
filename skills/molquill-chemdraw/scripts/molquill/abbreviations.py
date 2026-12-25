"""Collapse only chemically identical terminal groups, with an expandable CDXML graph."""

from dataclasses import dataclass
from xml.etree import ElementTree as ET

from rdkit import Chem

# The dummy atom is the external neighbour. No entry here can change the input chemistry.
PATTERNS = {
    "COOH": "C(=O)O",
    "CO2H": "C(=O)O",
    "CO2Me": "C(=O)OC",
    "CO2Et": "C(=O)OCC",
    "COOMe": "C(=O)OC",
    "COOEt": "C(=O)OCC",
    "OAc": "OC(C)=O",
    "Ac": "C(C)=O",
    "Me": "C",
    "Et": "CC",
    "OMe": "OC",
    "OEt": "OCC",
    "Ph": "c1ccccc1",
    "Bn": "Cc1ccccc1",
    "OBn": "OCc1ccccc1",
    "OBz": "OC(=O)c1ccccc1",
    "Bz": "C(=O)c1ccccc1",
    "Boc": "C(=O)OC(C)(C)C",
    "NHBoc": "NC(=O)OC(C)(C)C",
    "CF3": "C(F)(F)F",
    "NO2": "[N+](=O)[O-]",
    "NHAc": "NC(=O)C",
    "CHO": "C=O",
    "CN": "C#N",
    "CONH2": "C(=O)N",
    "SO2Me": "S(=O)(=O)C",
    "iPr": "C(C)C",
    "tBu": "C(C)(C)C",
    "OTBS": "O[Si](C)(C)C(C)(C)C",
    "TBS": "[Si](C)(C)C(C)(C)C",
    "OTBDMS": "O[Si](C)(C)C(C)(C)C",
    "OTBDPS": "O[Si](C(C)(C)C)(c1ccccc1)c1ccccc1",
    "TBDPS": "[Si](C(C)(C)C)(c1ccccc1)c1ccccc1",
    "SeMe": "[Se]C",
    "C(OEt)3": "C(OCC)(OCC)OCC",
    "OTMS": "O[Si](C)(C)C",
    "TMS": "[Si](C)(C)C",
    "OTES": "O[Si](CC)(CC)CC",
    "OTIPS": "O[Si](C(C)C)(C(C)C)C(C)C",
    "OPMB": "OCc1ccc(OC)cc1",
    "OMOM": "OCOC",
    "MOM": "COC",
    "Ts": "S(=O)(=O)c1ccc(C)cc1",
    "Ns": "S(=O)(=O)c1ccccc1[N+](=O)[O-]",
    "OTs": "OS(=O)(=O)c1ccc(C)cc1",
    "OMs": "OS(C)(=O)=O",
    "OTf": "OS(=O)(=O)C(F)(F)F",
    "Bpin": "B1OC(C)(C)C(C)(C)O1",
    "Cy": "C1CCCCC1",
    "PCy2": "P(C1CCCCC1)C1CCCCC1",
    "NHt-Bu": "NC(C)(C)C",
    "N3": "N=[N+]=[N-]",
    "N2": "=[N+]=[N-]",
}


LEFT_FORMS = {
    "OMe": "MeO",
    "OEt": "EtO",
    "OBn": "BnO",
    "OBz": "BzO",
    "COOMe": "MeOOC",
    "CO2Me": "MeO2C",
    "PCy2": "Cy2P",
    "NHt-Bu": "t-BuNH",
    "NHBoc": "BocHN",
    "OTBS": "TBSO",
    "OTMS": "TMSO",
    "OAc": "AcO",
    "OPMB": "PMBO",
    "OMOM": "MOMO",
    "OTBDPS": "TBDPSO",
}


@dataclass(frozen=True)
class Group:
    label: str
    anchor: int
    neighbour: int
    members: tuple[int, ...]
    left: bool = False


def groups(mol, requests, sites=None, left=()):
    sites = sites or {}
    if set(sites) - set(requests):
        raise ValueError("Specify abbreviate before choosing abbreviation sites")
    if not requests:
        return []
    missing = set(requests) - PATTERNS.keys()
    if missing:
        raise ValueError(f"Unsupported abbreviation. Choose from {', '.join(PATTERNS)}")
    targets = {Chem.MolToSmiles(Chem.MolFromSmiles("*" + PATTERNS[k])): k for k in requests}
    if len(targets) != len(requests):
        raise ValueError("Use one spelling per abbreviated group")
    found = []
    count = mol.GetNumAtoms()
    for b in mol.GetBonds():
        if b.IsInRing() or (
            b.GetBondType() != Chem.BondType.SINGLE
            and not ("N2" in requests and b.GetBondType() == Chem.BondType.DOUBLE)
        ):
            continue
        mapping = []
        broken = Chem.FragmentOnBonds(mol, [b.GetIdx()], dummyLabels=[(0, 0)])
        parts = Chem.GetMolFrags(broken, asMols=True, fragsMolAtomMapping=mapping)
        for frag, orig in zip(parts, mapping, strict=True):
            if not any(index >= count for index in orig) or len(orig) > 20:
                continue
            label = targets.get(Chem.MolToSmiles(frag))
            if label:
                a, bx = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if bx in orig:
                    a, bx = bx, a
                if label in sites and a not in sites[label]:
                    continue
                found.append(Group(label, a, bx, tuple(i for i in orig if i < count), a in left))
    if sorted(left) != sorted(g.anchor for g in found if g.left and g.label in LEFT_FORMS):
        raise ValueError("Expected distinct abbreviation anchors with supported left-facing forms")
    for label, anchors in sites.items():
        if sorted(anchors) != sorted(g.anchor for g in found if g.label == label):
            raise ValueError("Every abbreviation site must be an exact pendant match")
    if absent := set(requests) - {g.label for g in found}:
        raise ValueError("No exact pendant group for " + ", ".join(sorted(absent)))
    used = set()
    for g in found:
        if used.intersection(g.members):
            raise ValueError("Overlapping abbreviations. Choose one terminal group.")
        used.update(g.members)
    if len(used) >= count or any(g.neighbour in used for g in found):
        raise ValueError("Keep a visible parent structure when using abbreviations")
    return found


def printed_group(group, x, neighbor_x):
    if group.left:
        return LEFT_FORMS[group.label]
    return "t-BuNH" if group.label == "NHt-Bu" and x < neighbor_x else group.label


def collapse(f, groups, uid, theme):
    """Move the true subgraph under a Fragment node with one external connection point."""
    if not groups:
        return
    atoms = f.findall("n")
    for group in groups:
        first = atoms[group.anchor]
        label_id = uid()
        members = {atoms[i].get("id") for i in group.members}
        outer = ET.SubElement(
            f, "n", id=label_id, NodeType="Fragment", p=first.get("p"), color=first.get("color")
        )
        inside = ET.SubElement(outer, "fragment", id=uid())
        for i in group.members:
            f.remove(atoms[i])
            inside.append(atoms[i])
        ext = ET.SubElement(
            inside,
            "n",
            id=uid(),
            NodeType="ExternalConnectionPoint",
            p=atoms[group.neighbour].get("p"),
        )
        links = 0
        for bond in f.findall("b"):
            if bond.get("B") in members and bond.get("E") in members:
                f.remove(bond)
                inside.append(bond)
            elif bond.get("B") in members or bond.get("E") in members:
                key = "B" if bond.get("B") in members else "E"
                bond.set(key, label_id)
                links += 1
        if links != 1:
            raise ValueError("Abbreviation needs exactly one connection")
        link = ET.SubElement(inside, "b", id=uid(), B=first.get("id"), E=ext.get("id"))
        if PATTERNS[group.label].startswith("="):
            link.set("Order", "2")
        t = ET.SubElement(outer, "t", p=first.get("p"), Justification="Auto")
        label = printed_group(
            group,
            float(first.get("p").split()[0]),
            float(atoms[group.neighbour].get("p").split()[0]),
        )
        if label != group.label:
            outer.set("LabelDisplay", "Right")
        if group.label == "NHt-Bu":
            pre, post = label.split("t")
            runs = ((pre, "96"), ("t", "98"), (post, "96"))
        else:
            runs = ((label, "96"),)
        for part, face in runs:
            if part:
                ET.SubElement(
                    t, "s", font="3", face=face, size=f"{theme.font:.2f}", color=first.get("color")
                ).text = part
    for bond in f.findall("b"):
        f.remove(bond)
        f.append(bond)


def abbreviated_view(mol, groups):
    """Produce a display-only RDKit copy and preserve original indices for colours."""
    if not groups:
        return mol, list(range(mol.GetNumAtoms())), list(range(mol.GetNumBonds()))
    rw = Chem.RWMol(mol)
    remove = set()
    for g in groups:
        atom = rw.GetAtomWithIdx(g.anchor)
        atom.SetProp("atomLabel", g.label)
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(0)
        remove.update(set(g.members) - {g.anchor})
    ai = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in remove]
    bi = [
        b.GetIdx()
        for b in mol.GetBonds()
        if not remove.intersection({b.GetBeginAtomIdx(), b.GetEndAtomIdx()})
    ]
    for index in sorted(remove, reverse=True):
        rw.RemoveAtom(index)
    result = rw.GetMol()
    result.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(result)
    return result, ai, bi
