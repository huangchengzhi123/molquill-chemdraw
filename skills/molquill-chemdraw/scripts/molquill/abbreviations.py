"""Collapse only chemically identical terminal groups, with an expandable CDXML graph."""

import re
from dataclasses import dataclass
from xml.etree import ElementTree as ET

from rdkit import Chem

# For these pairs the end carrying the bond changes the constitution.
DIRECTIONAL = {"CN", "NC", "NCS", "SCN"}

# The dummy atom is the external neighbour. No entry here can change the input chemistry.
PATTERNS = {
    "COOH": "C(=O)O",
    "ZnCl": "[Zn]Cl",
    "CHN2": "C=[N+]=[N-]",
    "Si(OEt)3": "[Si](OCC)(OCC)OCC",
    "NHFmoc": "NC(=O)OCC1c2ccccc2-c2ccccc21",
    "NPhth": "N1C(=O)c2ccccc2C1=O",
    "B(9-BBN)": "B1C2CCCC1CCC2",
    "CO2tBu": "C(=O)OC(C)(C)C",
    "CCl3": "C(Cl)(Cl)Cl",
    "COCl": "C(=O)Cl",
    "CO2H": "C(=O)O",
    "CO2Me": "C(=O)OC",
    "NHCO2Me": "NC(=O)OC",
    "OCO2Me": "OC(=O)OC",
    "CO2Et": "C(=O)OCC",
    "COOMe": "C(=O)OC",
    "COOEt": "C(=O)OCC",
    "OAc": "OC(C)=O",
    "OCS2Me": "OC(=S)SC",
    "OAllyl": "OCC=C",
    "Ac": "C(C)=O",
    "Me": "C",
    "CH3": "C",
    "SiMe3": "[Si](C)(C)C",
    "SiMe2Bn": "[Si](C)(C)Cc1ccccc1",
    "SiEt3": "[Si](CC)(CC)CC",
    "OSiEt3": "O[Si](CC)(CC)CC",
    "OCH3": "OC",
    "Et": "CC",
    "OMe": "OC",
    "OEt": "OCC",
    "Ph": "c1ccccc1",
    "Bn": "Cc1ccccc1",
    "OBn": "OCc1ccccc1",
    "OBz": "OC(=O)c1ccccc1",
    "Bz": "C(=O)c1ccccc1",
    "Boc": "C(=O)OC(C)(C)C",
    "Cbz": "C(=O)OCc1ccccc1",
    "PMB": "Cc1ccc(OC)cc1",
    "OPMP": "Oc1ccc(OC)cc1",
    "OTr": "OC(c1ccccc1)(c1ccccc1)c1ccccc1",
    "NHBn": "NCc1ccccc1",
    "NHTroc": "NC(=O)OCC(Cl)(Cl)Cl",
    "STol": "Sc1ccc(C)cc1",
    "OBCy2": "OB(C1CCCCC1)C1CCCCC1",
    "NHBoc": "NC(=O)OC(C)(C)C",
    "CF3": "C(F)(F)F",
    "NO2": "[N+](=O)[O-]",
    "NHAc": "NC(=O)C",
    "NHNH2": "NN",
    "CHO": "C=O",
    "CN": "C#N",
    "NC": "[N+]#[C-]",
    "NCS": "N=C=S",
    "SCN": "SC#N",
    "SO2Ph": "S(=O)(=O)c1ccccc1",
    "CONH2": "C(=O)N",
    "SO2Me": "S(=O)(=O)C",
    "iPr": "C(C)C",
    "tBu": "C(C)(C)C",
    "Ot-Bu": "OC(C)(C)C",
    "OTBS": "O[Si](C)(C)C(C)(C)C",
    "TBS": "[Si](C)(C)C(C)(C)C",
    "OTBDMS": "O[Si](C)(C)C(C)(C)C",
    "OTBDPS": "O[Si](C(C)(C)C)(c1ccccc1)c1ccccc1",
    "OSiPh2t-Bu": "O[Si](C(C)(C)C)(c1ccccc1)c1ccccc1",
    "TBDPS": "[Si](C(C)(C)C)(c1ccccc1)c1ccccc1",
    "SeMe": "[Se]C",
    "C(OEt)3": "C(OCC)(OCC)OCC",
    "OTMS": "O[Si](C)(C)C",
    "TMS": "[Si](C)(C)C",
    "OTES": "O[Si](CC)(CC)CC",
    "TIPS": "[Si](C(C)C)(C(C)C)C(C)C",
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
    "CN": "NC",
    "NC": "CN",
    "NCS": "SCN",
    "SCN": "NCS",
    "CHO": "OHC",
    "Ot-Bu": "t-BuO",
    "OMs": "MsO",
    "CO2H": "HO2C",
    "COOH": "HOOC",
    "OSiPh2t-Bu": "t-BuPh2SiO",
    "OTf": "TfO",
    "CH3": "H3C",
    "SiMe3": "Me3Si",
    "SiMe2Bn": "BnMe2Si",
    "SiEt3": "Et3Si",
    "OSiEt3": "Et3SiO",
    "OCH3": "H3CO",
    "CO2Et": "EtO2C",
    "COOEt": "EtOOC",
    "NO2": "O2N",
    "OMe": "MeO",
    "OEt": "EtO",
    "OBn": "BnO",
    "OBz": "BzO",
    "COOMe": "MeOOC",
    "CO2Me": "MeO2C",
    "PCy2": "Cy2P",
    "NHt-Bu": "t-BuNH",
    "NHBoc": "BocHN",
    "NHAc": "AcHN",
    "OTBS": "TBSO",
    "OTMS": "TMSO",
    "OAc": "AcO",
    "OAllyl": "AllylO",
    "OPMB": "PMBO",
    "OTr": "TrO",
    "OPMP": "PMPO",
    "NHTroc": "TrocHN",
    "NHFmoc": "FmocHN",
    "NHBn": "BnHN",
    "STol": "TolS",
    "OMOM": "MOMO",
    "OTBDPS": "TBDPSO",
}

# An unqualified Cl2Bn label alone cannot locate its chlorines. Use a
# positional key internally, and retain the drawing's short label in the legend.
CHLOROBENZYL = {}
for _a, _b in ((2, 3), (2, 4), (2, 5), (2, 6), (3, 4), (3, 5)):
    _name = f"O({_a},{_b}-Cl2Bn)"
    _benzyl = "Cc1" + "".join("c(Cl)" if i in (_a, _b) else "c" for i in range(2, 7)) + "1"
    CHLOROBENZYL[_name] = _benzyl
    PATTERNS[_name] = "O" + _benzyl
    LEFT_FORMS[_name] = "Cl2BnO"


@dataclass(frozen=True)
class Group:
    label: str
    anchor: int
    neighbour: int
    members: tuple[int, ...]
    left: bool = False
    number: int | None = None
    ring_legend: bool = False


def groups(mol, requests, sites=None, left=(), numbered=None):
    sites = sites or {}
    if set(sites) - set(requests):
        raise ValueError("Specify abbreviate before choosing abbreviation sites")
    if not requests:
        return []
    missing = set(requests) - PATTERNS.keys()
    if missing:
        raise ValueError(f"Unsupported abbreviation. Choose from {', '.join(PATTERNS)}")
    targets = {}
    sizes = set()
    for name in requests:
        test = Chem.MolFromSmiles("*" + PATTERNS[name])
        sizes.add(test.GetNumAtoms())
        key = Chem.MolToSmiles(test)
        names = targets.setdefault(key, [])
        if names and (
            not sites.get(name)
            or any(
                not sites.get(other) or other == name or set(sites[other]).intersection(sites[name])
                for other in names
            )
        ):
            raise ValueError("Use one spelling per abbreviated group unless anchors are distinct")
        names.append(name)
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
            if not any(index >= count for index in orig) or len(orig) not in sizes:
                continue
            for label in targets.get(Chem.MolToSmiles(frag), ()):
                a, bx = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if bx in orig:
                    a, bx = bx, a
                if label in sites and a not in sites[label]:
                    continue
                found.append(
                    Group(
                        label,
                        a,
                        bx,
                        tuple(i for i in orig if i < count),
                        a in left,
                        (numbered or {}).get(label),
                    )
                )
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
    if group.number:
        r = "R" + "⁰¹²³⁴⁵⁶⁷⁸⁹"[group.number]
        return r + "O" if group.left else "O" + r
    if group.label in CHLOROBENZYL and not group.ring_legend:
        return group.label[1:] + "O" if group.left else group.label
    if group.left:
        return LEFT_FORMS[group.label]
    if group.label in CHLOROBENZYL:
        return "OBnCl2"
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
        if group.left or label == "t-BuNH":
            outer.set("LabelDisplay", "Right")
        if group.number:
            runs = ((label, "0"),)
        elif group.label in CHLOROBENZYL and not group.ring_legend:
            pre, post = label.split("Cl2")
            runs = ((pre, "0"), ("Cl2", "96"), (post, "0"))
        elif group.label == "NHt-Bu":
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
        x = mol.GetConformer().GetAtomPosition(g.anchor).x
        nx = mol.GetConformer().GetAtomPosition(g.neighbour).x
        label = printed_group(g, x, nx)
        if g.label in CHLOROBENZYL and not g.ring_legend:
            label = label.replace("Cl2", "Cl<sub>2</sub>")
        elif g.number:
            # RDKit's vector font leaves blank paths for Unicode superscripts.
            # Give its atom-label parser an explicit, raised ASCII numeral.
            label = label.replace("⁰¹²³⁴⁵⁶⁷⁸⁹"[g.number], f"<sup>{g.number}</sup>")
        else:
            label = re.sub(r"(\d+)", r"<sub>\1</sub>", label)
        atom.SetProp("atomLabel", label)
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
