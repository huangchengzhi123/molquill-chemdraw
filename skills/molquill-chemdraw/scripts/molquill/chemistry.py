"""Structure provenance, explicit sequence chemistry and stereo-aware identity."""

import json
import re
from collections import Counter
from dataclasses import dataclass, field, replace
from functools import lru_cache
from pathlib import Path
from typing import Any

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .abbreviations import CHLOROBENZYL, Group, groups
from .alkenes import check_directions, checked_smiles
from .schema import Figure, Item

MAX_ATOMS = 240
MAX_TOTAL = 1400


@lru_cache(maxsize=1)
def catalogue() -> list[dict]:
    return json.loads(Path(__file__).with_name("names.json").read_text(encoding="utf-8"))


def lookup(query: str) -> dict:
    query = query.casefold().strip()
    hits = [
        row
        for row in catalogue()
        if query in {n.casefold() for n in row["names"]} or query == f"cid:{row['cid']}"
    ]
    if len(hits) != 1:
        raise ValueError(
            "No unique offline match. Check the exact alias with 'catalog', supply "
            "SMILES or use 'lookup --online' separately for a public compound."
        )
    return hits[0]


def parse_smiles(smiles: str, *, keep_hydrogens=False) -> Chem.Mol:
    if any(c.isspace() for c in smiles) or "|" in smiles:
        raise ValueError("Use plain isomeric SMILES without names, whitespace or CXSMILES fields")
    params = Chem.SmilesParserParams()
    params.removeHs = not keep_hydrogens
    params.parseName = False
    params.allowCXSMILES = False
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles, params)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(
            "Cannot parse SMILES. For a name use 'name', for a text formula use 'formula'."
        )
    if "@" in smiles and len(re.findall("@@?", smiles)) != sum(
        atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for atom in mol.GetAtoms()
    ):
        raise ValueError("An explicit stereocentre was lost while parsing. Check SMILES chirality.")
    check_directions(smiles, mol)
    return mol


def canonical(mol: Chem.Mol) -> str:
    return checked_smiles(mol)


def unspecified(mol: Chem.Mol) -> list[str]:
    return [
        f"{info.type}:{info.centeredOn}"
        for info in Chem.FindPotentialStereo(mol)
        if str(info.specified) != "Specified"
    ]


def peptide(sequence: str, cyclic: bool) -> Chem.Mol:
    if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]{1,32}", sequence):
        raise ValueError("Use 1–32 uppercase standard L-amino acids. For modifications use SMILES.")
    if cyclic and len(sequence) < 2:
        raise ValueError("Head-to-tail closure requires at least two residues")
    mol = Chem.MolFromSequence(sequence)
    if mol is None:
        raise ValueError("Could not construct the peptide")
    if cyclic:
        # Residue metadata distinguishes backbone termini from Lys, Asp and Glu side chains.
        backbone = {}
        for a in mol.GetAtoms():
            info = a.GetPDBResidueInfo()
            backbone[(info.GetResidueNumber(), info.GetName().strip())] = a.GetIdx()
        last = len(sequence)
        terminal = backbone[last, "OXT"]
        n, c = backbone[1, "N"], backbone[last, "C"]
        rw = Chem.RWMol(mol)
        rw.AddBond(n, c, Chem.BondType.SINGLE)
        rw.RemoveAtom(terminal)
        mol = rw.GetMol()
        Chem.SanitizeMol(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol


def allene_center(atom):
    return (
        atom.GetAtomicNum() == 6
        and atom.GetDegree() == 2
        and all(
            b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(atom).GetAtomicNum() == 6
            for b in atom.GetBonds()
        )
    )


def equivalent_methyl(mol, centre, other):
    """True only for a plain quaternary carbon with two ordinary methyl branches."""
    atom = mol.GetAtomWithIdx(centre)
    if (
        atom.GetAtomicNum() != 6
        or atom.GetFormalCharge()
        or atom.GetDegree() != 4
        or int(atom.GetChiralTag())
        or any(b.GetBondType() != Chem.BondType.SINGLE for b in atom.GetBonds())
    ):
        return False
    methyl = [
        n.GetIdx()
        for n in atom.GetNeighbors()
        if n.GetDegree() == 1
        and n.GetAtomicNum() == 6
        and not n.GetIsotope()
        and not n.GetFormalCharge()
        and n.GetTotalNumHs() == 3
    ]
    return len(methyl) == 2 and other in methyl


def equivalent_ligand(mol, centre, other):
    """A unique identical pair of pendant groups has no tetrahedral parity.

    Restrict the extra case to disjoint ligands outside the ring. Include
    isotopes and assigned stereochemistry in symmetry ranks.
    """
    if equivalent_methyl(mol, centre, other):
        return True
    a = mol.GetAtomWithIdx(centre)
    if (
        a.GetAtomicNum() != 6
        or a.GetFormalCharge()
        or a.GetDegree() != 4
        or int(a.GetChiralTag())
        or any(b.GetBondType() != Chem.BondType.SINGLE for b in a.GetBonds())
    ):
        return False
    around = [b.GetOtherAtomIdx(centre) for b in a.GetBonds() if not b.IsInRing()]
    if (
        len(around) != 2
        or other not in around
        or any(mol.GetAtomWithIdx(i).GetDegree() == 1 for i in around)
    ):
        return False
    ranks = Chem.CanonicalRankAtoms(
        mol, breakTies=False, includeChirality=True, includeIsotopes=True
    )
    return ranks[around[0]] == ranks[around[1]]


def allene_terminal(mol, index):
    carbon = mol.GetAtomWithIdx(index)
    if carbon.GetAtomicNum() != 6 or carbon.GetDegree() != 3:
        return False
    for b in carbon.GetBonds():
        if b.GetBondType() != Chem.BondType.DOUBLE:
            continue
        middle = b.GetOtherAtom(carbon)
        if allene_center(middle):
            return True
    return False


def imine_at(bond):
    """C=N bond adjacent to the N-substituent's wavy single bond, if unique."""
    if bond.GetBondType() != Chem.BondType.SINGLE:
        return None
    hits = [
        other
        for atom in (bond.GetBeginAtom(), bond.GetEndAtom())
        if atom.GetAtomicNum() == 7 and atom.GetDegree() == 2 and atom.GetFormalCharge() == 0
        for other in atom.GetBonds()
        if other.GetBondType() == Chem.BondType.DOUBLE
        and other.GetOtherAtom(atom).GetAtomicNum() == 6
    ]
    return hits[0] if len(hits) == 1 else None


def secondary_radical(a):
    return (
        a.GetAtomicNum() == 6
        and a.GetNumRadicalElectrons() == 1
        and not a.GetFormalCharge()
        and a.GetDegree() == 2
        and a.GetTotalNumHs() == 1
        and all(b.GetBondType() == Chem.BondType.SINGLE for b in a.GetBonds())
    )


def check_scope(mol: Chem.Mol) -> None:
    if not (0 < mol.GetNumAtoms() <= MAX_ATOMS):
        raise ValueError(f"Expected 1–{MAX_ATOMS} atoms per item")
    if mol.GetStereoGroups() or Chem.GetMolSubstanceGroups(mol):
        raise ValueError("Enhanced stereo groups and SGroups require a specialised editor")
    if any(a.GetAtomicNum() == 0 or a.HasQuery() or a.GetAtomMapNum() for a in mol.GetAtoms()):
        raise ValueError(
            "Use ordinary unmapped atoms. Query atoms, atom maps and R-groups are unsupported."
        )
    if any(
        a.GetNumRadicalElectrons()
        and not secondary_radical(a)
        and not (
            a.GetDegree() == 0
            and a.GetFormalCharge() > 0
            and a.GetAtomicNum() in {*range(21, 31), *range(39, 49), *range(72, 81)}
        )
        for a in mol.GetAtoms()
    ):
        raise ValueError("Radical diagrams are outside this version's validated scope")
    if any(
        str(a.GetChiralTag())
        not in {"CHI_UNSPECIFIED", "CHI_TETRAHEDRAL_CW", "CHI_TETRAHEDRAL_CCW"}
        for a in mol.GetAtoms()
    ):
        raise ValueError("Only tetrahedral atom stereo is supported")
    for b in mol.GetBonds():
        if (
            b.HasQuery()
            or b.GetBondTypeAsDouble() not in {1, 1.5, 2, 3}
            or str(b.GetBondType()) not in {"AROMATIC", "SINGLE", "DOUBLE", "TRIPLE"}
        ):
            raise ValueError("Use ordinary single, double, triple or aromatic bonds")
        if "ATROP" in str(b.GetStereo()):
            raise ValueError("Atropisomeric bonds require explicit manual review")


@dataclass
class Entry:
    item: Item
    mol: Chem.Mol | None
    source: str
    formula: str
    marks: set[int] = field(default_factory=set)
    marked_bonds: set[int] = field(default_factory=set)
    atom_ink: dict[int, str] = field(default_factory=dict)
    hydrogen_sides: dict[int, str] = field(default_factory=dict)
    bond_ink: dict = field(default_factory=dict)
    allene_dots: set[int] = field(default_factory=set)
    warnings: list[str] = field(default_factory=list)
    geometry: dict = field(default_factory=dict)
    expected: str = ""
    groups: list[Group] = field(default_factory=list)

    def summary(self) -> dict[str, Any]:
        result = {
            "label": self.item.label,
            "source": self.source,
            "formula": self.formula,
            "warnings": self.warnings,
        }
        if self.mol is not None:
            if self.groups:
                result["abbreviations"] = [g.label for g in self.groups]
            result.update(
                smiles=self.expected,
                atoms=self.mol.GetNumAtoms(),
                bonds=self.mol.GetNumBonds(),
                charge=Chem.GetFormalCharge(self.mol),
                stereocenters=[
                    list(x)
                    for x in Chem.FindMolChiralCenters(
                        self.mol, includeUnassigned=True, useLegacyImplementation=False
                    )
                ],
                unspecified_stereo=unspecified(self.mol),
                geometry=self.geometry,
            )
        return result


def resolve(item: Item) -> Entry:
    if item.formula:
        return Entry(
            item,
            None,
            "typeset text",
            item.formula,
            warnings=["Formula only. Connectivity and molecular identity were not inferred."],
        )
    if item.name:
        hit = lookup(item.name)
        mol = parse_smiles(hit["smiles"])
        source = f"PubChem CID {hit['cid']} (offline)"
        if Chem.MolToInchiKey(mol) != hit["inchikey"] or CalcMolFormula(mol) != hit["formula"]:
            raise ValueError("Catalogue identity check failed")
    elif item.sequence:
        mol = peptide(item.sequence, item.cyclic)
        topology = "head-to-tail" if item.cyclic else "linear"
        source = f"{topology} L-peptide {item.sequence}"
    elif item.molblock:
        with rdBase.BlockLogs():
            mol = Chem.MolFromMolBlock(item.molblock, sanitize=True, strictParsing=True)
        source = "molblock"
        if mol is None:
            raise ValueError("Cannot read molblock")
        if item.keep_2d and (not mol.GetNumConformers() or mol.GetConformer().Is3D()):
            raise ValueError("keep_2d requires two-dimensional coordinates")
    elif item.inchi:
        if not item.inchi.startswith("InChI="):
            raise ValueError("InChI must start with InChI=")
        with rdBase.BlockLogs():
            mol = Chem.MolFromInchi(item.inchi)
        if mol is None:
            raise ValueError("Cannot parse InChI")
        source = "InChI"
    else:
        mol = parse_smiles(item.smiles, keep_hydrogens=item.keep_hydrogens)
        source = "SMILES"
    check_scope(mol)
    mol.SetIntProp("_MolFileChiralFlag", 1)
    entry = Entry(item, mol, source, CalcMolFormula(mol, True, False), expected=canonical(mol))
    entry.groups = groups(
        mol, item.abbreviate, item.abbreviation_sites, item.left_abbreviations, item.numbered_ethers
    )
    if item.molblock and "V2000" in item.molblock and "@" in entry.expected:
        flags = [line[12:15].strip() for line in item.molblock.splitlines() if "V2000" in line]
        if flags != ["1"]:
            raise ValueError(
                "Chiral MOL lacks its absolute flag. Confirm absolute configuration "
                "with isomeric SMILES or a reviewed absolute MOL."
            )
    if any(secondary_radical(a) for a in mol.GetAtoms()):
        entry.warnings.append(
            "Secondary carbon radical. Review unpaired-electron placement and spin."
        )
    if any(a.GetNumRadicalElectrons() and not secondary_radical(a) for a in mol.GetAtoms()):
        entry.warnings.append(
            "Free metal ion shown by charge only. No spin or coordination inferred."
        )
    if unspecified(mol):
        entry.warnings.append(
            "Input leaves potential stereochemistry unspecified. No isomer selected."
        )
    if item.highlight:
        pat = parse_smiles(item.highlight)
        check_scope(pat)
        maps = mol.GetSubstructMatches(pat, useChirality=True)
        if not maps:
            raise ValueError("Highlight fragment does not match")
        for match in maps:
            entry.marks.update(match)
            for b in pat.GetBonds():
                entry.marked_bonds.add(
                    mol.GetBondBetweenAtoms(
                        match[b.GetBeginAtomIdx()], match[b.GetEndAtomIdx()]
                    ).GetIdx()
                )
        if not entry.marked_bonds and all(
            mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in entry.marks
        ):
            raise ValueError(
                "A single implicit carbon has no visible label. Highlight a bond instead."
            )
    return entry


def prepare(spec: Figure) -> list[Entry]:
    entries = []
    total = 0
    for n, item in enumerate(spec.items(), start=1):
        try:
            ent = resolve(item)
            if ent.mol is not None:
                total += ent.mol.GetNumAtoms()
            entries.append(ent)
        except (RuntimeError, ValueError, KeyError) as exc:
            raise ValueError(f"Item {n}: {exc}") from exc
        if total > MAX_TOTAL:
            raise ValueError(f"Split the sheet into at most {MAX_TOTAL} atoms per figure")
    if spec.canvas and spec.canvas.ring_legend:
        key = spec.canvas.ring_legend
        texts = [c.text for c in spec.canvas.captions]
        labels = {g.label for ent in entries for g in ent.groups if g.label in CHLOROBENZYL}
        if (
            key not in CHLOROBENZYL
            or labels != {key}
            or texts.count("Cl_{2}Bn") != 1
            or texts.count("Cl") < 2
            or sum(v.kind == "rule" for v in spec.canvas.lines) < 12
            or sum(v.kind == "arc" for v in spec.canvas.lines) < 4
        ):
            raise ValueError(
                "An abbreviated Cl2Bn group needs one matching ring legend and its attachment boundary."
            )
        for ent in entries:
            ent.groups = [replace(g, ring_legend=True) if g.label == key else g for g in ent.groups]
    return entries


def balance(spec: Figure, entries: list[Entry]) -> list[dict]:
    """Inventory all explicitly drawn components, including hydrogen, isotope and charge."""
    if spec.canvas:
        from .schema import Step

        rows = [r for r in spec.canvas.lines if r.reactants]
        if not rows:
            return []
        checks = []
        for n, r in enumerate(rows, 1):
            step = Step(
                reactants=[entries[i].item for i in r.reactants if 0 <= i < len(entries)],
                products=[entries[i].item for i in r.products if 0 <= i < len(entries)],
            )
            if any(i < 0 or i >= len(entries) for i in r.reactants + r.products):
                raise ValueError("Reaction role index outside the canvas")
            row = balance(Figure(steps=[step]), [entries[i] for i in r.reactants + r.products])[0]
            checks.append({**row, "step": n})
        return checks
    checks = []
    start = 0
    for n, step in enumerate(spec.steps or [], 1):
        count = len(step.reactants) + len(step.products)
        row = entries[start : start + count]
        start += count
        delta = Counter()
        if any(e.mol is None for e in row):
            check = {"step": n, "balanced": None, "reason": "contains text formula"}
        else:
            for i, entry in enumerate(row):
                sign = -1 if i < len(step.reactants) else 1
                delta["charge"] += sign * Chem.GetFormalCharge(entry.mol)
                for a in Chem.AddHs(entry.mol).GetAtoms():
                    key = (str(a.GetIsotope()) if a.GetIsotope() else "") + a.GetSymbol()
                    delta[key] += sign
            changes = {k: v for k, v in sorted(delta.items()) if v}
            check = {"step": n, "balanced": not changes, "products_minus_reactants": changes}
        if step.complete and not check["balanced"]:
            raise ValueError(
                f"Step {n} was marked complete but the atom/charge check failed: {check}"
            )
        checks.append(check)
    return checks
