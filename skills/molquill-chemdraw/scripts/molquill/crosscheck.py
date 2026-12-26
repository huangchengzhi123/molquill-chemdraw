"""Compare source-bound literature evidence with the actual editable graphs."""

import re
from collections import Counter
from pathlib import Path
from typing import Literal

from pydantic import Field, model_validator
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from .pipeline import _digest, check_folder
from .schema import Spec
from .verify import Mismatch, decode

# Reported formula lists the ions' atoms without the trailing charge.
_OFFSETS = {
    "M": {},
    "[M]+": {},
    "[M+H]+": {"H": 1},
    "[M+Na]+": {"Na": 1},
    "[M+K]+": {"K": 1},
    "[M+NH4]+": {"N": 1, "H": 4},
    "[M-H]-": {"H": -1},
}


class Evidence(Spec):
    position: int = Field(ge=1, le=48)
    source: str = Field(min_length=1, max_length=512)
    formula: str | None = Field(None, min_length=1, max_length=160)
    smiles: str | None = Field(None, min_length=1, max_length=4096)
    ion: Literal["M", "[M]+", "[M+H]+", "[M+Na]+", "[M+K]+", "[M+NH4]+", "[M-H]-"] = "M"
    inchikey: str | None = Field(None, pattern=r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")

    @model_validator(mode="after")
    def consistent(self):
        if not self.source.strip() or not (self.formula or self.inchikey or self.smiles):
            raise ValueError("Supply a specific source and formula, isomeric SMILES or InChIKey")
        if self.formula is None and self.ion != "M":
            raise ValueError("Ion requires a reported formula")
        if self.formula is not None:
            _composition(self.formula)
        return self


class References(Spec):
    source_cdxml_sha256: str = Field(pattern=r"^[0-9a-f]{64}$")
    evidence: list[Evidence] = Field(min_length=1, max_length=256)


def _composition(s):
    # Simple Hill-style formulas, also allowing element orders used in papers.
    elements = {Chem.GetPeriodicTable().GetElementSymbol(i) for i in range(1, 119)}
    parts = re.findall(r"([A-Z][a-z]?)([1-9][0-9]{0,4}|)", s)
    if (
        not parts
        or "".join(a + n for a, n in parts) != s
        or any(a not in elements for a, n in parts)
    ):
        raise ValueError("Use plain element counts only, without charge, isotope, dots or groups")
    result = Counter()
    for sym, n in parts:
        if sym in result:
            raise ValueError("Use each element symbol just once")
        result[sym] = int(n or 1)
    return result


def _format(counts):
    order = ["C", "H"] if "C" in counts else []
    order += sorted(set(counts) - set(order))
    return "".join(a + (str(counts[a]) if counts[a] > 1 else "") for a in order if counts[a])


def crosscheck(folder: Path, refs: References):
    verified = check_folder(folder)
    doc = (folder / "figure.cdxml").read_bytes()
    if refs.source_cdxml_sha256 != _digest(doc):
        raise Mismatch("Evidence was prepared for another CDXML file. Check the record order.")
    mols = decode(doc)
    rows = []
    for e in refs.evidence:
        if e.position > len(mols):
            raise ValueError("Evidence position exceeds the molecular inventory")
        mol = mols[e.position - 1]
        r = e.model_dump(exclude_none=True)
        checks = []
        if e.formula:
            if (
                any(a.GetIsotope() for a in mol.GetAtoms())
                or Chem.GetFormalCharge(mol)
                or len(Chem.GetMolFrags(mol)) != 1
            ):
                raise ValueError("Formula checks require a single unlabelled, neutral molecule")
            base = rdMolDescriptors.CalcMolFormula(mol)
            atoms = _composition(base)
            atoms.update(_OFFSETS[e.ion])
            if min(atoms.values()) < 0:
                raise ValueError("Ion composition is impossible for this formula")
            r.update(
                drawn_formula=base,
                predicted_formula=_format(atoms),
                formula_match=atoms == _composition(e.formula),
            )
            checks.append(r["formula_match"])
        if e.smiles:
            from .chemistry import canonical
            from .stereocheck import difference

            r["structure_check"] = difference(e.smiles, canonical(mol))
            checks.append(r["structure_check"]["exact"])
        if e.inchikey:
            key = Chem.MolToInchiKey(mol)
            if not key:
                raise ValueError("Unable to derive InChIKey")
            r.update(drawn_inchikey=key, inchikey_match=key == e.inchikey)
            checks.append(r["inchikey_match"])
        r["match"] = all(checks)
        rows.append(r)
    problems = sorted({r["position"] for r in rows if not r["match"]})
    return {
        "ok": not problems,
        "status": "discrepancy" if problems else "supplied-evidence-matched",
        "source_status": verified["replication"],
        "source_cdxml_sha256": refs.source_cdxml_sha256,
        "molecule_count": len(mols),
        "positions_checked": len({r["position"] for r in rows}),
        "discrepant_positions": problems,
        "stereo_graph_positions_checked": len(
            {r["position"] for r in rows if r.get("structure_check")}
        ),
        "unchecked_positions": sorted(set(range(1, len(mols) + 1)) - {r["position"] for r in rows}),
        "comparisons": rows,
        "warning": "Checks only supplied evidence. Use independently verified isomeric SMILES for connectivity, tetrahedra and E/Z. Review unspecified stereochemistry, racemates, mixtures, axial chirality and reference provenance. No graphs changed.",
    }
