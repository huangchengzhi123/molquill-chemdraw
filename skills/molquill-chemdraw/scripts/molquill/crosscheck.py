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
    xyz: str | None = Field(None, min_length=1, max_length=32768)
    ion: Literal["M", "[M]+", "[M+H]+", "[M+Na]+", "[M+K]+", "[M+NH4]+", "[M-H]-"] = "M"
    inchikey: str | None = Field(None, pattern=r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")

    @model_validator(mode="after")
    def consistent(self):
        if not self.source.strip() or not (
            self.formula or self.inchikey or self.smiles or self.xyz
        ):
            raise ValueError("Supply a source plus a formula, isomeric SMILES, XYZ or InChIKey")
        if self.xyz and any(not ch.isprintable() and ch not in "\t\r\n" for ch in self.xyz):
            raise ValueError("Use printable XYZ rows separated by line breaks.")
        if self.xyz and self.smiles:
            raise ValueError("Give XYZ and SMILES as separate evidence rows for the same position.")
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


def _review_links(result, position, sites):
    """Link only unambiguous changes to verified sketch positions on this sheet."""
    if not sites or result.get("ambiguous_positions") or result.get("exact"):
        return
    group = sites[position - 1]
    if group["smiles"] != result["observed"]:
        return
    order = result.get("bond_order_check", {})
    if not order.get("ambiguous", True):
        for change in order["changes"]:
            pair = "-".join(map(str, change["observed_atoms"]))
            if pair in group.get("visible_bonds", {}):
                change["review"] = f"stereo.html?mol={position}&bond={pair}"
    for change in result.get("changes", []):
        atoms = change.get("observed_atoms")
        if not atoms:
            continue
        hits = [
            i
            for i, row in enumerate(group["sites"])
            if row["type"] == change["type"] and row.get("canonical_atoms") == atoms
        ]
        if len(hits) == 1:
            change["review"] = f"stereo.html?mol={position}&site={hits[0]}"


def crosscheck(folder: Path, refs: References):
    sites = []
    verified = check_folder(folder, _sites=sites)
    doc = (folder / "figure.cdxml").read_bytes()
    if refs.source_cdxml_sha256 != _digest(doc):
        raise Mismatch("Evidence was prepared for another CDXML file. Check the record order.")
    mols = decode(doc)
    rows = []
    for e in refs.evidence:
        if e.position > len(mols):
            raise ValueError("Evidence position exceeds the molecular inventory")
        mol = mols[e.position - 1]
        r = e.model_dump(exclude_none=True, exclude={"xyz"})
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
        if e.smiles or e.xyz:
            from .chemistry import canonical
            from .stereocheck import difference

            reference = e.smiles
            if e.xyz:
                from .evidence3d import infer_xyz

                r["coordinate_model"] = infer_xyz(e.xyz)
                reference = r["coordinate_model"]["smiles"]
            r["structure_check"] = difference(reference, canonical(mol))
            _review_links(r["structure_check"], e.position, sites)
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
        "stereo_review": verified.get("stereo_review", []),
        "variants": verified.get("variants", []),
        "stereo_graph_positions_unchecked": sorted(
            set(range(1, len(mols) + 1)) - {r["position"] for r in rows if "structure_check" in r}
        ),
        "source_cdxml_sha256": refs.source_cdxml_sha256,
        "molecule_count": len(mols),
        "racemate_positions": verified.get("racemate_positions", []),
        "positions_checked": len({r["position"] for r in rows}),
        "discrepant_positions": problems,
        "stereo_graph_positions_checked": len(
            {r["position"] for r in rows if r.get("structure_check")}
        ),
        "mirror_positions": sorted(
            {r["position"] for r in rows if r.get("structure_check", {}).get("mirror")}
        ),
        "bond_order_discrepancies": sorted(
            {r["position"] for r in rows if r.get("structure_check", {}).get("bond_order_check")}
        ),
        "bridge_discrepancies": sorted(
            {r["position"] for r in rows if r.get("structure_check", {}).get("bridge_changes")}
        ),
        "unchecked_positions": sorted(set(range(1, len(mols) + 1)) - {r["position"] for r in rows}),
        "comparisons": rows,
        "warning": "Checks only supplied evidence. A match does not clear source conflicts in stereo_review. Use independent isomeric SMILES or checked all-atom XYZ for connectivity, tetrahedra and E/Z. Mirrored assignments are discrepancies. Review unspecified stereochemistry, racemates, mixtures, axial chirality and reference provenance. No graphs changed.",
    }
