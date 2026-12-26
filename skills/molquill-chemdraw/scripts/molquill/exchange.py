"""Generate a separate, explicit molecular inventory. Never convert visual shorthand."""

import io
import json
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import rdDepictor, rdMolDescriptors

from .chemistry import canonical, unspecified
from .pipeline import _digest, check_folder, json_bytes
from .verify import Mismatch, _compare, decode, load_xml


def _exchange_layout(mol, smiles, position):
    """Write and parse a trial block before accepting the 2D orientation.

    A default 2D layout may put two neighbours on top of each other at a
    stereogenic bridgehead. Try independent layouts of exactly the same
    graph. Never repair a lost tetrahedron by manipulating its parity.
    """
    from .geometry import _edges, _options, _quality

    def candidates():
        first = Chem.Mol(mol)
        rdDepictor.Compute2DCoords(first)
        yield "standard", first
        for mode, alt, _ in _options(mol, False, None):
            yield mode, alt

    edges = _edges(mol)
    hetero = np.array([a.GetAtomicNum() != 6 for a in mol.GetAtoms()], float)
    verified = []
    for mode, trial in candidates():
        try:
            with rdBase.BlockLogs():
                reread = Chem.MolFromMolBlock(Chem.MolToMolBlock(trial), strictParsing=True)
                if reread is None or canonical(reread) != smiles:
                    continue
            coords = trial.GetConformer().GetPositions()[:, :2]
            if not np.isfinite(coords).all():
                continue
            if not len(edges):
                return trial, mode
            scale = np.median(np.linalg.norm(coords[edges[:, 1]] - coords[edges[:, 0]], axis=1))
            if scale < 1.0e-5:
                continue
            score, quality = _quality(coords / scale, edges, hetero)
        except (ValueError, RuntimeError):
            continue
        verified.append((score, trial, mode))
        if score < 1.5 and not quality["bond_proximity"]:
            break
    if not verified:
        raise Mismatch(f"No stereochemically intact SDF layout at position {position}.")
    return min(verified, key=lambda row: row[0])[1:]


def inventory(mols, reviewed=False):
    if not mols:
        raise ValueError("A drawing with at least one chemical structure is required")
    buffer = io.StringIO()
    expected = []
    rows = []
    with Chem.SDWriter(buffer) as writer:
        writer.SetProps(["MQ_INDEX", "FORMULA", "ISOMERIC_SMILES", "REVIEW", "UNSPECIFIED_COUNT"])
        for i, source in enumerate(mols, 1):
            sm = canonical(source)
            expected.append(sm)
            # Re-layout explicitly. Bracketed MOL exports may superimpose
            # copies, changing E/Z when another program reads coordinates.
            mol = Chem.MolFromSmiles(sm)
            if mol is None:
                raise Mismatch(f"Could not reconstruct SDF entry {i}")
            mol, layout = _exchange_layout(mol, sm, i)
            formula = rdMolDescriptors.CalcMolFormula(mol)
            count_unknown = len(unspecified(mol))
            label = "reference-draft" if reviewed else "source-graph"
            mol.SetProp("_Name", f"MolQuill {i:03d}")
            mol.SetProp("MQ_INDEX", str(i))
            mol.SetProp("FORMULA", formula)
            mol.SetProp("ISOMERIC_SMILES", sm)
            mol.SetProp("REVIEW", label)
            mol.SetProp("UNSPECIFIED_COUNT", str(count_unknown))
            writer.write(mol)
            rows.append(
                {
                    "position": i,
                    "formula": formula,
                    "smiles": sm,
                    "unspecified_count": count_unknown,
                    "coordinate_method": layout,
                }
            )
    data = buffer.getvalue().encode("utf-8")
    back = list(Chem.ForwardSDMolSupplier(io.BytesIO(data), strictParsing=True))
    if any(m is None for m in back):
        raise Mismatch("Unreadable SDF record")
    _compare(back, expected, "Reopened explicit SDF")
    for i, (row, m) in enumerate(zip(rows, back, strict=True), 1):
        if (
            m.GetProp("MQ_INDEX") != str(i)
            or m.GetProp("ISOMERIC_SMILES") != row["smiles"]
            or rdMolDescriptors.CalcMolFormula(m) != row["formula"]
        ):
            raise Mismatch(f"SDF record order or formula changed at position {i}")
    return data, rows


def exchange(folder: Path, out: Path):
    if out.exists() or out.is_symlink():
        raise FileExistsError("Choose a new exchange folder")
    verified = check_folder(folder)
    doc = (folder / "figure.cdxml").read_bytes()
    if load_xml(doc).findall(".//bracketedgroup"):
        raise ValueError("Use the full drawing with explicit repeats for exchange")
    mols = decode(doc)
    expected = [
        e["smiles"]
        for e in json.loads((folder / "report.json").read_bytes())["entries"]
        if e.get("smiles")
    ]
    _compare(mols, expected, "Source inventory")
    data, rows = inventory(mols, reviewed=bool(verified["replication"]))
    summary = {
        "source_cdxml_sha256": _digest(doc),
        "structures_sdf_sha256": _digest(data),
        "source_status": verified["replication"],
        "records": rows,
        "readback_isomeric_smiles_match": True,
        "warning": (
            "Molecule order follows the drawing data. Inspect the original for reaction roles, labels, "
            "mixtures and axial projections. SDF coordinates are regenerated. "
            "Readback checks the candidate graphs only."
        ),
    }
    out.mkdir(exist_ok=False, parents=True)
    for name, payload in [("structures.sdf", data), ("inventory.json", json_bytes(summary))]:
        with (out / name).open("xb") as stream:
            stream.write(payload)
    return {
        "ok": True,
        "structures": len(rows),
        "path": str(out.resolve()),
        "readback_isomeric_smiles_match": True,
        "warning": summary["warning"],
    }
