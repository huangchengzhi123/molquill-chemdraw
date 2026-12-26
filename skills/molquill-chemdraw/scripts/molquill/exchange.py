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


def _standard_inchi(source):
    """Use InChI's own MOL parser for text and the graph API for a molecule.

    Parsing the text with RDKit before both conversions would miss cases
    where the standard MOL reader interprets a crowded wedge as unknown.
    """
    try:
        from rdkit.Chem import rdinchi

        if not hasattr(rdinchi, "MolBlockToInchi"):
            return None
        with rdBase.BlockLogs():
            value, status, *_ = (
                rdinchi.MolBlockToInchi(source)
                if isinstance(source, str)
                else rdinchi.MolToInchi(source)
            )
        return value if value and status in (0, 1) else None
    except (ImportError, ValueError, RuntimeError):
        return None


def _exchange_layout(mol, smiles, position, *, standard=None):
    """Write and parse a trial block before accepting the 2D orientation.

    A default 2D layout may put two neighbours on top of each other at a
    stereogenic bridgehead. Try independent layouts of exactly the same
    graph. Never repair a lost tetrahedron by manipulating its parity.
    """
    from .geometry import _edges, _options, _quality

    def layouts(graph):
        first = Chem.Mol(graph)
        rdDepictor.Compute2DCoords(first)
        yield "standard", first
        for mode, alt, _ in _options(graph, False, None):
            yield mode, alt

    def candidates():
        yield from layouts(mol)
        if verified or mol.GetNumAtoms() < 3:
            return
        # Different atom order can change which bond is wedged in MOL.
        # Preserve the complete graph and retain only a verified layout.
        reverse = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
        for mode, trial in layouts(reverse):
            yield "reverse-order-" + mode, trial

    verified = []
    for mode, trial in candidates():
        try:
            with rdBase.BlockLogs():
                block = Chem.MolToMolBlock(trial)
                reread = Chem.MolFromMolBlock(block, strictParsing=True)
                if reread is None or canonical(reread) != smiles:
                    continue
            if standard is not None and _standard_inchi(block) != standard:
                continue
            edges = _edges(trial)
            hetero = np.array([a.GetAtomicNum() != 6 for a in trial.GetAtoms()], float)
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


def inventory(mols, reviewed=False, *, racemates=(), stereo_review=(), variants=()):
    if not mols:
        raise ValueError("A drawing with at least one chemical structure is required")
    flags = {r["position"]: ",".join(r["flags"]) for r in stereo_review}
    names = {r["position"]: r["name"] for r in variants}
    buffer = io.StringIO()
    expected = []
    standards = []
    rows = []
    with Chem.SDWriter(buffer) as writer:
        writer.SetProps(
            [
                "MQ_INDEX",
                "FORMULA",
                "ISOMERIC_SMILES",
                "REVIEW",
                "UNSPECIFIED_COUNT",
                "MQ_STEREO_SCOPE",
                "MQ_STEREO_REVIEW",
                "MQ_VARIANT",
            ]
        )
        for i, source in enumerate(mols, 1):
            sm = canonical(source)
            expected.append(sm)
            # Re-layout explicitly. Bracketed MOL exports may superimpose
            # copies, changing E/Z when another program reads coordinates.
            mol = Chem.MolFromSmiles(sm)
            if mol is None:
                raise Mismatch(f"Could not reconstruct SDF entry {i}")
            standard = _standard_inchi(mol)
            standards.append(standard)
            mol, layout = _exchange_layout(mol, sm, i, standard=standard)
            formula = rdMolDescriptors.CalcMolFormula(mol)
            count_unknown = len(unspecified(mol))
            label = "reference-draft" if reviewed else "source-graph"
            mol.SetProp("_Name", f"MolQuill {i:03d}")
            mol.SetProp("MQ_INDEX", str(i))
            mol.SetProp("FORMULA", formula)
            mol.SetProp("ISOMERIC_SMILES", sm)
            mol.SetProp("REVIEW", label)
            mol.SetProp("UNSPECIFIED_COUNT", str(count_unknown))
            if i in racemates:
                mol.SetProp("MQ_STEREO_SCOPE", "printed-racemate-review")
            if i in flags:
                mol.SetProp("MQ_STEREO_REVIEW", flags[i])
            if i in names:
                mol.SetProp("MQ_VARIANT", names[i])
            writer.write(mol)
            rows.append(
                {
                    "position": i,
                    "formula": formula,
                    "smiles": sm,
                    "unspecified_count": count_unknown,
                    "coordinate_method": layout,
                    "molfile_inchi": "matched" if standard else "unavailable",
                    **({"variant": names[i]} if i in names else {}),
                    **({"stereo_review": flags[i].split(",")} if i in flags else {}),
                    **({"stereo_scope": "printed-racemate-review"} if i in racemates else {}),
                }
            )
    contents = buffer.getvalue()
    data = contents.encode("utf-8")
    parts = contents.replace("\r\n", "\n").split("$$$$\n")
    if len(parts) != len(standards) + 1 or parts[-1].strip():
        raise Mismatch("Unexpected SDF record boundaries.")
    for i, (text, standard) in enumerate(zip(parts[:-1], standards, strict=True), 1):
        body, marker, _ = text.partition("\nM  END")
        if not marker or (
            standard is not None and _standard_inchi(body + marker + "\n") != standard
        ):
            raise Mismatch(f"Direct MOL/InChI interpretation changed at position {i}.")
    back = list(Chem.ForwardSDMolSupplier(io.BytesIO(data), strictParsing=True))
    if any(m is None for m in back):
        raise Mismatch("Unreadable SDF record")
    _compare(back, expected, "Reopened explicit SDF")
    for i, (row, m) in enumerate(zip(rows, back, strict=True), 1):
        if (
            m.GetProp("MQ_INDEX") != str(i)
            or m.GetProp("ISOMERIC_SMILES") != row["smiles"]
            or rdMolDescriptors.CalcMolFormula(m) != row["formula"]
            or (m.GetProp("MQ_STEREO_SCOPE") if m.HasProp("MQ_STEREO_SCOPE") else None)
            != row.get("stereo_scope")
            or (m.GetProp("MQ_STEREO_REVIEW") if m.HasProp("MQ_STEREO_REVIEW") else None)
            != flags.get(i)
            or (m.GetProp("MQ_VARIANT") if m.HasProp("MQ_VARIANT") else None) != names.get(i)
        ):
            raise Mismatch(f"SDF order, formula or review metadata changed at position {i}")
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
    racemates = verified.get("racemate_positions", [])
    stereo_review = verified.get("stereo_review", [])
    data, rows = inventory(
        mols,
        reviewed=bool(verified["replication"]),
        racemates=racemates,
        stereo_review=stereo_review,
        variants=verified.get("variants", []),
    )
    summary = {
        "source_cdxml_sha256": _digest(doc),
        "structures_sdf_sha256": _digest(data),
        "source_status": verified["replication"],
        "records": rows,
        "racemate_positions": racemates,
        "readback_isomeric_smiles_match": True,
        "warning": (
            "Molecule order follows the drawing data. Inspect the original for reaction roles, labels, "
            "mixtures and axial projections. SDF coordinates are regenerated. "
            "Readback checks the candidate graphs only."
        ),
    }
    checked = sum(row["molfile_inchi"] == "matched" for row in rows)
    summary["molfile_inchi_checks"] = checked
    if checked < len(rows):
        summary["warning"] += (
            f" Standard InChI comparison unavailable for {len(rows) - checked} records."
        )
    if stereo_review:
        summary["warning"] += (
            " Read MQ_STEREO_REVIEW for source uncertainties. Third-party tools can discard SD fields."
        )
    if count := verified.get("generic_diagrams"):
        summary["generic_diagrams_excluded"] = count
        summary["warning"] += (
            f" Excluded {count} generic or truncated diagrams without complete assignments."
        )
    out.mkdir(exist_ok=False, parents=True)
    for name, payload in [("structures.sdf", data), ("inventory.json", json_bytes(summary))]:
        with (out / name).open("xb") as stream:
            stream.write(payload)
    return {
        "ok": True,
        "structures": len(rows),
        "molfile_inchi_checks": checked,
        "variants": verified.get("variants", []),
        "stereo_review": stereo_review,
        **({"generic_diagrams_excluded": count} if count else {}),
        "racemate_positions": racemates,
        "path": str(out.resolve()),
        "readback_isomeric_smiles_match": True,
        "warning": summary["warning"],
    }
