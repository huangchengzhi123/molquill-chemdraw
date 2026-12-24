"""Bounded CLI file import. Specs and MCP calls never follow paths inside data."""

import csv
import io
import json
from collections import Counter
from pathlib import Path

from rdkit import Chem, rdBase

from .chemistry import canonical, check_scope, prepare
from .schema import Figure, Item, Step
from .verify import Mismatch, decode, load_xml


def reaction(value: str) -> Step:
    parts = value.split(">>")
    if len(parts) != 2 or ">" in "".join(parts):
        raise ValueError("Use 'A.B>>C.D' with plain SMILES. Supply conditions in above or below.")

    def side(value):
        return [Item(smiles=part) for part in value.split(".")]

    return Step(reactants=side(parts[0]), products=side(parts[1]))


def _from_graph(m):
    check_scope(m)
    return Item(smiles=canonical(m))


def read_spec(path: Path) -> Figure:
    if not path.is_file() or path.stat().st_size > 6_000_000:
        raise ValueError("Select a regular input file under 6 MB")
    raw = path.read_bytes()
    suffix = path.suffix.lower()
    if suffix == ".json":
        return Figure.model_validate(json.loads(raw.decode("utf-8-sig")))
    if suffix in {".mol", ".mdl"}:
        return Figure(molecules=[Item(molblock=raw.decode("utf-8-sig"))])
    if suffix in {".cdxml", ".cdx"}:
        xml = suffix == ".cdxml"
        mols = decode(raw, binary=not xml)
        if not mols:
            raise ValueError("No readable chemical graphs in this ChemDraw file")
        if xml:
            root = load_xml(raw)
            nested = root.findall(".//n/fragment")
            if len(root.findall(".//fragment")) - len(nested) != len(mols):
                raise ValueError(
                    "Nested or unsupported fragments. Supply reviewed MOL or SDF instead."
                )
        return Figure(molecules=[_from_graph(m) for m in mols])
    if suffix == ".sdf":
        items = []
        with rdBase.BlockLogs():
            for i, mol in enumerate(Chem.ForwardSDMolSupplier(io.BytesIO(raw)), 1):
                if mol is None:
                    raise ValueError(f"Could not read SDF record {i}")
                check_scope(mol)
                title = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
                item = Item(molblock=Chem.MolToMolBlock(mol), label=title)
                restored = Chem.MolFromMolBlock(item.molblock)
                if restored is None or canonical(restored) != canonical(mol):
                    raise ValueError(f"Could not preserve SDF record {i}")
                items.append(item)
                if i > 48:
                    raise ValueError("Split SDF into at most 48 records")
        return Figure(molecules=items)
    if suffix in {".csv", ".tsv"}:
        reader = csv.DictReader(
            io.StringIO(raw.decode("utf-8-sig"), newline=""),
            delimiter="," if suffix == ".csv" else "\t",
        )
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError("Supply unique CSV headers")
        unknown = set(reader.fieldnames) - set(Item.model_fields)
        if unknown:
            raise ValueError("Unknown CSV columns: " + ", ".join(sorted(unknown)))
        items = []
        for n, row in enumerate(reader, 2):
            if None in row:
                raise ValueError(f"Extra CSV field on row {n}")
            data = {k: v.strip() for k, v in row.items() if v and v.strip()}
            for k in {"cyclic", "keep_2d"} & data.keys():
                if data[k].lower() not in {"true", "false"}:
                    raise ValueError(f"Use true or false for {k} on row {n}")
                data[k] = data[k].lower() == "true"
            if "rotate" in data:
                data["rotate"] = float(data["rotate"])
            items.append(Item.model_validate(data))
            if len(items) > 48:
                raise ValueError("Split CSV into at most 48 items")
        return Figure(molecules=items)
    raise ValueError("Expected .json, .sdf, .mol, .cdxml, .cdx, .csv or .tsv")


def compare_file(path: Path, against: Path) -> dict:
    """Compare the multiset of complete molecular graphs, allowing arbitrary page order."""
    if path.suffix.lower() not in {".mol", ".mdl", ".sdf", ".cdxml", ".cdx"}:
        raise ValueError("Audit expects an editable chemistry file")
    expected_entries = prepare(read_spec(against))
    expected = Counter(e.expected for e in expected_entries if e.mol is not None)
    if not expected:
        raise ValueError(
            "No molecular graphs in the reference. Text-only formulas cannot be audited."
        )
    actual = Counter(e.expected for e in prepare(read_spec(path)) if e.mol is not None)
    if expected != actual:
        raise Mismatch(
            f"Graph inventory differs. Missing {sum((expected - actual).values())}, "
            f"unexpected {sum((actual - expected).values())}. Check stereo, salts and counts."
        )
    return {
        "ok": True,
        "matched_graphs": sum(expected.values()),
        "text_only_reference_items": len(expected_entries) - sum(expected.values()),
        "scope": "Isomeric molecular graphs with multiplicities. Order, roles, labels and layout are not compared.",
    }
