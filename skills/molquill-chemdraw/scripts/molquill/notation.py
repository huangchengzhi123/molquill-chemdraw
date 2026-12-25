"""Native-only companion for expanded repeats. The main drawing always stays explicit."""

import json
import tempfile
from copy import deepcopy
from itertools import count
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np

from . import native, preview
from .cdxml import _p
from .pipeline import _digest, check_folder, json_bytes, plan
from .replica import _space_expansions
from .schema import Figure, Item, Pose
from .verify import Mismatch, _compare, _near, _numbers, decode, inspect_native, load_xml


def _ids(root):
    return (str(i) for i in count(max(int(n.get("id")) for n in root.iter() if n.get("id")) + 1))


def _coordinates(evidence, full):
    if not full.canvas or not evidence.get("vector_trace"):
        raise ValueError("Expected a successful vector replica")
    c = full.canvas
    offset = np.asarray(evidence["vector_trace"]["origin_pt"])
    short = full.model_copy(deep=True)
    specs = {}
    for j, record in enumerate(evidence["molecules"]):
        rep = record.get("expanded_repeat")
        if not rep:
            continue
        nt = rep.get("notation")
        if not nt or rep["count"] not in (2, 3, 4):
            raise ValueError("No verified bracket template for this repeat")
        item = Item.model_validate(nt["item"])
        pose = Pose.model_validate(nt["pose_in_bonds"])
        pose.points = (np.asarray(pose.points) * c.bond + offset).round(5).tolist()
        _space_expansions(item, pose, c)
        short.canvas.poses[j] = pose
        short.molecules[j] = item
        points = [pose.points[i] for i in nt["atom_indices"]]
        brackets = [
            (x * c.bond + offset[0], y * c.bond + offset[1], v * c.bond + offset[1])
            for x, y, v in rep["brackets"]
        ]
        specs[j] = {
            "points": points,
            "brackets": brackets,
            "repeat": rep,
            "expanded": [
                (np.asarray(v["xy"]) * c.bond + offset).tolist()
                for v in record["trace"]["vertices"]
            ],
        }
    if not specs:
        raise ValueError("This replica contains no supported expanded repeats.")
    return Figure.model_validate(short.model_dump()), specs


def _locate(frag, spec):
    rep = spec["repeat"]
    needed = set(rep["original_vertices"]) | {i for pair in rep["crossings"] for i in pair}
    ids = {}
    for i in needed:
        hits = [
            a.get("id") for a in frag.findall("n") if _near(_numbers(a, "p"), spec["points"][i])
        ]
        if len(hits) != 1:
            raise Mismatch("Ambiguous repeat vertex")
        ids[i] = hits[0]
    sides = []
    for a, b in rep["crossings"]:
        hits = [e for e in frag.findall("b") if {e.get("B"), e.get("E")} == {ids[a], ids[b]}]
        if len(hits) != 1 or float(hits[0].get("Order", "1")) != 1:
            raise Mismatch("Missing single bond crossing a repeat")
        sides.append((hits[0], ids[a if a in rep["original_vertices"] else b]))
    return ids, sides


def _bracket(data, specs, width):
    root = load_xml(data)
    page = root.find("page")
    uid = _ids(root)
    for j, spec in specs.items():
        frag = page.findall("fragment")[j]
        ids, sides = _locate(frag, spec)
        rep = spec["repeat"]
        members = " ".join(ids[i] for i in rep["original_vertices"])
        group = ET.SubElement(
            page,
            "bracketedgroup",
            id=next(uid),
            BracketedObjectIDs=members,
            BracketUsage="MultipleGroup",
            RepeatCount=str(rep["count"]),
        )
        for k, ((x, y, v), (edge, inner)) in enumerate(zip(spec["brackets"], sides, strict=True)):
            coords = _p(x, y, x, v) if k else _p(x, v, x, y)
            g = ET.SubElement(
                page,
                "graphic",
                id=next(uid),
                GraphicType="Bracket",
                BracketType="Round",
                LineWidth=str(width),
                BoundingBox=coords,
            )
            if k:
                g.set("BracketUsage", "MultipleGroup")
                g.set("RepeatCount", str(rep["count"]))
            att = ET.SubElement(group, "bracketattachment", id=next(uid), GraphicID=g.get("id"))
            ET.SubElement(
                att, "crossingbond", id=next(uid), BondID=edge.get("id"), InnerAtomID=inner
            )
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)


def _check_groups(data, specs, expected):
    """Reconstruct the explicit graph in memory from the saved group memberships.

    Never trust a matching picture, nor the shorter graph a generic CDX reader
    sees if it ignores bracket metadata.
    """
    root = load_xml(data)
    page = root.find("page")
    uid = _ids(root)
    groups = page.findall("bracketedgroup")
    if len(groups) != len(specs):
        raise Mismatch("Changed bracket group count")
    for j, spec in specs.items():
        frag = page.findall("fragment")[j]
        rep = spec["repeat"]
        ids, sides = _locate(frag, spec)
        atoms = rep["original_vertices"]
        members = {ids[i] for i in atoms}
        found = [g for g in groups if set(g.get("BracketedObjectIDs", "").split()) == members]
        if (
            len(found) != 1
            or found[0].get("BracketUsage") != "MultipleGroup"
            or float(found[0].get("RepeatCount", "0")) != rep["count"]
        ):
            raise Mismatch(f"Missing repeat annotation on structure {j + 1}")
        g = found[0]
        crossings = g.findall("bracketattachment")
        if len(crossings) != 2:
            raise Mismatch("Expected a pair of bracket attachments")
        for k, (edge, inner) in enumerate(sides):
            hits = [
                att
                for att in crossings
                if any(
                    t.get("BondID") == edge.get("id") and t.get("InnerAtomID") == inner
                    for t in att.findall("crossingbond")
                )
            ]
            if len(hits) != 1:
                raise Mismatch("Repeat crossing changed")
            graphic = next(
                (el for el in page.findall("graphic") if el.get("id") == hits[0].get("GraphicID")),
                None,
            )
            x, y, v = spec["brackets"][k]
            if (
                graphic is None
                or graphic.get("BracketType") != "Round"
                or not _near(_numbers(graphic, "BoundingBox"), (x, y, x, v) if k else (x, v, x, y))
            ):
                raise Mismatch("Bracket type or location changed")
        # Copy the actual saved atoms and internal bonds. The template supplies
        # the placement only. A fresh parser must recover every original E/Z.
        orig = {n.get("id"): n for n in frag.findall("n")}
        bonds = [e for e in frag.findall("b") if {e.get("B"), e.get("E")} <= members]
        for i in atoms:
            orig[ids[i]].set("p", _p(*spec["expanded"][i]))
        left = sides[0][1]
        out, right = sides[1]
        endpoint = "B" if out.get("B") == right else "E"
        last = right
        if len(rep["added_vertices"]) + 1 != rep["count"]:
            raise Mismatch("Invalid repeat count")
        for copy in rep["added_vertices"]:
            mapping = {}
            for a, b in zip(atoms, copy, strict=True):
                n = deepcopy(orig[ids[a]])
                mapping[ids[a]] = next(uid)
                n.set("id", mapping[ids[a]])
                n.set("p", _p(*spec["expanded"][b]))
                frag.append(n)
            for old in bonds:
                e = deepcopy(old)
                e.set("id", next(uid))
                for end in ("B", "E"):
                    e.set(end, mapping[old.get(end)])
                frag.append(e)
            ET.SubElement(frag, "b", id=next(uid), B=last, E=mapping[left])
            last = mapping[right]
        out.set(endpoint, last)
        page.remove(g)
    _compare(decode(ET.tostring(root, encoding="utf-8")), expected, "Re-expanded notation")
    return len(specs)


def companion(folder: Path, out: Path, pixels=2400):
    if not 480 <= pixels <= 4800:
        raise ValueError("pixels must be 480–4800")
    if out.exists() or out.is_symlink():
        raise FileExistsError("Choose a new companion folder")
    if not check_folder(folder)["replication"]:
        raise ValueError("Expected a successful replication folder")
    evidence = json.loads((folder / "recognition.json").read_bytes())
    full = Figure.model_validate_json((folder / "source.json").read_bytes())
    expected = [e.expected for e in plan(full)[0]]
    short, specs = _coordinates(evidence, full)
    entries, page, xml, _ = plan(short)
    doc = _bracket(xml, specs, full.canvas.stroke)
    _check_groups(doc, specs, expected)
    files = {"notation.cdxml": doc}
    with tempfile.TemporaryDirectory(prefix="mq-") as temp:
        stage = Path(temp)
        (stage / "figure.cdxml").write_bytes(doc)
        # ChemDraw's MOL representation is an additional check only on the
        # compact drawing, never a standalone deliverable.
        native.export(stage, len(entries) == 1)
        report = inspect_native(
            stage, entries, page, doc, expanded_mol=expected[0] if len(entries) == 1 else None
        )
        reopened = (stage / "reopened.cdxml").read_bytes()
        report["repeat_groups_verified"] = _check_groups(reopened, specs, expected)
        report["reexpanded_isomeric_smiles_match"] = True
        report["warning"] = (
            "Bracketed notation only. Software ignoring repeat groups reads a shorter molecule. "
            "MOL conversions of unsaturated repeats can reverse E/Z if copies overlap. "
            "Use exchange on the explicit drawing for SDF. Do not export from the notation version."
        )
        files["notation.cdx"] = (stage / "figure.cdx").read_bytes()
        files["notation.svg"] = preview.native((stage / "export.svg").read_bytes(), page)
        files["notation.png"] = preview.raster(files["notation.svg"], pixels)[0]
    report["sha256"] = {k: _digest(v) for k, v in files.items()}
    files["notation-report.json"] = json_bytes(report)
    out.mkdir(exist_ok=False, parents=True)
    for name, data in files.items():
        with (out / name).open("xb") as f:
            f.write(data)
    return {
        "ok": True,
        "repeat_groups_verified": len(specs),
        "reexpanded_isomeric_smiles_match": True,
        "path": str(out.resolve()),
        "files": list(files),
        "warning": report["warning"],
    }
