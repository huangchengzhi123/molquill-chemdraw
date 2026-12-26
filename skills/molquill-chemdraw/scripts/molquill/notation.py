"""Bracketed companion for expanded repeats. The main drawing always stays explicit."""

import json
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
from .scratch import temporary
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
        if not nt:
            raise ValueError("No verified bracket template for this repeat")
        item = Item.model_validate(nt["item"])
        pose = Pose.model_validate(nt["pose_in_bonds"])
        pose.points = (np.asarray(pose.points) * c.bond + offset).round(5).tolist()
        _space_expansions(item, pose, c)
        short.canvas.poses[j] = pose
        short.molecules[j] = item
        points = [pose.points[i] for i in nt["atom_indices"]]
        for k, unit in enumerate([rep, *rep.get("additional", [])]):
            if unit["count"] not in range(2, 10) or (
                unit["count"] > 4 and len(unit["original_vertices"]) != 1
            ):
                raise ValueError("No verified bracket template for this repeat")
            brackets = [
                (x * c.bond + offset[0], y * c.bond + offset[1], v * c.bond + offset[1])
                for x, y, v in unit["brackets"]
            ]
            specs[(j, k)] = {
                "points": points,
                "brackets": brackets,
                "origin": offset,
                "repeat": unit,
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
    for key, spec in specs.items():
        j = key[0] if isinstance(key, tuple) else key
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
                # ChemDraw rebuilds the group from its visible bracket tag.
                # A RepeatCount on the graphic alone can revert to two.
                tag = ET.SubElement(g, "objecttag", TagType="Unknown", Name="bracketusage")
                scale = float(root.get("BondLength", "14.4"))
                size = float(np.clip(float(root.get("LabelSize", "10")) * 0.74, 3, 36))
                point = _p(x + 0.29 * scale, v + 0.15 * scale)
                if "number_box" in rep and "origin" in spec:
                    rect = np.array(rep["number_box"]) * scale + np.tile(spec["origin"], 2)
                    size = float(np.clip((rect[3] - rect[1]) / 0.716, 3, 36))
                    point = _p(rect[0], rect[3])
                t = ET.SubElement(tag, "t", p=point, CaptionLineHeight="variable")
                ET.SubElement(t, "s", font="3", size=f"{size:.3f}", color="0").text = str(
                    rep["count"]
                )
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
    for key, spec in specs.items():
        j = key[0] if isinstance(key, tuple) else key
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
            tags = graphic.findall("objecttag[@Name='bracketusage']")
            if k:
                if (
                    graphic.get("BracketUsage") != "MultipleGroup"
                    or len(tags) != 1
                    or len(tags[0].findall("t")) != 1
                    or "".join(tags[0].find("t").itertext()).strip() != str(rep["count"])
                ):
                    raise Mismatch(f"Incorrect visible repeat count on structure {j + 1}")
            elif tags:
                raise Mismatch("Duplicate repeat count on the other bracket")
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


def _preview(page, specs):
    """Draw only the printed bracket and count over the short, editable layout."""
    root = ET.fromstring(preview.portable(page))
    for spec in specs.values():
        repeat = spec["repeat"]
        for k, (x, y, v) in enumerate(spec["brackets"]):
            dy = v - y
            bow = repeat.get("bows", [0, 0])[k] * page.theme.bond
            if abs(bow) < 0.015 * abs(dy):
                bow = (-1 if k == 0 else 1) * 0.128 * dy
            ET.SubElement(
                root,
                "path",
                d=f"M{x} {y} Q{x + 2 * bow} {(y + v) * 0.5} {x} {v}",
                fill="none",
                stroke="#000000",
                **{"stroke-width": str(page.theme.width)},
            )
            if k:
                if "number_box" in repeat:
                    rect = np.array(repeat["number_box"]) * page.theme.bond + np.tile(
                        spec["origin"], 2
                    )
                    cx = (rect[0] + rect[2]) * 0.5
                    base = rect[3]
                    fs = (rect[3] - rect[1]) / 0.716
                else:
                    cx = x + 0.29 * page.theme.bond
                    base = v + 0.15 * page.theme.bond
                    fs = page.theme.font * 0.74
                ET.SubElement(
                    root,
                    "text",
                    x=str(cx),
                    y=str(base),
                    fill="#000000",
                    **{
                        "text-anchor": "middle",
                        "font-size": str(fs),
                        "font-family": "Arial, Liberation Sans, sans-serif",
                    },
                ).text = str(repeat["count"])
    return preview.trim_canvas(ET.tostring(root, encoding="utf-8"), page)


def companion(folder: Path, out: Path, pixels=2400, *, engine="auto"):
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
    if engine not in ("auto", "portable", "native"):
        raise ValueError("Unknown rendering engine")
    files = {"notation.cdxml": doc}
    if engine == "portable" or engine == "auto" and not native.availability()[0]:
        report = dict(
            engine="portable",
            repeat_groups_verified=len(specs),
            reexpanded_isomeric_smiles_match=True,
        )
        files["notation.svg"] = _preview(page, specs)
    else:
        report = _desktop(files, entries, page, doc, specs, expected)
    report["warning"] = (
        "Bracketed notation only. Software ignoring repeat groups reads a shorter molecule. "
        "MOL conversions of unsaturated repeats can reverse E/Z if copies overlap. "
        "Use exchange on the explicit drawing for SDF. Do not export from the notation version."
    )
    files["notation.png"] = preview.raster(files["notation.svg"], pixels)[0]
    return _save_companion(files, report, out)


def _desktop(files, entries, page, doc, specs, expected):
    with temporary(prefix="mq-") as temp:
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
        report["engine"] = "native"
        files["notation.cdx"] = (stage / "figure.cdx").read_bytes()
        files["notation.svg"] = preview.native((stage / "export.svg").read_bytes(), page)
        return report


def _save_companion(files, report, out):
    report["sha256"] = {k: _digest(v) for k, v in files.items()}
    files["notation-report.json"] = json_bytes(report)
    out.mkdir(exist_ok=False, parents=True)
    for name, data in files.items():
        with (out / name).open("xb") as f:
            f.write(data)
    return {
        "ok": True,
        "repeat_groups_verified": report["repeat_groups_verified"],
        "engine": report["engine"],
        "reexpanded_isomeric_smiles_match": True,
        "path": str(out.resolve()),
        "files": list(files),
        "warning": report["warning"],
    }
