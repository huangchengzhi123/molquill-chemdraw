"""Read-only stereo evidence. Preserve the atom indices of the original sketch."""

from collections import Counter

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler, rdMolDescriptors


def _inside_angle(atom, xy, ends):
    """Flag acyclic small-angle wedging (IUPAC ST-1.2.3).

    Most readers use the signed volume of the two plain bonds and
    the wedge. The eye may instead follow the apparent ligand order.
    """
    if len(ends) != 1 or atom.IsInRing() or atom.GetDegree() != 3 or atom.GetTotalNumHs() != 1:
        return False
    i = atom.GetIdx()
    j = ends[0]["target"]
    rest = [n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() != j]
    if len(rest) != 2:
        return False
    plane = np.stack([np.asarray(xy[k]) - xy[i] for k in rest], axis=1)
    if abs(np.linalg.det(plane)) < 0.05:
        return False
    values = np.linalg.solve(plane, np.asarray(xy[j]) - xy[i])
    return bool(min(values) > 0.03)


def _canonical_indices(mol):
    """Map sketch vertices through dehydrogenation and canonical traversal."""
    ordered = Chem.Mol(mol)
    for atom in ordered.GetAtoms():
        atom.SetIntProp("_mqSketchVertex", atom.GetIdx())
    ordered = Chem.RemoveHs(ordered)
    smi = Chem.MolToSmiles(ordered)
    order = [int(i) for i in ordered.GetProp("_smilesAtomOutputOrder").strip("[],").split(",")]
    restored = Chem.MolFromSmiles(smi)
    if restored is None or restored.GetNumAtoms() != len(order):
        return {}
    return {ordered.GetAtomWithIdx(i).GetIntProp("_mqSketchVertex"): j for j, i in enumerate(order)}


def site_evidence(mol, xy, sketch, wedges, record):
    """Assign CIP on a copy. Label optical evidence separately from CIP."""
    view = Chem.Mol(mol)
    for obj in (*view.GetAtoms(), *view.GetBonds()):
        obj.ClearProp("_CIPCode")
    try:
        rdCIPLabeler.AssignCIPLabels(view, maxRecursiveIterations=100000)
    except (RuntimeError, ValueError):
        sketch.notes.append("CIP calculation stopped. Review the assigned configurations manually.")
        for obj in (*view.GetAtoms(), *view.GetBonds()):
            obj.ClearProp("_CIPCode")
    projection = {v["vertex"]: v for v in record.get("chair_projection", {}).get("centres", [])}
    lines = {e.ids[0]: e for _, _, e in sketch.links}
    waves = {i for a, b, e in sketch.links if e.kind == "wavy" for i in (a, b)}
    canon = _canonical_indices(mol)
    marks = []
    for potential in Chem.FindPotentialStereo(mol):
        index = int(potential.centeredOn)
        specified = str(potential.specified) == "Specified"
        if str(potential.type) == "Atom_Tetrahedral":
            obj = view.GetAtomWithIdx(index)
            kind = "tetrahedral"
            ids = [index]
            ends = [
                dict(
                    target=b,
                    mark=style,
                    source_mark=lines[path].kind if path in lines else None,
                    path=path,
                )
                for a, b, style, path in wedges
                if a == index
            ]
            if index in projection:
                mode = "projection"
            elif ends and all(e["source_mark"] in ("wedge", "hash") for e in ends):
                mode = "wedge"
            elif ends:
                mode = "interpreted"
            else:
                mode = "graph"
        elif str(potential.type) == "Bond_Double":
            obj = view.GetBondWithIdx(index)
            kind = "double"
            ids = [obj.GetBeginAtomIdx(), obj.GetEndAtomIdx()]
            ends = []
            mode = "geometry"
        else:
            sketch.notes.append(f"Stereo of type {potential.type} is outside the site audit.")
            continue
        if not specified:
            mode = "wavy" if waves.intersection(ids) else "unknown"
        center = np.mean([xy[i] for i in ids], axis=0)
        row = {
            "type": kind,
            "atoms": ids,
            "xy": center.round(6).tolist(),
            "specified": specified,
            "cip": obj.GetProp("_CIPCode") if specified and obj.HasProp("_CIPCode") else None,
            "evidence": mode,
        }
        if all(i in canon for i in ids):
            row["canonical_atoms"] = sorted(canon[i] for i in ids)
        if ends:
            row["marks"] = ends
        split = [
            lines[v["path"]].split_outline
            for v in ends
            if v["path"] in lines and lines[v["path"]].split_outline is not None
        ]
        if split and specified:
            row.update(
                evidence="split_outline",
                split_paths=split,
                review="Provisional taper beside a triple bond. Check a separate drawing or SI before accepting this configuration.",
            )
        if mode == "wedge" and _inside_angle(obj, xy, ends):
            row["evidence"] = "inside_angle"
            row["review"] = "IUPAC ST-1.2.3"
            sketch.notes.append(
                f"Review vertex {index}. A wedge lies inside the smaller angle. Confirm configuration independently before use."
            )
        if mode == "projection":
            row["position"] = projection[index].get("position")
        if kind == "double":
            row["substituents"] = list(obj.GetStereoAtoms())
        marks.append(row)
    from .bridgecheck import short_bridges

    info = {"formula": rdMolDescriptors.CalcMolFormula(mol), "sites": marks}
    if canon:
        info["canonical_smiles"] = Chem.MolToSmiles(Chem.RemoveHs(mol))
        info["vertex_order"] = [canon.get(i) for i in range(len(xy))]
    if bridges := short_bridges(mol):
        info["short_bridges"] = bridges
        if any(item["path_order"] == "review" for item in bridges):
            sketch.notes.append(
                "Check the relative configuration at both ends of a short bridge. The three paths have the same local order."
            )
    return info


def _link_corresponding_sites(groups, counts):
    """Link uniquely identifiable local neighbourhoods on one sheet.

    Ranks come from the same achiral graph. Compare local parities, never
    descriptor strings, and skip symmetry ties even if one mapping looks good.
    """
    from .stereocheck import _molecule, _planar, positions

    by_site = {}
    for group in groups:
        if not group["sites"] or not any(q.get("canonical_atoms") for q in group["sites"]):
            continue
        try:
            mol = _molecule(group["smiles"])
            flat = _planar(mol)
            graph = Chem.MolToSmiles(flat)
            ranks = list(Chem.CanonicalRankAtoms(flat, breakTies=False, includeChirality=False))
            frequency = Counter(ranks)
            local = positions(mol, ranks)
        except (ValueError, RuntimeError):
            continue
        for index, row in enumerate(group["sites"]):
            ids = row.get("canonical_atoms")
            if not ids or min(ids) < 0 or max(ids) >= len(ranks):
                continue
            neighbours = {a.GetIdx() for i in ids for a in mol.GetAtomWithIdx(i).GetNeighbors()}
            if any(frequency[ranks[i]] != 1 for i in set(ids) | neighbours):
                continue
            key = (row["type"], *sorted(ranks[i] for i in ids))
            if key not in local or (local[key] is not None) != row["specified"]:
                continue
            by_site.setdefault((graph, key), []).append((group["position"], index, local[key], row))

    for matches in by_site.values():
        if not 2 <= len(matches) <= 16 or len({p for p, *_ in matches}) != len(matches):
            continue
        for source, _, here, row in matches:
            links = []
            for target, index, there, _ in matches:
                if target == source:
                    continue
                if here is None:
                    relation = "both_unspecified" if there is None else "only_there"
                elif there is None:
                    relation = "only_here"
                else:
                    relation = "same" if here == there else "opposite"
                links.append(dict(position=target, site=index, relation=relation))
            row["counterparts"] = links
            counts["linked_sites"] += 1


def ledger(records, route, source, metrics, engine):
    """Map each site to original and exported pixels via the global registration."""
    registration = metrics["candidate_to_reference"]
    bond = route.get("bond_px") or route["bond_pt"] * source["dpi"] / 72
    dims = source.get("crop_px")
    if dims and source.get("page_size_pt") and route["method"] != "raster-strokes":
        width = source["page_size_pt"][0] * (source["box"][2] - source["box"][0])
        bond = route["bond_pt"] * dims[0] / width
    groups = []
    counts = Counter()

    def location(xy):
        ref = np.asarray(xy) * bond
        draw = (ref - registration["xy"]) / registration["scale"]
        return {"reference_px": ref.round(3).tolist(), "figure_px": draw.round(3).tolist()}

    for number, r in enumerate(records, 1):
        audit = r["stereo_audit"]
        printed = {q["vertex"]: q for q in r.get("local_cip_labels", [])}
        checks = []
        vertices = [a["xy"] for a in r["trace"]["vertices"]]
        changes = {v["vertex"]: v for v in r.get("junction_branches", [])}
        parity = r.get("local_parity", {})
        signals = {w["vertex"]: w["checks"] for w in parity.get("wedges", [])}
        axes = {tuple(sorted(w["atoms"])): w for w in parity.get("double_bonds", [])}
        for q in audit["sites"]:
            k = q["type"]
            counts[k + ("_specified" if q["specified"] else "_unknown")] += 1
            row = {**q, **location(q["xy"])}
            if k == "tetrahedral" and q["atoms"][0] in changes:
                row["junction_branch"] = changes[q["atoms"][0]]
                counts["junction_changes"] += 1
            if q["evidence"] == "inside_angle":
                counts["inside_angle"] += 1
            if q.get("split_paths"):
                counts["split_outline"] += 1
            if q["evidence"] == "projection":
                counts["projection"] += 1
            if k == "tetrahedral" and q["atoms"][0] in signals:
                row["geometry_check"] = signals[q["atoms"][0]]
                counts["wedge_checks"] += len(row["geometry_check"])
            if k == "double" and tuple(sorted(q["atoms"])) in axes:
                row["geometry_check"] = axes[tuple(sorted(q["atoms"]))]
                counts["double_checks"] += 1
            if k == "tetrahedral" and q["atoms"][0] in printed:
                row["printed"] = printed[q["atoms"][0]]
                counts["printed_comparisons"] += 1
                counts["printed_conflicts"] += int(not row["printed"]["match"])
            checks.append(row)
        group = dict(
            position=number,
            smiles=r["selected"],
            formula=audit["formula"],
            sites=checks,
            box_bonds=np.r_[np.min(vertices, axis=0), np.max(vertices, axis=0)].round(5).tolist(),
            notes=r["trace"].get("notes", []),
        )
        if audit.get("canonical_smiles") == group["smiles"]:
            order = audit["vertex_order"]
            visible = {}
            for edge in r["trace"].get("bonds", []):
                a, b = edge["from"], edge["to"]
                if not 0 <= min(a, b) <= max(a, b) < min(len(order), len(vertices)) or None in (
                    order[a],
                    order[b],
                ):
                    continue
                # Index visible source bonds only. A bond hidden inside a
                # condensed label has no independent line to highlight.
                start, end = sorted((a, b), key=order.__getitem__)
                visible[f"{order[start]}-{order[end]}"] = [vertices[start], vertices[end]]
            if visible:
                group["visible_bonds"] = visible
        if audit.get("short_bridges"):
            bridges = []
            for bridge in audit["short_bridges"]:
                a, b = bridge["ends"]
                if max(a, b) >= len(vertices):
                    continue
                bridges.append(
                    {
                        **bridge,
                        "endpoints_px": [location(vertices[i])["reference_px"] for i in (a, b)],
                    }
                )
                counts["bridge_pairs"] += 1
                if bridge["path_order"] == "review":
                    counts["bridge_alerts"] += 1
                for site in checks:
                    if site["type"] == "tetrahedral" and site["atoms"][0] in (a, b):
                        site.setdefault("bridge_pairs", []).append(len(bridges) - 1)
            group["short_bridges"] = bridges
        if r.get("racemate_hint"):
            group["racemate_hint"] = r["racemate_hint"]
            counts["racemate_structures"] += 1
        if r.get("projection_check"):
            group["projection_check"] = r["projection_check"]
        if r.get("variant"):
            group["variant"] = r["variant"]
            group["variant_name"] = variant_name(r["variant"])
        if r.get("chair_projection"):
            group["assumption"] = r["chair_projection"]["assumption"]
        groups.append(group)
    _link_corresponding_sites(groups, counts)
    diagrams = []
    for graphic in route.get("annotation_only", []):
        if "symbolic_smiles" not in graphic:
            continue
        nodes = [v["xy"] for v in graphic["trace"]["vertices"]]
        marks = []
        for signal in graphic["local_parity"]["wedges"]:
            i = signal["vertex"]
            marks.append(
                dict(
                    type="generic",
                    atoms=[i],
                    xy=nodes[i],
                    evidence="generic",
                    marks=signal["checks"],
                    **location(nodes[i]),
                )
            )
        for pair in graphic.get("wavy_pairs", []):
            middle = np.mean([nodes[i] for i in pair], axis=0).round(5).tolist()
            marks.append(
                dict(
                    type="generic",
                    atoms=pair,
                    xy=middle,
                    evidence="wavy",
                    marks=[],
                    **location(middle),
                )
            )
        diagrams.append(
            dict(
                symbolic_smiles=graphic["symbolic_smiles"],
                **({"open_ends": graphic["open_ends"]} if "open_ends" in graphic else {}),
                sites=marks,
                box_bonds=np.r_[np.min(nodes, axis=0), np.max(nodes, axis=0)].round(5).tolist(),
            )
        )
    if diagrams:
        counts["generic_diagrams"] = len(diagrams)
        counts["generic_marked_sites"] = sum(len(d["sites"]) for d in diagrams)
    return dict(
        version=1,
        generic_diagrams=diagrams,
        engine=engine,
        source_sha256=source["sha256"],
        page=source.get("page"),
        scheme=source.get("scheme"),
        counts=dict(counts),
        structures=groups,
        reference_bond_px=round(bond, 5),
        alignment=registration,
        warnings=route.get("warnings", []),
        notice="Candidate CIP labels and possible sites. Atom indices start at 0 in each expanded sketch, not in canonical SMILES. Image coordinates use a single global fit and are approximate. Check the paper, the drawn stereobonds and any mixture or relative notation independently.",
    )


def review_flags(structures):
    """Carry source uncertainty through checks and record-only exports.

    Positions are on one sheet, in verified file order. Never transfer
    sketch atom indices onto a regenerated SDF atom order.
    """
    affected = []
    for row in structures:
        position = row["position"]
        flags = set()
        conflicts = []
        if row.get("racemate_hint"):
            flags.add("racemate")
        if any(b["path_order"] == "review" for b in row.get("short_bridges", [])):
            flags.add("bridge-order")
        for index, site in enumerate(row["sites"]):
            if site.get("junction_branch"):
                flags.add("junction-substituent")
            if not site["specified"]:
                flags.add("unspecified")
            if site.get("evidence") in {
                "inside_angle",
                "split_outline",
                "projection",
                "interpreted",
                "wavy",
            }:
                flags.add(site["evidence"].replace("_", "-"))
            printed = site.get("printed")
            if printed and not printed["match"]:
                flags.add("printed-cip-conflict")
                conflicts.append(
                    {
                        "printed": printed["printed"],
                        "computed": printed["computed"],
                        "review": f"stereo.html?mol={position}&site={index}",
                    }
                )
        if flags:
            affected.append(
                {
                    "position": position,
                    "flags": sorted(flags),
                    **({"conflicts": conflicts} if conflicts else {}),
                }
            )
    return affected


def variant_name(variant):
    """Short, single-line identifier for the selected row, independent of atom order."""
    import re

    name = variant["compound"]
    rows = [v for v in variant["rows"] if v.get("compound") == name]
    if len(rows) != 1:
        raise ValueError("No unique active row for this variant.")
    chosen = rows[0]
    groups = chosen.get("groups", {})
    if variant.get("assignment"):
        if chosen.get("group") != variant["assignment"]:
            raise ValueError("Substituent and legend row disagree.")
        groups = {"R": variant["assignment"]}
    if not re.fullmatch(r"[0-9]{1,4}(?:[A-Za-z]|-endo|-exo)?", name):
        raise ValueError("Invalid compound number on a variant sheet.")
    parts = []
    for key, value in sorted(groups.items()):
        if not re.fullmatch("[R1-9]", key) or not re.fullmatch("[A-Za-z0-9-]{1,16}", value):
            raise ValueError("Invalid substitution in the active legend.")
        parts.append(("R" if key == "R" else "R" + key) + "=" + value)
    return name + " (" + ", ".join(parts) + ")" if parts else name
