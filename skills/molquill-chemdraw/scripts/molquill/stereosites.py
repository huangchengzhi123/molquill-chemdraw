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
        if ends:
            row["marks"] = ends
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
    if bridges := short_bridges(mol):
        info["short_bridges"] = bridges
        if any(item["path_order"] == "review" for item in bridges):
            sketch.notes.append(
                "Check the relative configuration at both ends of a short bridge. The three paths have the same local order."
            )
    return info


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
        parity = r.get("local_parity", {})
        signals = {w["vertex"]: w["checks"] for w in parity.get("wedges", [])}
        axes = {tuple(sorted(w["atoms"])): w for w in parity.get("double_bonds", [])}
        for q in audit["sites"]:
            k = q["type"]
            counts[k + ("_specified" if q["specified"] else "_unknown")] += 1
            row = {**q, **location(q["xy"])}
            if q["evidence"] == "inside_angle":
                counts["inside_angle"] += 1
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
        if r.get("projection_check"):
            group["projection_check"] = r["projection_check"]
        if r.get("variant"):
            group["variant"] = r["variant"]
        if r.get("chair_projection"):
            group["assumption"] = r["chair_projection"]["assumption"]
        groups.append(group)
    return dict(
        version=1,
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
