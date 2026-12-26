"""Cross-check printed evidence without altering any stereochemical assignment."""

import re

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

from .glyphs import identify
from .schema import Caption


def hydrochloride(sketch, marks, used, gray, factor, fs, bond, dims, record):
    """Keep a dot only with a legible HCl and unique, adjacent neutral amine."""
    candidates = []
    for vertex, node in enumerate(sketch.nodes):
        if node.charge or node.label != "N":
            continue
        compact = node.spelling == "NH2" and len(node.edges) == 1
        if compact:
            x, y = node.xy * bond
            offset = 0.0
        else:
            # When the salt suffix follows the right edge of a small
            # alkoxyamine, anchor to its displayed terminal carbon.
            if (
                node.spelling != "NH"
                or len(node.edges) != 2
                or not any(sketch.nodes[j].label == "O" for j, e in node.edges)
                or any(e.double for j, e in node.edges)
                or len(sketch.nodes) > 9
            ):
                continue
            terminal = max(sketch.nodes, key=lambda n: n.xy[0])
            if (
                terminal.label != "C"
                or terminal.glyph is not None
                or len(terminal.edges) != 1
                or sketch.nodes[terminal.edges[0][0]].label != "O"
            ):
                continue
            x, y = terminal.xy * bond
            offset = 0.83
        region = sorted(
            (
                p
                for p in marks
                if p.idx not in used
                and (1.38 - offset) * fs < p.mid[0] - x < (3.68 - offset) * fs
                and abs(p.mid[1] - y) < 0.28 * fs
            ),
            key=lambda p: p.mid[0],
        )
        if len(region) != 4:
            continue
        dot, h, c, line = region
        if not (
            dot.curved
            and min(dot.ext) / fs > (0.115 if compact else 0.079)
            and max(dot.ext) / fs < 0.23
            and 1.43 - offset < (dot.mid[0] - x) / fs < 1.89 - offset
            and 0.58 < (c.mid[0] - h.mid[0]) / fs < 0.87
            and 0.33 < (line.mid[0] - c.mid[0]) / fs < 0.57
            and 0 < (h.lo[0] - dot.hi[0]) / fs < 0.265
            and 0.04 < line.ext[0] / fs < 0.15
            and all(
                0.61 < p.ext[1] / fs < 0.82 and abs(p.mid[1] - y) < (0.09 if compact else 0.22) * fs
                for p in region[1:]
            )
        ):
            continue
        gs = [identify(p, gray, factor, fs) for p in region[1:]]
        if not all(g and g.score < 0.14 for g in gs) or "".join(g.char for g in gs) not in (
            "HCl",
            "HCI",
        ):
            continue
        candidates.append((vertex, dot, c, region))
    if len(candidates) != 1:
        return []
    vertex, dot, c, region = candidates[0]
    sketch.hydrochloride = c.mid / bond
    paths = [p.idx for p in region]
    used.update(paths)
    record["salt"] = {
        "notation": "NH2·HCl" if sketch.nodes[vertex].spelling == "NH2" else "alkoxyamine·HCl",
        "paths": paths,
        "vertex": vertex,
        "policy": "Neutral disconnected HCl as printed. No protonation or covalent chlorine inferred.",
    }
    sketch.notes.append("Review free amine and hydrogen chloride as a single salt entry.")
    caption = Caption(
        at=(dot.mid / dims).round(7).tolist(), text="·", size=round(fs, 3), color=dot.color
    )
    return [(caption, {"origin": dot.idx, "annotation": True})]


def audit_printed(read, items, records, trace, dims, bond):
    """Associate only isolated, spatially unambiguous R/S letters with labelled centres."""
    sites = []
    implicit = []
    for j, (sketch, result) in enumerate(items):
        mol = Chem.Mol(result[0])
        for a in mol.GetAtoms():
            a.ClearProp("_CIPCode")
        try:
            rdCIPLabeler.AssignCIPLabels(mol, maxRecursiveIterations=100000)
        except (RuntimeError, ValueError):
            trace.setdefault("warnings", []).append(
                f"Unable to assign CIP labels at position {j + 1}."
            )
            continue
        for i, n in enumerate(sketch.nodes):
            atom = mol.GetAtomWithIdx(i)
            if n.label == "N" and n.spelling in ("", "N") and atom.GetTotalNumHs() == 1:
                implicit.append((j, i, n.xy * bond))
            if atom.HasProp("_CIPCode") and atom.GetProp("_CIPCode") in ("R", "S"):
                sites.append((j, i, n.xy * bond, atom.GetProp("_CIPCode")))
    assignments = {}
    duplicates = set()
    keep = []
    for cap, info in read:
        if "x0" in info and "x1" in info:
            y = cap.at[1] * dims[1] - 0.36 * cap.size
            x0, x1 = info["x0"], info["x1"]
            # A separate H stacked under an indole N is already present as
            # an implicit hydrogen on the atom. Do not print a second H.
            if cap.text == "H" and info.get("worst_error", 1) < 0.14:
                ns = [
                    (j, i)
                    for j, i, p in implicit
                    if abs((x0 + x1) / 2 - p[0]) < 0.09 * cap.size
                    and 0.54 < abs(y - p[1]) / cap.size < 1.06
                ]
                if len(ns) == 1:
                    j, i = ns[0]
                    records[j].setdefault("stacked_hydrogens", []).append(i)
                    continue
            text = re.sub(r"[~*{}\s]", "", cap.text)
            if re.fullmatch(r"(?:\([RS]\)){1,5}", text) and info.get("worst_error", 1) <= 0.18:
                letters = re.findall("[RS]", text)
                for k, letter in enumerate(letters):
                    x = x0 + (x1 - x0) * (k + 0.5) / len(letters)
                    near = sorted(
                        (np.linalg.norm(p - [x, y]) / bond, j, i, c) for j, i, p, c in sites
                    )
                    if (
                        not near
                        or near[0][0] > 0.82
                        or len(near) > 1
                        and near[1][0] - near[0][0] < 0.135
                    ):
                        continue
                    dist, j, i, c = near[0]
                    if (j, i) in assignments:
                        duplicates.add((j, i))
                    assignments[j, i] = dict(
                        vertex=i,
                        printed=letter,
                        computed=c,
                        match=letter == c,
                        offset_bonds=round(float(dist), 3),
                        origin=info.get("origin"),
                    )
        keep.append((cap, info))
    read[:] = keep
    for (j, i), row in assignments.items():
        if (j, i) in duplicates:
            continue
        records[j].setdefault("local_cip_labels", []).append(row)
        if not row["match"]:
            records[j]["confidence"] = "printed-stereo-conflict"
            trace.setdefault("warnings", []).append(
                f"Position {j + 1}, vertex {i}: printed {row['printed']}, drawn {row['computed']}. "
                "Kept the wedge. Review the source label, graph and association independently."
            )
            trace.setdefault("stereo_conflicts", []).append({"position": j + 1, **row})
