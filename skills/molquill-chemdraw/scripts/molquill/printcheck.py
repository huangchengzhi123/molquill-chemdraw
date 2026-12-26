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


def _racemate_labels(read, items, records, trace, dims, bond):
    """Link an explicit racemate label to one depiction, never infer a mixture.

    The label must be a numbered caption underneath the molecule or part
    of its selected substituent row. A yield, error bar or optical sign
    alone is insufficient. Do not change the hand shown in the paper.
    """
    hints = {}
    seen = []
    boxes = []
    for j, (sk, _) in enumerate(items):
        pts = np.array([n.xy for n in sk.nodes])
        boxes.append((pts.min(0), pts.max(0), pts))
        variant = records[j].get("variant", {})
        for row in variant.get("rows", []):
            if row.get("racemate") and row.get("compound") == variant.get("compound"):
                hints.setdefault(j, []).append(
                    dict(compound=row["compound"], origin=row.get("origin"), source="variant row")
                )
    for cap, info in read:
        compact = re.sub(r"[~*{}\s]", "", cap.text)
        tag = re.fullmatch(r"(?:\(±\)[−-]?|rac[−-])(\d{1,4}[a-zA-Z]?)", compact, re.I)
        if not tag:
            # Some captions put the compound number after a name or series letter.
            # Require both the complete mixture marker and the final parenthesized ID.
            tag = re.fullmatch(
                r"(?:\(±\)[−-]?|rac[−-])[A-Za-zα-ω][A-Za-zα-ω0-9′'−-]{2,60}\((\d{1,4}[A-Za-z]?)\)",
                compact,
                re.I,
            )
        if not tag:
            continue
        if any(
            row.get("origin") is not None and row["origin"] == info.get("origin")
            for rec in records
            for row in rec.get("variant", {}).get("rows", [])
        ):
            continue
        seen.append(compact)
        if "x0" not in info or "x1" not in info or info.get("worst_error", 1) > 0.26:
            continue
        x = (info["x0"] + info["x1"]) * 0.5 / bond
        y = (cap.at[1] * dims[1] - 0.36 * cap.size) / bond
        candidates = []
        for j, (lo, hi, pts) in enumerate(boxes):
            if records[j].get("variant"):
                continue
            gap = y - hi[1]
            width = hi[0] - lo[0]
            if not -0.50 < gap < 2.1 or x < lo[0] - 0.19 or x > hi[0] + 0.19:
                continue
            off = abs(x - (lo[0] + hi[0]) * 0.5) / max(1.0, width)
            if off > 0.51:
                continue
            # Captions may sit under one side when a long substituent
            # protrudes on the other. Require local support near the edge.
            if off > 0.40 or gap < 0.10:
                under = pts[
                    (pts[:, 0] >= info["x0"] / bond - 0.10)
                    & (pts[:, 0] <= info["x1"] / bond + 0.10)
                ]
                if not len(under) or not 0.25 < y - under[:, 1].max() < 1.95:
                    continue
            candidates.append(j)
        if len(candidates) != 1:
            continue
        j = candidates[0]
        hints.setdefault(j, []).append(
            dict(compound=tag[1], origin=info.get("origin"), source="numbered caption")
        )
    linked = 0
    for j, choices in hints.items():
        if len(choices) != 1:
            continue
        records[j]["racemate_hint"] = choices[0]
        linked += int(choices[0]["source"] == "numbered caption")
    positions = [j + 1 for j, r in enumerate(records) if r.get("racemate_hint")]
    if positions:
        trace["racemate_positions"] = positions
        trace.setdefault("warnings", []).append(
            f"Printed racemate notation near positions {positions}. The graph preserves only the depicted hand."
        )
    if len(seen) > linked:
        trace["unlinked_racemate_labels"] = len(seen) - linked
        trace.setdefault("warnings", []).append(
            "Some racemate labels lack a unique structure. Check the original, including excluded drawings."
        )


def _junction_changes(items, records, trace):
    """Compare the same rooted pair of rings, without assuming a reaction mapping.

    An H or a terminal carbon on the projected ring junction may change
    the formula while the perspective and all local faces look plausible.
    Only suggest a comparison. Never complete, invert, or remove a branch.
    """
    buckets = {}
    for pos, ((sketch, decoded), record) in enumerate(zip(items, records, strict=True), 1):
        centres = record.get("chair_projection", {}).get("centres", [])
        if not centres:
            continue
        mol = decoded[0]
        for site in centres:
            if site.get("projection") != "crossed chairs":
                continue
            i, k = site["vertex"], site["outside"]
            rings = [set(r) for r in mol.GetRingInfo().AtomRings() if i in r]
            if (
                len(rings) != 2
                or len(rings[0] & rings[1]) != 2
                or k in rings[0] | rings[1]
                or max(map(len, rings)) > 8
            ):
                continue
            atom = mol.GetAtomWithIdx(k)
            if atom.GetDegree() != 1 or atom.GetIsotope() or atom.GetFormalCharge():
                continue
            if atom.GetAtomicNum() == 1:
                label = "H"
            elif atom.GetAtomicNum() == 6 and atom.GetTotalNumHs() == 3:
                label = "Me"
            else:
                continue
            # Compare isolated saturated rings, without using the rest of
            # either molecule to break a symmetry between their junctions.
            core = rings[0] | rings[1]
            if any(mol.GetAtomWithIdx(j).GetAtomicNum() not in (6, 8) for j in core):
                continue
            marked = Chem.RWMol()
            ids = {
                j: marked.AddAtom(Chem.Atom(mol.GetAtomWithIdx(j).GetAtomicNum()))
                for j in sorted(core)
            }
            bonds = [
                b
                for b in mol.GetBonds()
                if b.GetBeginAtomIdx() in core and b.GetEndAtomIdx() in core
            ]
            if any(b.GetBondType() != Chem.BondType.SINGLE for b in bonds):
                continue
            for b in bonds:
                marked.AddBond(
                    ids[b.GetBeginAtomIdx()], ids[b.GetEndAtomIdx()], Chem.BondType.SINGLE
                )
            Chem.SanitizeMol(marked)
            ranks = Chem.CanonicalRankAtoms(marked, breakTies=False, includeChirality=False)
            if len({ranks[ids[j]] for j in rings[0] & rings[1]}) != 2:
                continue
            marked.GetAtomWithIdx(ids[i]).SetAtomMapNum(1)
            key = Chem.MolToSmiles(marked)
            buckets.setdefault(key, []).append(
                dict(
                    position=pos,
                    vertex=i,
                    outside=k,
                    branch=label,
                    printed=sketch.nodes[k].spelling or "bond end",
                )
            )
    for rows in buckets.values():
        if len(rows) < 3 or len({r["position"] for r in rows}) != len(rows):
            continue
        positions = {
            key: [r["position"] for r in rows if r["branch"] == key] for key in ("H", "Me")
        }
        if not all(positions.values()):
            continue
        trace.setdefault("junction_series", []).append(positions)
        for r in rows:
            records[r["position"] - 1].setdefault("junction_branches", []).append(r)
        trace.setdefault("warnings", []).append(
            f"Similar fused rings show H at positions {positions['H']} and a methyl at {positions['Me']}. "
            "Confirm the ring-junction branches in the original study. Their correspondence is provisional."
        )


def audit_printed(read, items, records, trace, dims, bond):
    """Associate only isolated, spatially unambiguous R/S letters with labelled centres."""
    _racemate_labels(read, items, records, trace, dims, bond)
    _junction_changes(items, records, trace)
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
