"""Keep generic N–R drawings separate from explicitly assigned chemical identities."""

from collections import Counter

import numpy as np
from rdkit import Chem

from .glyphs import glyphs, words
from .ink import Stroke, norm, outline, perp, unit
from .inkgraph import Node, decode_sketch
from .inktext import read_captions
from .schema import Vector


def free_groups(marks, gray, factor, fs, bond, used, regions):
    assigned = {p.idx for _, part in regions if isinstance(part, list) for p in part}
    free = [p for p in marks if p.idx not in used and p.idx not in assigned]
    groups = []
    for w in words(glyphs(free, gray, factor, fs), fs, gap=0.2):
        text = "".join(g.char for g in w)
        if text not in {"R", "Bn", "Boc", "RHN", "NHR"} or max(g.score for g in w) > 0.16:
            continue
        if max(g.base for g in w) - min(g.base for g in w) > 0.095 * fs:
            continue
        lead = w[-1] if text == "RHN" else w[0]
        if not 0.58 * fs < lead.mark.ext[1] < 0.92 * fs:
            continue
        lo = np.min([g.mark.lo for g in w], axis=0)
        hi = np.max([g.mark.hi for g in w], axis=0)
        ids = [
            p.idx for p in free if np.all(p.lo >= lo - 0.01 * fs) and np.all(p.hi <= hi + 0.01 * fs)
        ]
        groups.append(dict(text=text, pos=lead.pos / bond, path=lead.mark.idx, ids=ids))
    return groups


def matching_groups(sk, groups, text_scale):
    for i, n in enumerate(sk.nodes):
        if n.charge or n.radical or any(e.double or e.kind != "plain" for _, e in n.edges):
            continue
        for g in groups:
            delta = g["pos"] - n.xy
            if g["text"] in ("RHN", "NHR"):
                if n.label != "C" or n.glyph is not None or len(n.edges) != 1:
                    continue
                j, _ = n.edges[0]
                ray = unit(n.xy - sk.nodes[j].xy)
                if (1 if g["text"] == "NHR" else -1) * ray[0] < 0.55:
                    continue
                if (
                    0.14 < ray @ delta < 0.62
                    and abs(perp(ray) @ delta) < 0.105
                    and 0.72 < norm(g["pos"] - sk.nodes[j].xy) < 1.32
                ):
                    yield i, g
                continue
            if n.label != "N" or n.spelling != "N" or n.glyph is None or len(n.edges) != 2:
                continue
            dx, dy = delta / text_scale
            if (
                abs(dx) < 0.125
                and 0.73 < dy < 1.09
                and all(sk.nodes[j].xy[1] < n.xy[1] - 0.16 for j, _ in n.edges)
            ):
                yield i, g


def attach(sk, i, g, group):
    """Expand stacked text with a real N–protecting group bond."""
    n = sk.nodes[i]
    xy = n.xy + [0.0, 0.94]
    if any(norm(p.xy - xy) < 0.74 for j, p in enumerate(sk.nodes) if j != i):
        raise ValueError("Insufficient clearance for the stacked N substituent.")
    link = Stroke((g["path"],), n.xy, xy, n.color, sk.width, sk.width)
    j = len(sk.nodes)
    sk.nodes.append(Node(xy, group, n.color, g["path"], group, [(i, link)]))
    n.edges.append((j, link))
    sk.links.append((i, j, link))
    sk.labels.append(dict(path=g["path"], reading=g["text"], label=group, source="stacked"))
    sk.notes.append(f"Expanded {group} below N at vertex {i}. The new bond replaces stacked type.")
    return j


def _symbolic(sk, i, g):
    # Check the explicit scaffold with the usual wedge and valence guards.
    # Its implicit N hydrogen only reserves a valence. No capped molecule
    # is ever returned, written to the file or added to the inventory.
    n = sk.nodes[i]
    if g["text"] in ("RHN", "NHR"):
        n.xy = g["pos"].copy()
        n.label = n.spelling = "N"
        n.glyph = g["path"]
    audit = {}
    mol = decode_sketch(sk, record=audit, perspective=True)[0]
    if audit.get("chair_projection") or mol.GetAtomWithIdx(i).GetTotalNumHs() != 3 - len(n.edges):
        raise ValueError("Unresolved generic N substituent. Review the projection and valence.")
    rw = Chem.RWMol(mol)
    rw.AddBond(i, rw.AddAtom(Chem.Atom(0)), Chem.BondType.SINGLE)
    rw.RemoveAllConformers()
    Chem.SanitizeMol(rw)
    Chem.AssignStereochemistry(rw, force=True, cleanIt=True)
    return Chem.MolToSmiles(rw), audit["local_parity"]


def _art(sk, part, marks, gray, factor, fs, bond, dims):
    """Return editable rules and type, including each short stereohatch."""
    paths = {path for a, b, e in sk.links for path in e.ids}
    art = []
    letters = []
    for p in marks:
        if p.idx not in part:
            continue
        if p.idx not in paths:
            letters.append(p)
            continue
        e = outline(p)
        if not e:
            if p.curved or len(p.xy) != 4 or max(p.ext) > 0.36 * bond:
                raise ValueError("Unresolved stroke in generic structure.")
            j = int(np.argmin(np.linalg.norm(p.xy - np.roll(p.xy, 1, axis=0), axis=1)))
            a = (p.xy[j - 1] + p.xy[j]) / 2
            b = (p.xy[j - 2] + p.xy[(j + 1) % 4]) / 2
            width = norm(p.xy[j - 1] - p.xy[j])
            e = Stroke((p.idx,), a, b, p.color, width, width)
        steps = 8 if abs(e.w0 - e.w1) > 0.065 * bond else 1
        for k in range(steps):
            t = (k + 0.5) / steps
            a = e.a + (e.b - e.a) * max(0, k - 0.08) / steps
            b = e.a + (e.b - e.a) * min(steps, k + 1.08) / steps
            line = Vector(
                kind="rule",
                start=(a / dims).round(7).tolist(),
                end=(b / dims).round(7).tolist(),
                line_width=round(float(max(0.05, (1 - t) * e.w0 + t * e.w1)), 4),
                color=p.color,
            )
            art.append((line, [p.idx]))
    caps = read_captions(letters, gray, factor, fs, dims, local=True)
    seen = Counter(cap.text.replace("_{", "").replace("}", "") for cap, _ in caps)
    if seen != Counter(token["reading"] for token in sk.labels):
        raise ValueError("The drawn labels in the generic structure disagree with its graph.")
    return art, caps


def process(
    sk,
    groups,
    table,
    rec,
    trace,
    choice,
    used,
    marks,
    gray,
    factor,
    fs,
    bond,
    dims,
    found,
    annotations,
):
    candidates = list(matching_groups(sk, groups, fs / bond))
    if not candidates:
        return False
    if (
        len(candidates) != 1
        or candidates[0][1].get("claimed")
        or any(p in used for p in candidates[0][1]["ids"])
    ):
        raise ValueError("Ambiguous N substituents. Check the stacked labels and N positions.")
    i, g = candidates[0]
    text = g["text"]
    selected = text if text in ("Bn", "Boc") else None
    if text == "R" and table and table.get("stacked"):
        x, y = np.asarray(table["rows"][0]["xy"]) - g["pos"]
        if abs(x) < 0.98 and 0.65 < y < 1.95:
            if trace.get("variant_tables"):
                raise ValueError("More than one N matches this legend.")
            row = table["rows"][choice]
            selected = row["group"]
            record = dict(
                kind="stacked_N",
                compound=row["compound"],
                path=g["path"],
                assignment=selected,
                rows=table["rows"],
                vertex=len(sk.nodes),
            )
            rec["variant"] = record
            trace["variant_tables"] = [record]
            trace.setdefault("warnings", []).append(
                "Expanded only the N–R above its two-row legend. Check both variants separately."
            )
    if selected:
        attach(sk, i, g, selected)
        used.update(g["ids"])
        rec["paths"] = sorted(set(rec["paths"]) | set(g["ids"]))
        return False
    if rec["expected"] or not rec.get("paths"):
        raise ValueError("Review the generic R group against the proposed compound.")
    symbolic, parity = _symbolic(sk, i, g)
    art, caps = _art(sk, set(rec["paths"]), marks, gray, factor, fs, bond, dims)
    found.extend(art)
    annotations.extend(caps)
    trace.setdefault("annotation_only", []).append(
        dict(
            box=rec["box"],
            paths=sorted(set(rec["paths"]) | set(g["ids"])),
            reason="Generic N–R. Editable graphics and text only. The wildcard is unassigned.",
            symbolic_smiles=symbolic,
            local_parity=parity,
            nitrogen_vertex=i,
            trace=sk.summary(),
        )
    )
    g["claimed"] = True
    msg = (
        "Generic N–R structures are annotations only. No R identity or productive step is implied."
    )
    if msg not in trace.setdefault("warnings", []):
        trace["warnings"].append(msg)
    return True
