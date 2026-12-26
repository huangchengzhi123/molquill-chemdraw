"""Read a ring legend before expanding a positional chlorobenzyl abbreviation.

Cl2Bn is a family of six constitutional isomers. Require an unambiguous
key, equals sign, two labelled chlorines, a benzyl group and a transverse
wavy boundary. The legend contributes graphics only, never an extra molecule.
"""

import re

import numpy as np
from rdkit import Chem

from .abbreviations import CHLOROBENZYL
from .ink import outline, perp, unit
from .schema import Caption, Vector


def definition(nodes, vertices, terminal):
    """Replace the crossed end of the attachment stub by a dummy atom."""
    graph = Chem.RWMol()
    ids = {}
    for i in sorted(vertices):
        element = nodes[i].label
        if element not in ("C", "Cl"):
            return None
        ids[i] = graph.AddAtom(Chem.Atom("*" if i == terminal else element))
    for i in vertices:
        for j, edge in nodes[i].edges:
            if j not in vertices or edge.kind != "plain":
                return None
            if j > i:
                if graph.GetBondBetweenAtoms(ids[i], ids[j]):
                    return None
                graph.AddBond(
                    ids[i], ids[j], Chem.BondType.DOUBLE if edge.double else Chem.BondType.SINGLE
                )
    try:
        Chem.SanitizeMol(graph)
    except (ValueError, RuntimeError):
        return None
    code = Chem.MolToSmiles(graph)
    return next(
        (
            name
            for name, smi in CHLOROBENZYL.items()
            if Chem.MolToSmiles(Chem.MolFromSmiles("*" + smi)) == code
        ),
        None,
    )


def _boundary(p, tip, axis):
    if not p.curved or len(p.xy) < 17 or np.linalg.norm(p.mid - tip) > 0.34:
        return False
    along = (p.xy - tip) @ axis
    across = (p.xy - tip) @ perp(axis)
    if (
        not 0.49 < np.ptp(across) < 1.50
        or min(across) > -0.22
        or max(across) < 0.22
        or not 0.07 < np.ptp(along) < 0.34
        or not -0.03 < along.mean() < 0.28
    ):
        return False
    # Distinct alternating offsets along the contour, not a straight cut or text stem.
    values = along - along.mean()
    sign = np.sign(values[abs(values) > 0.025])
    return np.count_nonzero(np.diff(sign)) >= 6


def find_key(sketch, components, art, fs, dims):
    if not any(n.label == "OBnCl2" for n in sketch.nodes):
        return None
    keys = [
        r
        for r in sketch.labels
        if re.fullmatch(r"C[lI]2Bn-?=?", r["reading"]) and r["worst_error"] < 0.28
    ]
    if len(keys) != 1:
        return None
    key = keys[0]["path"]
    lo, hi = sketch.label_bounds[key]
    eq = [
        p
        for p in art
        if not p.curved
        and 0.28 * fs < p.ext[0] < 0.74 * fs
        and 0.03 * fs < p.ext[1] < 0.15 * fs
        and abs(p.mid[0] - hi[0]) < 0.49 * fs
        and lo[1] < p.mid[1] < hi[1]
    ]
    if (
        len(eq) != 2
        or abs(eq[0].mid[0] - eq[1].mid[0]) > 0.06 * fs
        or abs(eq[0].ext[0] - eq[1].ext[0]) > 0.065 * fs
        or not 0.08 * fs < abs(eq[0].mid[1] - eq[1].mid[1]) < 0.33 * fs
    ):
        return None
    start = (eq[0].mid + eq[1].mid) / 2
    nodes = sketch.nodes
    candidates = []
    for vertices in components:
        if len(vertices) != 10 or sum(nodes[i].label == "Cl" for i in vertices) != 2:
            continue
        ends = [i for i in vertices if len(nodes[i].edges) == 1 and nodes[i].label == "C"]
        if len(ends) != 1:
            continue
        tip = nodes[ends[0]]
        base = nodes[tip.edges[0][0]]
        centres = np.array(
            [nodes[i].xy for i in vertices if nodes[i].label == "C" and len(nodes[i].edges) > 1]
        )
        if len(centres) != 7 or not 0.19 < centres[:, 0].min() - start[0] < 0.92:
            continue
        if abs(np.median(centres[:, 1]) - start[1]) > 1.15:
            continue
        axis = unit(tip.xy - base.xy)
        waves = [p for p in art if _boundary(p, tip.xy, axis)]
        if len(waves) != 1:
            continue
        if name := definition(nodes, vertices, ends[0]):
            candidates.append((name, vertices, axis, waves[0]))
    if len(candidates) != 1:
        return None
    name, vertices, axis, wave = candidates[0]
    paths = {p.idx: p for p in art}
    used = {p.idx for p in eq} | {wave.idx}
    lines = []
    captions = []

    def point(x):
        v = x / dims
        if not np.all((v >= 0) & (v <= 1)):
            raise ValueError("Incomplete abbreviation legend. Include the entire boundary.")
        return v.round(7).tolist()

    def stroke(a, b, sweep=None):
        lines.append(
            Vector(kind="arc" if sweep else "rule", start=point(a), end=point(b), sweep=sweep)
        )

    def text(index, label):
        a, b = sketch.label_bounds[index]
        used.update(p.idx for p in art if np.all(p.mid >= a - 0.01) and np.all(p.mid <= b + 0.01))
        captions.append(
            (
                Caption(at=point(a + [0, 0.72 * fs]), text=label, left=True, markup=True),
                dict(origin=index, kind="abbreviation legend"),
            )
        )

    text(key, "Cl_{2}Bn")
    for i in vertices:
        if nodes[i].label == "Cl":
            text(nodes[i].glyph, "Cl")
        for j, e in nodes[i].edges:
            if j > i:
                used.update(e.ids)
    edges = {v for i in vertices for _, e in nodes[i].edges for v in e.ids}
    for index in sorted(edges | {p.idx for p in eq}):
        line = outline(paths[index])
        if line is None:
            return None
        stroke(line.a, line.b)
    span = np.ptp((wave.xy - wave.mid) @ perp(axis))
    turns = max(4, min(10, round(len(wave.xy) / 4.5)))
    pts = wave.mid + np.outer(np.linspace(-0.5, 0.5, turns + 1) * span, perp(axis))
    for n, (a, b) in enumerate(zip(pts[:-1], pts[1:], strict=True)):
        stroke(a, b, 120 if n % 2 == 0 else -120)
    return dict(label=name, vertices=vertices, paths=used, lines=lines, captions=captions)


def apply_key(sketch, key):
    for node in sketch.nodes:
        if node.label != "OBnCl2":
            continue
        if not key:
            raise ValueError("Cl2Bn needs a legible ring legend to locate both chlorines.")
        for label in sketch.labels:
            if label["path"] == node.glyph:
                if label["worst_error"] > 0.22:
                    raise ValueError(
                        "Unclear chlorobenzyl label. Check each atom at the attachment."
                    )
                label["label"] = key
        node.label = key
        sketch.notes.append(f"Read {node.spelling} as {key} from the local ring legend.")
