"""Stereochemical evidence for auto mode, independent of external compound names."""

import numpy as np
from rdkit import Chem

from .ink import Stroke, norm, perp, unit


def double_geometry(mol, sketch):
    """Read unambiguous side relationships of separated substituents.

    Never replace a wavy N-substituent by inferred imine geometry.
    """
    result = []
    waves = {i for a, b, e in sketch.links if e.kind == "wavy" for i in (a, b)}
    for s in Chem.FindPotentialStereo(mol):
        if str(s.type) != "Bond_Double" or str(s.specified) == "Specified":
            continue
        d = mol.GetBondWithIdx(s.centeredOn)
        a, b = d.GetBeginAtomIdx(), d.GetEndAtomIdx()
        if d.IsInRing() or a in waves or b in waves or max(a, b) >= len(sketch.nodes):
            continue
        if any(
            n.GetAtomicNum() == 7
            and n.GetDegree() == 1
            and n.GetTotalNumHs() == 1
            and sketch.nodes[n.GetIdx()].spelling in ("NH", "HN")
            for n in (d.GetBeginAtom(), d.GetEndAtom())
        ):
            sketch.notes.append(
                "Terminal =NH has no drawn N substituent. Geometry left unspecified."
            )
            continue
        direction = unit(sketch.nodes[b].xy - sketch.nodes[a].xy)
        choices = []
        for i in (a, b):
            options = []
            for j, edge in sketch.nodes[i].edges:
                if j in (a, b) or edge.double or edge.kind == "wavy":
                    continue
                v = unit(sketch.nodes[j].xy - sketch.nodes[i].xy)
                sine = float(perp(direction) @ v)
                if abs(sine) > 0.25:
                    options.append((j, sine))
            if not options or len(options) == 2 and options[0][1] * options[1][1] > 0:
                break
            choices.append(max(options, key=lambda t: abs(t[1])))
        if len(choices) != 2:
            raise ValueError("Substituent geometry of a potential double bond is unclear.")
        (lft, x), (rgt, y) = choices
        d.SetStereoAtoms(lft, rgt)
        d.SetStereo(Chem.BondStereo.STEREOCIS if x * y > 0 else Chem.BondStereo.STEREOTRANS)
        result.append(
            {"vertices": [a, b], "substituents": [lft, rgt], "same_side": bool(x * y > 0)}
        )
    if result:
        # The tetrahedral parity is already assigned and the original
        # wedge sites are recorded separately for the drawing. RDKit
        # otherwise skips an E/Z direction on the very same single bond.
        for b in mol.GetBonds():
            if b.GetBondDir() in (Chem.BondDir.BEGINWEDGE, Chem.BondDir.BEGINDASH):
                b.SetBondDir(Chem.BondDir.NONE)
        Chem.SetDoubleBondNeighborDirections(mol, mol.GetConformer())
        Chem.SetBondStereoFromDirections(mol)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return result


def split_aligned(part, raw, width, notes):
    """Recover a flared bond adjoining a collinear alkyne from a split outline.

    Some EPS conversions fuse one edge of a wedge with the middle line of
    a triple bond. Require both outer strokes and a second tapered contour.
    """
    tails = [
        p
        for p in part
        if not p.curved and len(p.xy) == 4 and 1.50 < max(p.ext) < 2.28 and raw[p.idx] is None
    ]
    if not tails:
        return
    sides = [e for e in raw.values() if e and 0.85 < e.length < 1.18 and max(e.w0, e.w1) < 0.09]
    for m in tails:
        for i in range(8):
            p, q, r, s = np.roll(m.xy if i < 4 else m.xy[::-1], -(i % 4), axis=0)
            tip = (r + s) * 0.5
            v = unit(tip - q)
            if not (
                0.87 < norm(tip - q) < 1.15
                and 0.79 < norm(q - p) < 1.19
                and 0.60 * width < norm(r - s) < 1.40 * width
                and v @ unit(q - p) > 0.986
            ):
                continue
            parallel = [
                e
                for e in sides
                if e.color == m.color
                and abs(e.u @ v) > 0.998
                and norm(e.mid - (q + tip) * 0.5) < 0.235
                and 0.115 < abs((e.mid - tip) @ perp(v)) < 0.245
            ]
            if len(parallel) != 2 or norm(parallel[0].mid + parallel[1].mid - q - tip) > 0.09:
                continue
            centre = parallel[0].mid + parallel[1].mid - tip
            candidates = [
                t
                for t in part
                if not t.curved
                and 3 <= len(t.xy) <= 7
                and t.idx != m.idx
                and t.color == m.color
                and max(t.ext) < 1.23
                and np.sum(np.linalg.norm(t.xy - p, axis=1) < 0.085) >= 2
                and min(np.linalg.norm(t.xy - centre, axis=1)) < 0.15
            ]
            if len(candidates) != 1:
                continue
            wedge = candidates[0]
            near = wedge.xy[np.linalg.norm(wedge.xy - p, axis=1) < 0.085].mean(0)
            flare = np.ptp(np.r_[wedge.xy @ perp(v), q @ perp(v)])
            if not 0.075 < flare < 0.33 or norm(near - centre) < 0.855:
                continue
            raw[m.idx] = Stroke((m.idx,), centre, tip, m.color, width, width)
            raw[wedge.idx] = Stroke(
                (wedge.idx,),
                near,
                centre,
                m.color,
                width,
                max(0.168, float(flare)),
                split_outline=m.idx,
            )
            notes.append(
                f"Provisional wedge at split contour {m.idx}. Check stereobond, alkyne and mixture in the source."
            )
            break
