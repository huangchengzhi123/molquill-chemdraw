"""Conservative five-membered ring perspective with adjacent, projected hydrogens."""

import numpy as np
from rdkit import Chem

from .chairs import _tag
from .ink import unit


def tilted_envelopes(mol, sketch):
    """Interpret a narrow vertical carbocycle with an equatorial H and an axial edge.

    Require the printed H, an opposing pair at the far side or an explicit
    carbonyl, and consistent branch directions along both side faces. The
    lower edge is the front of the drawing. No flat pentagons or lone
    unmarked substituents qualify. Mark the entire result as a hypothesis.
    """
    nodes = sketch.nodes
    xy = np.array([n.xy for n in nodes])
    potential = {
        int(s.centeredOn)
        for s in Chem.FindPotentialStereo(mol)
        if str(s.type) == "Atom_Tetrahedral" and str(s.specified) == "Unspecified"
    }
    rings = mol.GetRingInfo().AtomRings()
    matches = []
    for group in rings:
        if (
            len(group) != 5
            or max(group) >= len(nodes)
            or not all(nodes[i].label == "C" for i in group)
        ):
            continue
        if any(
            e.kind != "plain" or (j in group and e.double) for i in group for j, e in nodes[i].edges
        ):
            continue
        for step in (1, -1):
            for k in range(5):
                ring = [group[(k + x * step) % 5] for x in range(5)]
                a, b, c, d, e = ring
                if not {a, b, c} <= potential or len(nodes[e].edges) != 2:
                    continue
                if len(nodes[a].edges) != 3 or len(nodes[b].edges) != 4:
                    continue
                side = 1 if xy[b, 0] > xy[a, 0] else -1

                def vec(i, j, side=side):
                    return unit(xy[j] - xy[i]) * [side, 1]

                def outer(i, group=group):
                    return [j for j, _ in nodes[i].edges if j not in group]

                # Two nearly parallel, vertical side bonds and a
                # foreshortened horizontal edge with a single upturn.
                if not (
                    vec(a, b)[0] > 0.902
                    and -0.48 < vec(a, b)[1] < -0.045
                    and vec(b, c)[1] < -0.968
                    and vec(e, d)[1] < -0.968
                    and 0.45 < vec(a, e)[0] < 0.765
                    and vec(c, d)[0] < -0.52
                    and -1.7 < xy[d, 1] - xy[e, 1] < -0.65
                ):
                    continue
                oxygen = outer(a)[0]
                if nodes[oxygen].label != "O" or vec(a, oxygen)[0] > -0.86:
                    continue
                h = [p for p in outer(b) if nodes[p].label == "H" and vec(b, p)[0] > 0.79]
                if len(h) != 1:
                    continue
                h = h[0]
                branch = next(i for i in outer(b) if i != h)
                if vec(b, branch)[0] > -0.31 or vec(b, branch)[1] < 0.49:
                    continue
                back = [p for p in outer(c) if vec(c, p)[0] > 0.72 and vec(c, p)[1] < -0.13]
                if len(back) != 1:
                    continue
                back = back[0]
                near = [p for p in outer(c) if p != back]
                if near and (
                    len(near) != 1 or nodes[near[0]].label != "H" or vec(c, near[0])[0] > -0.93
                ):
                    continue
                if not near and mol.GetAtomWithIdx(c).GetTotalNumHs() != 1:
                    continue
                # Consistent cyclic order. The first two branches face
                # the viewer, the next substituent leaves the back edge.
                rows = [
                    (a, oxygen, [oxygen, e, b], True),
                    (b, h, [branch, a, c, h], True),
                    (c, near[0] if near else back, [back, b, d, *near], False),
                ]
                far = outer(d)
                if len(far) == 2 and d in potential:
                    front, away = sorted(far, key=lambda i: vec(d, i)[0])
                    if (
                        vec(d, front)[0] > -0.87
                        or vec(d, away)[0] < 0.37
                        or {nodes[i].label for i in far} != {"H", "O"}
                    ):
                        continue
                    rows.append((d, front, [front, c, e, away], True))
                elif not (
                    len(far) == 1
                    and nodes[far[0]].label == "O"
                    and mol.GetBondBetweenAtoms(d, far[0]).GetBondType() == Chem.BondType.DOUBLE
                ):
                    continue
                fused = [r for r in rings if r != group and set(r) & set(group)]
                if fused:
                    if (
                        len(fused) != 1
                        or len(fused[0]) != 6
                        or set(fused[0]) & set(group) != {a, b}
                    ):
                        continue
                    six = fused[0]
                    if max(six) >= len(nodes) or not {oxygen, branch} < set(six):
                        continue
                    if len(nodes[oxygen].edges) != 2 or len(nodes[branch].edges) != 2:
                        continue
                    tip = next(j for j, _ in nodes[oxygen].edges if j != a)
                    link = next(j for j, _ in nodes[branch].edges if j != b)
                    if not (
                        tip in six
                        and link in six
                        and mol.GetBondBetweenAtoms(tip, link)
                        and vec(oxygen, tip)[0] < -0.32
                        and vec(tip, link)[0] > 0.8
                        and vec(branch, link)[0] < -0.78
                    ):
                        continue
                    outside = [(j, bond) for j, bond in nodes[tip].edges if j not in six]
                    if len(outside) != 2 or tip not in potential:
                        continue
                    if not any(bond.kind == "wavy" for _, bond in outside):
                        axial, lateral = sorted(
                            [p for p, _ in outside], key=lambda p: -vec(tip, p)[1]
                        )
                        if (
                            vec(tip, axial)[1] < 0.945
                            or vec(tip, lateral)[0] > -0.68
                            or vec(tip, lateral)[1] > -0.16
                            or nodes[axial].label not in ("O", "OEt", "OMe")
                        ):
                            continue
                        rows.append((tip, axial, [axial, lateral, oxygen, link], False))
                elif len(nodes[oxygen].edges) != 1:
                    continue
                if any(
                    set(order) != {n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()}
                    for i, _, order, _ in rows
                ):
                    continue
                matches.append((ring, rows, side))
    if len(matches) != 1:
        return []
    ring, rows, side = matches[0]
    evidence = []
    for i, outside, order, front in rows:
        atom = mol.GetAtomWithIdx(i)
        atom.SetChiralTag(_tag(atom, order, front == (side == 1)))
        evidence.append(
            dict(
                vertex=i,
                outside=outside,
                ring=ring,
                position="tilted envelope",
                ligand_order=order,
                front=front,
                reflected=side < 0,
            )
        )
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if any(not int(mol.GetAtomWithIdx(i).GetChiralTag()) for i, _, _, _ in rows):
        raise ValueError("Part of the envelope projection was lost. Review all ring junctions.")
    return evidence
