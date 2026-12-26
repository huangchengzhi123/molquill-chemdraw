"""Restricted perspective interpretation of saturated, bridged chairs."""

import numpy as np
from rdkit import Chem

from .chairs import _frame, _tag
from .ink import perp, unit


def bridged_chairs(mol, sketch):
    """Require a horizontal six-ring chair with two parallel axial bridge bonds.

    Two other rings sharing a chain with this chair, a pre-existing wedge or
    a non-axial bridge disqualify this inference. Require the entire chair
    to be legible. Do not infer amine nitrogen inversion.
    """
    xy = np.asarray([n.xy for n in sketch.nodes])
    potential = {
        int(s.centeredOn)
        for s in Chem.FindPotentialStereo(mol)
        if str(s.type) == "Atom_Tetrahedral" and str(s.specified) == "Unspecified"
    }
    rings = mol.GetRingInfo().AtomRings()
    result = []
    for source in rings:
        if len(source) != 6 or max(source) >= len(xy):
            continue
        f = _frame(source, xy)
        if f is None:
            continue
        ring, axis, sign = f
        if sum(mol.GetAtomWithIdx(i).GetAtomicNum() == 7 for i in ring) != 1:
            continue
        if any(
            mol.GetAtomWithIdx(i).GetAtomicNum() not in (6, 7)
            or any(e.kind != "plain" or e.double for _, e in sketch.nodes[i].edges)
            for i in ring
        ):
            continue
        adjacent = [
            set(other) for other in rings if other != source and set(other).intersection(source)
        ]
        if len(adjacent) != 1 or len(adjacent[0].intersection(ring)) != 3:
            continue
        marks = []
        bridge = []
        for j, i in enumerate(ring):
            atom = mol.GetAtomWithIdx(i)
            if atom.GetAtomicNum() == 7 or atom.GetDegree() == 2:
                continue
            if i not in potential or atom.GetDegree() not in (3, 4):
                break
            outer = [k for k, _ in sketch.nodes[i].edges if k not in ring]
            direction = sign * (-1 if j % 2 else 1)
            branches = {}
            for k in outer:
                v = unit(xy[k] - xy[i])
                if abs(v @ axis) < 0.28 and (v @ perp(axis)) * direction > 0.92:
                    branches[True] = k
                    if k in adjacent[0]:
                        bridge.append((direction, i, k))
                elif (v @ axis) * (1 if j in (0, 1, 5) else -1) > 0.42 and k not in adjacent[0]:
                    branches[False] = k
            if len(branches) != len(outer) or not outer:
                break
            axial = True in branches
            order = [ring[j - 1], ring[(j + 1) % 6], branches[axial]]
            if len(outer) == 2:
                order.append(branches[not axial])
            tag = _tag(atom, order, (direction > 0) == axial)
            marks.append((i, branches[axial], tag, axial))
        else:
            if len(bridge) != 2 or bridge[0][0] != bridge[1][0] or len(marks) < 3:
                continue
            for i, k, tag, axial in marks:
                mol.GetAtomWithIdx(i).SetChiralTag(tag)
                result.append(
                    {
                        "vertex": i,
                        "outside": k,
                        "chair": ring,
                        "position": "axial" if axial else "equatorial",
                        "bridge": any(i == a for _, a, _ in bridge),
                    }
                )
    if result:
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        if any(
            mol.GetAtomWithIdx(q["vertex"]).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
            for q in result
        ):
            raise ValueError("Could not retain the complete bridge perspective.")
    return result


def annulated_chair(mol, sketch):
    """A half-chair fused to a foreshortened unsaturated five-membered ring.

    Require an explicit, interrupted bridgehead hydrogen and a vertical
    angular bond. A second tetrahedron on the small ring is only legible
    when a branch points along its projected normal like the reference H.
    """
    xy = np.asarray([n.xy for n in sketch.nodes])
    rings = sorted(mol.GetRingInfo().AtomRings(), key=len)
    if [len(r) for r in rings] != [5, 6] or max(map(max, rings)) >= len(xy):
        return []
    five, six = rings
    common = set(six) & set(five)
    if len(common) != 2:
        return []
    frame = _frame(six, xy)
    if frame is None:
        return []
    ring, axis, sign = frame
    atoms = set(six) | set(five)
    if any(
        mol.GetAtomWithIdx(i).GetAtomicNum() != 6
        or mol.GetAtomWithIdx(i).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
        or any(e.kind != "plain" for _, e in sketch.nodes[i].edges)
        for i in atoms
    ):
        return []
    shared = [i for i in common if mol.GetAtomWithIdx(i).GetDegree() == 4]
    if len(shared) != 1:
        return []
    i = shared[0]
    alkene = next(iter(common - {i}))
    if not any(k in five and e.double for k, e in sketch.nodes[alkene].edges):
        return []
    next_ring = [k for k, e in sketch.nodes[i].edges if k in five and k != alkene]
    protons = [
        k for k, e in sketch.nodes[i].edges if sketch.nodes[k].label == "H" and len(e.ids) == 2
    ]
    if len(protons) != 1 or len(next_ring) != 1:
        return []
    h, tip = protons[0], next_ring[0]
    j = ring.index(i)
    sign_i = sign * (-1 if j % 2 else 1)
    v = unit(xy[tip] - xy[i])
    if abs(v @ axis) > 0.18 or v @ perp(axis) * sign_i < 0.95:
        return []
    head = mol.GetAtomWithIdx(i)
    head_tag = _tag(head, [ring[j - 1], ring[(j + 1) % 6], tip, h], sign_i > 0)
    assignments = [(i, h, head_tag, "angular hydrogen")]
    for j, k in enumerate(ring):
        if k in common or mol.GetAtomWithIdx(k).GetDegree() == 2:
            continue
        branches = [t for t, _ in sketch.nodes[k].edges if t not in ring]
        if len(branches) != 1 or mol.GetAtomWithIdx(k).GetTotalNumHs() != 1:
            return []
        t = branches[0]
        w = unit(xy[t] - xy[k])
        axial_sign = sign * (-1 if j % 2 else 1)
        outside = 1 if j in (0, 1, 5) else -1
        if w @ axis * outside < 0.31 or w @ perp(axis) * axial_sign > -0.5:
            return []
        tag = _tag(mol.GetAtomWithIdx(k), [ring[j - 1], ring[(j + 1) % 6], t], axial_sign < 0)
        assignments.append((k, t, tag, "equatorial"))
    other = [
        k
        for k in five
        if k not in common
        and mol.GetAtomWithIdx(k).GetDegree() == 3
        and mol.GetAtomWithIdx(k).GetHybridization() == Chem.HybridizationType.SP3
    ]
    if other:
        if other != [tip]:
            return []
        # The near-normal is the short principal axis of the tilted ring.
        var, dirs = np.linalg.eigh(np.cov(xy[list(five)].T))
        normal = dirs[:, 0]
        if not (0.11 < var[0] / var[1] < 0.47 and abs(normal @ axis) > 0.89):
            return []
        branch = next(t for t, _ in sketch.nodes[tip].edges if t not in five)
        pivot = float(unit(xy[h] - xy[i]) @ normal)
        lateral = float(unit(xy[branch] - xy[tip]) @ normal)
        if abs(pivot) < 0.71 or abs(lateral) < 0.52:
            return []
        # Express the angular H with five-ring neighbours in cyclic order.
        small = list(five)

        def order(a, b):
            pos = small.index(a)
            return [small[pos - 1], small[(pos + 1) % 5], b]

        at_head = order(i, h) + [
            next(t for t, _ in sketch.nodes[i].edges if t not in five and t != h)
        ]
        sense = _tag(head, at_head, True) == head_tag
        tag = _tag(mol.GetAtomWithIdx(tip), order(tip, branch), sense == (pivot * lateral > 0))
        assignments.append((tip, branch, tag, "tilted ring relative to angular H"))
    result = []
    for site, t, tag, mode in assignments:
        mol.GetAtomWithIdx(site).SetChiralTag(tag)
        result.append(
            {
                "vertex": site,
                "outside": t,
                "chair": ring,
                "position": mode,
                "fused_ring": list(five),
            }
        )
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if any(mol.GetAtomWithIdx(site).GetChiralTag() != tag for site, _, tag, _ in assignments):
        raise ValueError("Annulated stereo not retained. Review tilted ring and omitted H.")
    return result


def _crossed_axials(frames, shared, sketch):
    """One axial bond interrupts the far edge. The other passes behind the near edge."""
    links = {frozenset((a, b)): e for a, b, e in sketch.links}
    core = set(frames[0][0]) | set(frames[1][0])
    front = set()
    back = set()
    for ring, _, _ in frames:
        near = links[frozenset(ring[1:3])]
        far = links[frozenset(ring[4:6])]
        for i in shared:
            for j, e in sketch.nodes[i].edges:
                if j in core:
                    continue
                if far.obscured_by in e.ids:
                    front.add(i)
                if e.obscured_by in near.ids:
                    back.add(i)
    return len(front) == len(back) == 1 and front | back == shared


def _fused_ether(mol, sketch, xy, frames, assigned):
    """Check a five-membered ether with a printed H in the same projection.

    Require a shared outside edge, two continuing equatorial links,
    one unambiguous axial substituent and one outward substituent at
    the new centre. Leave flat, unmarked and wavy cases alone.
    """
    found = []
    core = set(assigned)
    for side, axis, sign in frames:
        for ring in mol.GetRingInfo().AtomRings():
            if len(ring) != 5 or max(ring) >= len(xy) or len(set(side) & set(ring)) != 2:
                continue
            shared = set(side) & set(ring)
            if not shared <= core or not all(assigned[t]["position"] == "axial" for t in shared):
                continue
            if shared not in ({side[0], side[1]}, {side[2], side[3]}):
                continue
            if sorted(sketch.nodes[t].label for t in ring) != ["C", "C", "C", "C", "O"]:
                continue
            if any(assigned[i]["outside"] in ring for i in shared):
                continue
            start = next(i for i in shared if i in side[1:3])
            other = next(i for i in shared if i != start)
            # Travel the outside of the ring, in the same sense as the chair.
            path = list(ring)
            while path[0] != start:
                path = path[1:] + path[:1]
            if path[1] == other:
                path = [path[0], *path[:0:-1]]
            if path[-1] != other or sketch.nodes[path[1]].label != "O":
                continue
            if any(
                e.kind != "plain" or e.double for t in path[1:4] for _, e in sketch.nodes[t].edges
            ):
                continue
            if (sign > 0) == (other == side[0]) or len(sketch.nodes[path[3]].edges) != 2:
                continue
            i = path[2]
            atom = mol.GetAtomWithIdx(i)
            if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED or atom.GetDegree() != 4:
                continue
            outward = axis if side[0] == other else -axis
            below = perp(axis)
            tail = [j for j, _ in sketch.nodes[i].edges if j not in path]
            if len(tail) != 2 or sum(sketch.nodes[j].label == "H" for j in tail) != 1:
                continue
            if any(unit(xy[t] - xy[i]) @ outward > -0.33 for t in (path[1], path[3])):
                continue
            if unit(xy[path[3]] - xy[i]) @ below > -0.60:
                continue
            axial = [j for j in tail if unit(xy[j] - xy[i]) @ below > 0.93]
            eq = [
                j
                for j in tail
                if unit(xy[j] - xy[i]) @ outward > 0.91 and unit(xy[j] - xy[i]) @ below < -0.08
            ]
            if len(axial) != 1 or len(eq) != 1:
                continue
            order = [path[3], path[1]] if other == side[0] else [path[1], path[3]]
            tag = _tag(atom, order + [axial[0], eq[0]], True)
            found.append(
                (
                    i,
                    tag,
                    dict(
                        vertex=i,
                        outside=axial[0],
                        chair=path,
                        position="axial",
                        projection="fused ether",
                    ),
                )
            )
    return found


def crossed_chairs(mol, sketch):
    """A trans-fused pair corroborated by two *opposite* foreground crossings."""
    xy = np.asarray([n.xy for n in sketch.nodes])
    frames = []
    if not any(e.obscured_by is not None for _, _, e in sketch.links):
        return []
    for ring in mol.GetRingInfo().AtomRings():
        if (
            len(ring) != 6
            or max(ring) >= len(xy)
            or any(sketch.nodes[i].label != "C" for i in ring)
        ):
            continue
        if any(
            e.kind != "plain" or (e.double and j in ring)
            for i in ring
            for j, e in sketch.nodes[i].edges
        ):
            continue
        g = _frame(ring, xy)
        if g:
            frames.append(g)
    if len(frames) != 2 or frames[0][1] @ frames[1][1] < 0.98:
        return []
    shared = set(frames[0][0]) & set(frames[1][0])
    if len(shared) != 2 or not _crossed_axials(frames, shared, sketch):
        return []
    assigned = {}
    tags = {}
    for ring, axis, sign in frames:
        for t, i in enumerate(ring):
            atom = mol.GetAtomWithIdx(i)
            if atom.GetDegree() < 3 or atom.GetHybridization() != Chem.HybridizationType.SP3:
                continue
            if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
                return []
            direction = sign * (-1 if t % 2 else 1)
            outside = [j for j, _ in sketch.nodes[i].edges if j not in ring]
            if len(outside) not in (1, 2) or (
                len(outside) == 1 and (i in shared or atom.GetTotalNumHs() != 1)
            ):
                return []
            axial = []
            equatorial = []
            for j in outside:
                vector = unit(xy[j] - xy[i])
                down = vector @ perp(axis) * direction
                out = vector @ axis * (1 if t in (0, 1, 5) else -1)
                if down > 0.97:
                    axial.append(j)
                elif out > 0.37 and down < -0.08:
                    equatorial.append(j)
                else:
                    return []
            if len(axial) == 1 and len(equatorial) <= 1:
                k = axial[0]
                position = "axial"
                ordered = [ring[t - 1], ring[(t + 1) % 6], k, *equatorial]
                tag = _tag(atom, ordered, direction > 0)
            elif len(outside) == len(equatorial) == 1 and t in (0, 3):
                # Only a clear outward branch on a chair tip can stand
                # alone opposite an implicit axial hydrogen.
                k = equatorial[0]
                v = unit(xy[k] - xy[i])
                if abs(v @ axis) < 0.76 or direction * (v @ perp(axis)) > -0.21:
                    return []
                position = "equatorial"
                tag = _tag(atom, [ring[t - 1], ring[(t + 1) % 6], k], direction < 0)
            else:
                return []
            if i in tags:
                if tags[i] != tag or assigned[i]["outside"] != k:
                    raise ValueError("Two perspectives disagree at a fused chair junction.")
                assigned[i]["consistent_rings"].append(ring)
            else:
                tags[i] = tag
                assigned[i] = dict(
                    vertex=i,
                    outside=k,
                    chair=ring,
                    consistent_rings=[ring],
                    position=position,
                    projection="crossed chairs",
                )
    if any(i not in assigned or len(assigned[i]["consistent_rings"]) != 2 for i in shared):
        return []
    for i, tag, detail in _fused_ether(mol, sketch, xy, frames, assigned):
        if i in assigned:
            raise ValueError("Multiple readings of the same fused ether centre.")
        tags[i] = tag
        assigned[i] = detail
    for i, tag in tags.items():
        mol.GetAtomWithIdx(i).SetChiralTag(tag)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if any(mol.GetAtomWithIdx(i).GetChiralTag() != tag for i, tag in tags.items()):
        raise ValueError("The two crossing cues could not be preserved. Review the chair junction.")
    return list(assigned.values())


def fused_chairs(mol, sketch):
    """Infer a fully drawn, saturated chair network with axial terminals.

    Require every incident ring to yield the same neighbour parity at
    each shared centre. No neutral amine configuration is inferred.
    """
    xy = np.asarray([n.xy for n in sketch.nodes])
    rings = mol.GetRingInfo().AtomRings()
    if len(rings) < 2 or any(len(r) != 6 or max(r) >= len(xy) for r in rings):
        return []
    heads = {}
    members = set().union(*rings)
    if any(
        mol.GetAtomWithIdx(i).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
        or any(e.kind != "plain" or e.double for _, e in sketch.nodes[i].edges)
        for i in members
    ):
        return []
    if not all(any(len(set(r) & set(s)) == 2 for s in rings) for r in rings):
        return []
    for r in rings:
        frame = _frame(r, xy)
        if not frame:
            return []
        ring, axis, sign = frame
        for j, i in enumerate(ring):
            atom = mol.GetAtomWithIdx(i)
            if atom.GetDegree() < 3 or (atom.GetAtomicNum() == 7 and not atom.GetFormalCharge()):
                continue
            if atom.GetDegree() != 4 or atom.GetAtomicNum() not in (6, 7):
                return []
            outer = [k for k, _ in sketch.nodes[i].edges if k not in ring]
            if len(outer) != 2:
                return []
            direction = sign * (-1 if j % 2 else 1)
            choices = {}
            for k in outer:
                v = unit(xy[k] - xy[i])
                if (
                    abs(v @ axis) < 0.17
                    and (v @ perp(axis)) * direction > 0.96
                    and k not in members
                ):
                    choices[True] = k
                elif abs(v @ axis) > 0.37 and (v @ perp(axis)) * direction < -0.14:
                    choices[False] = k
            if len(choices) != 2:
                return []
            axial = choices[True]
            tag = _tag(atom, [ring[j - 1], ring[(j + 1) % 6], axial, choices[False]], direction > 0)
            if i in heads and heads[i][:2] != (tag, axial):
                raise ValueError("Fused chairs give conflicting configurations at a shared vertex.")
            heads.setdefault(i, (tag, axial, []))[2].append(ring)
    if sum(len(cycles) > 1 for _, _, cycles in heads.values()) < 2:
        return []
    result = []
    for i, (tag, k, cycles) in heads.items():
        mol.GetAtomWithIdx(i).SetChiralTag(tag)
        result.append(
            {
                "vertex": i,
                "outside": k,
                "chair": cycles[0],
                "consistent_rings": cycles,
                "position": "axial",
            }
        )
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if any(mol.GetAtomWithIdx(i).GetChiralTag() != tag for i, (tag, _, _) in heads.items()):
        raise ValueError("Could not retain all shared chair configurations.")
    return result
