"""Provisional tetrahedra in explicitly drawn, horizontal pyranose chairs.

See IUPAC graphical representation of stereochemical configuration, ST-3.
The lower side is read as the near side. A perspective interpretation is an
assumption, never an independent absolute stereochemical determination.
"""

import numpy as np
from rdkit import Chem

from .ink import norm, perp, unit


def _frame(ring, xy):
    # The end-to-end diagonal is long. The two shorter opposite pairs
    # define the near and far edges, parallel to each other but NOT the tips.
    ring = list(ring)
    distances = [norm(xy[ring[j]] - xy[ring[j + 3]]) for j in range(3)]
    i = int(np.argmax(distances))
    if max(distances) < 1.28 * sorted(distances)[1]:
        return None
    if xy[ring[i], 0] < xy[ring[i + 3], 0]:
        i += 3
    ring = ring[i:] + ring[:i]
    if xy[ring[1], 1] + xy[ring[2], 1] < xy[ring[5], 1] + xy[ring[4], 1]:
        ring = [ring[0], *ring[:0:-1]]
    pts = xy[ring]
    side = pts - np.roll(pts, 1, axis=0)
    scale = np.median(np.linalg.norm(side, axis=1))
    if not scale or np.linalg.norm(side[:3] + side[3:], axis=1).max() > 0.25 * scale:
        return None
    axis = (pts[0] - pts[3]) / scale
    middle = (pts[1] + pts[5] - pts[2] - pts[4]) / (2 * scale)
    depth = (pts[1] + pts[2] - pts[4] - pts[5]) / (2 * scale)
    bend = float(unit(axis) @ perp(unit(middle)))
    # Reject a regular hexagon, Haworth diagrams, boats and very oblique views.
    if not (
        2.15 < axis[0] < 2.90
        and abs(axis[1]) < 1.38
        and depth[1] > 0.42
        and abs(depth[0]) < 0.82
        and 0.31 < abs(bend) < 0.79
        and middle[0] > 0.65
    ):
        return None
    horizontal = unit(axis + 3 * middle)
    if abs(horizontal[1]) > 0.42:
        return None
    return ring, horizontal, 1 if bend > 0 else -1


def _tag(atom, ordered, down):
    actual = [ordered.index(a.GetIdx()) for a in atom.GetNeighbors()]
    inversions = sum(x > y for j, x in enumerate(actual) for y in actual[j + 1 :])
    clockwise = down != bool(inversions % 2)
    return Chem.ChiralType.CHI_TETRAHEDRAL_CW if clockwise else Chem.ChiralType.CHI_TETRAHEDRAL_CCW


def foreground(sketch):
    """Recognize a bold chair edge flanked by two *inward* flares.

    These two tapered bonds indicate depth of the near edge. Counting
    their narrow ends as independent stereomarks can reverse anomeric
    configuration. Require a complete pyranose chair or furanose Haworth frame.
    """
    if not any(e.kind == "bold" for _, _, e in sketch.links):
        return {}
    rw = Chem.RWMol()
    for _ in sketch.nodes:
        rw.AddAtom(Chem.Atom(6))
    links = {}
    for a, b, e in sketch.links:
        if a == b or rw.GetBondBetweenAtoms(a, b) is not None:
            return {}
        rw.AddBond(a, b, Chem.BondType.SINGLE)
        links[frozenset((a, b))] = (a, b, e)
    xy = np.array([n.xy for n in sketch.nodes])
    result = {}
    for cycle in Chem.GetSymmSSSR(rw):
        if len(cycle) == 5 and sorted(sketch.nodes[i].label for i in cycle) == ["C"] * 4 + ["O"]:
            ring = _haworth(list(cycle), sketch.nodes, xy)
            if ring:
                edges = [
                    links[frozenset((a, b))] for a, b in zip(ring, ring[1:] + ring[:1], strict=True)
                ]
                if (
                    not any(e.double for a, b, e in edges)
                    and [e.kind for _, _, e in edges]
                    == ["wedge", "bold", "wedge", "plain", "plain"]
                    and edges[0][0] == ring[0]
                    and edges[2][0] == ring[3]
                ):
                    result[frozenset(ring)] = [e.ids[0] for _, _, e in edges[:3]]
            continue
        if len(cycle) != 6 or sorted(sketch.nodes[i].label for i in cycle) != ["C"] * 5 + ["O"]:
            continue
        frame = _frame(cycle, xy)
        if not frame:
            continue
        ring = frame[0]
        edges = [links[frozenset((a, b))] for a, b in zip(ring, ring[1:] + ring[:1], strict=True)]
        if any(e.double for a, b, e in edges) or [e.kind for a, b, e in edges] != [
            "wedge",
            "bold",
            "wedge",
            "plain",
            "plain",
            "plain",
        ]:
            continue
        if edges[0][0] != ring[0] or edges[2][0] != ring[3]:
            continue
        if any(
            len(sketch.nodes[i].edges) != (2 if sketch.nodes[i].label == "O" else 3) for i in ring
        ):
            continue
        result[frozenset(ring)] = [e.ids[0] for a, b, e in edges[:3]]
    return result


def infer_chairs(mol, sketch, foregrounds=None):
    """Only complete a single unambiguous chair as a unit, never partially."""
    xy = np.array([n.xy for n in sketch.nodes])
    inferred = []
    links = {frozenset((a, b)): e for a, b, e in sketch.links}
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) == 5 and frozenset(ring) in (foregrounds or {}):
            inferred.extend(_furanose(mol, sketch.nodes, xy, links, ring))
            continue
        if len(ring) != 6 or max(ring) >= len(xy):
            continue
        flared = frozenset(ring) in (foregrounds or {})
        atoms = [mol.GetAtomWithIdx(i) for i in ring]
        if sorted(a.GetAtomicNum() for a in atoms) != [6] * 5 + [8]:
            continue
        if any(
            a.GetIsAromatic()
            or (not flared and mol.GetRingInfo().NumAtomRings(a.GetIdx()) != 1)
            or a.GetDegree() != (2 if a.GetAtomicNum() == 8 else 3)
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in a.GetBonds())
            for a in atoms
        ):
            continue
        frame = _frame(ring, xy)
        if not frame:
            continue
        ring, horizontal, sign = frame
        proposed = []
        skipped = 0
        hetero = 0
        for j, i in enumerate(ring):
            atom = mol.GetAtomWithIdx(i)
            if atom.GetAtomicNum() == 8:
                continue
            outer = [n for n in atom.GetNeighbors() if n.GetIdx() not in ring]
            if len(outer) != 1 or outer[0].GetIdx() >= len(xy) or atom.GetTotalNumHs() != 1:
                break
            n = outer[0].GetIdx()
            hetero += int(outer[0].GetAtomicNum() in (7, 8, 9, 16, 17, 35))
            relevant = [links.get(frozenset((i, x.GetIdx()))) for x in atom.GetNeighbors()]
            outside = links.get(frozenset((i, n)))
            if (
                flared
                and outside
                and outside.kind == "wavy"
                and atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
            ):
                skipped += 1
                continue
            if (
                not outside
                or outside.kind not in ("plain", "bold")
                or (
                    not flared
                    and any(e is None or e.kind not in ("plain", "bold") for e in relevant)
                )
            ):
                break
            if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
                break
            v = unit(xy[n] - xy[i])
            right = float(v @ horizontal)
            down = float(v @ perp(horizontal))
            direction = sign * (-1 if j % 2 else 1)
            # A near-vertical inward branch with the opposite axial sense is
            # neither a reliable axial nor an outward equatorial substituent.
            if abs(right) < (0.36 if flared else 0.26) and down * direction > 0.92:
                axial = True
            elif right * (1 if j in (0, 1, 5) else -1) > (
                0.20 if down * direction < -0.70 else 0.45
            ):
                axial = False
            else:
                break
            tag = _tag(atom, [ring[j - 1], ring[(j + 1) % 6], n], (direction > 0) == axial)
            proposed.append((i, n, tag, axial))
        if len(proposed) + skipped != 5 or skipped > 1 or hetero < 3:
            continue
        for i, n, tag, axial in proposed:
            mol.GetAtomWithIdx(i).SetChiralTag(tag)
            inferred.append(
                {
                    "vertex": i,
                    "outside": n,
                    "chair": ring,
                    "position": "axial" if axial else "equatorial",
                }
            )
    if inferred:
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        if any(
            mol.GetAtomWithIdx(q["vertex"]).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
            for q in inferred
        ):
            raise ValueError("Unresolved pyranose chair. Review the projection before export.")
    return inferred


def protect_unspecified(mol, sketch, *, folded=False):
    """Stop a reader assigning stereo to a folded but unmarked ring."""
    xy = np.array([n.xy for n in sketch.nodes])
    eligible = {
        int(v.centeredOn)
        for v in Chem.FindPotentialStereo(mol)
        if str(v.type) == "Atom_Tetrahedral" and str(v.specified) == "Unspecified"
    }
    changes = []
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) != 6 or max(ring) >= len(xy) or not _frame(ring, xy):
            continue
        for i in ring:
            if i not in eligible or mol.GetRingInfo().NumAtomRings(i) != 1:
                continue
            ends = [(j, e) for j, e in sketch.nodes[i].edges if j not in ring]
            if len(ends) != 1:
                continue
            j, e = ends[0]
            if (
                e.double
                or e.kind != "plain"
                or mol.GetAtomWithIdx(j).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
            ):
                continue
            e.kind = "wavy"
            changes.append({"vertex": i, "outside": j, "path": e.ids[0]})
    if folded:
        # Readers can invent a tetrahedron at a concave junction after
        # quantizing the coordinates. Mark a unique, otherwise plain
        # heteroatom bond. Never overwrite a wedge at either end.
        for i in sorted(eligible):
            if (
                i >= len(xy)
                or sketch.nodes[i].label != "C"
                or not mol.GetRingInfo().NumAtomRings(i)
            ):
                continue
            edges = sketch.nodes[i].edges
            if any(e.kind == "wavy" for _, e in edges):
                continue
            options = [
                (j, e)
                for j, e in edges
                if e.kind == "plain"
                and not e.double
                and (
                    sketch.nodes[j].label == "O"
                    and sketch.nodes[j].spelling in ("HO", "OH")
                    or sketch.nodes[j].label == "N"
                    and mol.GetBondBetweenAtoms(i, j).IsInRing()
                )
                and not mol.GetAtomWithIdx(j).GetChiralTag()
                and j not in eligible
            ]
            if len(options) == 1:
                j, e = options[0]
                e.kind = "wavy"
                changes.append({"vertex": i, "outside": j, "path": e.ids[0]})
    return changes


def _haworth(ring, nodes, xy):
    """Require a horizontal, flattened oxygen ring with a high rear oxygen."""
    i = next(i for i, j in enumerate(ring) if nodes[j].label == "O")
    r = list(ring[i + 1 :]) + list(ring[: i + 1])
    if xy[r[0], 0] < xy[r[3], 0]:
        r = [*r[3::-1], r[4]]
    if any(
        len(nodes[j].edges) not in ((2,) if i == 4 else (3, 4) if i in (1, 2) else (3,))
        for i, j in enumerate(r)
    ):
        return None
    a, b, c, d, o = xy[r]
    delta = a - d
    if not 1.78 < delta[0] < 3.52 or abs(delta[1]) > 0.11 * delta[0]:
        return None
    p = (xy[r] - (a + d) * 0.5) / delta[0]
    if (
        abs(p[4, 0]) < 0.14
        and -0.35 < p[4, 1] < -0.08
        and 0.15 < p[1, 0] < 0.42
        and -0.42 < p[2, 0] < -0.15
        and abs(p[1, 0] + p[2, 0]) < 0.08
        and abs(p[1, 1] - p[2, 1]) < 0.065
        and 0.113 < min(p[1, 1], p[2, 1]) < 0.40
    ):
        return r
    return None


def _furanose(mol, nodes, xy, links, cycle):
    ring = _haworth(list(cycle), nodes, xy)
    if not ring:
        return []
    axis = perp(unit(xy[ring[0]] - xy[ring[3]]))
    inferred = []
    unset = []
    for j, i in enumerate(ring[:-1]):
        a = mol.GetAtomWithIdx(i)
        outer = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() not in ring]
        if not outer or any(n >= len(nodes) for n in outer) or a.GetChiralTag():
            return []
        marks = [links.get(frozenset((i, n))) for n in outer]
        if not all(marks):
            return []
        # A ketofuranose can still be read at its remaining tetrahedra.
        if (
            j in (1, 2)
            and len(outer) == 1
            and marks[0].double
            and mol.GetAtomWithIdx(outer[0]).GetAtomicNum() == 8
            and mol.GetBondBetweenAtoms(i, outer[0]).GetBondType() == Chem.BondType.DOUBLE
        ):
            continue
        if (
            len(outer) not in (1, 2)
            or a.GetTotalNumHs() != 2 - len(outer)
            or any(e.GetBondType() != Chem.BondType.SINGLE for e in a.GetBonds())
        ):
            return []
        if len(outer) == 1 and marks[0].kind == "wavy" and j in (0, 3):
            unset.append(i)
            continue
        if any(e.kind != "plain" for e in marks):
            return []
        components = [float(unit(xy[n] - xy[i]) @ axis) for n in outer]
        if len(outer) == 2:
            # Explicit branch and O substituent must occupy opposite faces.
            if (
                j not in (1, 2)
                or components[0] * components[1] >= 0
                or min(map(abs, components)) < 0.42
                or max(map(abs, components)) < 0.74
            ):
                return []
            if abs(components[1]) > abs(components[0]):
                outer.reverse()
                components.reverse()
        elif abs(components[0]) < (0.34 if j in (0, 3) else 0.67):
            return []
        down = components[0] > 0
        tag = _tag(a, [ring[j - 1], ring[j + 1], *outer], down)
        inferred.append((i, outer[0], tag, down))
    if len(unset) > 1:
        return []
    for i, _, tag, _ in inferred:
        mol.GetAtomWithIdx(i).SetChiralTag(tag)
    return [
        dict(vertex=i, outside=n, haworth=ring, position="down" if down else "up")
        for i, n, _, down in inferred
    ]


def aromatic_flares(nodes, links, details, trace):
    """Recognize depth strokes confined to an alternating, planar aza ring."""
    if not any(n.label == "N" and len(n.edges) == 2 for n in nodes):
        return
    flares = []

    def visit(path, edges):
        for j, e in nodes[path[-1]].edges:
            if e.kind not in ("wedge", "bold", "plain") or bool(e.double) != bool(len(path) % 2):
                continue
            if len(path) == 6:
                if j == path[0] and any(x.kind == "wedge" for x in edges + [e]):
                    flares.extend(x for x in edges + [e] if x.kind == "wedge" and not x.double)
                continue
            if j not in path and nodes[j].label == "C" and len(nodes[j].edges) in (2, 3):
                visit(path + [j], edges + [e])

    for i, n in enumerate(nodes):
        if n.label == "N" and len(n.edges) == 2 and n.spelling == "N":
            visit([i], [])
    for e in flares:
        if e.kind == "wedge":
            e.kind = "bold"
            details[e.ids[0]].update(candidate="bold", recovered="aromatic depth stroke")
            trace.setdefault("aromatic_depth_marks", []).append(e.ids[0])
