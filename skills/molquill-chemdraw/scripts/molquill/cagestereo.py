"""Provisional configuration of repeated bridged perspectives.

Use local ligand order, not CIP labels. A shared face on the near side
of the projection induces the same cyclic order round the outer circuit.
The crossed rear path lies behind that circuit. Do not propagate stereo to
an open or flattened side chain or through an unmarked ring junction.
"""

from rdkit import Chem

from .chairs import _tag


def projected_centres(mol, sketch):
    if any(e.rear for _, _, e in sketch.links):
        from .projectionfit import infer

        return infer(mol, sketch)
    n = sketch.nodes
    refs = {a.perspective: i for i, a in enumerate(n) if a.perspective}
    if not refs:
        return _front_methylene(mol, sketch)
    if len(refs) != sum(bool(a.perspective) for a in n):
        raise ValueError("Overlapping perspective frames in a single structure.")
    if "aza_N" in refs:
        from .azachair import centres

        return centres(mol, sketch, refs)
    if "fold_joint" in refs:
        from .foldstereo import centres

        return centres(mol, sketch, refs)
    if "bridgeHead" in refs:
        from .bridgeink import centres

        return centres(mol, sketch, refs)
    needed = (
        "far",
        "upper",
        "lower",
        "front",
        "flank",
        "top",
        "remote",
        "foot",
        "above",
        "below",
        "flankH",
        "substituent",
        "methyl",
    )
    if not all(k in refs for k in needed):
        raise ValueError("Fragmented perspective with missing bridge vertices.")
    far, upper, lower, front, flank, top, remote, foot, above, below, _, side, me = map(
        refs.get, needed
    )
    ring = [far, upper, lower, front, flank, top]
    forward = n[front].xy[0] > n[flank].xy[0]
    out = []

    def impose(i, order, to, same, feature):
        atom = mol.GetAtomWithIdx(i)
        actual = {a.GetIdx() for a in atom.GetNeighbors()}
        if len(order) != len(actual) or actual != set(order) or to not in actual:
            raise ValueError("Unresolved branches at a projected bridge.")
        tag = _tag(atom, order, same == forward)
        if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            if atom.GetChiralTag() != tag:
                raise ValueError(f"Printed wedge at {i} contradicts the projection.")
            return
        atom.SetChiralTag(tag)
        out.append(dict(vertex=i, outside=to, position=feature, ligands=order))

    for k, third in enumerate([remote, above, below, foot, side]):
        i = ring[k]
        h = [j for j, _ in n[i].edges if n[j].label == "H"]
        order = [ring[k - 1], ring[k + 1], third, *h]
        to = h[0] if h else top if i == far else third
        impose(i, order, to, True, "shared near face")
    if "bridgeO" in refs:
        oxygen = refs["bridgeO"]
        impose(remote, [oxygen, far, foot, me], me, False, "rear oxygen bridge")
        tail = next((j for j, _ in n[oxygen].edges if j != remote), None)
        if tail not in (above, below):
            raise ValueError("Unresolved end of an oxygen bridge.")
        paths = [
            [upper, above, j, k, below, lower]
            for j, _ in n[above].edges
            if n[j].label == "C"
            for k, _ in n[below].edges
            if n[k].label == "C" and j != upper and k != lower and mol.GetBondBetweenAtoms(j, k)
        ]
        if len(paths) != 1:
            raise ValueError("No unique outer path at a bridged ring.")
        outer = paths[0]
        k = outer.index(tail)
        ext = [v for v, _ in n[tail].edges if v not in outer and v != oxygen]
        impose(
            tail, [outer[k - 1], outer[k + 1], *ext, oxygen], oxygen, False, "oxygen return path"
        )
        # The near cap is identifiable when a broad bond crosses the
        # interrupted path. The opposite cap requires a printed H mark.
        for k in (2, 3):
            cap = outer[k]
            if abs(outer.index(tail) - k) != 1:
                continue
            if any(e.double for _, e in n[cap].edges):
                continue
            h = [j for j, e in n[cap].edges if n[j].label == "H" and e.kind == "hash"]
            if "foreground" not in refs and not h:
                continue
            other = [j for j, _ in n[cap].edges if j not in outer and j not in h]
            if len(other) != 1 or n[other[0]].label not in ("O", "N"):
                continue
            impose(
                cap, [outer[k - 1], outer[k + 1], *other, *h], other[0], False, "folded end of cap"
            )
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if any(not int(mol.GetAtomWithIdx(a["vertex"]).GetChiralTag()) for a in out):
        raise ValueError("Unvalidated stereochemical assignment in a bridged projection.")
    return out


def _front_methylene(mol, sketch):
    """Bicyclo[3.1.1] projection with a bold two-bond methylene bridge.

    Require two independent short paths and a convex six-carbon outline.
    Treat a single bold bond or a coloured highlight as insufficient.
    """
    import numpy as np

    from .bridgecheck import short_bridges
    from .parity import wedge_sign

    bold = {
        frozenset((i, j))
        for i, j, e in sketch.links
        if e.kind == "bold" and not e.double and e.color == "#000000"
    }
    if len(bold) < 2:
        return []
    nodes = sketch.nodes
    xyz = np.array([n.xy for n in nodes])
    frames = []
    for bridge in short_bridges(mol):
        paths = sorted(bridge["paths"], key=len)
        if list(map(len, paths)) != [3, 3, 5]:
            continue
        start, end = bridge["ends"]
        near = [p[1] for p in paths[:2] if all(frozenset([p[1], e]) in bold for e in (start, end))]
        if len(near) != 1:
            continue
        mid = near[0]
        far = next(p[1] for p in paths[:2] if p[1] != mid)
        rim = paths[2] + [far]
        if max(rim) >= len(nodes) or any(nodes[i].label != "C" for i in rim + [mid]):
            continue
        if len(nodes[mid].edges) != 2 or any(len(nodes[i].edges) != 3 for i in (start, end)):
            continue
        if any(mol.GetAtomWithIdx(i).GetTotalNumHs() != 1 for i in (start, end)):
            continue

        def cross(a, b):
            return a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]

        outer = xyz[rim]
        sides = np.roll(outer, -1, axis=0) - outer
        lengths = np.linalg.norm(sides, axis=1)
        if min(lengths) < 0.73 or max(lengths) > 1.28:
            continue
        signed = cross(sides, np.roll(sides, -1, axis=0))
        if min(abs(signed)) < 0.39 or not (np.all(signed > 0) or np.all(signed < 0)):
            continue
        inside = cross(sides, xyz[mid] - outer) * np.sign(signed[0]) / lengths
        if min(inside) < 0.35 or np.linalg.norm(outer.mean(0) - xyz[mid]) > 0.34:
            continue
        core = set(rim + [mid])
        if any(
            e.kind != "plain" and mid not in (a, b)
            for a, b, e in sketch.links
            if a in core and b in core
        ):
            continue
        frames.append((start, end, mid, rim))
    if len(frames) != 1:
        return []
    start, end, mid, rim = frames[0]
    targets = {start: mid, end: mid}
    for i in rim[1:-2]:
        attached = [j for j, e in nodes[i].edges if j not in rim and frozenset((i, j)) in bold]
        if not attached:
            continue
        if len(attached) != 1 or nodes[attached[0]].label not in (
            "O",
            "N",
            "H",
            "F",
            "Cl",
            "Br",
            "I",
        ):
            raise ValueError("Unclear bold substituent on the perimeter of a methylene bridge.")
        targets[i] = attached[0]
    check = Chem.Mol(mol)
    found = []
    for i, j in targets.items():
        atom = check.GetAtomWithIdx(i)
        if atom.GetChiralTag() or atom.GetHybridization() != Chem.HybridizationType.SP3:
            raise ValueError(
                "An explicit stereomark conflicts with the projected methylene bridge."
            )
        volume = wedge_sign(mol, xyz, i, j, "wedge")
        if abs(volume) < 0.35:
            raise ValueError("Flattened perspective at a methylene bridge.")
        atom.SetChiralTag(
            Chem.ChiralType.CHI_TETRAHEDRAL_CW
            if volume < 0
            else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
        )
        found.append(
            dict(
                vertex=i,
                outside=j,
                methylene_bridge=mid,
                position="foreground bridge" if j == mid else "forward substituent",
                oriented_volume=round(volume, 5),
            )
        )
    Chem.AssignStereochemistry(check, cleanIt=True, force=True)
    if not all(check.GetAtomWithIdx(i).GetChiralTag() for i in targets) or not any(
        r["ends"] == [start, end] and r["path_order"] == "opposite" for r in short_bridges(check)
    ):
        raise ValueError("Contradictory or degenerate methylene bridge configuration.")
    for i in targets:
        mol.GetAtomWithIdx(i).SetChiralTag(check.GetAtomWithIdx(i).GetChiralTag())
    return found
