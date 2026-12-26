"""Projected chains with an axial H obscured by a heavy foreground bond.

Read depth from the crossing, never carry a compound identity across an
arrow. Require an independently legible view connected by an equivalence
sign and a matching perspective convention in the same panel.
"""

import numpy as np
from rdkit import Chem

from .ink import norm, unit
from .parity import wedge_sign


def projected_chain(mol, sketch):
    nodes = sketch.nodes
    xy = np.asarray([n.xy for n in nodes])
    if any(e.kind not in ("bold", "plain") for _, _, e in sketch.links):
        return []
    potential = {
        int(s.centeredOn)
        for s in Chem.FindPotentialStereo(mol)
        if str(s.type) == "Atom_Tetrahedral" and str(s.specified) == "Unspecified"
    }
    if len(potential) not in (3, 4) or max(potential) >= len(nodes):
        return []

    def hydrogen(i, sign):
        hits = [
            (j, e)
            for j, e in nodes[i].edges
            if nodes[j].label == "H" and e.kind == "plain" and sign * unit(xy[j] - xy[i])[1] > 0.965
        ]
        return hits[0] if len(hits) == 1 else (None, None)

    def near(i):
        return [j for j, e in nodes[i].edges if j in potential and not e.double]

    # A drawing convention with H aligned on the back row and a thick
    # bond crossing in front. Require an actual interruption of the H bond.
    hits = []
    for b in potential:
        h, behind = hydrogen(b, 1)
        if h is None or behind.obscured_by is None:
            continue
        for c in near(b):
            front = [
                j
                for j, e in nodes[c].edges
                if e.kind == "bold" and not e.double and behind.obscured_by in e.ids
            ]
            if len(front) != 1 or len(nodes[c].edges) != 3:
                continue
            f = front[0]
            if not (
                xy[c, 1] > xy[b, 1] and xy[f, 1] > xy[c, 1] and abs(xy[f, 0] - xy[c, 0]) > 0.65
            ):
                continue
            side = [j for j, e in nodes[c].edges if j not in (b, f) and e.kind == "plain"]
            if len(side) != 1 or len(nodes[side[0]].edges) != 1:
                continue
            proposed = [(b, c, h), (c, f, side[0])]
            for a in near(b):
                if a == c:
                    continue
                upper, _ = hydrogen(a, -1)
                if upper is None:
                    continue
                vec = unit(xy[b] - xy[a])
                others = [(j, e) for j, e in nodes[a].edges if j not in (b, upper)]
                if len(others) != 2:
                    continue
                if vec[1] > 0.76 and all(
                    e.kind == "plain" and mol.GetAtomWithIdx(j).GetIsAromatic() for j, e in others
                ):
                    proposed.append((a, b, upper))
                elif abs(vec[1]) < 0.35 and all(e.kind == "bold" for j, e in others):
                    # An additional bridgehead must have a unique lower
                    # edge on the foreground cycle.
                    branches = [
                        j
                        for j, e in others
                        if unit(xy[j] - xy[a])[1] > 0.73
                        and any(k == f and e2.kind == "bold" for k, e2 in nodes[j].edges)
                    ]
                    if len(branches) == 1:
                        proposed.append((a, branches[0], upper))
            if {i for i, _, _ in proposed} == potential:
                hits.append(proposed)
    if len(hits) != 1:
        return []
    results = []
    for i, j, k in hits[0]:
        volume = wedge_sign(mol, xy, i, j, "wedge")
        if abs(volume) < 0.25 or abs(wedge_sign(mol, xy, i, k, "wedge")) < 0.25:
            return []
        results.append(
            {
                "vertex": i,
                "outside": k,
                "near": j,
                "position": "occlusion",
                "forward_test": round(volume, 5),
            }
        )
    return results


def assign(mol, chain):
    for site in chain:
        atom = mol.GetAtomWithIdx(site["vertex"])
        if atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
            raise ValueError("Depth assignment would overwrite a stereomark.")
        atom.SetChiralTag(
            Chem.ChiralType.CHI_TETRAHEDRAL_CW
            if site["forward_test"] < 0
            else Chem.ChiralType.CHI_TETRAHEDRAL_CCW
        )
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if any(
        mol.GetAtomWithIdx(s["vertex"]).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
        for s in chain
    ):
        raise ValueError("Unstable tetrahedron at a projected crossing.")


def _same_pose(x, y):
    # Only compare directions, not chemical identity. Both graphs were
    # already read independently. Never use matched centres to add stereo.
    return all(norm(a - b) < 0.065 for a, b in zip(x, y, strict=True))


def confirm(items, records, trace, dims, bond):
    """For a projection require a source-equivalent flat view or an
    identical rendering of the same foreground crossing validated by one."""
    from .chemistry import canonical

    hits = {}
    for idx, r in enumerate(records):
        chain = r.get("occlusion")
        if not chain:
            continue
        sk, result = items[idx]
        xy = np.array([n.xy for n in sk.nodes])
        b, c = chain[0]["vertex"], chain[1]["vertex"]
        core = [
            xy[c] - xy[b],
            xy[chain[0]["outside"]] - xy[b],
            xy[chain[1]["near"]] - xy[c],
            xy[chain[1]["outside"]] - xy[c],
        ]
        for s in chain[2:]:
            if s["near"] == b:
                core.extend((xy[b] - xy[s["vertex"]], xy[s["outside"]] - xy[s["vertex"]]))
        hits[idx] = core
    if not hits:
        return
    proved = []
    for idx in hits:
        lo, hi = np.array(records[idx]["box"]).reshape(2, 2) * dims
        for x, y in trace.get("equivalence_centers_pt", []):
            if not lo[0] < x < hi[0] or not 0.4 * bond < lo[1] - y < 4 * bond:
                continue
            for j, r in enumerate(records):
                if j in hits or not r.get("local_parity", {}).get("wedges"):
                    continue
                a, b = np.array(r["box"]).reshape(2, 2) * dims
                if a[0] < x < b[0] and 0.4 * bond < y - b[1] < 4 * bond:
                    first = Chem.RemoveHs(items[j][1][0])
                    second = Chem.RemoveHs(items[idx][1][0])
                    if canonical(first) != canonical(second):
                        raise ValueError(
                            "Projected stereochemistry conflicts with a view linked by an equivalence sign."
                        )
                    records[idx]["projection_check"] = {"equivalent_view": j + 1}
                    proved.append(idx)
    for idx, core in hits.items():
        if idx in proved:
            continue
        linked = [
            i
            for i in proved
            if len(core) >= 6 and len(core) == len(hits[i]) and _same_pose(core, hits[i])
        ]
        if len(linked) != 1:
            raise ValueError(
                "Projection needs a matched drawing convention and an independent equivalent view."
            )
        records[idx]["projection_check"] = {
            "same_viewpoint": linked[0] + 1,
            "independent_read": True,
        }
