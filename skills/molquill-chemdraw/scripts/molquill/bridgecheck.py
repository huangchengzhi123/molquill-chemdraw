"""Relative configuration at the two ends of a short saturated bridge.

Walk the molecular graph, independently of the drawing. For a compact
untwisted cage, the same three short paths appear in opposite order at
the two ends. Report a review hint, never set chirality from this rule.
"""

from collections import defaultdict
from itertools import combinations

from rdkit import Chem


def _parity(atom, ends):
    order = [a.GetIdx() for a in atom.GetNeighbors()]
    if atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
        return None
    if len(order) == 3 and atom.GetTotalNumHs() == 1:
        order.append(-1)
    if len(order) != 4 or not set(ends) <= set(order):
        return None
    ranks = [order.index(i) for i in [*ends, *sorted(set(order) - set(ends))]]
    flip = sum(a > b for k, a in enumerate(ranks) for b in ranks[k + 1 :]) % 2
    return int(atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW) ^ flip


def short_bridges(mol):
    """Use only unique triples of internally disjoint chordless paths.

    Report atom indices in the supplied molecule. Fused bonds, tied
    routes, longer cages and unspecified ends give no conflict verdict.
    """
    if mol.GetRingInfo().NumRings() < 2:
        return []
    ring = defaultdict(set)
    for bond in mol.GetBonds():
        if bond.IsInRing():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            ring[a].add(b)
            ring[b].add(a)

    def eligible(i):
        a = mol.GetAtomWithIdx(i)
        return (
            len(ring[i]) >= 3
            and a.GetAtomicNum() == 6
            and a.GetTotalDegree() == 4
            and a.GetHybridization() == Chem.HybridizationType.SP3
        )

    heads = {i for i in ring if eligible(i)}
    evidence = []
    for start in sorted(heads):
        paths = defaultdict(list)
        stack = [(start,)]
        while stack:
            path = stack.pop()
            for j in sorted(ring[path[-1]]):
                if j in path or ring[j].intersection(path[:-1]):
                    continue
                route = (*path, j)
                if j in heads and j > start and j not in ring[start]:
                    paths[j].append(route)
                if len(route) < 5:
                    stack.append(route)
        for end, choices in sorted(paths.items()):
            if not 3 <= len(choices) <= 10:
                continue
            best = []
            for trio in combinations(choices, 3):
                if min(map(len, trio)) != 3:
                    continue
                inside = [i for path in trio for i in path[1:-1]]
                if len(set(inside)) != len(inside):
                    continue
                if any(
                    ring[i].intersection(p[1:-1]) for p, q in combinations(trio, 2) for i in q[1:-1]
                ):
                    continue
                best.append(trio)
            if len(best) != 1:
                continue
            paths3 = sorted(best[0])
            a, b = (
                _parity(mol.GetAtomWithIdx(i), [p[k] for p in paths3])
                for i, k in ((start, 1), (end, -2))
            )
            status = "unassigned" if a is None or b is None else "opposite" if a != b else "review"
            evidence.append(
                dict(ends=[start, end], paths=[list(p) for p in paths3], path_order=status)
            )
    return evidence
