"""Explicit source coordinates. No automatic rotation or reflection in this path."""

from dataclasses import replace

import numpy as np
from rdkit import Chem

from .chemistry import Entry
from .geometry import _edges, _quality
from .layout import THEMES, Page, Shape, Structure
from .schema import Figure
from .typeset import caption_runs


def _bond(mol, pair):
    i, j = pair
    if max(i, j) >= mol.GetNumAtoms() or min(i, j) < 0 or i == j:
        raise ValueError("Out-of-range atom pair")
    b = mol.GetBondBetweenAtoms(i, j)
    if b is None:
        raise ValueError("Referenced atoms are not bonded")
    return b


def _display_bonds(mol, pose):
    if len({a for a, _ in pose.wedge_bonds}) != len(pose.wedge_bonds):
        raise ValueError("Choose one wedge per stereocentre")
    touched = set()
    for pair in pose.wedge_bonds:
        bond = _bond(mol, pair)
        if (
            bond.GetBondType() != Chem.BondType.SINGLE
            or bond.GetIdx() in touched
            or mol.GetAtomWithIdx(pair[0]).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED
        ):
            raise ValueError("A wedge needs a specified stereocentre and a distinct single bond")
        bond.SetIntProp("_mqWedgeFrom", pair[0])
        touched.add(bond.GetIdx())
    if not pose.aromatic_doubles:
        return
    double_ids = {_bond(mol, p).GetIdx() for p in pose.aromatic_doubles}
    aromatic = {b.GetIdx() for b in mol.GetBonds() if b.GetIsAromatic()}
    if not double_ids <= aromatic:
        raise ValueError("Only aromatic ring double bonds can be repositioned")
    other = Chem.Mol(mol)
    Chem.Kekulize(other, clearAromaticFlags=True)
    change = np.zeros(mol.GetNumAtoms(), dtype=int)
    for i in aromatic:
        b = mol.GetBondWithIdx(i)
        order = 2 if i in double_ids else 1
        diff = order - int(other.GetBondWithIdx(i).GetBondTypeAsDouble())
        change[[b.GetBeginAtomIdx(), b.GetEndAtomIdx()]] += diff
        b.SetIntProp("_mqDrawOrder", order)
    if np.any(change):
        raise ValueError("Ring double-bond pattern would change valence")


def place(spec: Figure, entries: list[Entry]) -> Page:
    c = spec.canvas
    t = replace(THEMES[spec.style], bond=c.bond, width=c.stroke, font=c.font)
    page = Page(t, c.width, c.height, spacing=c.spacing, margin=c.margin, font_name=c.font_name)

    def point(pair):
        x, y = pair
        if not 0 < x < c.width or not 0 < y < c.height:
            raise ValueError("Canvas coordinate is outside the page")
        return x, y

    for i, (entry, pose) in enumerate(zip(entries, c.poses, strict=True)):
        mol = entry.mol
        if len(pose.points) != mol.GetNumAtoms():
            raise ValueError(
                f"Molecule {i + 1} needs one coordinate for each of {mol.GetNumAtoms()} atoms"
            )
        pts = np.array([point(p) for p in pose.points])
        centre = pts.mean(axis=0)
        xy = (pts - centre) * [1 / c.bond, -1 / c.bond]
        if np.abs(xy).max() > 170:
            raise ValueError("Coordinate span exceeds 170 standard bond lengths")
        _, metrics = _quality(
            xy, _edges(mol), np.array([a.GetAtomicNum() != 6 for a in mol.GetAtoms()])
        )
        if metrics["crossings"] or metrics["crowding"] > 0.08 or metrics["bond_proximity"] > 0.06:
            entry.warnings.append(
                "Review potential crossings or close atoms in the supplied layout."
            )
        conf = Chem.Conformer(mol.GetNumAtoms())
        conf.Set3D(False)
        for n, (x, y) in enumerate(xy):
            conf.SetAtomPosition(n, (x * 1.5, y * 1.5, 0.0))
        mol.RemoveAllConformers()
        mol.AddConformer(conf)
        _display_bonds(mol, pose)
        entry.geometry = {"layout": "source-canvas", **metrics}
        page.graphs.append(Structure(entry, *centre, f"m{i}"))
    for label in c.captions:
        content = caption_runs(label)
        page.text(*point(label.at), content, label.size, label.color, label.bold, label.left)
    for i, line in enumerate(c.lines):
        x, y = point(line.start)
        u, v = point(line.end)
        tag = f"a{i}"
        page.shapes.append(Shape(line.kind, x, u, y, line.color, tag, v))
        if line.reactants:
            refs = line.reactants + line.products
            if min(refs) < 0 or max(refs) >= len(entries) or len(refs) != len(set(refs)):
                raise ValueError("Use distinct, zero-based molecule indices on reaction arrows")
            page.steps.append(
                {
                    "Reactants": [f"m{n}" for n in line.reactants],
                    "Products": [f"m{n}" for n in line.products],
                    "Arrows": [tag],
                }
            )
    return page
