"""Explicit source coordinates. No automatic rotation or reflection in this path."""

from dataclasses import replace

import numpy as np
from rdkit import Chem

from .chemistry import Entry, allene_center, allene_terminal, equivalent_ligand, imine_at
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
    from collections import Counter

    counts = Counter(a for a, _ in pose.wedge_bonds)
    for a, n in counts.items():
        if a >= mol.GetNumAtoms() or (n > 1 and (n > 2 or mol.GetAtomWithIdx(a).GetDegree() != 4)):
            raise ValueError("Two wedge bonds require a fully drawn tetrahedral centre")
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
    page.bold_width = c.bold_width
    page.hash_spacing = c.hash_spacing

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
        for atom in pose.allene_dots:
            if (
                atom >= mol.GetNumAtoms()
                or atom in entry.allene_dots
                or not allene_center(mol.GetAtomWithIdx(atom))
                or any(atom in g.members for g in entry.groups)
            ):
                raise ValueError("Only distinct, visible C=C=C centres may carry allene dots")
            entry.allene_dots.add(atom)
        if entry.allene_dots:
            entry.warnings.append(
                "Allene centre dots are editable vector marks. Reposition them if you move the underlying atoms."
            )
        for tint in pose.atom_ink:
            if tint.atom >= mol.GetNumAtoms() or tint.atom in entry.atom_ink:
                raise ValueError("Expected a distinct atom index for each colour")
            entry.atom_ink[tint.atom] = tint.color
            if tint.hydrogen_side:
                atom = mol.GetAtomWithIdx(tint.atom)
                if (
                    atom.GetAtomicNum() not in (8, 16)
                    or atom.GetDegree() != 1
                    or atom.GetTotalNumHs() != 1
                    or atom.GetFormalCharge()
                    or atom.GetIsotope()
                    or atom.GetNumRadicalElectrons()
                    or any(tint.atom in g.members for g in entry.groups)
                ):
                    raise ValueError("Only a visible neutral OH or SH may use a hydrogen side.")
                entry.hydrogen_sides[tint.atom] = tint.hydrogen_side
        for tint in pose.bond_ink:
            bond = _bond(mol, tint.atoms)
            if bond.GetIdx() in entry.bond_ink or (tint.bold and bond.HasProp("_mqWedgeFrom")):
                raise ValueError("A bond can have one compatible drawing style")
            if tint.wavy:
                adjacent = imine_at(bond)
                unassigned_imine = adjacent is not None and any(
                    str(v.type) == "Bond_Double"
                    and str(v.specified) != "Specified"
                    and int(v.centeredOn) == adjacent.GetIdx()
                    for v in Chem.FindPotentialStereo(mol)
                )
                potential = {
                    int(v.centeredOn)
                    for v in Chem.FindPotentialStereo(mol)
                    if str(v.type) == "Atom_Tetrahedral" and str(v.specified) == "Unspecified"
                }
                if (
                    tint.bold
                    or tint.double_position
                    or tint.projection
                    or bond.HasProp("_mqWedgeFrom")
                    or bond.GetBondType() != Chem.BondType.SINGLE
                    or (
                        not unassigned_imine
                        if adjacent is not None
                        else not set(tint.atoms).intersection(potential)
                    )
                    or any(
                        mol.GetAtomWithIdx(a).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
                        for a in tint.atoms
                    )
                ):
                    raise ValueError(
                        "A wavy bond needs an unspecified tetrahedral centre or imine and cannot mask known stereo"
                    )
                entry.warnings.append(
                    "Wavy bond retains unspecified C=N geometry."
                    if unassigned_imine
                    else "Wavy bond preserves the unspecified configuration at a potential stereocentre."
                )
            if tint.equivalent_projection:
                a, b = tint.atoms
                if (
                    tint.allene_projection
                    or tint.bold
                    or tint.double_position
                    or bond.HasProp("_mqWedgeFrom")
                    or not equivalent_ligand(mol, a, b)
                ):
                    raise ValueError("Projection marks require equivalent pendant groups")
            if tint.allene_projection:
                if (
                    tint.bold
                    or tint.double_position
                    or bond.HasProp("_mqWedgeFrom")
                    or bond.GetBondType() != Chem.BondType.SINGLE
                    or not allene_terminal(mol, tint.atoms[0])
                ):
                    raise ValueError(
                        "Projection marks require a single bond from a terminal allene carbon"
                    )
                msg = "Allene projection retained in CDXML. Absolute axial configuration is not verified by the graph check."
                if msg not in entry.warnings:
                    entry.warnings.append(msg)
            entry.bond_ink[bond.GetIdx()] = tint
        for mark in entry.bond_ink.values():
            if mark.equivalent_projection:
                kinds = [
                    m.equivalent_projection
                    for m in entry.bond_ink.values()
                    if m.atoms[0] == mark.atoms[0] and m.equivalent_projection
                ]
                if sorted(kinds) != ["hash", "wedge"]:
                    raise ValueError(
                        "Equivalent ligand marks must form one wedge and one hash pair"
                    )
        entry.geometry = {"layout": "source-canvas", **metrics}
        page.graphs.append(Structure(entry, *centre, f"m{i}"))
    for label in c.captions:
        content = caption_runs(label)
        page.text(*point(label.at), content, label.size, label.color, label.bold, label.left)
    for i, line in enumerate(c.lines):
        x, y = point(line.start)
        u, v = point(line.end)
        if line.kind == "disc":
            r = u - x
            if r > 0.48 * c.bond:
                raise ValueError("An atom highlight must fit within one bond.")
            point((x - r, y - r))
            point((x + r, y + r))
        tag = f"a{i}"
        page.shapes.append(
            Shape(
                line.kind,
                x,
                u,
                y,
                line.color,
                tag,
                v,
                line.head_length,
                line.head_halfwidth,
                line.line_width,
                line.corner_radius,
                line.sweep,
                line.dashed,
            )
        )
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
