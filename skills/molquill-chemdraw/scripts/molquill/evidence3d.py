"""Read an independent, all-atom geometry for post-export checks only.

An XYZ file carries neither bond orders nor a claim about the experimental
hand. Use two connectivity criteria, check local geometry, and report the
result as inferred. Never alter the drawing or transfer this stereochemistry.
"""

import hashlib
import re

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds

from .alkenes import checked_smiles

_ELEMENTS = {"H", "C", "N", "O", "F", "Cl", "Br", "I", "Si"}
_NUMBER = re.compile(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")


def _parse(text):
    lines = text.splitlines()
    if len(lines) < 3 or not re.fullmatch(r"[1-9][0-9]{0,2}", lines[0].strip()):
        raise ValueError("Use one XYZ block with an atom count and a comment line.")
    n = int(lines[0])
    if not 3 <= n <= 240 or len(lines) != n + 2:
        raise ValueError("XYZ atom count must match a single 3–240 atom block.")
    xyz = []
    atoms = []
    for number, line in enumerate(lines[2:], 3):
        row = line.split()
        if (
            len(row) != 4
            or row[0] not in _ELEMENTS
            or not all(_NUMBER.fullmatch(q) and len(q) <= 32 for q in row[1:])
        ):
            raise ValueError(
                f"Invalid or unsupported XYZ row {number}. Use element and x y z in Å."
            )
        atoms.append(row[0])
        xyz.append([float(q) for q in row[1:]])
    if not {"H", "C"}.issubset(atoms):
        raise ValueError("Supply an organic XYZ geometry with all hydrogens explicit.")
    points = np.asarray(xyz, dtype=float)
    if not np.all(np.isfinite(points)) or np.max(np.abs(points)) > 1e4:
        raise ValueError("XYZ coordinates must be finite, in Å and within ±10000.")
    separation = np.linalg.norm(points[:, None] - points[None, :], axis=2)
    if np.any(separation[np.triu_indices(n, 1)] < 0.57):
        raise ValueError("Overlapping XYZ atoms. Check units and row order.")
    mol = Chem.RWMol()
    conf = Chem.Conformer(n)
    conf.Set3D(True)
    for sym, p in zip(atoms, points, strict=True):
        atom = Chem.Atom(sym)
        atom.SetNoImplicit(True)
        index = mol.AddAtom(atom)
        conf.SetAtomPosition(index, p.tolist())
    mol.AddConformer(conf)
    return mol.GetMol(), points


def _validate_geometry(mol, points):
    for item in Chem.FindPotentialStereo(mol):
        idx = int(item.centeredOn)
        if str(item.specified) != "Specified":
            raise ValueError("XYZ leaves a potential stereochemical site unassigned.")
        if str(item.type) == "Atom_Tetrahedral":
            atom = mol.GetAtomWithIdx(idx)
            nbr = [a.GetIdx() for a in atom.GetNeighbors()]
            if len(nbr) != 4:
                raise ValueError("XYZ tetrahedron requires four explicit neighbours.")
            v = points[nbr] - points[idx]
            v /= np.linalg.norm(v, axis=1)[:, None]
            if abs(np.linalg.det(v[1:] - v[0])) < 0.8:
                raise ValueError("XYZ stereocentre is too flat to determine its hand.")
        elif str(item.type) == "Bond_Double":
            bond = mol.GetBondWithIdx(idx)
            i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            ends = list(bond.GetStereoAtoms())
            if len(ends) != 2:
                raise ValueError("XYZ double bond has ambiguous substituents.")
            axis = points[j] - points[i]
            normals = np.cross(axis, points[ends] - points[[i, j]])
            norms = np.linalg.norm(normals, axis=1)
            if min(norms) < 0.1 or abs(normals[0] @ normals[1]) < 0.87 * np.prod(norms):
                raise ValueError("Twisted or degenerate double bond in XYZ evidence.")
        else:
            raise ValueError("XYZ evidence supports ordinary tetrahedra and alkenes only.")


def infer_xyz(text):
    """Accept one neutral, connected, closed-shell organic geometry in ångströms."""
    base, points = _parse(text)
    answers = []
    table = Chem.GetPeriodicTable()
    for vdw in (False, True):
        mol = Chem.Mol(base)
        try:
            rdDetermineBonds.DetermineBonds(
                mol,
                charge=0,
                useVdw=vdw,
                covFactor=1.25,
                embedChiral=True,
                maxIterations=10000,
            )
            Chem.SanitizeMol(mol)
            Chem.AssignStereochemistryFrom3D(mol, replaceExistingTags=True)
        except (ValueError, RuntimeError, TypeError) as exc:
            raise ValueError(
                "Cannot infer a bounded, neutral XYZ bond graph. Check explicit H and RDKit support."
            ) from exc
        if len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetFormalCharge()
            or a.GetNumRadicalElectrons()
            or a.GetTotalNumHs()
            or a.GetTotalValence() != table.GetDefaultValence(a.GetAtomicNum())
            for a in mol.GetAtoms()
        ):
            raise ValueError(
                "XYZ requires one uncharged, closed-shell molecule with all H present."
            )
        _validate_geometry(mol, points)
        answers.append(checked_smiles(mol))
    if answers[0] != answers[1]:
        raise ValueError(
            "Two XYZ connectivity criteria disagree. Check the original structure file."
        )
    return {
        "smiles": answers[0],
        "atom_count": len(points),
        "xyz_sha256": hashlib.sha256(text.encode("utf8")).hexdigest(),
        "warning": (
            "Bond orders and stereo inferred from all-atom XYZ coordinates. "
            "A model may show the opposite enantiomer. Verify the source assignment."
        ),
    }
