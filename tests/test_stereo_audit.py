"""Small original molecules. No paper files, reference edits, or network calls."""

import hashlib

import numpy as np
import pytest
from molquill.crosscheck import References, crosscheck
from molquill.parity import check_local, wedge_sign
from molquill.pipeline import draw
from molquill.schema import Figure, Item
from molquill.stereocheck import difference
from molquill.verify import Mismatch
from rdkit import Chem


@pytest.mark.parametrize(
    "smiles",
    [
        "C[C@H](F)Cl",
        "CO[C@H](C)C/C=C/Cl",
        "C/C=C/C=C/C",
        "C/C(F)=C(/Br)I",
        r"F/C=C\C[C@@H](Br)I",
        "C[C@H]1CC[C@@H](Cl)CC1",
        "F[C@](Br)(Cl)I",
        "C[C@H](F)C([2H])(F)F",
        "[O-][N+](=O)c1ccccc1.Cl",
        "CC(=O)[CH]C",
        "[C@H](N)(C)C(=O)O",
    ],
)
def test_parity_is_independent_of_atom_numbering(smiles):
    m = Chem.MolFromSmiles(smiles)
    for i in range(min(4, m.GetNumAtoms())):
        order = np.roll(np.arange(m.GetNumAtoms())[::-1], i).tolist()
        another = Chem.MolToSmiles(Chem.RenumberAtoms(m, order), canonical=False)
        assert difference(smiles, another)["exact"]
    for atom in m.GetAtoms():
        if not atom.GetChiralTag():
            continue
        m2 = Chem.Mol(m)
        m2.GetAtomWithIdx(atom.GetIdx()).InvertChirality()
        Chem.AssignStereochemistry(m2, cleanIt=True, force=True)
        d = difference(smiles, Chem.MolToSmiles(m2, canonical=False))
        assert d["skeleton"] and not d["exact"]
        assert d["counts"]["tetrahedral_inverted"] == 1


@pytest.mark.parametrize(
    "observed,reason",
    [
        ("C[C@@H](F)C/C=C/Br", "tetrahedral_inverted"),
        ("CC(F)C/C=C/Br", "tetrahedral_missing"),
        ("C[C@H](F)CC=CBr", "double_missing"),
        (r"C[C@H](F)C/C=C\Br", "double_inverted"),
    ],
)
def test_stereo_only_error_does_not_pass_as_correct_formula(observed, reason):
    s = "C[C@H](F)C/C=C/Br"
    d = difference(s, observed)
    assert d["skeleton"] and not d["exact"]
    assert d["counts"][reason] == 1
    if reason.endswith("missing"):
        assert difference(observed, s)["counts"][reason.replace("missing", "added")] == 1


@pytest.mark.parametrize(
    "a,b",
    [
        ("[13CH3]O", "CO"),
        ("COC", "CCO"),
        ("C#CC", "C=CC"),
        ("C[NH3+]", "CN"),
        ("CCN.Cl", "CCN"),
        ("C[CH]C", "CCC"),
        ("F[CH2]O", "FCO.[Na+]"),
    ],
)
def test_chemistry_mismatch_is_distinct_from_stereo(a, b):
    d = difference(a, b)
    assert not d["skeleton"] and not d["exact"]
    assert d["issue"].startswith("connectivity")


def test_unspecified_is_never_completed_by_silence():
    d = difference("CC(Cl)C=CF", "FC=CC(Cl)C")
    assert d["exact"]
    assert d["counts"] == {"tetrahedral_retained_unknown": 1, "double_retained_unknown": 1}


@pytest.mark.parametrize(
    "bad",
    [
        "F/C=C",
        "CC/C",
        "F/C=C(/C)C",
        "F/C=C(/C)/Cl",
        "[C@H](C)(C)O",
        "CC |$alias$|",
        "CO text",
        "C" * 241,
    ],
)
def test_lossy_or_invalid_evidence_rejected(bad):
    with pytest.raises(ValueError):
        difference(bad, bad)


def test_remote_automorphisms_do_not_obscure_a_local_change():
    # >512 permutations of spectator methyls with no effect at the centre.
    chain = "CO[Si](C)(C)C(C)(C)C"
    s = f"Cl[C@H](C(C({chain}){chain})F)C({chain})CC{chain}"
    d = difference(s, s.replace("@", "@@"))
    assert d["counts"]["tetrahedral_inverted"] == 1
    assert not d["ambiguous_positions"]


def test_equivalent_ends_report_ambiguous_site():
    d = difference("CC(F)CC(F)C", "C[C@H](F)CC(F)C")
    assert d["skeleton"] and not d["exact"]
    assert d["counts"]["tetrahedral_added"] == 1
    assert d["ambiguous_positions"]


@pytest.mark.parametrize(
    "s,points",
    [
        ("C[C@H](F)Cl", [[0, 1], [0, 0], [-1, -1], [1, -1]]),
        ("C[C@](F)(Cl)Br", [[0, 1], [0, 0], [-1, -0.6], [1, -0.6], [1, 1]]),
    ],
)
def test_source_wedge_reversal_reflection_and_translation(s, points):
    mol = Chem.MolFromSmiles(s)
    xy = np.array(points, float)
    mark = (
        "wedge"
        if (wedge_sign(mol, xy, 1, 0, "wedge") < 0)
        == (mol.GetAtomWithIdx(1).GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW)
        else "hash"
    )
    flip = "hash" if mark == "wedge" else "wedge"
    assert not check_local(mol, xy * 3 + 42, [(1, 0, mark, 57)])["issues"]
    assert check_local(mol, xy, [(1, 0, flip, 57)])["issues"]
    assert check_local(mol, xy * [-1, 1], [(1, 0, mark, 57)])["issues"]
    assert not check_local(mol, xy * [-1, 1], [(1, 0, flip, 57)])["issues"]
    assert check_local(mol, np.zeros_like(xy), [(1, 0, mark, 57)])["issues"]


def test_ligand_half_planes_near_collinear_and_mirror():
    mol = Chem.MolFromSmiles("F/C=C/Cl")
    points = np.array([[-1, 1], [0, 0], [1, 0], [2, -1]], float)
    for xy in (points, points * [-1, 1], points + 5):
        c = check_local(mol, xy, [])
        assert not c["issues"] and c["double_bonds"][0]["consistent"]
    for y in [1, 0, -0.04]:
        points[-1, 1] = y
        assert check_local(mol, points, [])["issues"]


def test_post_export_reference_digest_and_formula_collision(tmp_path):
    d = tmp_path / "out"
    draw(Figure(molecules=[Item(smiles="C[C@H](F)Cl"), Item(smiles="CC")]), d, engine="portable")
    doc = (d / "figure.cdxml").read_bytes()
    evidence = dict(
        position=1, source="independent example 1", smiles="C[C@@H](F)Cl", formula="C2H4ClF"
    )
    refs = References(source_cdxml_sha256=hashlib.sha256(doc).hexdigest(), evidence=[evidence])
    result = crosscheck(d, refs)
    assert result["stereo_graph_positions_checked"] == 1
    assert result["discrepant_positions"] == [1] and result["unchecked_positions"] == [2]
    row = result["comparisons"][0]
    assert row["formula_match"] and row["structure_check"]["counts"]["tetrahedral_inverted"] == 1
    assert (d / "figure.cdxml").read_bytes() == doc
    bad = refs.model_copy(update={"source_cdxml_sha256": "0" * 64})
    with pytest.raises(Mismatch):
        crosscheck(d, bad)
