"""Observable graph, stereochemistry, format and geometry invariants."""

from collections import Counter
from xml.etree import ElementTree as ET

import numpy as np
import pytest
from molquill.cdxml import molecular_graph
from molquill.chemistry import canonical, catalogue, lookup, peptide, resolve
from molquill.pipeline import plan
from molquill.readers import reaction
from molquill.schema import Figure, Item, Step
from molquill.typeset import formula_runs
from molquill.verify import Mismatch, decode, inspect_xml
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula


@pytest.mark.parametrize("row", catalogue(), ids=lambda r: str(r["cid"]))
def test_catalogue_identity_and_cdxml(row):
    for alias in row["names"]:
        assert lookup(alias)["cid"] == row["cid"]
    _, page, doc, info = plan(Figure(molecules=[Item(name=f"cid:{row['cid']}")], show_formula=True))
    [m] = decode(doc)
    assert Chem.MolToInchiKey(m) == row["inchikey"]
    assert CalcMolFormula(m) == row["formula"]
    assert info["checks"]["cdxml"]["structures"] == len(page.graphs) == 1


@pytest.mark.parametrize(
    "s",
    [
        "C[C@H](O)C(=O)O",
        "C[C@@H](O)C(=O)O",
        "CC(O)C(=O)O",
        "FC=CF",
        "F/C=C/F",
        r"F/C=C\F",
        "N#CC#N",
        "C1C2CC3CC1CC(C2)C3",
        "c1cc[nH]c1",
        "[2H]O[2H]",
        "[13CH3]C(=O)O",
        "[15NH4+]",
        "CC(=O)[O-].[Na+]",
        "[Ca+2].[Cl-].[Cl-]",
        "[Cu+2].[O-]S(=O)(=O)[O-].O.O.O.O.O",
        "[NH3+][C@@H](C)C([O-])=O",
        "[Fe+3]",
        "[O-]S(=O)(=O)[O-]",
        "O",
        "[Cl-]",
        "[Na+]",
        "[SiH4]",
        "F[C@](Cl)(Br)I",
        "ClC1=CC=CC=C1",
        "[C@H]1(C)CC[C@@H](O)CC1",
    ],
)
def test_diverse_graphs(s):
    _, _, doc, _ = plan(Figure(molecules=[Item(smiles=s)], show_formula=True))
    assert canonical(decode(doc)[0]) == canonical(Chem.MolFromSmiles(s))


@pytest.mark.parametrize(
    "seq", ["KDEIGP", "GAPY", "GSGSGS", "AWGPGF", "PFEGLFPEIK", "PP", "GFPAGL"]
)
def test_head_to_tail(seq):
    linear = peptide(seq, False)
    ring = peptide(seq, True)
    assert ring.GetNumAtoms() == linear.GetNumAtoms() - 1
    assert ring.GetNumBonds() == linear.GetNumBonds()
    assert Chem.AddHs(ring).GetNumAtoms() == Chem.AddHs(linear).GetNumAtoms() - 3
    ids = {
        (
            a.GetPDBResidueInfo().GetResidueNumber(),
            a.GetPDBResidueInfo().GetName().strip(),
        ): a.GetIdx()
        for a in ring.GetAtoms()
    }
    assert ring.GetBondBetweenAtoms(ids[1, "N"], ids[len(seq), "C"]) is not None
    assert (len(seq), "OXT") not in ids
    _, _, doc, _ = plan(Figure(molecules=[Item(sequence=seq, cyclic=True)]))
    assert canonical(decode(doc)[0]) == canonical(ring)


def test_independent_peptide():
    ring = peptide("GFPAGL", True)
    assert CalcMolFormula(ring) == "C27H38N6O6"
    assert Counter(tag for _, tag in Chem.FindMolChiralCenters(ring)) == {"S": 4}
    assert len(ring.GetSubstructMatches(Chem.MolFromSmarts("C(=O)N"))) == 6
    assert 18 in [len(x) for x in Chem.GetSymmSSSR(ring)]


def test_inchi():
    inp = Item(inchi="InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3")
    assert resolve(inp).expected == "CCO"


def test_undefined_stereo_preserved():
    e, _, doc, _ = plan(Figure(molecules=[Item(smiles="FC=CF"), Item(name="ibuprofen")]))
    assert all(i.warnings for i in e)
    assert b'Display="Wavy"' in doc
    assert "@" not in canonical(decode(doc)[1])


@pytest.mark.parametrize(
    "s", ["C1CC", "CC apple", "[CH3:1]O", "*C", "[CH3]", "C" * 241, "C |$foo$|", "[Co+2]<-N"]
)
def test_unsupported_rejected(s):
    with pytest.raises(ValueError):
        plan(Figure(molecules=[Item(smiles=s)]))


@pytest.mark.parametrize("s", ["Gf", "K-B", "BMX", "X", "P", "W" * 33])
def test_sequence_scope(s):
    with pytest.raises(ValueError):
        resolve(Item(sequence=s, cyclic=True))


@pytest.mark.parametrize(
    "s", ["Fe3+", "Xx2", "CuSO4·", "(CH3", "([)]", "C2H0", "2", "NH4^0+", "()"]
)
def test_formula_errors(s):
    with pytest.raises(ValueError):
        formula_runs(s)


def test_formula_typography_and_no_graph_inference():
    _, _, doc, report = plan(
        Figure(
            molecules=[
                Item(formula=s)
                for s in ["C2H6O", "CuSO4·5H2O", "[Fe(CN)6]^3-", "^13CH4", "NH4+", "Fe^3+"]
            ]
        )
    )
    assert not decode(doc)
    assert report["checks"]["cdxml"]["isomeric_smiles_match"] is None
    faces = [(s.text, s.get("face")) for s in ET.fromstring(doc).iter("s")]
    assert ("3−", "64") in faces and ("13", "64") in faces and ("3+", "64") in faces
    assert ("·5H", "0") in faces and ("6", "32") in faces


def test_aligned_coordinates_and_bond_pattern():
    spec = Figure(
        molecules=[Item(name=n) for n in ["L-Phenylalanine", "L-Tyrosine", "L-DOPA"]],
        align="N[C@@H](Cc1ccccc1)C(=O)O",
        highlight_changes=True,
    )
    entries, _, doc, _ = plan(spec)
    core = Chem.MolFromSmiles(spec.align)
    pts = []
    orders = []
    for m, e in zip(decode(doc), entries, strict=True):
        match = m.GetSubstructMatch(core, useChirality=True)
        xy = m.GetConformer().GetPositions()[list(match), :2]
        pts.append(xy - xy.mean(axis=0))
        graph, _ = molecular_graph(e.mol)
        ix = e.mol.GetSubstructMatch(core, useChirality=True)
        orders.append(
            [
                graph.GetBondBetweenAtoms(
                    ix[b.GetBeginAtomIdx()], ix[b.GetEndAtomIdx()]
                ).GetBondTypeAsDouble()
                for b in core.GetBonds()
            ]
        )
    assert all(np.allclose(x, pts[0], atol=0.0002) for x in pts[1:])
    assert orders[0] == orders[1] == orders[2]
    assert [len(e.marks) for e in entries] == [0, 1, 2]


def test_balance_flags_isotope_and_charge():
    step = reaction("CC(=O)O.CCO>>CCOC(C)=O.O")
    step.complete = True
    assert plan(Figure(steps=[step]))[-1]["balance"][0]["balanced"]
    step = reaction("[13CH3]CO>>CCO")
    report = plan(Figure(steps=[step]))[-1]
    assert report["balance"][0]["products_minus_reactants"] == {"13C": -1, "C": 1}
    assert not plan(Figure(steps=[reaction("[Na+]>>[K+]")]))[-1]["balance"][0]["balanced"]
    step.complete = True
    with pytest.raises(ValueError, match="balance"):
        plan(Figure(steps=[step]))
    with pytest.raises(ValueError, match="balance"):
        plan(
            Figure(
                steps=[
                    Step(
                        reactants=[Item(formula="H2O")], products=[Item(smiles="O")], complete=True
                    )
                ]
            )
        )


def test_fault_injection():
    e, page, doc, _ = plan(
        Figure(molecules=[Item(smiles="C[C@H](O)C(=O)O", label="A")], show_formula=True)
    )
    root = ET.fromstring(doc)
    bond = root.find(".//b[@Display]")
    assert bond is not None
    bond.set(
        "Display", "WedgeBegin" if bond.get("Display") == "WedgedHashBegin" else "WedgedHashBegin"
    )
    with pytest.raises(Mismatch, match="identity"):
        inspect_xml(ET.tostring(root), e, page)
    with pytest.raises(Mismatch, match="text"):
        inspect_xml(doc.replace(b'face="32"', b'face="0"'), e, page)
    with pytest.raises(Mismatch, match="relative"):
        inspect_xml(doc.replace(b"<n ", b'<n EnhancedStereoType="And" ', 1), e, page)
    with pytest.raises(Mismatch):
        inspect_xml(doc.replace(b'Element="8"', b'Element="16"'), e, page)


def test_reaction_role_swap_rejected():
    e, page, doc, _ = plan(Figure(steps=[reaction("CCO.CC(=O)O>>CCOC(C)=O.O")]))
    bad = (
        doc.replace(b"StepReactants", b"StepTEMP")
        .replace(b"StepProducts", b"StepReactants")
        .replace(b"StepTEMP", b"StepProducts")
    )
    with pytest.raises(Mismatch):
        inspect_xml(bad, e, page, original=doc)
