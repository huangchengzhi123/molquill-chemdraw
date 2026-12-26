"""Regression checks for position-preserving editing, external groups and wedges."""

import os
from pathlib import Path
from xml.etree import ElementTree as ET

import pytest
from molquill.abbreviations import PATTERNS
from molquill.chemistry import canonical
from molquill.pipeline import check_folder, draw, plan
from molquill.readers import read_spec
from molquill.schema import Canvas, Caption, Figure, Item, Pose, Vector
from molquill.verify import Mismatch, decode, inspect_xml
from rdkit import Chem
from rdkit.Chem import rdDepictor

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("label", list(PATTERNS))
def test_expandable_fragments(label):
    # Diazo groups attach to an aliphatic carbon via a double bond.
    pattern = PATTERNS[label]
    # The outer phenyl ring must not consume a label inside the pendant fragment.
    smile = f"FC({pattern})C" if pattern.startswith("=") else f"Fc%99ccc({pattern})cc%99"
    item = Item(smiles=smile, abbreviate=[label])
    entries, _, data, result = plan(Figure(molecules=[item]))
    assert result["checks"]["cdxml"]["isomeric_smiles_match"]
    assert canonical(decode(data)[0]) == entries[0].expected
    root = ET.fromstring(data)
    group = root.find("./page/fragment/n[@NodeType='Fragment']")
    shown = "".join(group.find("t").itertext())
    assert shown in ({"t-BuNH", "NHt-Bu"} if label == "NHt-Bu" else {label})
    assert group.find("fragment/n[@NodeType='ExternalConnectionPoint']") is not None
    assert group.findall("fragment/b")


@pytest.mark.parametrize("labels", [["NotReal"], ["COOH", "CO2H"], ["OAc", "Ac"], ["NHBoc"]])
def test_bad_abbreviations(labels):
    with pytest.raises(ValueError):
        plan(Figure(molecules=[Item(name="aspirin", abbreviate=labels)]))


def test_nested_roundtrip(tmp_path):
    item = Item(name="aspirin", abbreviate=["OAc", "COOH"])
    result = draw(Figure(molecules=[item]), tmp_path / "nested", "portable", 680)
    assert result["checks"]["cdxml"]["visible_positions_checked"] == 8
    spec = read_spec(tmp_path / "nested/figure.cdxml")
    assert (
        canonical(Chem.MolFromSmiles(spec.molecules[0].smiles))
        == plan(Figure(molecules=[item]))[0][0].expected
    )
    assert check_folder(tmp_path / "nested")["ok"]


def positioned(smiles, wedges=None, doubles=None):
    m = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(m)
    points = (m.GetConformer().GetPositions()[:, :2] * [10, -10] + 120).tolist()
    pose = Pose(points=points, wedge_bonds=wedges or [], aromatic_doubles=doubles or [])
    return Figure(
        molecules=[Item(smiles=smiles)], canvas=Canvas(width=240, height=240, bond=15, poses=[pose])
    )


@pytest.mark.parametrize(
    "smiles,wedges",
    [
        ("C[C@@H](O)C(=O)O", [[1, 0]]),
        ("C[C@H](O)C(=O)O", [[1, 0]]),
        ("C[C@@H](O)C(=O)O", [[1, 2]]),
        ("F/C=C/C[C@H](O)C", [[4, 3]]),
        ("O=C1O[C@H]([C@@H](O)CO)C(O)=C1O", [[3, 2], [4, 5]]),
        ("N[C@@H](Cc1ccc(O)c(O)c1)C(=O)O", [[1, 0]]),
    ],
)
def test_wedge_starts_at_specified_centre_even_if_atom_order_is_reversed(smiles, wedges):
    entries, _, data, _ = plan(positioned(smiles, wedges))
    assert canonical(decode(data)[0]) == entries[0].expected
    frag = ET.fromstring(data).find("page/fragment")
    ids = [a.get("id") for a in frag.findall("n")]
    for i, j in wedges:
        b = frag.find(f"b[@B='{ids[i]}'][@E='{ids[j]}']")
        assert b.get("Display") in {"WedgeBegin", "WedgedHashBegin"}


def test_legal_kekule_choice():
    benzene = positioned("c1ccccc1", doubles=[[1, 2], [3, 4], [5, 0]])
    _, _, doc, _ = plan(benzene)
    f = ET.fromstring(doc).find("page/fragment")
    ids = [a.get("id") for a in f.findall("n")]
    drawn = [{ids.index(b.get("B")), ids.index(b.get("E"))} for b in f.findall("b[@Order='2']")]
    assert drawn == [{1, 2}, {3, 4}, {5, 0}]
    with pytest.raises(ValueError, match="valence"):
        plan(positioned("c1ccccc1", doubles=[[1, 2], [3, 4]]))


@pytest.mark.parametrize("bad", [[[2, 0]], [[9, 1]], [[0, 1]], [[1, 0], [1, 2]]])
def test_impossible_wedge(bad):
    with pytest.raises(ValueError):
        plan(positioned("C[C@H](O)C(=O)O", wedges=bad))


def scheme():
    return Figure(
        molecules=[Item(smiles="CCO"), Item(smiles="COC")],
        style="journal",
        canvas=Canvas(
            width=315,
            height=200,
            bond=17,
            poses=[
                Pose(points=[[25, 55], [40, 46.5], [55, 55]]),
                Pose(points=[[243, 135], [258, 126.5], [273, 135]]),
            ],
            lines=[
                Vector(start=[92, 70], end=[201, 118], reactants=[0], products=[1]),
                Vector(start=[206, 53], end=[126, 53], kind="equilibrium"),
                Vector(start=[94, 95], end=[94, 133], kind="resonance"),
                Vector(start=[29, 163], end=[288, 163], kind="rule"),
            ],
            captions=[
                Caption(at=[42, 83], text="A", bold=True),
                Caption(at=[256, 154], text="B"),
                Caption(at=[156, 184], text="C2H6O", formula=True),
                Caption(at=[202, 32], text="k_{obs} · A^{®}", markup=True),
            ],
        ),
    )


def test_canvas_compares_roles_labels_and_diagonal_arrows(tmp_path):
    spec = scheme()
    entries, page, data, result = plan(spec)
    assert result["balance"][0]["balanced"] is True
    report = draw(spec, tmp_path / "portable", "portable", 1200)
    assert report["checks"]["cdxml"]["reaction_arrows"] == 3
    assert report["checks"]["cdxml"]["reaction_steps"] == 1
    assert read_spec(tmp_path / "portable/source.json") == spec
    for kind in ("move", "wrong-arrow", "flip", "wrong-side"):
        doc = ET.fromstring(data)
        step = doc.find("./page/scheme/step")
        if kind == "move":
            doc.find("./page/fragment/n").set("p", "26 55")
        elif kind == "wrong-arrow":
            step.set("ReactionStepArrows", doc.findall("./page/arrow")[1].get("id"))
        elif kind == "flip":
            a = doc.find("./page/arrow")
            p = a.get("Head3D")
            a.set("Head3D", a.get("Tail3D"))
            a.set("Tail3D", p)
        else:
            step.set("ReactionStepProducts", step.get("ReactionStepReactants"))
        with pytest.raises(Mismatch):
            inspect_xml(ET.tostring(doc), entries, page)


def test_bad_canvas_points_or_indices():
    for kind in ["count", "outside", "overlap", "reaction", "index", "repeated"]:
        spec = scheme()
        if kind == "count":
            spec.canvas.poses[0].points.pop()
        elif kind == "outside":
            spec.canvas.poses[0].points[0] = [0, 2]
        elif kind == "overlap":
            spec.canvas.poses[0].points[0] = spec.canvas.poses[0].points[1]
        elif kind == "reaction":
            spec.canvas.lines[0].products = [0]
        elif kind == "index":
            spec.canvas.lines[0].products = [7]
        else:
            spec.canvas.lines[0].reactants = [0, 0]
        with pytest.raises(ValueError):
            plan(spec)


@pytest.mark.native
@pytest.mark.skipif(
    os.environ.get("MOLQUILL_TEST_NATIVE") != "1", reason="Needs idle licensed ChemDraw"
)
@pytest.mark.parametrize("job", ["arrows", "abbreviations", "wedge"])
def test_native_canvas(tmp_path, job):
    spec = {
        "arrows": scheme(),
        "abbreviations": Figure(molecules=[Item(name="aspirin", abbreviate=["COOH", "OAc"])]),
        "wedge": positioned("C[C@@H](O)C(=O)O", [[1, 0]]),
    }[job]
    result = draw(spec, tmp_path / job, "native", 1150)
    assert result["checks"]["native"]["isomeric_smiles_match"]
    assert check_folder(tmp_path / job)["ok"]


@pytest.mark.parametrize("side,element", [("left", "O"), ("right", "O"), ("left", "S")])
def test_terminal_h_display_does_not_move_the_chemical_anchor(tmp_path, side, element):
    ink = {"atom": 1, "color": "#000000", "hydrogen_side": side}
    pose = Pose(points=[[103.0, 65.0], [118.0, 65.0]], atom_ink=[ink])
    spec = Figure(
        molecules=[Item(smiles="C" + element)],
        canvas=Canvas(width=240, height=140, bond=15, poses=[pose]),
    )
    _, _, data, _ = plan(spec)
    node = ET.fromstring(data).find(".//n[@LabelDisplay]")
    assert node is not None and node.get("LabelDisplay") == ("Right" if side == "left" else "Left")
    assert node.find("t/s").text == ("H" + element if side == "left" else element + "H")
    assert canonical(decode(data)[0]) == canonical(Chem.MolFromSmiles("C" + element))
    pose.atom_ink[0].atom = 0
    with pytest.raises(ValueError, match="neutral OH or SH"):
        plan(spec)


def test_site_disc_is_editable_and_distinct_from_a_chemical_label():
    art = Vector(kind="disc", start=[40.0, 46.5], end=[44.0, 46.5], color="#147ECE")
    spec = Figure(
        molecules=[Item(smiles="CCC")],
        canvas=Canvas(
            width=90,
            height=90,
            bond=16.0,
            poses=[Pose(points=[[25.0, 55.0], [40.0, 46.5], [55.0, 55.0]])],
            lines=[art],
        ),
    )
    entries, page, data, _ = plan(spec)
    assert inspect_xml(data, entries, page)["display_marks"]["site_highlights"] == 1
    doc = ET.fromstring(data)
    oval = doc.find("./page/graphic")
    assert oval.get("GraphicType") == "Oval"
    oval.set("color", "0")
    with pytest.raises(Mismatch, match="atom highlight"):
        inspect_xml(ET.tostring(doc), entries, page)
    with pytest.raises(ValueError, match="reaction arrow"):
        Vector(kind="disc", start=[1.0, 1.0], end=[2.0, 1.0], reactants=[0], products=[1])
