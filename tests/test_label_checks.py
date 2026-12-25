"""Regression tests for labels, graphical mechanisms and shared native steps."""

from copy import deepcopy
from types import SimpleNamespace
from xml.etree import ElementTree as ET

import numpy as np
import pytest
from molquill.chemistry import canonical
from molquill.pipeline import plan
from molquill.schema import BondInk, Canvas, Caption, Figure, Item, Pose, Vector
from molquill.vectors import _dangling_text, _no_reaction
from molquill.verify import Mismatch, decode, inspect_xml
from rdkit import Chem
from rdkit.Chem import rdDepictor


@pytest.mark.parametrize(
    "name,sm", [("OBz", "CCOC(=O)c1ccccc1"), ("Bz", "CCC(=O)c1ccccc1"), ("OBn", "CCOCc1ccccc1")]
)
def test_contracted_ester_is_a_graph(name, sm):
    spec = Figure(molecules=[Item(smiles=sm, abbreviate=[name])])
    _, _, doc, _ = plan(spec)
    assert ET.fromstring(doc).find(".//n/fragment") is not None
    assert canonical(decode(doc)[0]) == canonical(Chem.MolFromSmiles(sm))


def test_terminal_letter_is_not_a_free_caption():
    rec = [
        {
            "trace": {
                "vertices": [
                    {"xy": [0, 0], "degree": 3, "label": "C"},
                    {"xy": [0, 0.6], "degree": 1, "label": "C"},
                ],
                "bonds": [{"from": 0, "to": 1}],
            }
        }
    ]

    def letters(dx=0, dy=0):
        return [
            [
                SimpleNamespace(
                    pos=np.array([dx + j * 4, 9.7 + dy]),
                    char=c,
                    mark=SimpleNamespace(idx=34 + j, ext=[3.5, 4.5]),
                )
                for j, c in enumerate("OQz")
            ]
        ]

    hits = _dangling_text(letters(), 6.6, 10, rec)
    assert [q["text"] for q in hits] == ["OQz"] and hits[0]["vertex"] == 1
    assert not _dangling_text(letters(0, 10), 6.6, 10, rec)
    rec[0]["trace"]["vertices"][1]["degree"] = 2
    assert not _dangling_text(letters(), 6.6, 10, rec)


def test_crossed_arrow_requires_both_evidence_items():
    caps = [
        Caption(text="X", at=[0.2, 0.40], size=6),
        Caption(text="No Reaction", at=[0.2, 0.69], size=6),
    ]
    lines = [Vector(start=[0.2, 0.2], end=[0.2, 0.6]), Vector(start=[0.4, 0.2], end=[0.4, 0.6])]
    dims = np.array([130, 110])
    assert _no_reaction(caps, lines, dims, 12) == [0]
    for one in caps:
        assert not _no_reaction([one], lines, dims, 12)


def mechanism():
    return Figure(
        molecules=[Item(smiles="CC")],
        canvas=Canvas(
            width=170,
            height=114,
            bond=15,
            poses=[Pose(points=[[35, 45], [50, 45]])],
            lines=[
                Vector(kind="curved_arrow", start=[58, 40], end=[83, 37], sweep=-95),
                Vector(kind="rule", start=[24, 20], end=[24, 66]),
                Vector(start=[70, 74], end=[106, 74]),
            ],
        ),
    )


def test_nonmolecular_annotations_and_tampering():
    entries, page, doc, stats = plan(mechanism())
    info = stats["checks"]["cdxml"]
    assert info["display_marks"] == {"rules": 1, "curved_arrows": 1}
    assert info["reaction_arrows"] == 1
    for name, key, value in [
        ("graphic", "BoundingBox", "10 20 30 40"),
        ("arrow", "ArrowheadTail", "Full"),
    ]:
        tree = ET.fromstring(doc)
        tree.find("./page/" + name).set(key, value)
        with pytest.raises(Mismatch):
            inspect_xml(ET.tostring(tree), entries, page)
    with pytest.raises(ValueError):
        Vector(kind="curved_arrow", start=[4, 9], end=[8, 9], sweep=90, reactants=[0], products=[1])


def test_shared_inferred_steps_require_distinct_schemes_and_identical_attributes():
    entries, page, doc, _ = plan(mechanism())
    root = ET.fromstring(doc)
    canvas = root.find("page")
    arr = canvas.findall("arrow")[-1].get("id")
    f = canvas.find("fragment").get("id")
    scheme = ET.SubElement(canvas, "scheme", id="8192")
    step = ET.SubElement(scheme, "step", id="8193", ReactionStepReactants=f, ReactionStepArrows=arr)
    step2 = deepcopy(step)
    step2.set("id", "8195")
    scheme.append(step2)
    with pytest.raises(Mismatch):
        inspect_xml(ET.tostring(root), entries, page, original=doc)
    scheme.remove(step2)
    ET.SubElement(canvas, "scheme", id="8194").append(step2)
    native = inspect_xml(ET.tostring(root), entries, page, original=doc)
    assert native["unassigned_arrows_with_inferred_roles"][0]["identical_inferred_schemes"] == [
        0,
        1,
    ]
    assert native["declared_steps_verified"] == 0
    step2.set("ReactionStepProducts", f)
    with pytest.raises(Mismatch):
        inspect_xml(ET.tostring(root), entries, page, original=doc)


def test_wavy_imine_never_overwrites_assigned_geometry():
    mol = Chem.MolFromSmiles("CC=Nc1ccccc1")
    rdDepictor.Compute2DCoords(mol)
    pts = (mol.GetConformer().GetPositions()[:, :2] * 10 + 65).tolist()
    fig = Figure(
        molecules=[Item(smiles="CC=Nc1ccccc1")],
        canvas=Canvas(
            width=160,
            height=135,
            bond=15,
            poses=[Pose(points=pts, bond_ink=[BondInk(atoms=[2, 3], wavy=True)])],
        ),
    )
    _, _, doc, _ = plan(fig)
    assert canonical(decode(doc)[0]) == canonical(mol)
    assert len(ET.fromstring(doc).findall(".//b[@Display='Wavy']")) == 1
    fig.molecules[0].smiles = "C/C=N/c1ccccc1"
    with pytest.raises(ValueError, match="cannot mask known stereo"):
        plan(fig)
