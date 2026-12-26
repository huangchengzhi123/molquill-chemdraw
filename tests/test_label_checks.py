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
                Vector(kind="rule", start=[24, 20], end=[24, 66], line_width=2.1),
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
        ("arrow[@ArrowheadHead='None']", "Head3D", "10 20 0"),
        ("arrow[@ArrowheadHead='None']", "LineWidth", "0.51"),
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


def test_barred_shaft_requires_a_pair_and_has_no_reaction_roles():
    from molquill.ink import PathMark
    from molquill.inktext import barred_arrows, non_step_graphics

    slashes = []
    for i, x in enumerate([40, 42.4]):
        pts = np.array([[x, 25], [x + 0.45, 25.25], [x - 4.55, 33.91], [x - 5, 33.66]])
        slashes.append(PathMark(22 + i, pts, "#000000", False, 0))
    dims = np.array([100.0, 100.0])
    line = Vector(start=[0.15, 0.295], end=[0.55, 0.295], head_length=4.0, head_halfwidth=1.0)
    found = [(line, {7, 8})]
    assert barred_arrows(slashes[:1], dims, 10, found) == []
    assert barred_arrows(slashes, dims, 10, found) == [0]
    assert len(found) == 3
    trace = {"no_reaction_line_indices": [0]}
    shapes = non_step_graphics([v for v, _ in found], trace, 10)
    assert all(v.kind == "rule" for v in shapes)
    assert trace["graphical_arrow_indices"] == [0]
    with pytest.raises(ValueError, match="reaction assignment"):
        non_step_graphics([line.model_copy(update={"reactants": [0], "products": [1]})], trace, 10)


def test_dashed_arrow_needs_a_notched_head_and_periodic_shaft():
    from molquill.ink import PathMark
    from molquill.inktext import dashed_arrows

    head = PathMark(4, np.array([[50, 20], [46, 19], [46.5, 20], [46, 21.0]]), "#000000", True, 0)
    bars = []
    for i, x in enumerate([46.5, 41.5, 36.5]):
        bars.append(
            PathMark(
                i,
                np.array([[x, 20.2], [x - 2.5, 20.2], [x - 2.5, 19.8], [x, 19.8]]),
                "#000000",
                False,
                0,
            )
        )

    def inspect(marks):
        return list(dashed_arrows(marks, np.array([110.0, 90.0]), 10))

    assert not inspect(bars)
    assert not inspect([head, bars[0]])
    assert not inspect([head, bars[0], bars[2]])
    found = inspect([head, *bars])
    assert [v.kind for v, _ in found] == ["forward", "rule", "rule"]
    assert found[0][1] == {0, 4}


def test_generic_marks_are_not_counted_as_specific_compound_stereocentres():
    from molquill.stereosites import ledger
    from molquill.stereoview import render

    graphic = dict(
        symbolic_smiles="*NC[C@H](F)C",
        trace={"vertices": [{"xy": [1.0, 2.0]}, {"xy": [3.0, 4.0]}]},
        local_parity={"wedges": [{"vertex": 1, "checks": [{"mark": "wedge", "target": 0}]}]},
    )
    report = ledger(
        [],
        dict(method="outlined-pdf", bond_pt=11, annotation_only=[graphic]),
        dict(dpi=720, sha256="0" * 64),
        {"candidate_to_reference": dict(xy=[2.0, 6.0], scale=2)},
        "native",
    )
    assert report["counts"] == {"generic_diagrams": 1, "generic_marked_sites": 1}
    assert report["structures"] == []
    mark = report["generic_diagrams"][0]["sites"][0]
    assert mark["type"] == "generic" and "cip" not in mark
    assert mark["figure_px"] == [164.0, 217.0]
    assert b'option value="generic"' in render(report)


def test_threshold_spill_is_rejected_only_on_its_matching_pale_background():
    from molquill.pixels import Part
    from molquill.rasterink import background_spill

    blob = Part(1, np.array([12.0, 12.0]), np.array([8.0, 5.0]), 40, np.ones((5, 8), dtype=bool))
    image = np.full((40, 40, 3), 255, dtype="uint8")
    image[12:17, 12:20] = [125, 254, 254]
    assert not background_spill(image, blob, 42)
    image[:] = [136, 254, 255]
    image[12:17, 12:20] = [125, 254, 254]
    assert background_spill(image, blob, 42)
    image[14, 15] = [70, 150, 165]
    assert not background_spill(image, blob, 42)


@pytest.mark.parametrize("red,expected", [(True, "#FF0000"), (False, "#000000")])
def test_only_an_independent_bright_wedge_supports_faint_hatch_colour(red, expected):
    from molquill.rasterink import tint

    image = np.full((96, 96, 3), 255, dtype="uint8")
    image[13:27, 20:80] = [255, 0, 0] if red else [0, 0, 0]
    image[53:67, 20:80] = [158, 82, 96]
    image[73:87, 20:80] = [53, 94, 98]
    nodes = [SimpleNamespace(xy=np.array([x, y]), glyph=None) for y in (1, 3, 4) for x in (1, 4)]
    links = [
        (2 * i, 2 * i + 1, SimpleNamespace(kind=t)) for i, t in enumerate(["wedge", "hash", "hash"])
    ]
    tint(SimpleNamespace(nodes=nodes, links=links), image, {}, 20)
    assert links[1][2].color == expected
    assert links[2][2].color == "#000000"


def _numbered_oxygen_example():
    def cap(path, text, y):
        width = 3 if path in (10, 20) else 21
        return (
            Caption(text=text, at=[0.5, (y + 3.6) / 100]),
            {"origin": path, "x0": 50 - width, "x1": 50 + width, "worst_error": 0.04},
        )

    read = [
        cap(10, "*{8a}", 40),
        cap(11, "(R = Me: 80%)", 52),
        cap(20, "*{8b}", 64),
        cap(21, "(R ~{=} H: 64.5%)", 76),
    ]
    equals = [SimpleNamespace(idx=i, mid=np.array([40.0, y])) for i, y in [(14, 51), (24, 75)]]
    return read, equals


def test_separate_number_and_yield_rows_stay_bound_to_both_captions():
    from molquill.legends import _paired_rows, highlight_table

    read, pairs = _numbered_oxygen_example()
    read.reverse()
    table = _paired_rows(read, pairs, 10, 15, np.array([100.0, 100.0]))
    assert [(r["compound"], r["group"]) for r in table] == [("8a", "Me"), ("8b", "H")]
    trace = {"variant_tables": [{"kind": "single_R", "compound": "8b", "rows": table}]}
    highlight_table(read, trace)
    assert [c.color for c, _ in read] == ["#006B63"] * 2 + ["#87909D"] * 2
    read[1] = (read[1][0].model_copy(update={"text": "9c"}), read[1][1])
    with pytest.raises(ValueError, match="compound number"):
        highlight_table(read, trace)


@pytest.mark.parametrize(
    "case",
    [
        "missing_equals",
        "repeated",
        "misaligned",
        "extra_number",
        "bad_yield",
        "bad_group",
        "low_quality",
        "malformed",
    ],
)
def test_do_not_expand_ambiguous_separate_oxygen_rows(case):
    from molquill.legends import _paired_rows

    read, pairs = _numbered_oxygen_example()
    if case == "missing_equals":
        pairs.pop()
    elif case == "repeated":
        read[2] = (read[0][0].model_copy(update={"at": read[2][0].at}), read[2][1])
    elif case == "misaligned":
        read[0][1]["x0"] -= 8
    elif case == "extra_number":
        read.append((read[2][0], {**read[2][1], "origin": 36}))
    elif case == "bad_yield":
        read[3] = (read[3][0].model_copy(update={"text": "(R = H: 120%)"}), read[3][1])
    elif case == "bad_group":
        read[3] = (read[3][0].model_copy(update={"text": "(R = Bn: 54%)"}), read[3][1])
    elif case == "low_quality":
        read[3][1]["worst_error"] = 0.29
    elif case == "malformed":
        read[2] = (read[2][0].model_copy(update={"text": "*{8b"}), read[2][1])
    assert not _paired_rows(read, pairs, 10, 15, np.array([100.0, 100.0]))
