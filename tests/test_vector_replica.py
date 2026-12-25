"""Self-contained reconstruction tests. No paper figures or external data required."""

import hashlib
import json
import os
from xml.etree import ElementTree as ET

import numpy as np
import pytest
from molquill.capture import scan
from molquill.chemistry import canonical
from molquill.ink import PathMark, Stroke
from molquill.inkgraph import Node, Sketch, _complete_tetrahedra, _paired_stems, decode_sketch
from molquill.notation import _bracket, _check_groups
from molquill.pipeline import check_folder, draw, plan
from molquill.repeats import expand
from molquill.replica import Blueprint, Region, _choose, replicate
from molquill.schema import Canvas, Figure, Item, Pose, Vector
from molquill.verify import Mismatch, inspect_xml
from PIL import Image, ImageDraw
from rdkit import Chem
from rdkit.Chem import rdDepictor


def auto():
    return Blueprint(method="vector", detect_regions=True, molecules=[Region()])


def synthetic_pdf(tmp_path, extra=""):
    canvas = pytest.importorskip("reportlab.pdfgen.canvas")
    pytest.importorskip("pdfplumber")
    pytest.importorskip("pypdfium2")
    pytest.importorskip("cv2")
    path = tmp_path / "chains.pdf"
    pdf = canvas.Canvas(str(path), pagesize=(196, 76))
    pdf.setLineWidth(0.62)
    for x in (14, 114):
        for i in range(4):
            pdf.line(x + 14 * i, 44 + 8 * (i % 2), x + 14 * (i + 1), 44 + 8 * ((i + 1) % 2))
    if extra == "text":
        pdf.drawString(42, 13, "Cl")
    if extra == "image":
        pdf.drawInlineImage(Image.new("RGB", (22, 14), "red"), 20, 13)
    pdf.save()
    return path


def test_vector_pdf_reconstructs_two_disjoint_chains(tmp_path):
    pdf = synthetic_pdf(tmp_path)
    dest = tmp_path / "replica"
    result = replicate(pdf, dest, auto(), dpi=480, engine="portable", resolution=900)
    assert result["ok"] and result["status"] == "review-required"
    doc = ET.parse(dest / "figure.cdxml")
    assert len(doc.findall(".//fragment")) == 2
    assert len(doc.findall(".//b")) == 8 and not doc.findall(".//embeddedobject")
    evidence = json.loads((dest / "recognition.json").read_bytes())
    assert evidence["vector_trace"]["automatic_regions"] == 2
    assert [r["selected"] for r in evidence["molecules"]] == ["CCCCC"] * 2
    assert check_folder(dest)["ok"]


@pytest.mark.parametrize("kind,pattern", [("text", "live PDF text"), ("image", "embedded image")])
def test_mixed_pdf_stops_instead_of_losing_atoms(tmp_path, kind, pattern):
    pdf = synthetic_pdf(tmp_path, kind)
    with pytest.raises(ValueError, match=pattern):
        replicate(pdf, tmp_path / "out", auto(), dpi=480, engine="portable")
    assert not (tmp_path / "out" / "figure.cdxml").exists()


def test_mismatch_has_review_bundle_without_silent_fallback(tmp_path, monkeypatch):
    def failed(*args, **kwargs):
        raise Mismatch("Reopened CDX molecular identity or order differs at structure 2.")

    pdf = synthetic_pdf(tmp_path)
    from molquill import replica

    monkeypatch.setattr(replica, "draw", failed)
    dest = tmp_path / "review"
    result = replicate(pdf, dest, auto(), engine="native")
    assert not result["ok"] and not result["editable_created"]
    data = json.loads((dest / "recognition.json").read_bytes())
    assert data["molecules"][1]["issue"] == data["readback_failure"]
    assert (dest / "review.html").is_file() and not (dest / "figure.cdx").exists()


def test_vector_path_edits_need_a_verified_crop():
    with pytest.raises(ValueError, match="pinned"):
        Blueprint(method="vector", molecules=[Region(vector_labels={"7": "OH"})])
    with pytest.raises(ValueError, match="Automatic"):
        Blueprint(method="vector", detect_regions=True, molecules=[Region(name="aspirin")])
    with pytest.raises(ValueError, match="32"):
        Blueprint(method="vector", molecules=[Region()] * 33)
    assert len(Blueprint(method="vector", molecules=[Region()] * 18).molecules) == 18
    with pytest.raises(ValueError, match="verified identity"):
        Region(complete_stereo=True)


def test_single_vote_is_rejected_when_three_resamplings_fail():
    _, r = _choose(Region(), [{"smiles": "CC"}, {}, {}, {}], None, None)
    assert "Only one" in r["issue"] and "selected" not in r


def test_paired_stroke_is_carbonyl_evidence():
    lines = {
        i: Stroke((i,), np.array([x, 1.0]), np.array([x, 1.0 + length]), "#000000", 0.044, 0.044)
        for i, (x, length) in enumerate([(0, 0.60), (0.18, 0.60), (2, 0.60)])
    }
    found = _paired_stems(lines, 0.044)
    assert {0, 1}.issubset(found) and 2 not in found


def molecule(s):
    m = Chem.MolFromSmiles(s)
    rdDepictor.Compute2DCoords(m)
    return m


def test_fill_only_missing_stereo():
    before = molecule("FC(Cl)CBr")
    after = molecule("F[C@H](Cl)CBr")
    mol, changed = _complete_tetrahedra(before, after)
    assert canonical(mol) == canonical(after) and changed == [1]
    assert "@" not in canonical(before)


@pytest.mark.parametrize(
    "a,b,pattern",
    [
        ("F[C@@H](Cl)CBr", "F[C@H](Cl)CBr", "conflicts"),
        ("FC(Cl)CBr", "FC(Cl)CI", "connectivity"),
        ("F/C=C/Br", "F/C=C\\Br", "alkene geometry"),
        ("FC(Cl)C(Cl)F", "F[C@H](Cl)[C@H](Cl)F", "Ambiguous"),
        ("CCC", "CCC", "No missing"),
    ],
)
def test_never_change_the_supplied_graph_or_assigned_stereo(a, b, pattern):
    with pytest.raises(ValueError, match=pattern):
        _complete_tetrahedra(molecule(a), molecule(b))


def chain():
    nodes = [Node(np.array([0.85 * i, 1.0 + 0.5 * (i % 2)])) for i in range(5)]
    links = []
    for i in range(4):
        e = Stroke((i,), nodes[i].xy, nodes[i + 1].xy, "#000000", 0.04, 0.04)
        links.append((i, i + 1, e))
        nodes[i].edges.append((i + 1, e))
        nodes[i + 1].edges.append((i, e))
    return Sketch(nodes, links, [], [], [], 0.04)


def pair(n):
    left = PathMark(30, np.array([[0.58, 0.5], [0.58, 2.0]]), "#000000", True, 0.04)
    right = PathMark(31, np.array([[1.98, 2.0], [1.98, 0.5]]), "#000000", True, 0.04)
    return [(left, right, [(32, n)] if n else [])]


@pytest.mark.parametrize("k", [2, 3, 4])
def test_expansion_uses_the_bracket_intersections(k):
    sketch = chain()
    rec = {}
    assert expand(sketch, pair(str(k)), rec) == {30, 31, 32}
    mol = decode_sketch(sketch)[0]
    assert canonical(mol) == "C" * (5 + 2 * (k - 1))
    assert rec["expanded_repeat"]["original_vertices"] == [1, 2]


@pytest.mark.parametrize("k", ["", "n", "7", "0"])
def test_no_guessed_repeat_length(k):
    with pytest.raises(ValueError, match="count"):
        expand(chain(), pair(k), {})


def test_no_stereo_or_heteroatom_expansion():
    sk = chain()
    sk.nodes[1].label = "O"
    with pytest.raises(ValueError, match="hydrocarbon"):
        expand(sk, pair("2"), {})
    sk = chain()
    sk.links[1][2].kind = "hash"
    with pytest.raises(ValueError, match="stereobond"):
        expand(sk, pair("2"), {})


def notation():
    sk = chain()
    points = [(n.xy * 16 + 15).tolist() for n in sk.nodes]
    spec = Figure(
        molecules=[Item(smiles="CCCCC")],
        canvas=Canvas(width=108, height=80, poses=[Pose(points=points)], bond=16),
    )
    entries, page, doc, _ = plan(spec)
    rec = {}
    expand(sk, pair("2"), rec)
    specs = {
        0: dict(
            points=points,
            brackets=[(24.28, 23, 47), (46.68, 23, 47)],
            repeat=rec["expanded_repeat"],
            expanded=[(n.xy * 16 + 15).tolist() for n in sk.nodes],
        )
    }
    return entries, page, _bracket(doc, specs, 0.61), specs


@pytest.mark.parametrize("fault", ["count", "position", "bond", "member", "connectivity"])
def test_reexpand_saved_group_and_check_every_membership(fault):
    _, _, data, specs = notation()
    assert _check_groups(data, specs, ["CCCCCCC"]) == 1
    root = ET.fromstring(data)
    if fault == "count":
        root.find(".//bracketedgroup").set("RepeatCount", "3")
    if fault == "position":
        root.find(".//graphic").set("BoundingBox", "2 2 2 2")
    if fault == "member":
        root.find(".//bracketedgroup").set("BracketedObjectIDs", "201 203")
    if fault == "bond":
        root.find(".//crossingbond").set("InnerAtomID", "999")
    if fault == "connectivity":
        root.find(".//n").set("Element", "8")
    with pytest.raises(Mismatch):
        _check_groups(ET.tostring(root), specs, ["CCCCCCC"])


def correlation():
    return Figure(
        molecules=[Item(smiles="CCC")],
        canvas=Canvas(
            width=130,
            height=104,
            poses=[Pose(points=[[40, 60], [52.5, 52.5], [65, 60]])],
            lines=[
                Vector(kind="correlation", start=[40, 43], end=[66, 43], sweep=-180, head_length=4),
                Vector(kind="arc", start=[26, 32], end=[26, 74], sweep=54),
            ],
        ),
    )


def test_correlations_are_not_reactions():
    entries, page, data, r = plan(correlation())
    assert r["checks"]["cdxml"]["reaction_arrows"] == 0
    assert r["checks"]["cdxml"]["display_marks"] == {"arcs": 1, "correlations": 1}
    root = ET.fromstring(data)
    root.find(".//arrow").set("AngularSize", "180")
    with pytest.raises(Mismatch, match="curved"):
        inspect_xml(ET.tostring(root), entries, page)
    with pytest.raises(ValueError, match="reaction"):
        Vector(kind="correlation", start=[2, 4], end=[6, 9], sweep=180, reactants=[0], products=[1])


def test_landmark_drawing_records_source_pixels_and_override(tmp_path):
    pytest.importorskip("cv2")
    path = tmp_path / "marks.png"
    im = Image.new("RGB", (440, 210), "white")
    pts = [(54, 118), (154, 61), (254, 118), (354, 61)]
    ImageDraw.Draw(im).line(pts, fill="black", width=5)
    im.save(path)
    dest = tmp_path / "scan"
    scan(path, dest)
    editor = (dest / "landmarks.html").read_text(encoding="utf8")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest in editor and 'src="reference.png"' in editor and "innerHTML" not in editor
    pin = {
        "source_sha256": digest,
        "source_page": 1,
        "source_box": [0, 0, 1, 1],
        "method": "landmarks",
    }
    marks = [dict(at=[x / im.width, y / im.height]) for x, y in pts]
    for j, links in enumerate([[], [dict(atoms=[1, 2], kind="double")]]):
        reg = Region(landmarks=marks, reviewed_links=links)
        cfg = Blueprint(**pin, molecules=[reg])
        out = tmp_path / str(j)
        assert replicate(path, out, cfg, engine="portable")["ok"]
        row = json.loads((out / "recognition.json").read_bytes())["molecules"][0]
        assert len(row["landmark_measurements"]) == 3
        if j:
            assert row["landmark_measurements"][1]["reviewed"]["kind"] == "double"
            assert "=" in row["selected"]
        else:
            assert row["selected"] == "CCCC"
    with pytest.raises(ValueError, match="distinct"):
        Blueprint(
            **pin,
            molecules=[Region(landmarks=marks, reviewed_links=[dict(atoms=[1, 1], kind="omit")])],
        )


@pytest.mark.native
@pytest.mark.skipif(
    os.environ.get("MOLQUILL_TEST_NATIVE") != "1", reason="Needs an idle licensed ChemDraw"
)
def test_native_curve_and_roundtrip_brackets(tmp_path):
    from molquill import native
    from molquill.verify import inspect_native

    r = draw(correlation(), tmp_path / "curve", "native")
    assert r["checks"]["native"]["display_marks"]["correlations"] == 1
    entries, page, xml, specs = notation()
    folder = tmp_path / "bracket"
    folder.mkdir()
    (folder / "figure.cdxml").write_bytes(xml)
    native.export(folder, True)
    with pytest.raises(Mismatch, match="Reopened expanded MOL"):
        inspect_native(folder, entries, page, xml, expanded_mol="CCCCCC")
    report = inspect_native(folder, entries, page, xml, expanded_mol="CCCCCCC")
    assert report["isomeric_smiles_match"] and report["expanded_mol_check"]
    assert _check_groups((folder / "reopened.cdxml").read_bytes(), specs, ["CCCCCCC"]) == 1


def test_identify_short_noe_legend_separately():
    from molquill.inktext import _correlations

    # Two 5 pt heads nearly consume a 10 pt arc. The residual curved
    # segments meet at the top and touch each notch.
    marks = [
        PathMark(
            i, np.array([[x, 24], [x - 1.2, 19], [x, 20.5], [x + 1.2, 19]]), "#000000", False, 0
        )
        for i, x in enumerate([20.0, 30.0])
    ]
    for i, x in enumerate([20.0, 30.0]):
        u = np.linspace(0, np.pi / 2, 12)
        marks.append(
            PathMark(
                i + 2,
                np.stack([25 + (x - 25) * np.cos(u), 20.5 - 0.5 * np.sin(u)], 1),
                "#000000",
                True,
                0,
            )
        )
    dims = np.array([70, 60])
    [(v, ids)] = list(_correlations(marks, dims, 10))
    assert v.kind == "correlation" and abs(v.sweep) == 180
    assert ids == {0, 1, 2, 3} and v.head_length < 5
    assert not list(_correlations(marks[:-1], dims, 10))


def test_space_protected_hub_without_moving_visible_oxygen():
    from molquill.inkgraph import PATTERNS, _separate_branches

    frag = Chem.MolFromSmiles("*" + PATTERNS["OTBDPS"])
    rdDepictor.Compute2DCoords(frag)
    xy = frag.GetConformer().GetPositions()[:, :2] / 1.5
    frozen = xy.copy()
    out = _separate_branches(frag, xy)
    np.testing.assert_array_equal(frozen, xy)
    np.testing.assert_array_equal(xy[:2], out[:2])
    mask = Chem.GetDistanceMatrix(frag) >= 2

    def nearest(p):
        return np.linalg.norm(p[:, None, :] - p[None, :, :], axis=2)[mask].min()

    assert nearest(out) >= nearest(xy) - 1e-6
    for bond in frag.GetBonds():
        if bond.IsInRing():
            i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            np.testing.assert_allclose(xy[i] - xy[j], out[i] - out[j], atol=1e-6)


def test_exchange_keeps_ez_duplicates_and_uncertainty(tmp_path):
    import io

    from molquill.exchange import exchange

    molecules = ["CC/C=C/C", "CC/C=C\\C", "C[C@H](N)CO", "CC/C=C/C", "CC(N)CO"]
    spec = Figure(molecules=[Item(smiles=s) for s in molecules])
    source, target = tmp_path / "input", tmp_path / "records"
    draw(spec, source, "portable")
    result = exchange(source, target)
    assert result["structures"] == 5
    info = json.loads((target / "inventory.json").read_bytes())
    sdf = (target / "structures.sdf").read_bytes()
    assert info["structures_sdf_sha256"] == hashlib.sha256(sdf).hexdigest()
    back = list(Chem.ForwardSDMolSupplier(io.BytesIO(sdf)))
    assert [canonical(v) for v in back] == [canonical(Chem.MolFromSmiles(s)) for s in molecules]
    assert back[-1].GetProp("UNSPECIFIED_COUNT") == "1"
    with pytest.raises(FileExistsError):
        exchange(source, target)
    with (source / "figure.cdxml").open("ab") as stream:
        stream.write(b" ")
    with pytest.raises(Mismatch):
        exchange(source, tmp_path / "tamper")
    assert not (tmp_path / "tamper").exists()


def test_exchange_fails_if_sdf_reverses_geometry(monkeypatch):
    from molquill.exchange import inventory

    with pytest.raises(ValueError, match="at least one"):
        inventory([])
    monkeypatch.setattr(
        Chem, "ForwardSDMolSupplier", lambda *a, **k: [Chem.MolFromSmiles("F/C=C\\Cl")]
    )
    with pytest.raises(Mismatch, match="Reopened explicit SDF"):
        inventory([Chem.MolFromSmiles("F/C=C/Cl")])


def test_link_evidence_to_drawing_and_unsilenced_conflicts(tmp_path):
    from molquill.cli import main
    from molquill.crosscheck import Evidence, References, crosscheck

    source = tmp_path / "input"
    draw(Figure(molecules=[Item(smiles="CCO"), Item(smiles="COC")]), source, "portable")
    doc = source / "figure.cdxml"
    sha = hashlib.sha256(doc.read_bytes()).hexdigest()
    key = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
    ref = References(
        source_cdxml_sha256=sha,
        evidence=[
            Evidence(position=1, source="example A", formula="C2H7O", ion="[M+H]+", inchikey=key),
            Evidence(position=1, source="example B", formula="C2H6ONa", ion="[M+Na]+"),
            Evidence(position=2, source="example C", formula="C2H5O", ion="[M-H]-"),
        ],
    )
    good = crosscheck(source, ref)
    assert good["ok"] and good["positions_checked"] == 2
    assert good["comparisons"][1]["predicted_formula"] == "C2H6NaO"
    ref.evidence.append(Evidence(position=2, source="example D", formula="C2H6O", inchikey=key))
    ref.evidence.append(Evidence(position=1, source="example E", formula="C2H6"))
    bad = crosscheck(source, ref)
    assert bad["discrepant_positions"] == [1, 2]
    assert bad["comparisons"][-2]["formula_match"] and not bad["comparisons"][-2]["inchikey_match"]
    evidence = tmp_path / "list.json"
    evidence.write_text(ref.model_dump_json(), encoding="utf-8")
    assert main(["crosscheck", str(source), "--against", str(evidence)]) == 3
    assert hashlib.sha256(doc.read_bytes()).hexdigest() == sha
    ref.source_cdxml_sha256 = "1" * 64
    with pytest.raises(Mismatch, match="another CDXML"):
        crosscheck(source, ref)


@pytest.mark.parametrize(
    "value", ["C0", "C(OH)2", "CuSO4.5H2O", "H2H", "C01", "Csx", "D2O", "H+", "13C"]
)
def test_ambiguous_reference_formula_is_rejected(value):
    from molquill.crosscheck import Evidence

    with pytest.raises(ValueError):
        Evidence(position=1, source="example", formula=value)


@pytest.mark.parametrize(
    "smiles,ion_formula,neutral",
    [
        ("CCO", "C2H10NO", "C2H6O"),
        ("CC(N)=O", "C2H9N2O", "C2H5NO"),
        ("CSCCO", "C3H12NOS", "C3H8OS"),
    ],
)
def test_ammonium_adduct_needs_one_extra_n_and_four_h(tmp_path, smiles, ion_formula, neutral):
    from molquill.crosscheck import Evidence, References, crosscheck

    source = tmp_path / "input"
    draw(Figure(molecules=[Item(smiles=smiles)]), source, "portable")
    sha = hashlib.sha256((source / "figure.cdxml").read_bytes()).hexdigest()
    refs = References(
        source_cdxml_sha256=sha,
        evidence=[
            Evidence(position=1, source="measured ion", formula=ion_formula, ion="[M+NH4]+"),
            Evidence(position=1, source="neutral formula", formula=neutral, ion="[M+NH4]+"),
        ],
    )
    rows = crosscheck(source, refs)["comparisons"]
    assert rows[0]["match"] and rows[0]["predicted_formula"] == ion_formula
    assert rows[0]["drawn_formula"] == neutral
    assert not rows[1]["match"]
