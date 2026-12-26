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


@pytest.mark.parametrize(
    "fault", ["count", "position", "bond", "member", "connectivity", "printed", "absent"]
)
def test_reexpand_saved_group_and_check_every_membership(fault):
    _, _, data, specs = notation()
    assert _check_groups(data, specs, ["CCCCCCC"]) == 1
    root = ET.fromstring(data)
    if fault == "count":
        root.find(".//bracketedgroup").set("RepeatCount", "3")
    if fault == "printed":
        root.find(".//graphic/objecttag/t/s").text = "7"
    if fault == "absent":
        tag = root.find(".//graphic/objecttag")
        tag.remove(tag.find("t"))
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


@pytest.mark.parametrize("angle", [0, 0.64, 1.57, 2.3])
@pytest.mark.parametrize("reverse", [False, True])
def test_long_hatched_bond_keeps_the_distal_bars_and_the_attached_ester(angle, reverse):
    from types import SimpleNamespace

    from molquill.ink import full_hatches, perp
    from molquill.vectors import _dangling_text

    axis = np.asarray([np.cos(angle), np.sin(angle)])
    start = np.array([2.0, 3.0])
    strokes = []
    for i in range(10):
        p = start + (0.2 + i * 0.17) * axis
        d = perp(axis) * (0.028 + 0.008 * i)
        strokes.append(PathMark(i, np.array([p - d, p + d]), "#101010", False, 0.06))
    if reverse:
        strokes.reverse()
    marks, used = full_hatches(strokes)
    assert used == set(range(10)) and len(marks) == 1 and marks[0].kind == "hash"
    assert np.allclose(marks[0].a, start) and np.allclose(marks[0].b, start + 1.76 * axis)
    # If a future parser loses two bars, the independent guard must
    # still find the ester. Reading the candidate twice cannot do this.
    p = start + 2.14 * axis
    token = [
        SimpleNamespace(
            char=c, pos=p + 0.37 * j * perp(axis), mark=SimpleNamespace(idx=20 + j, ext=[0.3, 0.52])
        )
        for j, c in enumerate("CO2Me")
    ]
    nodes = [dict(label="C", degree=4, xy=start), dict(label="C", degree=1, xy=start + 1.41 * axis)]
    row = {
        "trace": {
            "vertices": nodes,
            "bonds": [{"from": 0, "to": 1, "kind": "hash", "paths": list(range(8))}],
        }
    }
    hits = _dangling_text([token], 0.68, 1, [row])
    assert len(hits) == 1 and hits[0]["text"] == "CO2Me"
    nodes[1].update(label="CO2Me", xy=p)
    assert not _dangling_text([token], 0.68, 1, [row])


def test_parallel_and_tapered_strokes_are_not_repeated_ring_edges():
    from molquill.inkgraph import _overprinted

    def edge(i, a, b, y=0, kind="plain"):
        return Stroke((i,), np.array([a, y]), np.array([b, y]), "#000000", 0.05, 0.05, kind)

    source = [
        edge(1, 0, 1),
        edge(2, 0.87, 0.08),
        edge(3, 0.12, 0.91, 0.18),
        edge(4, 0.1, 0.9, 0, "wedge"),
    ]
    notes = []
    out = _overprinted(source, notes)
    assert [e.ids for e in out] == [(1, 2), (3,), (4,)] and len(notes) == 1


def test_an_acute_angle_exocyclic_double_bond_needs_two_connected_strokes():
    from molquill.ink import merge_orders
    from molquill.inkfeatures import centre_terminal_pairs

    def edge(i, x, y, w, z):
        return Stroke((i,), np.array([x, y]), np.array([w, z]), "#111111", 0.04, 0.04)

    outlines = [edge(0, 1.10, -0.09, -0.19, -0.09), edge(1, 1.10, 0.09, 0.0, 0.09)]
    anchor = [edge(2, 0, 0, -0.6, -0.8), edge(3, 0, 0, 0.88, 0.48)]
    raw = {e.ids[0]: e for e in outlines + anchor}
    for tails in (anchor[:1], anchor):
        source = merge_orders(outlines + tails)
        notes = []
        centre_terminal_pairs(source, [], raw, notes)
        assert (source[-1].double == "center") == bool(notes) == (len(tails) == 2)
        if notes:
            assert np.allclose(source[-1].a, [0, 0]) and np.allclose(source[-1].b, [1.1, 0])


def test_split_two_adjacent_wedge_labels_but_keep_the_same_solvent_intact():
    from types import SimpleNamespace

    from molquill.inkgraph import _separate_termini

    gs = [
        SimpleNamespace(char=c, pos=np.array([i * 0.45, 0.0]), score=0.02)
        for i, c in enumerate("MeOH")
    ]
    bonds = [
        Stroke((j,), np.array([x, 1.0]), np.array([x, 0.35]), "#000000", 0.05, 0.18, typ)
        for j, (x, typ) in enumerate([(0.0, "wedge"), (0.9, "hash")])
    ]
    assert _separate_termini(gs, bonds)
    assert not _separate_termini(gs, bonds[:1])
    assert not _separate_termini(gs, [])
    gs[1].score = 0.24
    assert not _separate_termini(gs, bonds)


def test_two_retro_shafts_and_a_matching_tip_are_graphical_only():
    from molquill.inktext import retro_rules

    rows = [[[2.8, 6.8], [3, 7], [3.2, 6.8]], [[2.9, 1], [2.9, 6.9]], [[3.1, 1], [3.1, 6.9]]]
    marks = [PathMark(i, np.asarray(p), "#000000", False, 0.06) for i, p in enumerate(rows)]
    dims = np.array([10, 10])
    assert not list(retro_rules(marks[:2], dims, 1, set()))
    lines = list(retro_rules(marks, dims, 1, set()))
    assert len(lines) == 4 and all(v.kind == "rule" for v, _ in lines)
    assert {i for _, paths in lines for i in paths} == {0, 1, 2}


def test_terminal_zinc_chloride_has_two_explicit_neighbors():
    from molquill.abbreviations import PATTERNS

    g = Chem.MolFromSmiles("CC" + PATTERNS["ZnCl"])
    assert g.HasSubstructMatch(Chem.MolFromSmarts("[CH3]-[CH2]-[Zn]-[Cl]"))
    assert all(not a.GetNumRadicalElectrons() and not a.GetFormalCharge() for a in g.GetAtoms())
    assert g.GetAtomWithIdx(2).GetDegree() == 2


def test_condition_after_a_full_length_bond_never_swallows_an_unattached_group():
    from molquill.vectors import _printed_condition

    hit = dict(vertex=1, text="DCC", path=18, advance_bonds=0.62)
    edge = {"from": 0, "to": 1, "kind": "plain", "double": None}
    row = {"trace": {"vertices": [{"xy": [1.0, 0.0]}, {"xy": [1.0, 1.0]}], "bonds": [edge]}}
    ctx = {"caption_candidates": [{"origin": 16, "caption": {"text": "DCC, DMAP"}}]}
    assert _printed_condition(hit, row, ctx)
    assert not _printed_condition(hit, row, {})
    assert not _printed_condition({**hit, "text": "COOEt"}, row, ctx)
    assert not _printed_condition({**hit, "advance_bonds": 0.38}, row, ctx)
    edge["kind"] = "wedge"
    assert not _printed_condition(hit, row, ctx)


def test_round_atom_mark_requires_both_circle_outlines_and_a_carbon_site():
    from molquill.inktext import site_highlights

    xy = np.array([[0, 2], [-2, 0], [0, -2], [2, 0]]) + 40
    shapes = [PathMark(i, xy, "#5599EE", True, w) for i, w in enumerate([0.0, 0.45])]
    dim = np.array([100, 100])
    site = {"xy": [4.0, 4.0], "label": "C", "degree": 2}
    records = [dict(trace=dict(vertices=[site]))]
    assert not list(site_highlights(shapes[:1], records, dim, 10))
    disc, ids, loc = next(site_highlights(shapes, records, dim, 10))
    assert ids == {0, 1} and loc["vertex"] == 0 and disc.kind == "disc"
    site.update(label="O")
    assert not list(site_highlights(shapes, records, dim, 10))


def test_chemical_ratio_equals_requires_aligned_outlines():
    from molquill.glyphs import Glyph
    from molquill.inktext import _equal_signs

    def char(ch, x, y, i):
        xy = np.array([[x, y], [x + 0.48, y], [x + 0.48, y + 0.07], [x, y + 0.07]])
        return Glyph(ch, 0, PathMark(i, xy, "#000000", False, 0), 0.04, 1.0, 1.3, x, x + 0.5)

    digit = char("5", 1, 0.96, 0)
    top = char("-", 0.32, 0.88, 1)
    bottom = char("−", 0.32, 1.09, 2)
    assert [g.char for g in _equal_signs([digit, bottom, top], 1)] == ["5", "="]
    assert len(_equal_signs([top, bottom], 1)) == 2
    assert len(_equal_signs([digit, top, char("-", 0.96, 0.88, 3)], 1)) == 3


def test_orthogonal_dividers_and_shaft_tail_are_graphics_only():
    from molquill.inktext import orthogonal_rules
    from molquill.schema import Vector

    dims = np.array([320.0, 240.0])
    shaft = Vector(start=[0.25, 0.50], end=[0.6, 0.5], line_width=0.5)
    found = [(shaft, {81, 82})]

    def rect(index, x, y, w, h):
        xy = [[x, y], [x + w, y], [x + w, y + h], [x, y + h]]
        return PathMark(index, np.array(xy, dtype=float), "#000000", False, 0)

    tail = rect(1, 80.7, 68.0, 0.5, 52.3)
    divider = [rect(2, 129.3, 35, 1.4, 61), rect(3, 130, 95.3, 150, 1.4)]
    output = list(orthogonal_rules([tail, *divider], dims, 10.0, found))
    assert [ids for v, ids in output if v.kind == "rule"] == [{1}, {2}, {3}]
    assert all(not v.reactants and not v.products for v, _ in output)
    # A short bond, a detached rule, an ambiguous pair and a tapered sliver must not qualify.
    stray = rect(4, 84.2, 60, 0.50, 60)
    short = rect(5, 80, 110, 0.50, 10)
    taper = rect(6, 80, 70, 0.5, 50)
    taper.xy[1, 0] += 0.25
    for marks in ([stray, short, taper], [tail, rect(7, 79.75, 120, 0.5, 50)], divider[:1]):
        assert not list(orthogonal_rules(marks, dims, 10.0, found))
    assert not list(orthogonal_rules([tail, *divider], dims, 10.0, found + output))


def test_return_arrow_needs_two_unique_matching_turns():
    from molquill.inktext import return_rules
    from molquill.schema import Vector

    dims = np.array([100.0, 100.0])
    shaft = Vector(start=[0.7, 0.8], end=[0.5, 0.8], line_width=0.4)
    found = [(shaft, {20, 21})]

    def stroke(index, x, y, dx, dy, color="#000000"):
        offset = np.array([-dy, dx]) * 0.2 / np.hypot(dx, dy)
        a = np.array([x, y])
        b = a + np.array([dx, dy])
        return PathMark(
            index, np.array([a + offset, b + offset, b - offset, a - offset]), color, False, 0
        )

    middle = stroke(1, 70, 80, 0, -35)
    tail = stroke(2, 70, 45, -54, 0)
    marks = [middle, tail]
    rules = list(return_rules(marks, dims, 10, found))
    assert [ids for rule, ids in rules if rule.kind == "rule"] == [{1}, {2}]
    assert not list(return_rules(marks, dims, 10, found + rules))
    for sample in (
        [middle],
        [middle, stroke(3, 70, 45, 25, 0)],
        [middle, stroke(4, 70, 45, -34, 0, "#336699")],
        [middle, stroke(5, 69, 45, -23, 0)],
        [*marks, stroke(6, 70, 45, -36, 0)],
    ):
        assert not list(return_rules(sample, dims, 10, found))
