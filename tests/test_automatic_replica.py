"""End-to-end automatic mode on tiny generated PDF drawings and corruptions."""

import hashlib
import io
import json
import os
import tempfile
from pathlib import Path
from types import SimpleNamespace
from xml.etree import ElementTree as ET

import numpy as np
import pytest
from molquill.chemistry import canonical
from molquill.cli import main
from molquill.exchange import inventory
from molquill.hypothesis import panels
from molquill.ink import PathMark, full_hatches
from molquill.inkgraph import Node, Sketch
from molquill.inktext import illustrative_marks
from molquill.pipeline import check_folder
from molquill.printcheck import audit_printed
from molquill.replica import Blueprint, Region, replicate
from molquill.resample import _compare_rows, _pair_rows, verify_raster
from molquill.schema import Caption, Vector
from molquill.scheme import locate
from molquill.verify import Mismatch
from PIL import Image
from rdkit import Chem


def recipe(**overrides):
    return Blueprint(
        **({"method": "auto", "detect_regions": True, "molecules": [Region()]} | overrides)
    )


def sample(tmp_path, n=1, strip=True, kind="Scheme"):
    pdfgen = pytest.importorskip("reportlab.pdfgen.canvas")
    pytest.importorskip("pdfplumber")
    pytest.importorskip("pypdfium2")
    pytest.importorskip("cv2")
    f = tmp_path / "example.pdf"
    canvas = pdfgen.Canvas(str(f), pagesize=(214, 152))
    for _ in range(n):
        canvas.setFont("Helvetica", 9)
        canvas.drawString(12, 134, "See Scheme 2 in this example.")
        canvas.setLineWidth(0.60)
        if strip:
            canvas.line(12, 112, 202, 112)
            canvas.setFillGray(0.84)
            canvas.rect(12, 26, 190, 19, stroke=0, fill=1)
            canvas.setFillGray(0)
        canvas.drawString(18, 32, f"{kind} 2: Two examples")
        for x in (24, 119):
            for i in range(4):
                canvas.line(x + 14 * i, 78 + 8 * (i % 2), x + 14 * (i + 1), 78 + 8 * ((i + 1) % 2))
        canvas.showPage()
    canvas.save()
    return f


def test_trial_verifies_and_discards_only_the_replica(tmp_path, monkeypatch):
    from trial import run

    paper = sample(tmp_path)
    original = paper.read_bytes()
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    result = run(
        ["replicate", "--input", str(paper), "--scheme", "2", "--pixels", "720", "--verify-sdf"]
    )
    assert result["coverage"]["graph_positions_unchecked"] == 2
    assert result["chemical_checks"]["primary"]["molfile_inchi_checks"] == 2
    assert result["trial"] and result["engine"] == "portable" and result["structures"] == 2
    assert result["readback"]["ok"] and result["readback"]["replication"] == "review-required"
    assert result["output_bytes_removed"] > 0 and "path" not in result and "files" not in result
    assert list(tmp_path.iterdir()) == [paper] and paper.read_bytes() == original


def test_automatic_scheme_is_a_candidate_even_on_readback(tmp_path):
    f = sample(tmp_path)
    target = tmp_path / "candidate"
    d = replicate(f, target, recipe(scheme=2), engine="portable", dpi=720, resolution=960)
    assert d["ok"] and d["status"] == "review-required" and d["structures"] == 2
    assert check_folder(target)["replication"] == "review-required"
    meta = json.loads((target / "recognition.json").read_bytes())
    assert meta["source"]["locator"] == "caption-strip"
    assert meta["source"]["sha256"] == hashlib.sha256(f.read_bytes()).hexdigest()
    assert meta["source"]["scheme"] == 2 and meta["review_required"]
    assert all(not r["expected"] and r["selected"] == "CCCCC" for r in meta["molecules"])
    assert not ET.parse(target / "figure.cdxml").findall(".//embeddedobject")
    audit = json.loads((target / "stereo.json").read_bytes())
    assert len(audit["structures"]) == 2 and not audit["counts"]
    assert (target / "stereo.html").is_file()
    (target / "stereo.json").write_bytes(b"{}")
    with pytest.raises(Mismatch):
        check_folder(target)


def test_auto_cli_refuses_identity_or_manual_map(tmp_path, capsys):
    f = sample(tmp_path)
    out = tmp_path / "out"
    args = [
        "replicate",
        "--scheme",
        "2",
        "--input",
        str(f),
        "--out",
        str(out),
        "--engine",
        "portable",
    ]
    assert main(args + ["--smiles", "CCCCC"]) != 0
    assert not out.exists()
    assert "hints" in capsys.readouterr().err
    m = tmp_path / "map.json"
    m.write_text(recipe().model_dump_json(), encoding="utf8")
    assert main(args + ["--map", str(m)]) != 0
    assert not out.exists()


def test_mentions_cannot_select_a_frame(tmp_path):
    with pytest.raises(ValueError, match="Located 0"):
        locate(sample(tmp_path, strip=False), 2)


def test_duplicate_schemes_require_page_disambiguation(tmp_path):
    f = sample(tmp_path, n=2)
    with pytest.raises(ValueError, match="Located 2"):
        locate(f, 2)
    assert locate(f, 2, page=2)["page"] == 2
    with pytest.raises(ValueError, match="page"):
        locate(f, 2, page=9)
    with pytest.raises(ValueError, match="scheme number or a crop"):
        replicate(f, tmp_path / "crop", recipe(scheme=2), box=[0, 0, 1, 1])


@pytest.mark.parametrize(
    "options",
    [
        {"molecules": [Region(smiles="CCC")]},
        {"molecules": [Region(), Region()]},
        {"detect_regions": False},
        {"lines": [Vector(start=[0.3, 0.1], end=[0.7, 0.1])]},
        {"scheme": 0},
        {"scheme": 2, "source_box": [0, 0, 1, 1]},
    ],
)
def test_auto_cannot_be_seeded_with_graphs_or_marks(options):
    with pytest.raises(ValueError):
        recipe(**options)


def test_full_tapered_run_in_both_path_orders():
    seq = []
    for i in range(5):
        x = 0.18 * (i + 1)
        w = 0.037 + 0.015 * i
        xy = np.array([[x - 0.016, -w], [x + 0.016, -w], [x + 0.016, w], [x - 0.016, w]])
        seq.append(PathMark(i, xy, "#000000", False, 0))
    for order in [seq, seq[::-1]]:
        lines, used = full_hatches(order)
        assert len(lines) == 1 and used == set(range(5))
        assert lines[0].kind == "hash" and lines[0].ids == tuple(range(5))
        assert lines[0].a[0] < lines[0].b[0]


def test_parallel_bars_are_not_measured_as_a_tapered_wedge():
    marks = [
        PathMark(i, np.array([[x, -0.10], [x, 0.10]]), "#000000", False, 0.046)
        for i, x in enumerate([0.14, 0.28, 0.42, 0.56, 0.70])
    ]
    assert [e.kind for e in full_hatches(marks)[0]] == ["bars"]


def test_matching_is_spatial_before_chemical():
    a = dict(box=[0.1, 0.2, 0.3, 0.6], selected="C[C@@H](F)Br")
    b = dict(box=[0.6, 0.2, 0.8, 0.6], selected="C[C@H](F)Br")
    assert _pair_rows([a, b], [b, a]) == [1, 0]
    assert not _compare_rows([a, b], [b, a])
    mismatch = _compare_rows(
        [a, b], [dict(a, selected=b["selected"]), dict(b, selected=a["selected"])]
    )
    assert len(mismatch["changes"]) == 2
    assert mismatch["changes"][0]["comparison"]["counts"]["tetrahedral_inverted"] == 1
    assert _compare_rows([a, b], [a])
    assert _compare_rows([a, b], [a, a])
    assert _compare_rows([a], [dict(a, variant={"compound": "other"})])


@pytest.mark.parametrize("other", ["C[C@H](F)Br", "C[C@@H](F)Br", None])
def test_raster_needs_agreement_when_resampling_possible(monkeypatch, other):
    pytest.importorskip("cv2")
    from molquill import bitmap, resample

    def fake(dpi):
        return SimpleNamespace(
            image=Image.new("RGB", (960, 640)),
            info=dict(page=1, box=[0, 0, 1, 1], dpi=dpi, sha256="abc"),
        )

    def run(c, recipe, choice):
        text = "C[C@H](F)Br" if c.info["dpi"] == 720 else other
        return (
            "draft" if text else None,
            [dict(box=[0.2, 0.2, 0.8, 0.8], selected=text)],
            {"warnings": []},
        )

    monkeypatch.setattr(resample, "capture", lambda f, p, b, d, vectors=False: fake(d))
    monkeypatch.setattr(bitmap, "bitmap_trace", run)
    _, fig, rows, trace = verify_raster(Path("placeholder.pdf"), fake(720), recipe(), 0)
    if other == "C[C@H](F)Br":
        assert fig and trace["render_checks"]["agreed"]
    else:
        assert not fig and rows[0]["issue"] and not trace["render_checks"]["agreed"]


def test_a_box_without_a_transition_state_heading_is_never_excluded():
    frame = PathMark(
        100,
        np.array([[10.0, 10.0], [190.0, 10.0], [190.0, 90.0], [10.0, 90.0]]),
        "#000000",
        False,
        0.6,
    )
    marks = [frame] + [
        PathMark(i, np.array([[x, 60.0], [x + 1, 65.0]]), "#000000", False, 0.6)
        for i, x in enumerate(range(20, 170, 4))
    ]
    keep, graphic, caps = panels(marks, np.zeros((100, 200)), 1, 8, 10, np.array([200, 100]), {})
    assert len(keep) == len(marks) and not graphic and not caps


def test_matched_square_brackets_do_not_create_bonds():
    a = PathMark(1, np.array([[14, 10], [10, 10], [10, 55], [14, 55]]), "#000000", False, 0.5)
    b = PathMark(2, np.array([[84, 55], [88, 55], [88, 10], [84, 10]]), "#000000", False, 0.5)
    assert not illustrative_marks([a], np.array([100, 100]), 10)
    result = illustrative_marks([a, b], np.array([100, 100]), 10)
    assert len(result) == 6 and all(q.kind == "rule" for q, _ in result)


def test_printed_configuration_is_not_authority_to_invert_graph():
    mol = Chem.MolFromSmiles("C[C@H](F)Cl")
    orig = canonical(mol)
    from rdkit.Chem import rdCIPLabeler

    rdCIPLabeler.AssignCIPLabels(mol)
    printed = "S" if mol.GetAtomWithIdx(1).GetProp("_CIPCode") == "R" else "R"
    nodes = [Node(np.array(p, float)) for p in [[3, 5], [4, 5], [4, 4], [5, 5]]]
    sk = Sketch(nodes, [], [], [], [], 0.04)
    evidence = [{}]
    trace = {}
    cap = Caption(at=[0.40, 0.48], text=f"({printed})", size=6)
    audit_printed(
        [(cap, dict(x0=35, x1=45, worst_error=0.05))],
        [(sk, [mol])],
        evidence,
        trace,
        [100, 100],
        10,
    )
    assert not evidence[0]["local_cip_labels"][0]["match"]
    assert trace["stereo_conflicts"][0]["vertex"] == 1
    assert canonical(mol) == orig


def test_sdf_layout_retries_without_altering_the_molecular_graph(monkeypatch):
    # Force only the first candidate to fail. The second must be a real,
    # separately generated graph re-read from an SDF record.
    original = Chem.MolFromMolBlock
    calls = []

    def read(*args, **kwargs):
        calls.append(True)
        return None if len(calls) == 1 else original(*args, **kwargs)

    monkeypatch.setattr(Chem, "MolFromMolBlock", read)
    m = Chem.MolFromSmiles("C[C@H](F)C/C=C/Br")
    data, rows = inventory([m])
    assert rows[0]["coordinate_method"] != "standard"
    back = list(Chem.ForwardSDMolSupplier(io.BytesIO(data)))
    assert canonical(back[0]) == canonical(m)
    assert len(calls) > 1


def test_sdf_no_acceptable_layout_fails_closed(monkeypatch):
    monkeypatch.setattr(Chem, "MolFromMolBlock", lambda *a, **kw: Chem.MolFromSmiles("CC"))
    with pytest.raises(Mismatch, match="SDF layout"):
        inventory([Chem.MolFromSmiles("CO")])


@pytest.mark.parametrize("kind", ["Fig.", "Figure", "FIG"])
def test_figure_selector_is_distinct_from_scheme(tmp_path, kind):
    f = sample(tmp_path, kind=kind)
    assert locate(f, 2, kind="figure")["figure"] == 2
    with pytest.raises(ValueError, match="Located 0"):
        locate(f, 2)
    with pytest.raises(ValueError):
        recipe(scheme=2, figure=2)
    with pytest.raises(ValueError):
        recipe(figure=2, source_box=[0, 0, 1, 1])
    out = tmp_path / "auto"
    replicate(f, out, recipe(figure=2), dpi=720, engine="portable")
    source = json.loads((out / "recognition.json").read_bytes())["source"]
    assert source["figure"] == 2 and "scheme" not in source


def stereosheet(pdfgen, temp, tilt=0):
    paper = temp / "controls.pdf"
    can = pdfgen.Canvas(str(paper), pagesize=(448, 238))
    controls = []
    for i, stroke in enumerate(("solid", "dashes", "plain")):
        for j in range(4):
            can.saveState()
            reflected = j >= 2
            cis = bool(j % 2)
            x, y = 55 + j * 112, 196 - i * 76
            can.translate(x, y)
            can.rotate(tilt)
            if reflected:
                can.scale(-1, 1)
            can.setLineWidth(0.68)
            # All-carbon 4-methylhex-2-ene; no labels or structural metadata.
            for a, b in [
                ((-27.712, 0), (-13.856, 8)),
                ((-13.856, 8), (0, 0)),
                ((0, 0), (13.856, 8)),
                ((13.856, 8), (27.712, 0)),
                ((27.712, 0), (27.712, -16) if cis else (41.568, 8)),
            ]:
                can.line(*a, *b)
            can.line(14.04, 5.02, 25.10, -1.37)
            if stroke == "solid":
                p = can.beginPath()
                p.moveTo(-0.265, 0)
                p.lineTo(-1.91, -16)
                p.lineTo(1.91, -16)
                p.lineTo(0.265, 0)
                p.close()
                can.drawPath(p, stroke=0, fill=1)
            elif stroke == "dashes":
                for t in range(8):
                    span = 0.33 + t * 0.227
                    y0 = -1 - t * 2.1
                    can.line(-span, y0, span, y0)
            else:
                can.line(0, 0, 0, -16)
            can.restoreState()
            # Alkenyl > ethyl > methyl > H. On the front-facing projection
            # the first three run counterclockwise, with implicit H away.
            tetra = None if stroke == "plain" else "R" if reflected != (stroke == "dashes") else "S"
            controls.append((x, y, tetra, "Z" if cis else "E"))
    can.save()
    return paper, controls


def _flatten_sheet(pdf, tmp_path, dpi, medium):
    pdfium = pytest.importorskip("pypdfium2")
    with pdfium.PdfDocument(str(pdf)) as doc:
        page = doc[0]
        raster = page.render(scale=dpi / 72)
        img = raster.to_pil().convert("RGB")
        raster.close()
        page.close()
    if medium == "unread":
        from PIL import ImageDraw

        # A detached unknown glyph beside the first skeleton must not be discarded.
        ImageDraw.Draw(img).ellipse((31, 152, 51, 176), outline="black", width=3)
        medium = "png"
    path = tmp_path / f"pixels.{medium}"
    img.save(path, quality=80)
    return path


def test_unlettered_scale_must_explain_detached_ink(tmp_path):
    pdfgen = pytest.importorskip("reportlab.pdfgen.canvas")
    pytest.importorskip("cv2")
    paper, _ = stereosheet(pdfgen, tmp_path)
    raster = _flatten_sheet(paper, tmp_path, 360, "unread")
    out = tmp_path / "candidate"
    with pytest.raises(ValueError, match="ink|etter|label"):
        replicate(raster, out, recipe(), engine="portable", dpi=360, resolution=1410)
    assert not (out / "figure.cdxml").exists()


@pytest.mark.parametrize(
    ("tilt", "dpi", "engine", "medium"),
    [
        (0, 720, "portable", "pdf"),
        (29, 480, "portable", "pdf"),
        (-29, 720, "portable", "pdf"),
        (-20, 192, "portable", "png"),
        (-70, 192, "portable", "png"),
        (-29, 450, "portable", "jpg"),
        pytest.param(
            29,
            720,
            "native",
            "pdf",
            marks=[
                pytest.mark.native,
                pytest.mark.skipif(
                    os.environ.get("MOLQUILL_TEST_NATIVE") != "1",
                    reason="Needs idle licensed ChemDraw",
                ),
            ],
        ),
    ],
)
def test_automatic_stereo_from_printed_strokes(tmp_path, tilt, dpi, engine, medium):
    """Mirroring reverses tetrahedra, preserves E/Z and cannot assign a plain branch."""
    from molquill.verify import decode

    pdfgen = pytest.importorskip("reportlab.pdfgen.canvas")
    for library in ("pdfplumber", "pypdfium2", "cv2"):
        pytest.importorskip(library)
    paper, truth = stereosheet(pdfgen, tmp_path, tilt)
    if medium != "pdf":
        paper = _flatten_sheet(paper, tmp_path, dpi, medium)
    out = tmp_path / "candidate"
    run = replicate(paper, out, recipe(), engine=engine, dpi=dpi, resolution=1410)
    assert run["ok"] and check_folder(out)["ok"]
    rows = json.loads((out / "recognition.json").read_bytes())["molecules"]
    assert len(rows) == len(truth) == 12
    assert check_folder(out)["stereo_review"] == [
        {"position": i, "flags": ["unspecified"]} for i in range(9, 13)
    ]
    for ext in ["cdxml", "cdx"] if engine == "native" else ["cdxml"]:
        graphs = decode((out / f"figure.{ext}").read_bytes(), binary=ext == "cdx")
        seen = set()
        for row, mol in zip(rows, graphs, strict=True):
            mid = np.array(row["box"]).reshape(2, 2).mean(0)
            x, y = mid * [448, 238]
            # Match print positions before checking chemistry. Text order may vary.
            left, top, tetra, alkene = min(truth, key=lambda t: abs(t[0] - x) + abs(238 - t[1] - y))
            assert abs(left - x) < 26 and abs(238 - top - y) < 26
            assert (left, top) not in seen
            seen.add((left, top))
            sites = {s["type"]: s.get("cip") for s in row["stereo_audit"]["sites"]}
            assert sites == {"tetrahedral": tetra, "double": alkene}
            mol = Chem.RemoveHs(mol)
            assert Chem.MolToSmiles(mol, isomericSmiles=False) == Chem.MolToSmiles(
                Chem.MolFromSmiles("CC=CC(C)CC")
            )
            Chem.AssignCIPLabels(mol)
            assigned = [a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")]
            geometric = [b.GetProp("_CIPCode") for b in mol.GetBonds() if b.HasProp("_CIPCode")]
            assert assigned == ([tetra] if tetra else [])
            assert geometric == [alkene]
        assert len(seen) == 12


def test_sdf_direct_mol_reader_rejects_ambiguous_stereo_independently(monkeypatch):
    from molquill import exchange

    original = exchange._standard_inchi
    molecule = Chem.MolFromSmiles("C[C@@H](F)C/C=C/Br")
    if original(molecule) is None:
        pytest.skip("This RDKit build lacks the direct MOL reader")
    attempts = []

    def conservative_reader(source):
        value = original(source)
        if isinstance(source, str):
            attempts.append(source)
            if len(attempts) == 1:
                return "lost tetrahedral centre"
        return value

    monkeypatch.setattr(exchange, "_standard_inchi", conservative_reader)
    block, rows = exchange.inventory([molecule])
    assert len(attempts) >= 3 and rows[0]["coordinate_method"] != "standard"
    assert rows[0]["molfile_inchi"] == "matched"
    assert original(molecule) == original(block.decode().split("M  END")[0] + "M  END\n")


def test_sdf_retests_final_mol_text_and_never_silently_skips_a_mismatch(monkeypatch):
    from molquill import exchange

    molecule = Chem.MolFromSmiles("C[C@@H](O)F")

    def changed(source):
        return (
            "wrong final structure"
            if isinstance(source, str) and source.startswith("MolQuill ")
            else "same candidate"
        )

    monkeypatch.setattr(exchange, "_standard_inchi", changed)
    with pytest.raises(Mismatch, match="MOL/InChI interpretation"):
        exchange.inventory([molecule])
    monkeypatch.setattr(
        exchange, "_standard_inchi", lambda t: None if isinstance(t, str) else "expected"
    )
    with pytest.raises(Mismatch, match="intact SDF"):
        exchange.inventory([molecule])
    monkeypatch.setattr(exchange, "_standard_inchi", lambda t: None)
    _, rows = exchange.inventory([molecule])
    assert rows[0]["molfile_inchi"] == "unavailable"


@pytest.mark.parametrize(
    "smiles", ["C[C@H](F)C/C=C\\O", "C[C@H]1C[C@@H]2C=C[C@H]1C2", "C[C@H]1CC(O)C[C@@H]1F"]
)
def test_sdf_ring_and_open_chain_match_mol_inchi_and_graph(smiles):
    from molquill import exchange

    m = Chem.MolFromSmiles(smiles)
    if exchange._standard_inchi(m) is None:
        pytest.skip("This RDKit build lacks the direct MOL reader")
    data, rows = exchange.inventory([m])
    assert rows[0]["molfile_inchi"] == "matched"
    assert exchange._standard_inchi(m) == exchange._standard_inchi(
        data.decode().split("M  END")[0] + "M  END\n"
    )
    with Chem.ForwardSDMolSupplier(io.BytesIO(data)) as records:
        assert canonical(next(records)) == canonical(m)


@pytest.mark.parametrize("left,number", [(False, 1), (True, 2), (False, 9)])
def test_numbered_oxygen_keeps_a_visible_superscript_and_full_graph(tmp_path, left, number):
    from molquill.pipeline import draw
    from molquill.schema import Figure, Item
    from molquill.verify import decode

    sm = "CCO[Si](C)(C)C"
    item = Item(
        smiles=sm,
        abbreviate=["OTMS"],
        left_abbreviations=[2] if left else [],
        numbered_ethers={"OTMS": number},
    )
    out = tmp_path / "numbered"
    assert draw(Figure(molecules=[item]), out, "portable", 720)["ok"]
    assert check_folder(out)["ok"]
    doc = (out / "figure.cdxml").read_bytes()
    assert canonical(decode(doc)[0]) == canonical(Chem.MolFromSmiles(sm))
    r = "R" + "⁰¹²³⁴⁵⁶⁷⁸⁹"[number]
    assert [t.text for t in ET.fromstring(doc).findall(".//s")] == [r + "O" if left else "O" + r]
    glyphs = [p for p in ET.parse(out / "figure.svg").iter() if p.get("class") == "atom-2"]
    assert len(glyphs) == 3 and all(p.get("d") for p in glyphs)


def _open_strip(cuts=2, mirror=False):
    """Only the five interior carbons are specified. Both termini are open."""
    from PIL import ImageDraw

    unit = 88
    scale = 3
    im = Image.new("RGB", (740 * scale, 360 * scale), "white")
    draw = ImageDraw.Draw(im)
    points = np.array([[130 + unit * 0.866025 * i, 163 + 0.5 * unit * (i % 2)] for i in range(7)])
    if mirror:
        points[:, 1] = 360 - points[:, 1]

    def stroke(p):
        draw.line(
            [tuple(t) for t in (p * scale).round().astype(int)],
            fill="black",
            width=5 * scale,
            joint="curve",
        )

    stroke(points)
    for i, j in [(0, 1), (-1, -2)][:cuts]:
        axis = (points[i] - points[j]) / unit
        v = np.array([-axis[1], axis[0]])
        t = np.linspace(-0.5, 0.5, 151)
        stroke(
            points[i]
            + unit * ((0.17 + 0.062 * np.sin(8 * np.pi * t))[:, None] * axis + t[:, None] * v)
        )
    return im.resize((740, 360), Image.Resampling.LANCZOS), unit


@pytest.mark.parametrize("cuts,mirror", [(1, False), (2, False), (2, True)])
def test_transverse_waves_never_become_two_terminal_methyl_groups(cuts, mirror):
    pytest.importorskip("cv2")
    from molquill.insets import insets
    from molquill.pixels import components, extract_parts

    image, bond = _open_strip(cuts, mirror)
    fs, factor = 0.59 * bond, 6
    gray = 255 - np.asarray(image).min(2)
    parts = components(gray)
    lines, small, chars, vectors, *_ = extract_parts(parts, gray, bond, fs, factor)
    trace = {"warnings": []}
    omit, captions = insets(
        image, parts, lines, chars, fs, bond, factor, trace, vectors=vectors, small=small
    )
    assert omit == {p.idx for p in parts} and not captions
    (record,) = trace["annotation_only"]
    assert record["symbolic_smiles"] == ("*CCCCCC" if cuts == 1 else "*CCCCC*")
    assert len(record["open_ends"]) == cuts
    assert record["local_parity"]["issues"] == []
    assert len(vectors) == record["editable_strokes"]
    assert all(v.kind in ("rule", "arc") and not v.reactants for v in vectors)
    assert sum(v.kind == "arc" for v in vectors) >= 6


def test_open_fragment_wave_has_no_cip_or_specific_structure_count():
    from molquill.stereosites import ledger

    mark = dict(
        symbolic_smiles="*CC(O)C*",
        open_ends=[0, 4],
        wavy_pairs=[[2, 3]],
        trace={"vertices": [{"xy": [float(i), 2.0]} for i in range(5)]},
        local_parity={"wedges": []},
    )
    report = ledger(
        [],
        dict(method="raster-strokes", bond_px=60, annotation_only=[mark]),
        dict(dpi=720, sha256="0" * 64),
        {"candidate_to_reference": dict(xy=[0, 0], scale=1)},
        "portable",
    )
    assert not report["structures"]
    (graphic,) = report["generic_diagrams"]
    (site,) = graphic["sites"]
    assert site["atoms"] == [2, 3] and site["evidence"] == "wavy" and "cip" not in site
    assert site["reference_px"] == [150.0, 120.0]
