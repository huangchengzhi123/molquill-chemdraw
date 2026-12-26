"""End-to-end automatic mode on tiny generated PDF drawings and corruptions."""

import hashlib
import io
import json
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
    result = run(["replicate", "--input", str(paper), "--scheme", "2", "--pixels", "720"])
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
