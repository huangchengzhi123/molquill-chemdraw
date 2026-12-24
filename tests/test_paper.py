"""Offline reference, graph-versus-appearance and recovery tests."""

import hashlib
import json
import os
import zipfile
from pathlib import Path

import pytest
from molquill import optics
from molquill.capture import capture, check_box, scan
from molquill.cli import main
from molquill.compare import compare_files, compare_images
from molquill.pipeline import check_folder
from molquill.recover import recover
from molquill.replica import (
    Blueprint,
    Region,
    _choose,
    _disagreements,
    _isolate,
    _mapping,
    replicate,
)
from molquill.verify import Mismatch
from PIL import Image, ImageDraw, PngImagePlugin
from rdkit import Chem
from rdkit.Chem import rdDepictor

GALLERY = Path(__file__).resolve().parents[1] / "gallery"
REF = GALLERY / "reference.pdf"
ASP = "CC(=O)Oc1ccccc1C(=O)O"


def example_image(tmp_path):
    path = tmp_path / "image.png"
    img = Image.new("RGBA", (520, 260), (0, 0, 0, 0))
    draw = ImageDraw.Draw(img)
    draw.line([(90, 170), (195, 110), (300, 170)], (0, 0, 0, 255), 5)
    img.save(path)
    return path


def manual():
    return Blueprint(
        molecules=[
            Region(
                smiles="CCC",
                points=[[90 / 520, 170 / 260], [195 / 520, 110 / 260], [300 / 520, 170 / 260]],
            )
        ]
    )


def trial(smiles):
    raw = Chem.MolFromSmiles(smiles)
    rdDepictor.Compute2DCoords(raw)
    return {"mol": raw, "smiles": Chem.MolToSmiles(raw), "ink_width_px": 450}


@pytest.mark.parametrize(
    "box",
    [[0, 0, 1], [0, 0.4, 0.3, 0.4], [0.7, 0.1, 0.5, 1], [0, 0, 1.01, 1], [0, 0, float("nan"), 1]],
)
def test_bad_bounds(box):
    with pytest.raises(ValueError):
        check_box(box)


def test_source_capture(tmp_path):
    src = example_image(tmp_path)
    c = capture(src, box=(0, 0, 0.5, 0.5))
    assert c.image.size == (260, 130) and c.image.getpixel((0, 0)) == (255, 255, 255)
    assert c.info["sha256"] == hashlib.sha256(src.read_bytes()).hexdigest()
    for kwargs in [{"dpi": 71}, {"page": 2}, {"box": [0, 0, 0.0001, 0.3]}]:
        with pytest.raises(ValueError):
            capture(src, **kwargs)
    gif = tmp_path / "not-supported.gif"
    gif.write_bytes(b"")
    with pytest.raises(ValueError):
        capture(gif)


def test_reference_is_pinned_to_reviewed_file_page_and_box(tmp_path):
    src = example_image(tmp_path)
    recipe = manual()
    recipe.source_box = [0.0, 0.0, 1.0, 1.0]
    recipe.source_page = 1
    recipe.source_sha256 = "0" * 64
    for kwargs in ({"page": 2}, {"box": (0, 0.2, 1, 1)}, {}):
        with pytest.raises(ValueError, match="blueprint"):
            replicate(src, tmp_path / "other", recipe, engine="portable", **kwargs)
    assert not (tmp_path / "other").exists()


@pytest.mark.parametrize(
    "fields",
    [
        {"molecules": [{"points": [[0.2, 0.3]]}]},
        {"molecules": [{"smiles": "C", "name": "methane"}]},
        {"molecules": [{"transfer_skeleton": True}]},
        {"molecules": [{"smiles": "CC", "points": [[1.2, 0.2], [1, 0.5]]}]},
        {"molecules": [{"box": [0, 0.2, 1, 0.2]}]},
        {"molecules": [{}], "lines": [{"kind": "rule", "start": [0.2, 0.2], "end": [0.1, 1.05]}]},
        {"molecules": [{}], "captions": [{"at": [-0.01, 0.1], "text": "x"}]},
        {"molecules": [{}], "source_box": [0, 1, 1, 1]},
        {"molecules": [{}], "source_page": 0},
        {"molecules": [{"hidden": "test"}]},
        {"molecules": [{}], "source_sha256": "unknown"},
    ],
)
def test_invalid_blueprints(fields):
    with pytest.raises(ValueError):
        Blueprint.model_validate(fields)


def test_pdf_capture_and_grid(tmp_path):
    pytest.importorskip("pypdfium2")
    pytest.importorskip("pdfplumber")
    pytest.importorskip("cv2")
    out = tmp_path / "sheet"
    result = scan(REF, out, 1, (0, 0, 1, 1), 180)
    assert result["size"] == [820, 305] and result["pdf_segments"] >= 12
    data = json.loads((out / "evidence.json").read_bytes())
    assert data["ink_regions"] and any(row["text"] == "Aspirin" for row in data["pdf"]["text"])
    editor = (out / "map.html").read_text(encoding="utf8")
    assert data["sha256"] in editor and "Aspirin" not in editor
    assert 'src="reference.png"' in editor and "recipe.json" in editor
    with pytest.raises(FileExistsError):
        scan(REF, out)
    with pytest.raises(ValueError, match="PDF page"):
        capture(REF, 2)
    with pytest.raises(ValueError, match="DPI"):
        capture(REF, 1, dpi=1600)


def test_image_comparison_is_not_graph_validation(tmp_path):
    pytest.importorskip("cv2")
    path = example_image(tmp_path)
    img = capture(path).image
    same, files = compare_images(img, img, tolerance=0)
    assert same["stroke_f1"] == same["exact_ink_iou"] == 1
    assert not same["regions"]
    assert files["original.png"] == files["redraw.png"]
    rotated, _ = compare_images(img, img.transpose(Image.Transpose.FLIP_TOP_BOTTOM))
    assert rotated["stroke_f1"] < 0.75 and rotated["regions"]
    assert all(0 <= x <= 1 for x in rotated["regions"][0]["source_box"])
    with pytest.raises(ValueError):
        compare_images(img, img, tolerance=20)
    with pytest.raises(ValueError, match="foreground"):
        compare_images(img, Image.new("RGB", (50, 50), "white"))
    result = compare_files(path, path, tmp_path / "compare")
    assert result["chemical_check"] is False and (tmp_path / "compare/review.html").exists()


def test_manual_never_uses_optical_engine(tmp_path, monkeypatch):
    pytest.importorskip("cv2")
    monkeypatch.setattr(
        optics, "recognize", lambda _: pytest.fail("manual annotations should bypass Java")
    )
    out = tmp_path / "manual"
    result = replicate(example_image(tmp_path), out, manual(), engine="portable", resolution=650)
    assert result["status"] == "review-required" and result["visual_review_required"]
    assert check_folder(out)["hashes_checked"] == 13
    row = json.loads((out / "recognition.json").read_bytes())["molecules"][0]
    assert row["confidence"] == "manual-coordinates"
    with (out / "differences.png").open("ab") as f:
        f.write(b"x")
    with pytest.raises(Mismatch):
        check_folder(out)


def test_inconsistent_candidates_never_auto_win(tmp_path, monkeypatch, capsys):
    path = example_image(tmp_path)
    monkeypatch.setattr(
        optics, "recognize", lambda _: [[trial("CCO"), trial("CCO"), trial("CCO"), trial("CCC")]]
    )
    out = tmp_path / "conflict"
    assert main(["replicate", "--input", str(path), "--out", str(out), "--engine", "portable"]) == 3
    result = json.loads(capsys.readouterr().out)
    assert result["status"] == "review-required"
    assert not result["editable_created"] and not (out / "figure.cdxml").exists()
    assert {p.name for p in out.iterdir()} == {
        "reference.png",
        "recognition.json",
        "blueprint.json",
        "review.html",
    }
    review = (out / "review.html").read_text(encoding="utf8")
    assert review.count("data:image/png;base64,") == 2 and "trace.html" not in review
    assert "识别候选 · 3 次" in review and "暂停导出" in review
    # A supplied structure absent from every recognition must also stop.
    result = replicate(
        path,
        tmp_path / "mismatch",
        Blueprint(molecules=[Region(smiles="CCC=O")]),
        engine="portable",
    )
    assert not result["ok"] and not (tmp_path / "mismatch/figure.cdxml").exists()
    assert (tmp_path / "mismatch/trace.html").is_file()
    html = (tmp_path / "mismatch/review.html").read_text(encoding="utf8")
    assert "trace.html" in html and "给定参照" in html and "CCC=O" in html


def test_exact_and_explicit_transfer_are_distinct(tmp_path, monkeypatch):
    pytest.importorskip("cv2")
    path = example_image(tmp_path)
    recipe = manual()
    recipe.molecules[0].points = None
    monkeypatch.setattr(optics, "recognize", lambda _: [[trial("CCC"), trial("CCO")]])
    result = replicate(path, tmp_path / "mixed", recipe, engine="portable")
    assert result["ok"] and result["status"] == "review-required"
    assert any("disagree" in w for w in result["warnings"])
    monkeypatch.setattr(optics, "recognize", lambda _: [[trial("C=CC")]])
    recipe.molecules[0].transfer_skeleton = True
    dest = tmp_path / "transfer"
    result = replicate(path, dest, recipe, engine="portable")
    assert result["ok"] and result["status"] == "review-required"
    row = json.loads((dest / "recognition.json").read_bytes())["molecules"][0]
    assert not row["match"] and row["confidence"] == "reference-layout-transfer"
    assert row["selected"] == "CCC"
    assert not _mapping(Chem.MolFromSmiles("CCO"), Chem.MolFromSmiles("CCC"), transfer=True)


def test_stereo_disagreement_counts_as_mismatch():
    ref = Region(smiles="C[C@H](O)C(=O)O")
    result, record = _choose(ref, [trial("C[C@@H](O)C(=O)O")], None, Blueprint(molecules=[ref]))
    assert result is None and not record["match"]
    assert "stereo" in record["issue"]
    [flag] = record["alternative_differences"][0]["differences"]
    assert flag["kind"] == "stereocentre" and flag["atoms"] == [1]
    assert {flag["expected"], flag["observed"]} == {"R", "S"}


def test_local_stereo_flags_and_visual_pins():
    from molquill.compare import _flag_panel

    [flag] = _disagreements(Chem.MolFromSmiles("F/C=C/Cl"), Chem.MolFromSmiles(r"F/C=C\Cl"))
    assert flag["kind"] == "bond-stereo" and flag["atoms"] == [1, 2]
    flag["source_xy"] = [0.36, 0.42]
    panel = _flag_panel([{"alternative_differences": [{"differences": [flag]}]}])
    assert 'class="pin"' in panel and "left:36.0000%;top:42.0000%" in panel and "双键构型" in panel


def test_mask_is_local_to_recognition():
    original = Image.new("RGB", (200, 120), "black")
    region = Region(box=[0.1, 0.1, 0.8, 0.8], exclude=[[0.2, 0.2, 0.35, 0.35]])
    masked = _isolate(original, region, (20, 12, 160, 96))
    assert masked.getpixel((30, 18)) == (255, 255, 255)
    assert masked.getpixel((5, 18)) == (0, 0, 0) and original.getpixel((50, 30)) == (0, 0, 0)
    with pytest.raises(ValueError, match="exclusion"):
        Region(box=region.box, exclude=[[0, 0, 0.5, 0.5]])


def test_engine_install_pins(tmp_path, monkeypatch):
    fake = tmp_path / "fake.jar"
    fake.write_bytes(b"invalid")
    monkeypatch.setenv("MOLQUILL_MOLVEC", str(fake))
    monkeypatch.setattr(optics, "status", lambda: {"missing": []})
    monkeypatch.setattr(optics, "_run", lambda *args: pytest.fail("cannot launch unverified file"))
    with pytest.raises(ValueError, match="untouched"):
        optics.setup()
    assert fake.read_bytes() == b"invalid"


def test_exact_source_recovery_from_zip(tmp_path):
    src = tmp_path / "supplement.zip"
    raw = (GALLERY / "levodopa.cdxml").read_bytes()
    with zipfile.ZipFile(src, "w") as z:
        z.writestr("../bad.cdxml", raw)
        z.writestr("other/else.txt", b"not a molecule")
        z.writestr("other/unreadable.cdx", b"not a cdx")
        z.writestr("metadata/strange.cdxml", b"<!ENTITY x 'unsafe'><CDXML/>")
    out = tmp_path / "extracted"
    result = recover(src, out)
    [entry] = result["entries"]
    assert not (tmp_path / "bad.cdxml").exists()
    assert entry["byte_preserved"] and entry["original_chemdraw"]
    assert (out / entry["file"]).read_bytes() == raw
    assert len(result["skipped"]) == 2
    assert sorted(p.name for p in out.iterdir()) == ["recovery.json", "structure-01.cdxml"]
    with pytest.raises(FileExistsError):
        recover(src, out)


def test_pdf_attachment_byte_equality(tmp_path):
    pdf = pytest.importorskip("pypdfium2")
    src = tmp_path / "test.pdf"
    raw = (GALLERY / "replica.cdxml").read_bytes()
    with pdf.PdfDocument(REF) as doc:
        doc.new_attachment("ignored.txt").set_data(b"Private text")
        doc.new_attachment("graph.cdxml").set_data(raw)
        doc.save(str(src))
    out = tmp_path / "chemistry"
    [item] = recover(src, out)["entries"]
    assert item["byte_preserved"] and (out / item["file"]).read_bytes() == raw
    assert recover(REF, tmp_path / "none")["status"] == "no-supported-source"


def test_recover_png_text_without_deserializing_pickle(tmp_path):
    saved = tmp_path / "embedded.png"
    meta = PngImagePlugin.PngInfo()
    meta.add_text("rdkitPKL rdkit 1", "ignored")
    meta.add_text("SMILES rdkit 1", "C[C@@H](O)C(=O)O")
    Image.new("RGB", (100, 100), "white").save(saved, pnginfo=meta)
    [result] = recover(saved, tmp_path / "out")["entries"]
    assert result["byte_preserved"] is False
    assert result["first_isomeric_smiles"] == "C[C@@H](O)C(=O)O"


@pytest.mark.optical
@pytest.mark.skipif(
    not optics.status()["installed"], reason="Needs local paper extra and the verified JAR"
)
@pytest.mark.parametrize("engine", ["portable", pytest.param("native", marks=pytest.mark.native)])
def test_real_optical_fixture(tmp_path, engine):
    if engine == "native" and os.environ.get("MOLQUILL_TEST_NATIVE") != "1":
        pytest.skip("Native opt-in required")
    recipe = Blueprint.model_validate_json((GALLERY / "recipe.json").read_bytes())
    out = tmp_path / "trace"
    result = replicate(REF, out, recipe, engine=engine)
    assert result["status"] == "reference-matched" and result["structures"] == 2
    assert result["stroke_f1"] > (0.91 if engine == "native" else 0.70)
    assert check_folder(out)["hashes_checked"] == (14 if engine == "native" else 13)
    evidence = json.loads((out / "recognition.json").read_bytes())
    assert all(
        len(r["attempts"]) == 4 and r["pdf_geometry"]["matched_strokes"] >= 5
        for r in evidence["molecules"]
    )
    assert sorted(evidence["molecules"][1]["abbreviations"]) == ["COOH", "OAc"]
    details = json.loads((out / "report.json").read_bytes())
    assert all(row["geometry"]["min_nonbonded_distance"] > 0.68 for row in details["entries"])
    assert all(row["geometry"]["crossings"] == 0 for row in details["entries"])
    if engine == "native":
        assert result["checks"]["native"]["isomeric_smiles_match"]
