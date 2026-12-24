"""Fit an independently supplied graph without depending on optical recognition."""

import base64
import io
import json
import shutil
import subprocess
from pathlib import Path

import pytest
from molquill import optics
from molquill.cli import main
from molquill.pipeline import check_folder
from molquill.replica import Blueprint, Region, replicate, trace
from molquill.trace_editor import atom_order
from PIL import Image, ImageDraw
from rdkit import Chem


def picture(tmp_path):
    file = tmp_path / "source.png"
    im = Image.new("RGB", (520, 260), "white")
    ImageDraw.Draw(im).line([(90, 170), (195, 110), (300, 170)], "black", 5)
    im.save(file)
    return file


def body(folder):
    text = (folder / "trace.html").read_text(encoding="utf8")
    return json.loads(text.split("dimensions]=", 1)[1].split(";\n", 1)[0])


def annotated():
    return {
        "smiles": "CCC",
        "points": [[90 / 520, 170 / 260], [195 / 520, 110 / 260], [300 / 520, 170 / 260]],
        "anchor_atoms": [0, 2],
        "atom_order_sha256": atom_order(Chem.MolFromSmiles("CCC")),
    }


def test_cli_trace_with_offline_name(tmp_path, capsys):
    path, folder = picture(tmp_path), tmp_path / "marked"
    assert main(["trace", "--input", str(path), "--out", str(folder), "--name", "左旋多巴"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["editor"] == "trace.html" and not result["editable_created"]
    doc, [model], size = body(folder)
    assert size == [520, 260] and doc["source_box"] == [0, 0, 1, 1]
    assert len(model["atoms"]) == 14 and any(" · S" in x for x in model["labels"])
    assert len(model["bonds"]) == 14 and model["index"] == 0
    with Image.open(io.BytesIO(base64.b64decode(model["png"], validate=True))) as img:
        assert list(img.size) == model["dimensions"]
        img.verify()
    assert sorted(p.name for p in folder.iterdir()) == ["reference.png", "trace.html"]


def test_region_retention_and_inert_source_text(tmp_path):
    path, folder = picture(tmp_path), tmp_path / "manual"
    label = "</script><script>test()</script>"
    recipe = Blueprint.model_validate(
        {"molecules": [{}, annotated()], "captions": [{"at": [0.3, 0.4], "text": label}]}
    )
    trace(path, folder, recipe)
    doc, [mol], _ = body(folder)
    assert mol["index"] == 1
    assert len(doc["molecules"]) == 2 and doc["captions"][0]["text"] == label
    assert Blueprint.model_validate(doc).molecules[1].anchor_atoms == [0, 2]
    assert label not in (folder / "trace.html").read_text(encoding="utf8")
    with pytest.raises(FileExistsError):
        trace(path, folder, recipe)
    for kwargs in ({"page": 2}, {"box": (0.1, 0.1, 1, 1)}):
        with pytest.raises(ValueError, match="blueprint"):
            trace(path, tmp_path / "other", Blueprint.model_validate(doc), **kwargs)
    assert not (tmp_path / "other").exists()


def test_guided_replication_keeps_draft_state(tmp_path, monkeypatch):
    pytest.importorskip("cv2")
    monkeypatch.setattr(optics, "recognize", lambda _: pytest.fail("No OCR expected"))
    path, folder = picture(tmp_path), tmp_path / "placed"
    recipe = Blueprint.model_validate({"molecules": [annotated()]})
    result = replicate(path, folder, recipe, engine="portable", resolution=640)
    assert result["status"] == "review-required"
    assert any("anchor atoms" in w for w in result["warnings"])
    [e] = json.loads((folder / "recognition.json").read_bytes())["molecules"]
    assert e["anchor_atoms"] == [0, 2] and e["confidence"] == "anchor-assisted-layout"
    assert check_folder(folder)["replication"] == "review-required"


def test_order_binding_rejects_different_atom_order_or_stereo(tmp_path):
    def key(s):
        return atom_order(Chem.MolFromSmiles(s))

    assert key("CCO") != key("OCC")
    assert key("C[C@H](O)CC") != key("C[C@@H](O)CC")
    manual = annotated()
    manual["smiles"] = "OCC"
    recipe = Blueprint.model_validate({"molecules": [manual]})
    for operation in (trace, replicate):
        with pytest.raises(ValueError, match="order"):
            operation(picture(tmp_path), tmp_path / "never", recipe)
    assert not (tmp_path / "never").exists()


def test_incomplete_reference_not_a_trace(tmp_path):
    with pytest.raises(ValueError, match="independent"):
        trace(picture(tmp_path), tmp_path / "out", Blueprint(molecules=[Region()]))
    assert not (tmp_path / "out").exists()


@pytest.mark.skipif(not shutil.which("node"), reason="Optional Node.js editor check")
def test_interactive_trace_file(tmp_path):
    pytest.importorskip("cv2")
    source = picture(tmp_path)
    trace(source, tmp_path / "guide", Blueprint(molecules=[Region(smiles="CCC")]))
    path = tmp_path / "traced.json"
    subprocess.run(
        [
            shutil.which("node"),
            Path(__file__).with_name("trace_ui.cjs"),
            tmp_path / "guide/trace.html",
            path,
        ],
        check=True,
        timeout=15,
    )
    model = Blueprint.model_validate_json(path.read_bytes())
    assert model.molecules[0].anchor_atoms == [0, 2]
    outcome = replicate(source, tmp_path / "replica", model, engine="portable")
    assert outcome["status"] == "review-required" and outcome["stroke_f1"] > 0.88
    assert check_folder(tmp_path / "replica")["ok"]


@pytest.mark.parametrize("indices", ([0], [2, 2], [-1, 2], [0, 3], [0, 1, 2]))
def test_invalid_anchor_sets(indices):
    with pytest.raises(ValueError):
        Region(**{**annotated(), "anchor_atoms": indices})
    with pytest.raises(ValueError):
        Region(smiles="CCC", anchor_atoms=[1, 2])
