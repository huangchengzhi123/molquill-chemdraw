"""Position-only suggestions keep unknown words, reaction roles and units open for review."""

import json
from pathlib import Path

import numpy as np
import pytest
from molquill.annotations import _heads, annotate
from molquill.replica import Blueprint, Region
from molquill.schema import Caption, Vector
from molquill.typeset import inline_runs
from PIL import Image, ImageDraw

ROOT = Path(__file__).resolve().parents[1]
GALLERY = ROOT / "gallery"


def boxes():
    item = Blueprint.model_validate_json((GALLERY / "recipe.json").read_bytes())
    item.captions = []
    return item


def sample(tmp_path, direction):
    im = Image.new("RGB", (720, 270), "white")
    pen = ImageDraw.Draw(im)
    pen.line([(35, 135), (105, 85), (170, 135)], width=5, fill="black")
    pen.line([(550, 135), (610, 85), (675, 135)], width=5, fill="black")
    pen.line([(210, 120), (500, 120)], width=3, fill="black")
    if direction in ("right", "both"):
        pen.polygon([(475, 113), (504, 120), (475, 127)], fill="black")
    if direction in ("left", "both"):
        pen.polygon([(235, 113), (206, 120), (235, 127)], fill="black")
    # A geometric placeholder for an unreadable text line above the arrow.
    for x in [301, 324, 347, 370]:
        pen.rectangle((x, 39, x + 13, 69), outline=(20, 50, 130), width=3)
    img = tmp_path / "diagram.png"
    im.save(img)
    return img, Blueprint(
        molecules=[
            Region(smiles="CCC", box=[0.0, 0.1, 0.27, 0.8]),
            Region(smiles="CCC", box=[0.73, 0.1, 1.0, 0.8]),
        ]
    )


@pytest.mark.parametrize("direction", ["left", "right", "both"])
def test_shapes_and_missing_text(tmp_path, direction):
    pytest.importorskip("cv2")
    path, recipe = sample(tmp_path, direction)
    out = tmp_path / "labels"
    status = annotate(path, out, recipe)
    assert status["status"] == "review-required" and status["proposed_lines"] == 1
    assert status["blank_captions"] == status["proposed_captions"] == 1
    draft = json.loads((out / "draft.json").read_bytes())
    [caption] = draft["captions"]
    assert caption["text"] == "" and caption["color"] == "#143282"
    with pytest.raises(ValueError):
        Blueprint.model_validate(draft)
    caption["text"] = "A"
    doc = Blueprint.model_validate(draft)
    [line] = doc.lines
    assert not line.reactants and not line.products
    assert (line.kind == "resonance") == (direction == "both")
    assert (line.start[0] > line.end[0]) == (direction == "left")
    details = json.loads((out / "suggestions.json").read_bytes())
    assert [r["index"] for r in details["new_objects"]] == [3, 4]
    with Image.open(out / "reference.png") as src, Image.open(path) as original:
        assert src.tobytes() == original.tobytes()
    assert not (out / "figure.cdxml").exists()


def test_rule_without_a_head():
    assert _heads(np.ones((4, 200), dtype=np.uint8), 18) is None


def test_pdf_text_layer_and_colour(tmp_path):
    pytest.importorskip("cv2")
    pytest.importorskip("pdfplumber")
    pytest.importorskip("pypdfium2")
    out = tmp_path / "labels"
    result = annotate(GALLERY / "reference.pdf", out, boxes())
    assert result["blank_captions"] == 0 and result["proposed_captions"] == 2
    doc = Blueprint.model_validate_json((out / "draft.json").read_bytes())
    assert sorted(c.text for c in doc.captions) == ["Aspirin", "Salicylic acid"]
    assert all(c.bold and c.color == "#0B6461" and c.size == 11 for c in doc.captions)
    assert doc.molecules == boxes().molecules
    assert all(abs(c.at[1] - 0.885) < 0.006 for c in doc.captions)
    assert doc.source_page == 1 and doc.source_sha256 == boxes().source_sha256
    again = annotate(GALLERY / "reference.pdf", tmp_path / "again", doc)
    assert again["proposed_captions"] == again["proposed_lines"] == 0


def test_inert_annotations_and_no_write_on_bad_size(tmp_path):
    pytest.importorskip("cv2")
    path, recipe = sample(tmp_path, "right")
    recipe.lines = [Vector(start=[0.2, 0.7], end=[0.7, 0.7], reactants=[0], products=[1])]
    payload = "</script><script>alert(1)</script>"
    recipe.captions = [Caption(at=[0.5, 0.7], text=payload)]
    out = tmp_path / "marked"
    for size in [0, float("nan"), 150]:
        with pytest.raises(ValueError, match="captions"):
            annotate(path, out, recipe, caption_size=size)
    assert not out.exists()
    annotate(path, out, recipe)
    html = (out / "map.html").read_text(encoding="utf8")
    assert payload not in html and html.count("</script>") == 1
    draft = json.loads((out / "draft.json").read_bytes())
    assert draft["captions"][0]["text"] == payload and draft["lines"][0]["reactants"] == [0]


def test_inline_script_states_and_syntax():
    runs = inline_runs("Ac_{2}O (X^{®})")
    assert [(r.value, r.script) for r in runs] == [
        ("Ac", 0),
        ("2", -1),
        ("O (X", 0),
        ("®", 1),
        (")", 0),
    ]
    with pytest.raises(ValueError):
        Caption(at=[0.5, 0.2], text="O_{2}", markup=True, formula=True)
    for text in ("A_{}", "A^{x_{y}}", "{2}", "^{2", "A}"):
        with pytest.raises(ValueError):
            Caption(at=[0.5, 0.2], text=text, markup=True)
