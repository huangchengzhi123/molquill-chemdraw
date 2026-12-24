"""Public tour samples must be both accessible and chemically reusable."""

import base64
import hashlib
import json
import re
import runpy
import shutil
import subprocess
from pathlib import Path

import pytest
from molquill.chemistry import resolve
from molquill.readers import read_spec
from molquill.recover import recover
from molquill.replica import Blueprint
from molquill.trace_editor import check_order

ROOT = Path(__file__).resolve().parents[1]
GALLERY = ROOT / "gallery"


def test_packaged_guide_and_downloads():
    raw = (ROOT / "index.html").read_text(encoding="utf8")
    offline = runpy.run_path(str(ROOT / "tools/bundle_intro.py"))["bundle"]()
    files = json.loads(re.search(r"const files\s*=\s*(\{.+\});", offline)[1])
    assert "gallery/overview.pdf" in files
    assert not re.search(r'(?:src|href)="(?:gallery|examples)/', offline)
    for f, value in files.items():
        assert base64.b64decode(value.split(",", 1)[1], validate=True) == (ROOT / f).read_bytes()
    tabs = re.findall(r'data-example="(\w+)"', raw)
    assert len(set(tabs)) == 9
    for name in tabs:
        for suffix in (".png", ".cdxml"):
            assert f"gallery/{name}{suffix}" in files
        assert any(f"examples/{name}." in f for f in files)


def test_attached_cdxml_is_a_byte_preserving_round_trip(tmp_path):
    pytest.importorskip("pypdfium2")
    src = GALLERY / "overview.pdf"
    out = tmp_path / "demo"
    result = recover(src, out)
    assert result["status"] == "recovered" and len(result["entries"]) == 2
    expected = {(GALLERY / name).read_bytes() for name in ["levodopa.cdxml", "replica.cdxml"]}
    assert all(r["byte_preserved"] for r in result["entries"])
    paths = [out / row["file"] for row in result["entries"]]
    assert {p.read_bytes() for p in paths} == expected
    assert sorted(len(read_spec(p).molecules) for p in paths) == [1, 2]


def test_published_metrics_and_source_fingerprint():
    example = Blueprint.model_validate_json((GALLERY / "recipe.json").read_bytes())
    assert (
        example.source_sha256
        == hashlib.sha256((GALLERY / "reference.pdf").read_bytes()).hexdigest()
    )
    data = json.loads((GALLERY / "comparison.json").read_bytes())
    for name in ("README.zh-CN.md", "README.md", "index.html"):
        doc = (ROOT / name).read_text(encoding="utf8")
        for key in ["stroke_f1", "exact_ink_iou"]:
            assert f"{data[key]:.3f}" in doc


def test_standalone_placement_exercise():
    raw = (GALLERY / "practice.html").read_text(encoding="utf8")
    source = (GALLERY / "levodopa.png").read_bytes()
    assert 'src="reference.png"' not in raw
    assert raw.count(base64.b64encode(source).decode("ascii")) == 2
    assert hashlib.sha256(source).hexdigest() in raw


@pytest.mark.skipif(not shutil.which("node"), reason="Optional Node.js exercise check")
def test_published_exercise_export(tmp_path):
    file = tmp_path / "traced.json"
    subprocess.run(
        [
            shutil.which("node"),
            ROOT / "tests/trace_ui.cjs",
            GALLERY / "practice.html",
            file,
            "exercise",
        ],
        check=True,
        timeout=12,
    )
    recipe = Blueprint.model_validate_json(file.read_bytes())
    row = recipe.molecules[0]
    assert row.anchor_atoms == [0, 7] and len(row.points) == 14
    check_order(row, resolve(row.identity()).mol)
