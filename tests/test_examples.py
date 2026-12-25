"""Keep the public examples, documentation and chemical drawings in sync."""

import hashlib
import json
import re
from pathlib import Path

import pytest
from molquill.chemistry import prepare
from molquill.pipeline import plan
from molquill.readers import read_spec
from molquill.schema import Figure
from molquill.verify import inspect_xml
from PIL import Image
from rdkit import rdBase

ROOT = Path(__file__).resolve().parents[1]
SKILL = ROOT / "skills" / "molquill-chemdraw"
DOCS = [
    ROOT / "README.md",
    ROOT / "README.zh-CN.md",
    ROOT / "PROMPT.md",
    ROOT / "gallery" / "README.md",
    SKILL / "SKILL.md",
    SKILL / "references" / "figures.md",
    SKILL / "references" / "runtime.md",
    SKILL / "references" / "paper.md",
]


@pytest.mark.parametrize("doc", DOCS, ids=lambda f: f.relative_to(ROOT).as_posix())
def test_relative_links_and_json_recipes(doc, tmp_path):
    text = doc.read_text(encoding="utf-8")
    prose = re.sub(r"`{3}.*?`{3}|`[^`]*`", "", text, flags=re.DOTALL)
    for url in re.findall(r"\]\(([^ )]+)\)", prose):
        if "://" not in url and not url.startswith("#"):
            linked = (doc.parent / url.split("#", 1)[0]).resolve()
            assert linked.is_relative_to(ROOT) and linked.is_file(), url
    for sample in re.findall(r"```json\n(.*?)```", text, flags=re.DOTALL):
        if doc.name == "paper.md":
            if "source_cdxml_sha256" in json.loads(sample):
                from molquill.crosscheck import References, crosscheck
                from molquill.pipeline import draw
                from molquill.schema import Item

                target = tmp_path / "ethanol"
                draw(Figure(molecules=[Item(smiles="CCO")]), target, "portable")
                digest = hashlib.sha256((target / "figure.cdxml").read_bytes()).hexdigest()
                refs = References.model_validate_json(
                    sample.replace("<64 lowercase hex characters from inventory.json>", digest)
                )
                checked = crosscheck(target, refs)
                assert checked["ok"] and len(checked["comparisons"]) == 2
                continue
            from molquill.replica import Blueprint

            recipe = Blueprint.model_validate_json((ROOT / "gallery/recipe.json").read_bytes())
            assert Blueprint.model_validate_json(sample) == recipe.model_copy(
                update={"source_sha256": None}
            )
            continue
        figure = Figure.model_validate_json(sample)
        assert plan(figure)[-1]["entries"]


@pytest.mark.parametrize("src", sorted((ROOT / "examples").glob("*.*")), ids=lambda f: f.stem)
def test_editable_gallery_matches_examples(src):
    figure = read_spec(src)
    if src.name == "chinese.csv":
        figure.columns = 3
        figure.title = "常见化合物"
        figure.show_formula = True
    entries, page, _, _ = plan(figure)
    base = ROOT / "gallery" / src.stem
    stored = json.loads((base.parent / "manifest.json").read_bytes())[src.stem]
    for ext in (".cdxml", ".png"):
        assert hashlib.sha256(base.with_suffix(ext).read_bytes()).hexdigest() == stored[ext[1:]]
    report = inspect_xml(
        base.with_suffix(".cdxml").read_bytes(),
        entries,
        page,
        compare_layout=stored["rdkit"] == rdBase.rdkitVersion,
    )
    assert report["structures"] == sum(e.mol is not None for e in prepare(figure))
    with Image.open(base.with_suffix(".png")) as image:
        assert max(image.size) == 1800
        image.verify()
