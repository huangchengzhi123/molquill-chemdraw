"""Keep the public examples, documentation and chemical drawings in sync."""

import re
from pathlib import Path

import pytest
from molquill.chemistry import prepare
from molquill.pipeline import plan
from molquill.readers import read_spec
from molquill.schema import Figure
from molquill.verify import inspect_xml
from PIL import Image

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
]


@pytest.mark.parametrize("doc", DOCS, ids=lambda f: f.relative_to(ROOT).as_posix())
def test_relative_links_and_json_recipes(doc):
    text = doc.read_text(encoding="utf-8")
    prose = re.sub(r"`{3}.*?`{3}|`[^`]*`", "", text, flags=re.DOTALL)
    for url in re.findall(r"\]\(([^ )]+)\)", prose):
        if "://" not in url and not url.startswith("#"):
            linked = (doc.parent / url.split("#", 1)[0]).resolve()
            assert linked.is_relative_to(ROOT) and linked.is_file(), url
    for sample in re.findall(r"```json\n(.*?)```", text, flags=re.DOTALL):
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
    report = inspect_xml(base.with_suffix(".cdxml").read_bytes(), entries, page)
    assert report["structures"] == sum(e.mol is not None for e in prepare(figure))
    with Image.open(base.with_suffix(".png")) as image:
        assert max(image.size) == 1800
        image.verify()
