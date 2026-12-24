"""Make an offline trace exercise using the original L-DOPA rendering. Run with the package installed."""

import argparse
import base64
from pathlib import Path

from molquill.capture import capture
from molquill.replica import Blueprint, Region
from molquill.trace_editor import editor

ROOT = Path(__file__).resolve().parents[1]


def example():
    source = ROOT / "gallery/levodopa.png"
    recipe = Blueprint(
        molecules=[Region(name="levodopa")], style="studio", bond=18.0, stroke=0.8, font=10.3
    )
    text = editor(capture(source), recipe).decode("utf8")
    inline = "data:image/png;base64," + base64.b64encode(source.read_bytes()).decode("ascii")
    hint = """<div class="rail"><strong>左旋多巴练习　·　从 2 个原子开始</strong>
<p>选中 0，在原图蓝色 N 的中心点一下。再选 7，点最右边红色 O 的中心。选择“拟合剩余原子”，观察 1 号手性中心、苯环和羧基的位置。若有偏差，选中对应编号后重新定位。</p>
<a style="color:#00675c" href="SOURCE" download="levodopa.png">保存练习原图 levodopa.png ↓</a>　<span class="small">完成后将原图和导出的 traced.json 放在同一文件夹。</span></div>"""
    return (
        text.replace('src="reference.png"', f'src="{inline}"')
        .replace(
            '<div class="grid">',
            hint.replace("SOURCE", inline) + '<div class="grid" style="margin-top:16px">',
            1,
        )
        .replace("原图文件", "levodopa.png")
        .replace("MolQuill · 原子定位", "MolQuill · 左旋多巴定位练习")
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, help="New HTML exercise file")
    out = p.parse_args().out
    with out.open("x", encoding="utf8", newline="\n") as f:
        f.write(example())
