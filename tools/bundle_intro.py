"""Create a standalone, offline copy of the Chinese interactive gallery."""

import argparse
import base64
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MIME = {
    ".html": "text/html;charset=utf-8",
    ".png": "image/png",
    ".svg": "image/svg+xml",
    ".cdxml": "application/octet-stream",
    ".pdf": "application/pdf",
    ".csv": "text/csv",
    ".json": "application/json",
}


def bundle():
    page = (ROOT / "index.html").read_text(encoding="utf-8")
    fixed = re.findall(r'(?:src|href)="((?:gallery|examples)/[\w-]+\.\w+)"', page)
    tabs = re.findall(r'data-example="([a-z]+)"', page)
    if len(set(tabs)) != 9 or page.count("{/*INLINE_ASSETS*/}") != 1:
        raise ValueError("Unexpected page layout")
    assets = set(fixed)
    for sample in tabs:
        assets.update(
            {
                f"gallery/{sample}.png",
                f"gallery/{sample}.cdxml",
                f"examples/{sample}." + ("csv" if sample == "chinese" else "json"),
            }
        )
    assets.update({"gallery/overlay.png", "gallery/differences.png"})
    embedded = {}
    for name in sorted(assets):
        f = ROOT / name
        if f.is_symlink() or not f.resolve().is_relative_to(ROOT):
            raise ValueError(f"Unexpected path: {name}")
        embedded[name] = f"data:{MIME[f.suffix]};base64," + base64.b64encode(f.read_bytes()).decode(
            "ascii"
        )
    for name in set(fixed):
        page = page.replace('"' + name + '"', '"' + embedded[name] + '"')
    return page.replace("{/*INLINE_ASSETS*/}", json.dumps(embedded, separators=(",", ":")))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New HTML file")
    args = parser.parse_args()
    result = bundle()
    with args.out.open("x", encoding="utf-8", newline="\n") as f:
        f.write(result)
    print(f"Saved {args.out.name} with all assets embedded.")


if __name__ == "__main__":
    main()
