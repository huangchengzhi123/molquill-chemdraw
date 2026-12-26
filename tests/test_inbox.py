"""Opt-in MCP reference access stays in a dedicated directory and binds to one session."""

import asyncio
import json
import os
import shutil
import sys
from pathlib import Path

import pytest
from molquill.optics import status
from PIL import Image, ImageDraw

ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / "skills/molquill-chemdraw/scripts/draw.py"
GALLERY = ROOT / "gallery"


def test_inbox_boundaries(tmp_path):
    pytest.importorskip("mcp")
    from molquill.server import create_server, reference

    folder = (tmp_path / "in").resolve()
    folder.mkdir()
    for n in [
        "../else.png",
        r"..\else.png",
        "name.json",
        "NUL.png",
        "file..png",
        "con.x.pdf",
        "LPT1.PDF",
        r"C:\bad.png",
        "https://host/p.png",
        "test.png:alt",
        ".env",
        "file.py",
        "__name__.pdf",
        "todo.png.exe",
        "does-not-exist.png",
    ]:
        with pytest.raises(ValueError):
            reference(folder, n)
    ok = folder / "图 1.2 (A).png"
    ok.write_bytes(b"local")
    assert reference(folder, ok.name) == ok
    with pytest.raises(ValueError):
        create_server(folder, inbox=folder)
    with pytest.raises(ValueError):
        create_server(folder / "child", inbox=folder)
    with pytest.raises(ValueError):
        create_server(tmp_path, inbox=folder)
    try:
        os.link(ok, folder / "alias.png")
    except OSError:
        return
    with pytest.raises(ValueError):
        reference(folder, ok.name)


@pytest.mark.parametrize(
    "job,engine",
    [
        ("manual", "portable"),
        pytest.param("optical", "portable", marks=pytest.mark.optical),
        pytest.param("optical", "native", marks=[pytest.mark.optical, pytest.mark.native]),
    ],
)
def test_stdio_with_inbox(tmp_path, job, engine):
    pytest.importorskip("cv2")
    pytest.importorskip("pypdfium2")
    pytest.importorskip("mcp")
    if job == "optical" and not status()["installed"]:
        pytest.skip("Needs MolVec")
    if engine == "native" and os.environ.get("MOLQUILL_TEST_NATIVE") != "1":
        pytest.skip("Native opt-in required")
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    inbox = tmp_path / "in"
    inbox.mkdir()
    shutil.copyfile(GALLERY / "overview.pdf", inbox / "sample.pdf")
    output = tmp_path / "figures"
    if job == "manual":
        name = "drawing.png"
        im = Image.new("RGB", (540, 270), "white")
        ImageDraw.Draw(im).line([(110, 175), (220, 110), (330, 175)], fill="black", width=5)
        im.save(inbox / name)
        recipe = {
            "molecules": [{"smiles": "CCC", "points": [[0.2, 0.65], [0.4, 0.41], [0.6, 0.65]]}]
        }
    else:
        name = "source.pdf"
        shutil.copyfile(GALLERY / "reference.pdf", inbox / name)
        recipe = json.loads((GALLERY / "recipe.json").read_bytes())

    async def run():
        params = StdioServerParameters(
            command=sys.executable,
            args=[
                "-B",
                str(RUNNER),
                "mcp",
                "--root",
                str(output),
                "--inbox",
                str(inbox),
                "--engine",
                engine,
            ],
        )
        async with stdio_client(params) as (read, write), ClientSession(read, write) as session:
            await session.initialize()
            manifest = await session.list_tools()
            assert len(manifest.tools) == 13
            calls = [
                ("recover_reference", {"filename": "sample.pdf", "slug": "recover"}),
                (
                    "annotate_reference",
                    {
                        "filename": name,
                        "slug": "suggest",
                        "recipe": {"molecules": recipe["molecules"]},
                    },
                ),
                ("preview_reference", {"slug": "suggest"}),
                ("trace_reference", {"filename": name, "slug": "position", "recipe": recipe}),
                ("scan_reference", {"filename": name, "slug": "scan"}),
                ("preview_reference", {"slug": "scan"}),
                ("replicate_figure", {"filename": name, "recipe": recipe, "slug": "paper"}),
                ("check_figure", {"slug": "paper"}),
                ("preview_differences", {"slug": "paper"}),
                ("preview_figure", {"slug": "paper"}),
            ]
            for tool, args in calls:
                res = await session.call_tool(tool, args)
                assert not res.isError, res
                if tool == "replicate_figure":
                    trial = json.loads(res.content[0].text)
                    assert trial["engine"] == engine
                    if engine == "native":
                        assert trial["checks"]["native"]["binary_graph_check"]
                if tool == "recover_reference":
                    assert (
                        "SMILES" not in res.content[0].text
                        and "first_isomeric_smiles" not in res.content[0].text
                    )
                    assert len(list((output / "recover").glob("*.cdxml"))) == 2
                if tool == "annotate_reference" and job == "optical":
                    assert "Aspirin" not in res.content[0].text
                    assert "Aspirin" in (output / "suggest/draft.json").read_text(encoding="utf8")
                if tool == "trace_reference":
                    assert (output / "position/trace.html").is_file()
                if "preview_" in tool:
                    assert res.content[0].mimeType == "image/png"
            for tool, bad in [
                ("recover_reference", {"filename": "../outside.pdf", "slug": "other"}),
                ("annotate_reference", {"filename": name, "recipe": recipe, "slug": "../else"}),
                ("trace_reference", {"filename": name, "recipe": recipe, "slug": "position"}),
                ("scan_reference", {"filename": "../outside.pdf", "slug": "new"}),
                ("preview_reference", {"slug": "paper"}),
                ("preview_figure", {"slug": "scan"}),
                ("replicate_figure", {"filename": name, "recipe": recipe, "slug": "../escape"}),
            ]:
                assert (await session.call_tool(tool, bad)).isError
            with (output / "scan/grid.png").open("ab") as f:
                f.write(b"changed")
            assert (await session.call_tool("preview_reference", {"slug": "scan"})).isError
            assert sorted(p.name for p in output.iterdir()) == [
                "paper",
                "position",
                "recover",
                "scan",
                "suggest",
            ]

    asyncio.run(asyncio.wait_for(run(), timeout=180 if engine == "native" else 90))
