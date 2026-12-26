"""Smoke tests for the copy installer and the MCP stdio transport."""

import asyncio
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
NAME = "molquill-chemdraw"
SKILL = ROOT / "skills" / NAME


@pytest.mark.parametrize(
    "client,folder",
    [
        ("codex", ".agents"),
        ("claude", ".claude"),
        ("gemini", ".agents"),
        ("copilot", ".github"),
        ("cursor", ".cursor"),
    ],
)
def test_installer_creates_new_project_skill(tmp_path, client, folder):
    args = [sys.executable, str(ROOT / "install.py"), "--client", client, "--without-env"]
    subprocess.run(args, check=True, cwd=tmp_path, capture_output=True)
    target = tmp_path / folder / "skills" / NAME
    assert (target / "SKILL.md").read_bytes() == (SKILL / "SKILL.md").read_bytes()
    assert (target / "LICENSE").is_file()
    assert (target / "references" / "figures.md").is_file()
    assert (target / "scripts" / "molquill" / "names.json").is_file()
    assert (target / "scripts" / "trial.py").is_file()
    assert not (target / ".venv").exists()
    preserve = target / "SKILL.md"
    preserve.write_text("local changes", encoding="utf-8")
    assert subprocess.run(args, cwd=tmp_path, capture_output=True).returncode != 0
    assert preserve.read_text(encoding="utf-8") == "local changes"


def test_skill_runner_outside_repository(tmp_path):
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    result = subprocess.run(
        [
            sys.executable,
            str(SKILL / "scripts" / "draw.py"),
            "draw",
            "--sequence",
            "GFPAGL",
            "--cyclic",
            "--out",
            "ring",
            "--engine",
            "portable",
        ],
        check=True,
        capture_output=True,
        cwd=tmp_path,
        env=env,
    )
    assert json.loads(result.stdout)["structures"] == 1
    assert (tmp_path / "ring" / "figure.cdxml").is_file()


def test_mcp_rejects_unsafe_output_names(tmp_path):
    pytest.importorskip("mcp")
    from molquill.server import destination

    for name in [
        "../output",
        "/etc",
        "NUL",
        "COM1",
        r"bad\name",
        "C:file",
        "foo.bar",
        "a/b",
        "..",
        "CON",
    ]:
        with pytest.raises(ValueError):
            destination(tmp_path.resolve(), name)
    assert destination(tmp_path.resolve(), "氨基酸_1").name == "氨基酸_1"


@pytest.mark.parametrize("engine", ["portable", pytest.param("native", marks=pytest.mark.native)])
def test_stdio(tmp_path, engine):
    pytest.importorskip("mcp")
    if engine == "native" and os.environ.get("MOLQUILL_TEST_NATIVE") != "1":
        pytest.skip("Native opt-in required")
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    async def exchange():
        params = StdioServerParameters(
            command=sys.executable,
            args=["-B", str(SKILL / "scripts" / "draw.py"), "mcp", "--root", str(tmp_path)]
            + (["--engine", "native"] if engine == "native" else []),
        )
        async with stdio_client(params) as (read, write), ClientSession(read, write) as session:
            await session.initialize()
            tools = await session.list_tools()
            assert {t.name for t in tools.tools} == {
                "draw_figure",
                "preview_figure",
                "plan_figure",
                "lookup_compound",
                "check_figure",
                "molquill_status",
            }
            spec = {"molecules": [{"name": "咖啡因", "label": "Caffeine"}], "show_formula": True}
            for name, args in [
                ("molquill_status", {}),
                ("lookup_compound", {"name": "咖啡因"}),
                ("plan_figure", {"spec": spec}),
                ("draw_figure", {"spec": spec, "slug": "demo", "pixels": 560}),
                ("check_figure", {"slug": "demo"}),
                ("preview_figure", {"slug": "demo"}),
            ]:
                res = await session.call_tool(name, args)
                assert not res.isError, res
                if name == "draw_figure":
                    result = json.loads(res.content[0].text)
                    assert result["engine"] == engine
                    if engine == "native":
                        assert result["checks"]["native"]["binary_graph_check"]
                        assert (tmp_path / "demo/figure.cdx").is_file()
                if name == "preview_figure":
                    assert res.content[0].type == "image"
                    assert res.content[0].mimeType == "image/png"
            for name, args in [
                ("draw_figure", {"slug": "demo", "spec": spec}),
                ("preview_figure", {"slug": "unrelated"}),
                ("draw_figure", {"slug": "../outside", "spec": spec}),
                ("plan_figure", {"spec": {"molecules": [{"path": "evil"}]}}),
            ]:
                assert (await session.call_tool(name, args)).isError
            assert sorted(p.name for p in tmp_path.iterdir()) == ["demo"]

    asyncio.run(asyncio.wait_for(exchange(), timeout=150 if engine == "native" else 60))
