"""Create an isolated interpreter beside SKILL.md, using the runner's PEP 723 requirements."""

import argparse
import json
import os
import subprocess
import sys
import tomllib
import venv
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mcp", action="store_true", help="Include the optional local MCP layer")
    p.add_argument(
        "--config", type=Path, help="Print stdio settings for a dedicated output root and exit"
    )
    p.add_argument("--engine", choices=["portable", "native", "auto"], default="portable")
    args = p.parse_args()
    runner = Path(__file__).resolve().with_name("draw.py")
    base = runner.parents[1] / ".venv"
    python = base / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    if args.config:
        if not python.is_file():
            p.error("Run setup_env.py --mcp first")
        subprocess.run([str(python), "-c", "import mcp.server.fastmcp"], check=True)
        cmd = {
            "command": str(python),
            "args": [
                str(runner),
                "mcp",
                "--root",
                str(args.config.expanduser().resolve()),
                "--engine",
                args.engine,
            ],
        }
        print(json.dumps({"mcpServers": {"molquill": cmd}}, indent=2, ensure_ascii=True))
        return
    if base.is_symlink() or (base.exists() and not (base / ".molquill").is_file()):
        p.error("Refusing to use an unrelated .venv")
    if not python.is_file():
        base.mkdir(exist_ok=True)
        (base / ".molquill").touch()
        venv.create(base, with_pip=False)
    lines = runner.read_text(encoding="utf-8").splitlines()
    meta = tomllib.loads(
        "\n".join(
            s.removeprefix("# ")
            for s in lines[lines.index("# /// script") + 1 : lines.index("# ///")]
        )
    )
    deps = meta["dependencies"]
    if args.mcp:
        deps.append("mcp>=1.18,<2")
    subprocess.run(
        [
            sys.executable,
            "-m",
            "pip",
            "--python",
            str(python),
            "install",
            "--disable-pip-version-check",
            "--only-binary=:all:",
            *deps,
        ],
        check=True,
    )
    subprocess.run([str(python), str(runner), "doctor"], check=True)
    print(json.dumps({"python": str(python), "script": str(runner)}))


if __name__ == "__main__":
    main()
