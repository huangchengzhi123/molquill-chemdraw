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
        "--paper",
        action="store_true",
        help="Install local recognition tools and fetch the pinned MolVec release",
    )
    p.add_argument("--jar", type=Path, help="Local MolVec JAR instead of a download, with --paper")
    p.add_argument(
        "--config", type=Path, help="Print stdio settings for a dedicated output root and exit"
    )
    p.add_argument("--engine", choices=["portable", "native", "auto"], default="portable")
    p.add_argument(
        "--inbox", type=Path, help="Opt in with --config to reading named files in a separate inbox"
    )
    args = p.parse_args()
    if args.inbox and not args.config:
        p.error("--inbox is for --config only")
    if args.jar and not args.paper:
        p.error("--jar requires --paper")
    if args.config and (args.jar or args.paper):
        p.error("Finish --paper setup before generating a configuration")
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
        if args.inbox:
            cmd["args"].extend(["--inbox", str(args.inbox.expanduser().resolve(strict=True))])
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
    if args.paper:
        deps.extend(
            [
                "pdfplumber>=0.11.5,<0.12",
                "pypdfium2>=4.30,<6",
                "opencv-python-headless>=4.10,<6",
                "jdk4py>=21,<22",
            ]
        )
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
    if args.paper:
        command = [str(python), str(runner), "setup-paper"]
        if args.jar:
            command.extend(["--jar", str(args.jar.expanduser().resolve())])
        subprocess.run(command, check=True)
    subprocess.run([str(python), str(runner), "doctor"], check=True)
    print(json.dumps({"python": str(python), "script": str(runner)}))


if __name__ == "__main__":
    main()
