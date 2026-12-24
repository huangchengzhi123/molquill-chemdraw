"""Install a fresh project or user skill without changing any AI client's settings."""

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

NAME = "molquill-chemdraw"
SOURCE = Path(__file__).resolve().parent / "skills" / NAME


def target(args):
    if args.skills_dir:
        return args.skills_dir.expanduser().resolve() / NAME
    base = Path.home() if args.scope == "user" else Path.cwd()
    folder = {
        "codex": ".agents",
        "gemini": ".agents",
        "shared": ".agents",
        "cursor": ".cursor",
        "claude": ".claude",
        "copilot": ".github" if args.scope == "project" else ".copilot",
    }[args.client]
    return base / folder / "skills" / NAME


def main():
    p = argparse.ArgumentParser(description=__doc__)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--client", choices=["codex", "claude", "gemini", "cursor", "copilot", "shared"]
    )
    group.add_argument("--skills-dir", type=Path, help="Explicit parent skills directory")
    p.add_argument("--scope", choices=["project", "user"], default="project")
    modes = p.add_mutually_exclusive_group()
    modes.add_argument(
        "--without-env", action="store_true", help="Copy only. Use an existing Python or uv."
    )
    modes.add_argument(
        "--mcp", action="store_true", help="Also install the MCP SDK in the isolated environment"
    )
    p.add_argument(
        "--paper",
        action="store_true",
        help="Install PDF/image recognition including the pinned MolVec release",
    )
    p.add_argument("--jar", type=Path, help="Use a local pinned MolVec JAR with --paper")
    args = p.parse_args()
    if args.without_env and args.paper:
        p.error("--without-env and --paper cannot be combined")
    if args.jar and not args.paper:
        p.error("--jar requires --paper")
    dst = target(args)
    if dst.exists() or dst.is_symlink() or SOURCE in dst.parents:
        p.error(
            "Choose a new destination outside the source skill. Existing skills are never overwritten."
        )
    allowed = {".py", ".md", ".yaml", ".json", ".txt"}
    paths = []
    for file in SOURCE.rglob("*"):
        rel = file.relative_to(SOURCE)
        if any(
            part.startswith(".") or part == "__pycache__" or part.endswith(".egg-info")
            for part in rel.parts
        ):
            continue
        if not file.is_symlink() and file.is_file() and file.suffix in allowed:
            paths.append(rel)
    dst.mkdir(parents=True, exist_ok=False)
    for rel in sorted(paths):
        (dst / rel).parent.mkdir(parents=True, exist_ok=True)
        with (dst / rel).open("xb") as dest, (SOURCE / rel).open("rb") as src:
            shutil.copyfileobj(src, dest)
    shutil.copyfile(SOURCE.parents[1] / "LICENSE", dst / "LICENSE")
    print(json.dumps({"skill": str(dst), "files": len(paths) + 1}), flush=True)
    if not args.without_env:
        command = [sys.executable, str(dst / "scripts" / "setup_env.py")]
        if args.mcp:
            command.append("--mcp")
        if args.paper:
            command.append("--paper")
        if args.jar:
            command.extend(["--jar", str(args.jar.expanduser().resolve())])
        subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
