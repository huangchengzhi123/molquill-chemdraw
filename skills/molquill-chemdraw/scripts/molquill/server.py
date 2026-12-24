"""Local MCP surface. Tools take structures, never file paths or remote URLs."""

import argparse
import re
from pathlib import Path
from threading import Lock

from mcp.server.fastmcp import FastMCP, Image
from mcp.types import ToolAnnotations

from .chemistry import lookup
from .cli import doctor
from .pipeline import check_folder, draw, plan
from .schema import Backend, Figure

READ = ToolAnnotations(readOnlyHint=True, destructiveHint=False, openWorldHint=False)
WRITE = ToolAnnotations(
    readOnlyHint=False, destructiveHint=False, idempotentHint=False, openWorldHint=False
)


def destination(root: Path, slug: str) -> Path:
    if not re.fullmatch(r"[^\W_][\w-]{0,55}", slug) or re.fullmatch(
        r"(?i)con|prn|aux|nul|com[0-9¹²³]|lpt[0-9¹²³]", slug
    ):
        raise ValueError("Choose a short folder name using letters, digits, hyphens or underscores")
    p = root / slug
    if p.is_symlink() or p.resolve() != p:
        raise ValueError("No linked output folders")
    return p


def create_server(root: Path, engine: Backend = "portable"):
    root = root.expanduser().resolve()
    root.mkdir(exist_ok=True, parents=True)
    api = FastMCP(
        "MolQuill",
        log_level="WARNING",
        instructions=(
            "Draw editable chemical structures in a dedicated local output directory. "
            "Use the exact molecule identity supplied. Names use the offline catalogue. "
            "Do not invent stereochemistry or turn formula-only requests into molecular graphs."
        ),
    )
    created = set()
    lock = Lock()

    @api.tool(annotations=READ)
    def molquill_status() -> dict:
        """Check local format support and the configured engine without opening ChemDraw."""
        return {**doctor(), "engine": engine}

    @api.tool(annotations=READ)
    def lookup_compound(name: str) -> dict:
        """Resolve an exact English or Chinese name or cid:number using only the offline catalogue."""
        return lookup(name)

    @api.tool(annotations=READ)
    def plan_figure(spec: Figure) -> dict:
        """Check structure identity, omitted stereochemistry, layout and balance without saving."""
        return plan(spec)[-1]

    @api.tool(annotations=WRITE)
    def draw_figure(slug: str, spec: Figure, pixels: int = 1600) -> dict:
        """Create a fresh named drawing bundle. Pass molecules or steps. Use an unused simple slug."""
        with lock:
            result = draw(spec, destination(root, slug), engine, pixels)
            created.add(slug)
            return result

    def current(slug):
        if slug not in created:
            raise ValueError("Only figures created during this connection can be opened")
        return destination(root, slug)

    @api.tool(annotations=READ)
    def check_figure(slug: str) -> dict:
        """Recheck serialized output for a drawing made during this connection."""
        return check_folder(current(slug))

    @api.tool(annotations=READ)
    def preview_figure(slug: str) -> Image:
        """Return the verified PNG of a drawing created during this connection to the client."""
        path = current(slug)
        check_folder(path)
        return Image(data=(path / "figure.png").read_bytes(), format="png")

    return api


def serve(root: Path, engine: Backend = "portable"):
    create_server(root, engine).run(transport="stdio")


def main():
    p = argparse.ArgumentParser(description="Start MolQuill on standard input/output")
    p.add_argument("--root", type=Path, required=True, help="Dedicated drawing output directory")
    p.add_argument("--engine", choices=["portable", "auto", "native"], default="portable")
    args = p.parse_args()
    serve(args.root, args.engine)


if __name__ == "__main__":
    main()
