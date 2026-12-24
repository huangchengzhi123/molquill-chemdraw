"""Render in staging and deliver only verified files. Never replace a user's original."""

import hashlib
import json
import tempfile
from pathlib import Path
from typing import Any

from rdkit import rdBase

from . import __version__, cdxml, native, preview
from .chemistry import balance, prepare
from .geometry import arrange
from .layout import layout
from .schema import Backend, Figure
from .verify import Mismatch, _compare, decode, inspect_native, inspect_xml


def json_bytes(value) -> bytes:
    return (json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def plan(spec: Figure):
    entries = prepare(spec)
    steps = balance(spec, entries)
    arrange(entries, spec.align, scheme=bool(spec.steps), highlight_changes=spec.highlight_changes)
    page = layout(spec, entries)
    doc = cdxml.render(page)
    xml = inspect_xml(doc, entries, page)
    notes = [f"Item {i}: {msg}" for i, e in enumerate(entries, 1) for msg in e.warnings]
    for s in steps:
        if s["balanced"] is not True:
            notes.append(
                f"Step {s['step']}: incomplete or unverified atom/charge balance. "
                "See balance for explicit components."
            )
    result = {
        "version": __version__,
        "rdkit": rdBase.rdkitVersion,
        "style": spec.style,
        "entries": [e.summary() for e in entries],
        "balance": steps,
        "checks": {"cdxml": xml},
        "warnings": notes,
    }
    return entries, page, doc, result


def draw(spec: Figure, out: Path, engine: Backend = "auto", pixels=1800) -> dict[str, Any]:
    if engine not in ("auto", "native", "portable"):
        raise ValueError("engine must be auto, portable or native")
    if not 480 <= pixels <= 4800:
        raise ValueError("pixels must be 480–4800")
    if out.exists() or out.is_symlink():
        raise FileExistsError("Output exists. Choose a new folder to preserve earlier work.")
    entries, page, doc, report = plan(spec)
    files = {
        "figure.cdxml": doc,
        "source.json": json_bytes(spec.model_dump(exclude_defaults=True, mode="json")),
    }
    report["engine"] = "portable"
    if engine != "portable":
        ready, reason = native.availability()
        if not ready:
            if engine == "native":
                raise RuntimeError(reason)
            report["warnings"].append("Portable output. " + reason)
        else:
            # Desktop applications can have limited Unicode or long-path support.
            # Pass a fresh, short staging filename, never the input path.
            with tempfile.TemporaryDirectory(prefix="mq-") as tmp:
                stage = Path(tmp)
                (stage / "figure.cdxml").write_bytes(doc)
                native.export(stage, len(page.graphs) == 1)
                report["checks"]["native"] = inspect_native(stage, entries, page, doc)
                svg = preview.native((stage / "export.svg").read_bytes(), page)
                files["figure.cdx"] = (stage / "figure.cdx").read_bytes()
                report["engine"] = "native"
    if report["engine"] == "portable":
        svg = preview.portable(page)
    files["figure.svg"] = svg
    files["figure.png"], report["checks"]["preview"] = preview.raster(svg, pixels)
    report["sha256"] = {name: _digest(data) for name, data in files.items()}
    files["report.json"] = json_bytes(report)
    out.mkdir(parents=True, exist_ok=False)
    for name, data in files.items():
        with (out / name).open("xb") as f:
            f.write(data)
    return {
        "ok": True,
        "engine": report["engine"],
        "structures": len(page.graphs),
        "path": str(out.resolve()),
        "files": list(files),
        "warnings": report["warnings"],
        "checks": report["checks"],
    }


def check_folder(out: Path):
    """Verify a delivered bundle against its local spec and original checksums."""
    if out.is_symlink():
        raise ValueError("Select a regular output folder")

    def read(name):
        path = out / name
        if path.is_symlink() or not path.is_file() or path.stat().st_size > 40_000_000:
            raise ValueError(f"Expected a regular generated {name} under 40 MB")
        return path.read_bytes()

    report = json.loads(read("report.json"))
    files = {"figure.cdxml", "figure.svg", "figure.png", "source.json"}
    if report.get("engine") == "native":
        files.add("figure.cdx")
    elif report.get("engine") != "portable":
        raise Mismatch("Invalid engine in report")
    if set(report.get("sha256", {})) != files:
        raise Mismatch("Unexpected manifest")
    data = {name: read(name) for name in files}
    for name, content in data.items():
        if _digest(content) != report["sha256"][name]:
            raise Mismatch(f"{name} differs from the recorded output")
    spec = Figure.model_validate_json(data["source.json"])
    entries = prepare(spec)
    arrange(entries, spec.align, scheme=bool(spec.steps), highlight_changes=spec.highlight_changes)
    page = layout(spec, entries)
    current = inspect_xml(data["figure.cdxml"], entries, page)
    expect = [e.expected for e in entries if e.mol is not None]
    binary = False
    if expect and "figure.cdx" in data:
        from rdkit import Chem

        if getattr(Chem, "HasChemDrawCDXSupport", lambda: False)():
            _compare(decode(data["figure.cdx"], binary=True), expect, "Saved CDX")
            binary = True
    return {
        "ok": True,
        "hashes_checked": len(files),
        "cdxml": current,
        "binary_graph_check": binary,
        "native_app_run_now": False,
    }
