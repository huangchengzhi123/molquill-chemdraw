"""Render in staging and deliver only verified files. Never replace a user's original."""

import hashlib
import json
from pathlib import Path
from typing import Any

from rdkit import rdBase

from . import __version__, cdxml, native, preview
from .chemistry import balance, prepare
from .geometry import arrange
from .layout import layout
from .schema import Backend, Figure
from .scratch import temporary
from .verify import Mismatch, _compare, decode, inspect_native, inspect_xml


def json_bytes(value) -> bytes:
    return (json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _page(spec, entries):
    if spec.canvas:
        from .canvas import place

        return place(spec, entries)
    arrange(entries, spec.align, scheme=bool(spec.steps), highlight_changes=spec.highlight_changes)
    return layout(spec, entries)


def plan(spec: Figure):
    entries = prepare(spec)
    steps = balance(spec, entries)
    page = _page(spec, entries)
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
            with temporary(prefix="mq-") as tmp:
                stage = Path(tmp)
                (stage / "figure.cdxml").write_bytes(doc)
                native.export(stage, len(page.graphs) == 1)
                report["checks"]["native"] = inspect_native(stage, entries, page, doc)
                inferred = report["checks"]["native"]["unassigned_arrows_with_inferred_roles"]
                if inferred:
                    report["warnings"].append(
                        f"ChemDraw inferred unverified reaction roles on {len(inferred)} unassigned arrows in CDX. "
                        "Review the native report or use CDXML for the declared roles only."
                    )
                svg = preview.native((stage / "export.svg").read_bytes(), page)
                files["figure.cdx"] = (stage / "figure.cdx").read_bytes()
                report["engine"] = "native"
    if report["engine"] == "portable":
        svg = preview.portable(page)
        if spec.canvas:
            svg = preview.trim_canvas(svg, page)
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


def check_folder(out: Path, *, _second=False, _sites=None):
    """Verify a delivered bundle against its local spec and original checksums."""
    if out.is_symlink():
        raise ValueError("Select a regular output folder")

    def read(name):
        path = out / name
        limit = 112_000_000 if name == "reference.png" else 40_000_000
        if path.is_symlink() or not path.is_file() or path.stat().st_size > limit:
            raise ValueError(f"Expected a regular generated {name} up to {limit // 1_000_000} MB")
        return path.read_bytes()

    report = json.loads(read("report.json"))
    files = {"figure.cdxml", "figure.svg", "figure.png", "source.json"}
    if report.get("engine") == "native":
        files.add("figure.cdx")
    elif report.get("engine") != "portable":
        raise Mismatch("Invalid engine in report")
    if set(report.get("sha256", {})) != files:
        raise Mismatch("Unexpected manifest")
    extra = set()
    if "replication" in report:
        extra = {
            "reference.png",
            "blueprint.json",
            "recognition.json",
            "original.png",
            "redraw.png",
            "overlay.png",
            "differences.png",
            "review.html",
            "comparison.json",
        }
        if "stereochemistry" in report["replication"]:
            extra.update({"stereo.json", "stereo.html"})
        sums = report["replication"].get("sha256", {})
        if set(sums) != extra:
            raise Mismatch("Unexpected replica manifest")
        for name in sorted(extra):
            if _digest(read(name)) != sums[name]:
                raise Mismatch(f"{name} differs from the recorded output")
    data = {name: read(name) for name in files}
    for name, content in data.items():
        if _digest(content) != report["sha256"][name]:
            raise Mismatch(f"{name} differs from the recorded output")
    spec = Figure.model_validate_json(data["source.json"])
    entries = prepare(spec)
    page = _page(spec, entries)
    compare_layout = bool(spec.canvas) or report.get("rdkit") == rdBase.rdkitVersion
    current = inspect_xml(data["figure.cdxml"], entries, page, compare_layout=compare_layout)
    expect = [e.expected for e in entries if e.mol is not None]
    binary = False
    if expect and "figure.cdx" in data:
        from rdkit import Chem

        if getattr(Chem, "HasChemDrawCDXSupport", lambda: False)():
            _compare(decode(data["figure.cdx"], binary=True), expect, "Saved CDX")
            binary = True
    companion = {}
    if "stereo.json" in extra:
        ledger = json.loads(read("stereo.json"))
        sites = ledger["structures"]
        generic = ledger.get("generic_diagrams", [])
        recognition = json.loads(read("recognition.json"))
        trace = recognition.get("vector_trace", {})
        annotations = [g for g in trace.get("annotation_only", []) if "symbolic_smiles" in g]
        if [a["symbolic_smiles"] for a in annotations] != [g["symbolic_smiles"] for g in generic]:
            raise Mismatch(
                "The generic drawings changed or were mixed into the molecular inventory"
            )
        if generic:
            companion["generic_diagrams"] = len(generic)
        if len(sites) != len(expect) or any(
            row["position"] != i or row["smiles"] != smiles
            for i, (row, smiles) in enumerate(zip(sites, expect, strict=True), 1)
        ):
            raise Mismatch("The stereo evidence is for a different molecule or position")
        from .stereosites import review_flags, variant_name

        variants = []
        if len(sites) != len(recognition["molecules"]):
            raise Mismatch("Incorrect number of recognized molecules in the stereo ledger")
        for row, source in zip(sites, recognition["molecules"], strict=True):
            variant = source.get("variant")
            if variant != row.get("variant"):
                raise Mismatch("Different variant assignments in the stereo ledger and recognition")
            if variant:
                title = variant_name(variant)
                if row.get("variant_name", title) != title:
                    raise Mismatch("The selected variant changed in the stereo viewer")
                variants.append({"position": row["position"], "name": title})
        if variants:
            companion["variants"] = variants
        if flags := review_flags(sites):
            companion["stereo_review"] = flags
        if _sites is not None:
            _sites.extend(sites)
        linked = [row["position"] for row in sites if row.get("racemate_hint")]
        if linked:
            companion["racemate_positions"] = linked
    if "second_sheet" in report:
        sheet = out / "variant-2"
        if (
            _second
            or sheet.is_symlink()
            or not sheet.is_dir()
            or getattr(sheet, "is_junction", lambda: False)()
        ):
            raise Mismatch("Missing or unsafe companion sheet")
        if _digest(read("variant-2/report.json")) != report["second_sheet"]:
            raise Mismatch("The companion sheet manifest differs from the original")
        companion["second_sheet"] = check_folder(sheet, _second=True)
    return {
        "ok": True,
        **companion,
        "hashes_checked": len(files) + len(extra),
        "placement_check": "replayed"
        if compare_layout
        else "saved file digest only (RDKit version changed)",
        "replication": report.get("replication", {}).get("status"),
        "cdxml": current,
        "binary_graph_check": binary,
        "native_app_run_now": False,
    }
