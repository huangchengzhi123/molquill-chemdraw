"""Recover original chemistry files before using optical inference.

No extracted object is opened in a desktop application. Never trust an archive path,
an embedded instruction, or an image's pickle payload.
"""

import ctypes
import hashlib
import io
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

from PIL import Image
from rdkit import Chem, rdBase

from .capture import MAX_AREA, fresh, save
from .chemistry import canonical
from .pipeline import json_bytes
from .schema import Figure, Item
from .verify import decode, load_xml

EXTS = {".cdx", ".cdxml", ".mol", ".sdf"}
MAX_BYTES = 6_000_000


def pdf_sources(data):
    import pypdfium2 as pdf
    from pypdfium2 import raw

    try:
        with pdf.PdfDocument(data) as doc:
            if doc.count_attachments() > 96:
                raise ValueError("Choose a PDF with at most 96 attachments")
            for index in range(doc.count_attachments()):
                attachment = doc.get_attachment(index)
                ext = Path(attachment.get_name()).suffix.lower()
                if ext not in EXTS:
                    continue
                length = ctypes.c_ulong()
                raw.FPDFAttachment_GetFile(attachment, None, 0, length)
                if not 0 < length.value <= MAX_BYTES:
                    continue
                blob = bytes(attachment.get_data())
                if len(blob) == length.value:
                    yield f"attachment {index + 1}", ext, blob
    except pdf.PdfiumError as ex:
        raise ValueError("Could not read PDF attachments. Use an unlocked, readable PDF.") from ex


def zip_sources(data):
    try:
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            if len(z.infolist()) > 4096:
                raise ValueError("Choose a smaller archive")
            for index, info in enumerate(z.infolist(), 1):
                ext = Path(info.filename).suffix.lower()
                if (
                    info.is_dir()
                    or ext not in EXTS
                    or info.flag_bits & 1
                    or not 0 < info.file_size <= MAX_BYTES
                    or info.file_size > max(1, info.compress_size) * 350
                ):
                    continue
                # Ignore source names entirely when writing. No extractall or nested archives.
                with z.open(info) as f:
                    content = f.read(MAX_BYTES + 1)
                if len(content) == info.file_size:
                    yield f"member {index}", ext, content
    except (zipfile.BadZipFile, NotImplementedError, RuntimeError) as exc:
        raise ValueError("Unreadable or unsupported archive") from exc


def png_sources(data):
    with Image.open(io.BytesIO(data), formats=["PNG"]) as im:
        if im.width * im.height > MAX_AREA or getattr(im, "n_frames", 1) != 1:
            raise ValueError("Choose a single PNG up to 36 MP")
        for k, text in im.text.items():
            if len(text) > MAX_BYTES:
                continue
            label = k.split(" ", 1)[0].upper()
            if label in ("MOL", "CDXML"):
                yield "PNG text", "." + label.lower(), text.encode("utf-8")
            elif label == "SMILES" and 0 < len(text) <= 4096 and " " not in text.strip():
                yield "PNG text", ".smi", text.strip().encode("utf-8")


def _inspect(ext, data):
    if not data or len(data) > MAX_BYTES:
        raise ValueError("Invalid attachment size")
    if ext == ".cdxml":
        xml = load_xml(data)
        if not xml.findall("page"):
            raise ValueError("CDXML has no page")
        return {"pages": len(xml.findall("page")), "fragments": len(xml.findall(".//fragment"))}
    if ext == ".cdx":
        if not data.startswith(b"VjCD0100\x04\x03\x02\x01") or len(data) < 30:
            raise ValueError("Missing CDX header")
        if not getattr(Chem, "HasChemDrawCDXSupport", lambda: False)():
            return {"validation": "CDX header only"}
        return {"readable_graphs": len(decode(data, binary=True))}
    with rdBase.BlockLogs():
        if ext == ".sdf":
            molecules = []
            for m in Chem.ForwardSDMolSupplier(io.BytesIO(data)):
                if m is None or not m.GetNumAtoms() or len(molecules) >= 512:
                    raise ValueError("Incomplete or oversized SDF")
                molecules.append(m)
        elif ext == ".mol":
            molecules = [Chem.MolFromMolBlock(data.decode("utf-8-sig"))]
        else:
            molecules = [Chem.MolFromSmiles(data.decode("utf-8"))]
    if not molecules or any(m is None or not m.GetNumAtoms() for m in molecules):
        raise ValueError("No readable graph")
    return {"readable_graphs": len(molecules), "first_isomeric_smiles": canonical(molecules[0])}


def recover(src: Path, out: Path):
    fresh(out)
    if not src.is_file() or src.is_symlink() or src.stat().st_size > 100_000_000:
        raise ValueError("Use a regular local input up to 100 MB")
    ext = src.suffix.lower()
    data = src.read_bytes()
    if ext in EXTS:
        stream = [("original file", ext, data)]
    elif ext == ".pdf":
        stream = pdf_sources(data)
    elif ext == ".zip":
        stream = zip_sources(data)
    elif ext == ".png":
        stream = png_sources(data)
    else:
        raise ValueError(
            "Recover from CDX, CDXML, MOL, SDF, a PDF attachment, ZIP member or PNG text"
        )
    files = {}
    entries = []
    skipped = []
    total = 0
    for ordinal, (kind, suffix, raw) in enumerate(stream, 1):
        total += len(raw)
        if ordinal > 64 or total > 40_000_000:
            raise ValueError(
                "Split the source into at most 64 chemistry candidates totalling 40 MB"
            )
        try:
            metadata = _inspect(suffix, raw)
        except (ET.ParseError, ValueError, RuntimeError, OSError) as exc:
            skipped.append({"source": kind, "format": suffix, "error": type(exc).__name__})
            continue
        if suffix == ".smi":
            spec = Figure(molecules=[Item(smiles=metadata["first_isomeric_smiles"])])
            content = json_bytes(spec.model_dump(exclude_defaults=True))
            name = f"structure-{ordinal:02d}.json"
        else:
            content = raw
            name = f"structure-{ordinal:02d}{suffix}"
        exact = kind != "PNG text"
        files[name] = content
        entries.append(
            {
                "file": name,
                "source": kind,
                "byte_preserved": exact,
                "original_chemdraw": suffix in {".cdx", ".cdxml"},
                "sha256": hashlib.sha256(content).hexdigest(),
                **metadata,
            }
        )
    report = {
        "ok": True,
        "status": "recovered" if entries else "no-supported-source",
        "input_sha256": hashlib.sha256(data).hexdigest(),
        "entries": entries,
        "skipped": skipped,
        "notice": "No desktop files were opened. Treat attachments as untrusted. Check correspondence to the requested figure, metadata and redistribution rights. Byte equality covers the recovered stream only.",
    }
    save(out, {**files, "recovery.json": json_bytes(report)})
    for entry in entries:
        if hashlib.sha256((out / entry["file"]).read_bytes()).hexdigest() != entry["sha256"]:
            raise ValueError("Written file differs from recovered data")
    return {**report, "path": str(out.resolve())}
