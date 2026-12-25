"""Local source capture. All public crop coordinates are fractions from the upper left."""

import hashlib
import io
import math
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageOps

from .pipeline import json_bytes

FULL = (0.0, 0.0, 1.0, 1.0)
EXTENSIONS = {".png", ".jpg", ".jpeg", ".bmp", ".tif", ".tiff", ".webp", ".pdf"}
MAX_AREA = 36_000_000


def check_box(box):
    if len(box) != 4 or not (0 <= box[0] < box[2] <= 1 and 0 <= box[1] < box[3] <= 1):
        raise ValueError("Use left top right bottom as fractions 0–1 from the upper-left corner")
    return box


def pixels(size, box):
    check_box(box)
    x0, y0, x1, y1 = [round(u * v) for u, v in zip(size * 2, box, strict=True)]
    if x1 - x0 < 5 or y1 - y0 < 5:
        raise ValueError("Crop smaller than five pixels")
    return x0, y0, x1, y1


def png(image):
    stream = io.BytesIO()
    image.save(stream, format="PNG")
    return stream.getvalue()


def fresh(folder):
    if folder.exists() or folder.is_symlink():
        raise FileExistsError("Choose a new output directory. Never replace the original.")


def save(folder, data):
    folder.mkdir(exist_ok=False, parents=True)
    for name, content in data.items():
        with (folder / name).open("xb") as f:
            f.write(content)


@dataclass
class Capture:
    image: Image.Image
    info: dict
    width_pt: float | None = None


def _pdf_pixels(data, page, box, dpi):
    import pypdfium2 as pdf

    with pdf.PdfDocument(data) as doc:
        if not 1 <= page <= len(doc):
            raise ValueError(f"Choose a PDF page from 1 to {len(doc)}")
        p = doc[page - 1]
        w, h = p.get_size()
        if not all(math.isfinite(v) and 0 < v <= 40000 for v in (w, h)):
            raise ValueError("Unexpected PDF page dimensions")
        left, t, r, b = box
        scale = dpi / 72
        width = w * (r - left)
        height = h * (b - t)
        if max(width, height) * scale > 12000 or width * height * scale**2 > MAX_AREA:
            raise ValueError("Use a tighter box or lower the rendering DPI")
        if min(width, height) * scale < 5:
            raise ValueError("PDF crop is too small")
        bmp = p.render(
            scale=scale,
            crop=(w * left, h * (1 - b), w * (1 - r), h * t),
            may_draw_forms=False,
            draw_annots=False,
        )
        image = bmp.to_pil().convert("RGB").copy()
        bmp.close()
        p.close()
    return image, width, {"page_size_pt": [round(w, 3), round(h, 3)], "dpi": dpi}


def _vectors(data, page, box, size):
    import pdfplumber
    from pdfminer.pdfdocument import PDFPasswordIncorrect

    result = {"text": [], "segments": [], "shapes": 0, "images": 0, "truncated": False}
    try:
        with pdfplumber.open(io.BytesIO(data), pages=[page]) as doc:
            p = doc.pages[0]
            if p.rotation or abs(p.width - size[0]) > 1.5 or abs(p.height - size[1]) > 1.5:
                return {
                    "warning": "Rotated or offset PDF crop. Use the rendered image coordinates."
                }
            x, y, r, b = [a * s for a, s in zip(box, size * 2, strict=True)]

            def coord(i, j):
                return [round((i - x) / (r - x), 6), round((j - y) / (b - y), 6)]

            def inside(obj):
                return (
                    x <= 0.5 * (obj["x0"] + obj["x1"]) <= r
                    and y <= 0.5 * (obj["top"] + obj["bottom"]) <= b
                )

            for w in p.extract_words(extra_attrs=["fontname", "size"]):
                if inside(w):
                    result["text"].append(
                        {
                            "text": w["text"][:200],
                            "box": coord(w["x0"], w["top"]) + coord(w["x1"], w["bottom"]),
                            "size": round(w["size"], 3),
                            "font": w["fontname"][:70],
                        }
                    )
                    if len(result["text"]) >= 2000:
                        result["truncated"] = True
                        break
            for v in p.lines + p.curves + p.rects:
                if not inside(v):
                    continue
                result["shapes"] += 1
                points = v.get("pts", [])
                path = v.get("path") or []
                if len(points) > 10 or any(e[0] not in {"m", "l", "h", "re"} for e in path):
                    continue
                for a, c in zip(points, points[1:], strict=False):
                    if math.dist(a, c) >= 1.2:
                        result["segments"].append([*coord(*a), *coord(*c)])
                if len(result["segments"]) > 5000:
                    result["truncated"] = True
                    break
            result["images"] = sum(inside(im) for im in p.images)
    except (ValueError, TypeError, KeyError, RuntimeError, IndexError, PDFPasswordIncorrect):
        return {"warning": "Vector extraction was incomplete. Inspect the rendered page."}
    return result


def capture(src: Path, page=1, box=FULL, dpi=360, *, vectors=False):
    if (
        not src.is_file()
        or src.is_symlink()
        or src.suffix.lower() not in EXTENSIONS
        or src.stat().st_size > 100_000_000
    ):
        raise ValueError("Use a regular PDF, PNG, JPEG, BMP, TIFF or WebP under 100 MB")
    check_box(box)
    if not 72 <= dpi <= 1200 or page < 1:
        raise ValueError("Use DPI 72–1200 and a one-based page number")
    data = src.read_bytes()
    info = {
        "sha256": hashlib.sha256(data).hexdigest(),
        "page": page,
        "box": list(box),
        "coordinates": "Fractions of the visible page from top left. Local coordinates refer to the crop.",
    }
    width_pt = None
    if src.suffix.lower() == ".pdf":
        import pypdfium2 as pdf

        try:
            image, width_pt, extra = _pdf_pixels(data, page, box, dpi)
        except pdf.PdfiumError as ex:
            raise ValueError(
                "Could not render PDF. Supply an unlocked and readable document."
            ) from ex
        info.update(extra)
        if vectors:
            info["pdf"] = _vectors(data, page, box, extra["page_size_pt"])
    else:
        if page != 1:
            raise ValueError("Use page 1 for a raster figure")
        with warnings.catch_warnings():
            warnings.simplefilter("error", Image.DecompressionBombWarning)
            try:
                with Image.open(
                    io.BytesIO(data), formats=["PNG", "JPEG", "BMP", "TIFF", "WEBP"]
                ) as im:
                    if (
                        im.width * im.height > MAX_AREA
                        or max(im.size) > 15000
                        or getattr(im, "n_frames", 1) != 1
                    ):
                        raise ValueError(
                            "Choose a single still image up to 36 MP and 15000 px per side"
                        )
                    original = ImageOps.exif_transpose(im)
                    info["original_px"] = list(original.size)
                    rgba = original.crop(pixels(original.size, box)).convert("RGBA")
                    image = Image.alpha_composite(
                        Image.new("RGBA", rgba.size, "white"), rgba
                    ).convert("RGB")
            except (Image.DecompressionBombError, Image.DecompressionBombWarning) as exc:
                raise ValueError("Oversized input image") from exc
    image.info.clear()
    info["crop_px"] = list(image.size)
    return Capture(image, info, width_pt)


def guide(image):
    """A coordinate ruler for humans and vision-capable clients, always a separate file."""
    im = image.copy()
    im.thumbnail((1800, 1800))
    w, h = im.size
    top = 26
    left = 40
    m = Image.new("RGB", (w + left * 2, h + top * 2), "#f0f6f7")
    m.paste(im, (left, top))
    d = ImageDraw.Draw(m, "RGBA")
    for i in range(11):
        x = left + round((w - 1) * i / 10)
        y = top + round((h - 1) * i / 10)
        d.line([x, top, x, top + h], fill=(0, 112, 139, 62), width=1)
        d.line([left, y, w + left, y], fill=(0, 112, 139, 62), width=1)
        if i % 2 == 0 or w > 340:
            d.text((x - 10, 6), f"{i / 10:.1f}", fill="#075261")
            d.text((x - 10, h + top + 6), f"{i / 10:.1f}", fill="#075261")
        if i % 2 == 0 or h > 220:
            d.text((6, y - 7), f"{i / 10:.1f}", fill="#075261")
            d.text((w + left + 7, y - 7), f"{i / 10:.1f}", fill="#075261")
    return m


def regions(image):
    """Group nearby ink. These are proposals, never assignments of molecular identity."""
    import cv2

    small = image.copy()
    small.thumbnail((1600, 1600))
    w, h = small.size
    mask = (np.asarray(small.convert("L")) < 185).astype(np.uint8)
    size = max(4, min(20, round(min(w, h) * 0.022)))
    grow = cv2.dilate(mask, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (size, size)))
    _, _, stats, _ = cv2.connectedComponentsWithStats(grow)
    props = []
    for x, y, u, v, _ in stats[1:].tolist():
        if u < max(18, w * 0.024) or v < max(16, h * 0.018) or u * v < 0.0009 * w * h:
            continue
        candidate = [max(0, x) / w, max(0, y) / h, min(w, x + u) / w, min(h, y + v) / h]
        props.append([round(i, 6) for i in candidate])
    return sorted(props, key=lambda p: (round(p[1] * 12), p[0]))[:96]


def scan(src, out, page=1, box=FULL, dpi=240):
    from .landmark_editor import editor as landmark_editor
    from .map_editor import editor

    fresh(out)
    c = capture(src, page, box, dpi, vectors=True)
    c.info["ink_regions"] = regions(c.image)
    c.info["notice"] = (
        "Regions may be text, partial molecules or entire rows. Review each before recognition."
    )
    save(
        out,
        {
            "reference.png": png(c.image),
            "grid.png": png(guide(c.image)),
            "evidence.json": json_bytes(c.info),
            "map.html": editor(c.info),
            "landmarks.html": landmark_editor(c.info),
        },
    )
    return {
        "ok": True,
        "path": str(out.resolve()),
        "page": page,
        "size": list(c.image.size),
        "regions": len(c.info["ink_regions"]),
        "pdf_segments": len(c.info.get("pdf", {}).get("segments", [])),
        "files": ["grid.png", "reference.png", "evidence.json", "map.html", "landmarks.html"],
    }
