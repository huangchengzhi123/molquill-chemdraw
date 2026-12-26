"""Locate numbered, captioned diagrams by page geometry, not by article identity."""

from __future__ import annotations

import hashlib
import io
import math
import re

from .capture import MAX_AREA, check_box


def _prefix(kind):
    if kind == "figure":
        return r"fig(?:ure)?\.?"
    if kind == "scheme":
        return "scheme"
    raise ValueError("Choose figure or scheme.")


def _captions(page, number, kind="scheme"):
    pattern = _prefix(kind)
    words = page.extract_words(extra_attrs=["fontname", "size"])
    for w in words:
        token = w["text"].casefold()
        if not re.match(pattern, token):
            continue
        if re.fullmatch(pattern, token):
            rest = sorted(
                (
                    q
                    for q in words
                    if -0.2 <= q["x0"] - w["x1"] < w["size"] * 1.32
                    and abs(q["top"] - w["top"]) < 1.3
                ),
                key=lambda q: q["x0"],
            )
            if not rest:
                continue
            token += rest[0]["text"]
        if re.fullmatch(rf"{pattern}\s*{number}[:.]?", token):
            yield w


def _frames(page, number, kind="scheme"):
    # A caption inside a shaded strip, with a matching top rule.
    # The second supported convention is one embedded image above a caption.
    # Inline mentions cannot be used as approximate crop boundaries.
    for w in _captions(page, number, kind):
        x, y, em = w["x0"], w["top"], w["size"]
        for strip in page.rects:
            if not (
                0 <= x - strip["x0"] < 1.8 * em
                and 0 <= y - strip["top"] < 1.5 * em
                and strip["width"] > 10 * em
                and strip["height"] >= em
                and strip["bottom"] >= w["bottom"]
            ):
                continue
            left, r, b = strip["x0"], strip["x1"], strip["top"]
            lines = [
                v["bottom"]
                for v in page.lines + page.rects
                if abs(v["x0"] - left) < 1.5
                and abs(v["x1"] - r) < 1.5
                and v["height"] < 2
                and v["bottom"] < b - 3 * em
            ]
            if lines:
                yield (left + 0.9, max(lines) + 0.8, r - 0.9, b - 0.8), "caption-strip"
        for im in page.images:
            if (
                (
                    abs(im["x0"] - x) < 2.2 * em
                    or im["width"] > 0.59 * page.width
                    and abs(im["x0"] + im["x1"] - page.width) < 3 * em
                    and im["x0"] - x > 0
                    and x < 0.19 * page.width
                )
                and im["width"] > 8 * em
                and im["height"] > 2 * em
                and -0.4 <= y - im["bottom"] <= 2.45 * em
            ):
                yield (im["x0"], im["top"], im["x1"], im["bottom"]), "caption-image"


def locate(src, number, page=None, dpi=720, *, kind="scheme"):
    """Resolve a unique diagram without chemical hints. Fail closed on ambiguity."""
    import pdfplumber
    import pypdfium2 as pdf

    if (
        src.suffix.lower() != ".pdf"
        or not src.is_file()
        or src.is_symlink()
        or src.stat().st_size > 100_000_000
    ):
        raise ValueError("Use a local PDF under 100 MB with a numbered scheme or figure.")
    if not 1 <= number <= 9999 or not 72 <= dpi <= 1200:
        raise ValueError("Use a positive diagram number and a supported DPI.")
    pattern = _prefix(kind)
    data = src.read_bytes()
    pages = []
    with pdf.PdfDocument(data) as doc:
        if page is not None and not 1 <= page <= len(doc):
            raise ValueError("Requested page is out of range.")
        if not page and len(doc) > 200:
            raise ValueError("More than 200 pages. Supply a page number as well.")
        for i in [page - 1] if page else range(len(doc)):
            pg = doc[i]
            try:
                tp = pg.get_textpage()
                if tp.count_chars() > 150_000:
                    raise ValueError("Page has too many characters. Use an isolated crop.")
                text = tp.get_text_bounded()
                tp.close()
                if re.search(rf"\b{pattern}\s*{number}\b", text, re.I):
                    pages.append(i + 1)
            finally:
                pg.close()
    matches = {}
    if pages:
        with pdfplumber.open(io.BytesIO(data), pages=pages) as doc:
            for p in doc.pages:
                if p.rotation or p.bbox[:2] != (0, 0):
                    continue
                for coords, method in _frames(p, number, kind):
                    box = [v / s for v, s in zip(coords, (p.width, p.height) * 2, strict=True)]
                    check_box(box)
                    left, t, r, b = coords
                    scale = math.sqrt(MAX_AREA / ((r - left) * (b - t))) * 72
                    safe = min(scale, 12000 * 72 / max(r - left, b - t))
                    fits = min(dpi, math.floor(safe - 0.2))
                    if fits < 72:
                        raise ValueError("Numbered diagram exceeds rendering limits.")
                    matches[(p.page_number, tuple(box))] = {
                        kind: number,
                        "locator": method,
                        "box": box,
                        "page": p.page_number,
                        "source_sha256": hashlib.sha256(data).hexdigest(),
                        "dpi": fits,
                    }
    if len(matches) != 1:
        raise ValueError(
            f"Located {len(matches)} unambiguous frames for {kind.title()} {number}. "
            f"Provide a page and box without --{kind}. No alternative diagram was selected."
        )
    return next(iter(matches.values()))


def raster_source(src, capture):
    """Only route an entire raster crop to the bitmap reader, never skip mixed content."""
    if src.suffix.lower() != ".pdf":
        return True
    import pdfplumber

    data = src.read_bytes()
    if hashlib.sha256(data).hexdigest() != capture.info["sha256"]:
        raise ValueError("PDF changed after capture")
    with pdfplumber.open(io.BytesIO(data), pages=[capture.info["page"]]) as doc:
        p = doc.pages[0]
        left, t, r, b = [
            v * s for v, s in zip(capture.info["box"], (p.width, p.height) * 2, strict=True)
        ]
        return any(
            im["x0"] <= left + 1
            and im["top"] <= t + 1
            and im["x1"] >= r - 1
            and im["bottom"] >= b - 1
            for im in p.images
        )
