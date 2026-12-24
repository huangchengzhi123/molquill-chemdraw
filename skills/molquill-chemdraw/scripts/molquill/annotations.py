"""Find likely caption baselines and straight arrows outside reviewed structure boxes."""

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from .capture import fresh, pixels, png, save
from .map_editor import editor
from .pipeline import json_bytes
from .replica import _source
from .schema import Caption, Vector


def _ink(image, recipe):
    import cv2

    data = np.asarray(image)
    mask = (cv2.cvtColor(data, cv2.COLOR_RGB2GRAY) < 182).astype(np.uint8)
    h, w = mask.shape
    excluded = np.zeros_like(mask)
    for part in recipe.molecules:
        a, b, c, d = pixels(image.size, part.box)
        region = np.ones((d - b, c - a), np.uint8)
        for sub in part.exclude:
            u, v, x, y = pixels(image.size, sub)
            region[v - b : y - b, u - a : x - a] = 0
        excluded[b:d, a:c] |= region
    mask[excluded > 0] = 0
    for line in recipe.lines:

        def xy(p):
            return tuple(round(q * v) for q, v in zip(p, (w, h), strict=True))

        cv2.line(mask, xy(line.start), xy(line.end), 0, max(2, round(0.007 * max(image.size))))
    return mask


def _heads(region, cap):
    """Only propose an arrow when an elongated shaft and a distinct wider tip coexist."""
    h, w = region.shape
    if w < max(16, cap * 3.2) or w < 5.5 * h or h < 3 or h > cap * 1.2:
        return None
    profile = region.sum(axis=0)
    mid = profile[w // 4 : 3 * w // 4]
    stroke = float(np.median(mid))
    if stroke < 1 or np.mean(np.abs(mid - stroke) <= max(1, 0.22 * stroke)) < 0.95:
        return None
    left, right = profile[: w // 4], profile[-w // 4 :]
    tips = [
        float(s.max()) >= max(2.1 * stroke, stroke + 2) and np.count_nonzero(s >= 1.8 * stroke) >= 2
        for s in (left, right)
    ]
    if not any(tips):
        return None
    centre = float(np.median(np.nonzero(region[:, w // 4 : 3 * w // 4])[0]) + 0.5)
    if not 0.25 <= centre / h <= 0.75:
        return None
    return centre, tips


def _arrows(mask, labels, stats, cap):
    h, w = mask.shape
    objects = []
    for i, (x, y, u, v, _) in enumerate(stats, 1):
        if max(u, v) < cap * 3.2 or max(u, v) < min(u, v) * 5.5:
            continue
        region = labels[y : y + v, x : x + u] == i
        found = _heads(region if u > v else region.T, cap)
        if not found:
            continue
        cursor, (left, right) = found
        if u > v:
            start, end = [x / w, (y + cursor) / h], [(x + u) / w, (y + cursor) / h]
        else:
            start, end = [(x + cursor) / w, y / h], [(x + cursor) / w, (y + v) / h]
        if left and not right:
            start, end = end, start
        arrow = Vector(start=start, end=end, kind="resonance" if left and right else "forward")
        objects.append((arrow, [x, y, x + u, y + v]))
        mask[y : y + v, x : x + u][region] = 0
    return objects


def _row_text(words, box):
    """Use the actual PDF text layer when its word centres fall in the same ink group."""
    matches = []
    x0, y0, x1, y1 = box
    for word in words:
        left, top, right, bottom = word["box"]
        x, y = (left + right) / 2, (top + bottom) / 2
        if x0 <= x <= x1 and y0 - (y1 - y0) * 0.35 <= y <= y1 + (y1 - y0) * 0.35:
            matches.append(word)
    if not matches:
        return "", None, False
    matches.sort(key=lambda item: item["box"][0])
    largest = max(w["size"] for w in matches)
    if not 1 <= largest <= 140 or min(w["size"] for w in matches) < 0.90 * largest:
        # Ambiguous superscripts, subscripts or font changes need a human transcription.
        return "", None, False
    text = " ".join(w["text"] for w in matches)
    if len(text) > 200 or not text.isprintable() or "(cid:" in text.lower():
        return "", None, False
    return text, round(largest, 3), all("bold" in w["font"].lower() for w in matches)


def _captions(image, mask, cap, words, points, known):
    import cv2

    h, w = mask.shape
    # Join text across ordinary word spaces while keeping nearby baselines separate.
    kx = max(2, round(cap * 0.90))
    ky = max(1, round(cap * 0.28))
    expanded = cv2.dilate(mask, np.ones((ky, kx), np.uint8))
    _, _, blocks, _ = cv2.connectedComponentsWithStats(expanded)
    result = []
    rgb = np.asarray(image)
    for x, y, u, v, _ in blocks[1:].tolist():
        x0, y0, x1, y1 = (
            max(0, x + (kx - 1) // 2),
            max(0, y + (ky - 1) // 2),
            min(w, x + u - kx // 2),
            min(h, y + v - ky // 2),
        )
        if x == 0:
            x0 = 0
        if y == 0:
            y0 = 0
        if x + u == w:
            x1 = w
        if y + v == h:
            y1 = h
        if y1 - y0 < 0.34 * cap or x1 - x0 < 0.06 * cap or y1 - y0 > 3.3 * cap:
            continue
        rows, cols = np.nonzero(mask[y0:y1, x0:x1])
        if len(rows) < max(3, cap**2 * 0.016):
            continue
        rows, cols = rows + y0, cols + x0
        x0, y0, x1, y1 = map(int, (cols.min(), rows.min(), cols.max() + 1, rows.max() + 1))
        if any(
            x0 - 0.5 * cap <= c.at[0] * w <= x1 + 0.5 * cap
            and y0 - 0.3 * cap <= c.at[1] * h <= y1 + 0.35 * cap
            for c in known
        ):
            continue
        box = [x0 / w, y0 / h, x1 / w, y1 / h]
        text, size, bold = _row_text(words, box)
        if not size:
            size = points
        # Infer a baseline from the body of the line. Isolated descenders are often lower.
        centre = (x0 + x1) / (2 * w)
        yend = y1
        if y1 - y0 > 1.08 * cap:
            letters = cv2.connectedComponentsWithStats(mask[y0:y1, x0:x1])[2][1:]
            main = letters[letters[:, 3] >= 0.63 * cap]
            if len(main) >= 3:
                yend = y0 + float(np.median(main[:, 1] + main[:, 3]))
        if y1 - y0 < 0.80 * cap and x1 - x0 < cap:
            yend += (cap - (y1 - y0)) * 0.50
        colors = rgb[rows, cols]
        tone = colors[colors.sum(axis=1) <= np.percentile(colors.sum(axis=1), 30)]
        color = "#{:02X}{:02X}{:02X}".format(*np.median(tone, axis=0).astype(int))
        values = {
            "at": [round(centre, 7), round(min(1, yend / h), 7)],
            "size": size,
            "bold": bold,
            "color": color,
            "formula": False,
            "text": text,
        }
        if text:
            Caption.model_validate(values)
        result.append((values, [x0, y0, x1, y1]))
        if len(result) > 160:
            break
    return result


def _guide(image, objects):
    draw = ImageDraw.Draw(image)
    scale = max(12, min(26, round(image.width * 0.011)))
    try:
        font = ImageFont.load_default(size=scale)
    except TypeError:  # Pillow 10.0
        font = ImageFont.load_default()
    for index, kind, (x, y, u, v) in objects:
        color = "#007569" if kind == "line" else "#AC2049"
        draw.rectangle((x, y, u, v), outline=color, width=max(1, scale // 10))
        label = str(index)
        width = int(draw.textlength(label, font=font)) + 6
        left = max(1, x - width - 2) if x > width else min(image.width - width - 1, u + 1)
        top = max(1, y - scale // 3)
        draw.rectangle((left, top, left + width, top + scale + 3), fill=color)
        draw.text((left + 3, top), label, font=font, fill="white")
    return image


def annotate(src, out, recipe, *, page=None, box=None, dpi=480, caption_size=None):
    import cv2

    fresh(out)
    if caption_size is not None and not 1 <= caption_size <= 140:
        raise ValueError("Use 1–140 point captions")
    c = _source(src, recipe, page, box, dpi, vectors=True)
    image = c.image.copy()
    image.thumbnail((3600, 3600), Image.Resampling.LANCZOS)
    mask = _ink(image, recipe)
    _, components, stats, _ = cv2.connectedComponentsWithStats(mask)
    if len(stats) > 12001:
        raise ValueError("Too many components. Use one clean scheme crop.")
    parts = stats[1:].tolist()
    heights = [h for _, _, w, h, a in parts if a > 4 and h >= 3 and 0.05 < w / h < 3.2]
    factor = image.width / c.width_pt if c.width_pt else 0
    cap = (
        caption_size * factor * 0.72
        if caption_size and factor
        else np.percentile(heights, 78)
        if heights
        else 12
    )
    cap = min(220, max(3, float(cap)))
    size = float(caption_size or (round(cap / factor / 0.72, 2) if factor else 10))
    lines = _arrows(mask, components, parts, cap)
    captions = _captions(
        image,
        mask,
        cap,
        c.info.get("pdf", {}).get("text", []),
        min(140, max(1, size)),
        recipe.captions,
    )
    seed = recipe.model_dump(exclude_none=True)
    seed.update(
        source_sha256=c.info["sha256"], source_page=c.info["page"], source_box=c.info["box"]
    )
    if len(lines) + len(recipe.lines) > 64 or len(captions) + len(recipe.captions) > 160:
        raise ValueError("Too many proposals. Select a smaller scheme.")
    objects = []
    for obj, loc in lines:
        seed["lines"].append(obj.model_dump())
        objects.append((len(recipe.molecules) + len(seed["lines"]), "line", loc))
    for row, loc in captions:
        seed["captions"].append(row)
        objects.append(
            (len(recipe.molecules) + len(seed["lines"]) + len(seed["captions"]), "caption", loc)
        )
    missing = sum(not row["text"] for row, _ in captions)
    evidence = {
        "review_required": True,
        "source_sha256": c.info["sha256"],
        "page": c.info["page"],
        "box": c.info["box"],
        "guide_size": list(image.size),
        "note": "Geometry proposals only. Review every arrow, label, unit and sign. Blank text is unrecognized.",
        "new_objects": [{"index": i, "type": kind, "box_px": rect} for i, kind, rect in objects],
        "existing_captions": len(recipe.captions),
        "existing_lines": len(recipe.lines),
    }
    save(
        out,
        {
            "reference.png": png(c.image),
            "guide.png": png(_guide(image, objects)),
            "suggestions.json": json_bytes(evidence),
            "draft.json": json_bytes(seed),
            "map.html": editor(c.info, seed),
        },
    )
    return {
        "ok": True,
        "path": str(out.resolve()),
        "status": "review-required",
        "proposed_lines": len(lines),
        "proposed_captions": len(captions),
        "blank_captions": missing,
        "editable_created": False,
    }
