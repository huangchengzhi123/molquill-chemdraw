"""Separate crystallographic pictures, truncated fragments and R-group keys."""

import re

import numpy as np

from .abbreviations import LEFT_FORMS, PATTERNS
from .glyphs import words
from .ink import norm
from .rastergraph import Token
from .rastertext import read_raster_text
from .schema import Caption, Vector


def numbered_labels(parts, chars, gray, fs, bond, tokens, trace):
    """Resolve a single, explicit R superscript = group key for the scheme."""
    rs = [g for g in chars if g.char == "R"]
    if not rs:
        return {}
    mapping = {}
    conflicts = set()
    keys = set()
    for r in rs:
        row = [
            p.mark()
            for p in parts
            if r.pos[0] - 0.54 * fs < p.mid[0] < r.pos[0] + 7.2 * fs
            and abs(p.mid[1] - r.pos[1]) < 0.65 * fs
            and max(p.ext) < 1.32 * fs
        ]
        for caption, _ in read_raster_text(row, gray, 1, fs, np.array(gray.shape[::-1])):
            text = re.sub(r"\*\{([A-Za-z]+)\}", r"\1", caption.text)
            m = re.match(r"^R\^\{([1-9])\}\s*=\s*([A-Za-z]+)(?=[,;]|$)", text)
            if not m:
                continue
            index = int(m[1])
            target = "O" + m[2]
            if target not in PATTERNS or not LEFT_FORMS.get(target, "").endswith("O"):
                continue
            if index in mapping and mapping[index] != target:
                conflicts.add(index)
            mapping[index] = target
            keys.add(r.mark.idx)
    if conflicts or not mapping or len(set(mapping.values())) != len(mapping):
        return {}
    aliases = {}
    for r in rs:
        if r.mark.idx in keys:
            continue
        numbers = [
            g
            for g in chars
            if g.char in "123456789"
            and 0.5 * fs < g.size < 0.87 * fs
            and 0.225 * fs < g.pos[0] - r.pos[0] < 0.84 * fs
            and 0.15 * fs < r.pos[1] - g.pos[1] < 0.5 * fs
        ]
        if len(numbers) != 1 or int(numbers[0].char) not in mapping:
            continue
        digit = numbers[0]
        index = int(digit.char)
        oxygens = [
            g
            for g in chars
            if g.char == "O"
            and abs(g.pos[1] - r.pos[1]) < 0.10 * fs
            and (
                0.545 * fs < r.pos[0] - g.pos[0] < 0.92 * fs
                or 0.39 * fs < g.pos[0] - digit.pos[0] < 0.855 * fs
            )
        ]
        if len(oxygens) != 1:
            continue
        oxygen = oxygens[0]
        group = sorted([r, digit, oxygen], key=lambda g: g.pos[0])
        target = mapping[index]
        spelling = target if group[0] is oxygen else LEFT_FORMS[target]
        token = Token(group, spelling, target, [oxygen.pos / bond])
        tokens[:] = [t for t in tokens if not set(t.ids).intersection(token.ids)]
        tokens.append(token)
        aliases[token.ids[0]] = index
    if aliases:
        trace["r_key"] = {str(i): name[1:] for i, name in mapping.items()}
        trace["warnings"].append(
            "Numbered oxygen substituents were expanded using a printed R-group legend. Check both the key and its scope."
        )
    return aliases


def _wave_bar(p, bond):
    if not (
        0.55 * bond < max(p.ext) < 1.42 * bond
        and 0.105 * bond < min(p.ext)
        and 0.095 < p.density < 0.53
    ):
        return False
    pts = p.coords()
    u, v = np.linalg.svd(pts - pts.mean(0), full_matrices=False)[2]
    x, y = ((pts - pts.mean(0)) @ np.array([u, v]).T).T / bond
    if not 0.72 < np.ptp(x) < 1.26 or not 0.125 < np.ptp(y) < 0.31:
        return False
    bins = np.minimum(25, ((x - x.min()) / np.ptp(x) * 26).astype(int))
    counts = np.bincount(bins, minlength=26)
    if min(counts) == 0:
        return False
    profile = np.bincount(bins, weights=y, minlength=26) / counts
    hot = profile[abs(profile) > 0.022]
    if np.count_nonzero(np.diff(np.sign(hot))) < 4:
        return False
    return u


def _cutouts(parts, bond, lines, dims, trace):
    bars = []
    terminal = set()
    if len(lines) > 1400:
        raise ValueError("Too many raster strokes.")
    for p in parts:
        axis = _wave_bar(p, bond)
        if axis is False:
            continue
        for e in lines:
            if p.idx in e.ids or e.length < 0.68 or abs(e.u @ axis) > 0.39:
                continue
            mid = p.mid / bond
            q = min((e.a, e.b), key=lambda xy: norm(xy - mid))
            delta = mid - q
            if norm(delta) >= 0.29:
                continue
            bars.append((p, e.ids[0]))
            outward = (q - (e.b if q is e.a else e.a)) / e.length
            if (
                delta @ outward > 0.07
                and abs(delta @ axis) < 0.15
                and 0.68 < e.length < 1.32
                and not any(f is not e and min(norm(f.a - q), norm(f.b - q)) < 0.20 for f in lines)
            ):
                terminal.add((p.idx, e.ids[0]))
    borders = {}
    for p, i in bars:
        borders.setdefault(i, []).append(p)
    # Two transverse cuts indicate an intentionally incomplete scaffold.
    # A single wave must be centred just beyond an isolated terminal bond.
    objects = {p.idx: p for p in parts}
    for i, ends in borders.items():
        if len({p.idx for p in ends}) < 2 and not (
            len(ends) == 1
            and (ends[0].idx, i) in terminal
            and sum(i in e.ids and e.length > 0.45 for e in lines) >= 3
        ):
            continue
        body = objects[i]
        left = np.min([body.lo] + [p.lo for p in ends], axis=0) - 0.56 * bond
        right = np.max([body.hi] + [p.hi for p in ends], axis=0) + 0.56 * bond
        yield (
            "truncated scaffold",
            left,
            right,
            {p.idx for p in parts if np.all(p.mid >= left) and np.all(p.mid <= right)},
        )


def crystal_labels(image, parts, chars, fs, bond):
    """Small illustrations identified by X-ray text AND dense fragmented ink.

    Use a connected ink envelope above the explicit label. Do not drop
    coloured molecular drawings, or infer a graph from a crystal picture.
    """
    import cv2

    names = words(chars, fs, gap=0.15)
    crosses = [t[-1] for t in names if "".join(c.char for c in t) in ("X", "(X")]
    rays = [t[:3] for t in names if "".join(c.char for c in t).lower() in ("ray", "ray)")]
    if not crosses or not rays:
        return
    dims = np.asarray(image.size)
    r = max(1, int(round(bond * 0.087)))
    kernel = np.ones([2 * r + 1] * 2, "uint8")
    mids = np.array([p.mid for p in parts])
    for x in crosses:
        near = [
            t
            for t in rays
            if 0.59 * fs < t[0].pos[0] - x.pos[0] < 1.25 * fs
            and abs(t[0].pos[1] - x.pos[1]) < 0.21 * fs
        ]
        if len(near) != 1:
            continue
        paren = any(t[-1] is x and len(t) == 2 for t in names)
        mid = x.pos + np.array([-0.75 if paren else 1.58, 0]) * bond
        if not any(
            p.ext[1] < 0.16 * fs
            and p.ext[0] > 0.15 * fs
            and x.pos[0] < p.mid[0] < near[0][0].pos[0]
            and abs(p.mid[1] - x.pos[1]) < 0.20 * fs
            for p in parts
        ):
            continue
        lo = np.maximum(0, np.floor(mid - [6.15 * bond, 9.2 * bond])).astype(int)
        hi = np.minimum(dims, np.ceil(mid + [6.15 * bond, -0.39 * bond])).astype(int)
        if min(hi - lo) < 3.4 * bond or np.prod(hi - lo) > 12_000_000:
            continue
        mask = np.asarray(image.crop((*lo, *hi))).min(2) < 129
        count, _, stats, _ = cv2.connectedComponentsWithStats(
            cv2.dilate(mask.astype("uint8"), kernel)
        )
        for start, top, w, h, area in stats[1:]:
            if not (
                4 * bond < w < 11 * bond and 3.3 * bond < h < 8.5 * bond and area > 0.149 * w * h
            ):
                continue
            a = lo + [start, top]
            b = a + [w, h]
            if (
                not 0.31 * bond < mid[1] - b[1] < 2.50 * bond
                or abs((a[0] + b[0]) / 2 - mid[0]) > 1.14 * bond
            ):
                continue
            low = np.maximum(0, a - [0.35 * bond, 0.24 * bond])
            high = np.minimum(hi, b + [0.35 * bond, 0.03 * bond])
            picks = np.nonzero(np.all((mids >= low) & (mids <= high), axis=1))[0]
            inset = [parts[i] for i in picks]
            if len(inset) < 39 or sum(max(p.ext) < 0.28 * bond for p in inset) < 28:
                # Low-density renderings can coalesce into one large
                # connected object. Require a textured, shaded inset.
                tile = np.asarray(image.crop((*a, *b)))
                darkness = 255 - tile.min(2)
                if not paren and (
                    w > 4.56 * bond
                    and h > 4.1 * bond
                    and np.mean((darkness > 27) & (darkness < 144)) > 0.062
                    and np.mean(np.ptp(tile, axis=2) > 55) > 0.012
                    and np.mean(darkness > 170) > 0.034
                    and any(p.ext[0] > 0.45 * w and p.ext[1] > 0.58 * h for p in inset)
                ):
                    # A shaded ball-and-stick inset may break at pale
                    # highlights. The X-ray caption and tone distribution
                    # are both required.
                    pass
                elif not (
                    paren
                    and 5.4 * bond < w
                    and 3.9 * bond < h
                    and sum(p.ext[0] > 0.84 * w and p.ext[1] > 0.81 * h for p in inset) == 1
                    and np.mean((darkness > 27) & (darkness < 144)) > 0.047
                    and np.mean(np.ptp(tile, axis=2) > 50) > 0.003
                ):
                    continue
            if any(p.ext[0] > w + 0.31 * bond or p.ext[1] > h + 0.31 * bond for p in inset):
                continue
            yield ("crystal illustration", low, high, {p.idx for p in inset})
            break


def _crystal_row(image, parts, rows, fs, bond):
    """Isolate a ruled row explicitly captioned ORTEP. Leave the
    captions, record the area omitted, and never absorb the next row."""
    heads = [g[0].pos for g in rows if "".join(letter.char for letter in g) == "ORTEP"]
    if len(heads) < 2 or np.ptp([p[1] for p in heads]) > 0.35 * fs:
        return None
    width, height = image.size
    text = min(pt[1] for pt in heads)
    if not text > height - 2.7 * bond or np.ptp([p[0] for p in heads]) < width * 0.33:
        return None
    dashes = [
        p
        for p in parts
        if 0.10 < p.ext[0] / bond < 0.41
        and p.ext[1] < 0.082 * bond
        and p.density > 0.64
        and text - 19 * bond < p.mid[1] < text - 3.4 * bond
    ]
    if len(dashes) < 18:
        return None
    for level in sorted({int(p.mid[1]) for p in dashes}, reverse=True):
        rules = [p for p in dashes if abs(p.mid[1] - level) < 0.046 * bond]
        if len(rules) < 18:
            continue
        x = np.sort([p.mid[0] for p in rules])
        if (
            np.ptp(x) < 0.85 * width
            or np.quantile(abs(np.diff(x) - np.median(np.diff(x))), 0.85) > 0.05 * bond
        ):
            continue
        bottom = text - 0.82 * fs
        area = np.asarray(image.crop((0, int(level + 0.3 * bond), width, int(bottom))))
        # Require scattered colour sites in several distinct illustrations.
        sections = np.array_split(area, len(heads), axis=1)
        if any(np.count_nonzero(np.ptp(q, axis=2) > 70) < 0.19 * bond**2 for q in sections):
            continue
        ids = {p.idx for p in parts if p.lo[1] > level + 0.09 * bond and p.hi[1] < bottom}
        if len(ids) >= 8 * len(heads):
            return (
                "row of crystal illustrations",
                np.array([0, level + 0.09 * bond]),
                np.array([width, bottom]),
                ids,
            )
    return None


def insets(image, parts, lines, chars, fs, bond, factor, trace, *, vectors=None, small=()):
    dims = np.array(image.size)
    omit = set()
    captions = []
    regions = []
    words_by_name = {"".join(g.char for g in w): w for w in words(chars, fs, gap=0.15)}
    panel = _crystal_row(image, parts, words(chars, fs, gap=0.15), fs, bond)
    if panel:
        regions.append(panel)
    elif "ORTEP" in words_by_name:
        label = words_by_name["ORTEP"]
        # Require explicit title AND multitone region. Never strip an
        # arbitrary colour-coded molecule just because its bonds have colour.
        y, x = np.where(np.ptp(np.asarray(image), axis=2) > 15)
        if x.size > bond**2 * 0.7:
            low = np.array([min(x), min(y)]) - 0.29 * bond
            high = np.array([max(x), max(y)]) + 0.29 * bond
            if (
                min(high - low) > 3.5 * bond
                and np.all(label[0].pos >= low - bond)
                and np.all(label[0].pos <= high + bond)
            ):
                keep = {g.mark.idx for g in label}
                ids = {
                    p.idx
                    for p in parts
                    if np.all(p.mid >= low)
                    and np.all(p.mid <= high)
                    and p.idx not in keep
                    and p.lo[1] > low[1] - 0.25 * bond
                }
                regions.append(("crystal illustration", low, high, ids))
    regions.extend(crystal_labels(image, parts, chars, fs, bond))
    regions.extend(_ccdc_panels(image, parts, chars, fs, bond))
    regions.extend(_labelled_models(image, parts, fs, bond))
    regions.extend(_cutouts(parts, bond, lines, dims, trace))
    for kind, lo, hi, ids in regions:
        omit.update(ids)
        box = (np.r_[lo, hi] / np.tile(dims, 2)).clip(0, 1).round(7).tolist()
        if kind == "truncated scaffold" and vectors is not None:
            from .openink import read_open_scaffold

            try:
                partial = read_open_scaffold(
                    image,
                    [p for p in parts if p.idx in ids],
                    lines,
                    chars,
                    small,
                    fs,
                    bond,
                    factor,
                    vectors,
                )
            except (ValueError, RuntimeError, IndexError, KeyError) as exc:
                trace["warnings"].append(f"Partial scaffold could not be verified. {exc}")
                partial = None
            if partial:
                art, labels, record = partial
                vectors.extend(art)
                captions.extend(labels)
                trace.setdefault("annotation_only", []).append(
                    dict(record, box=box, components=sorted(ids), editable_strokes=len(art))
                )
                trace["warnings"].append(
                    "Open scaffold retained as graphics only. Check the wave cuts and stereobonds. "
                    "A cut is not a methyl group and has no assigned molecular identity."
                )
                continue
        trace.setdefault("excluded_insets", []).append(
            {"kind": kind, "box": box, "components": sorted(ids)}
        )
        trace["warnings"].append(
            f"Excluded {kind}. This is a partial drawing. See the original and the exclusion box in recognition.json."
        )
        captions.append(
            (
                Caption(
                    text="[see original]"
                    if kind == "truncated scaffold"
                    else "[crystal illustration omitted]",
                    color="#776E66",
                    size=round(fs / factor * 0.73, 3),
                    at=(((lo + hi) / 2) / dims).round(7).tolist(),
                ),
                {"annotation": True},
            )
        )
    return omit, captions


def extra_rules(parts, bond, dims, factor):
    """Simple brackets and short parallel vertical rules, excluded from chemistry."""
    from .rasterink import equivalence_rules

    bars = equivalence_rules(parts, bond)
    for p in parts:
        if min(p.ext) > bond or p.ext[0] > bond and p.idx not in bars:
            continue
        coords = []
        if p.ext[1] > 3 * bond and 0.15 * bond < p.ext[0] < 0.73 * bond:
            x = np.flatnonzero(p.mask.mean(axis=0) > 0.85)
            y = np.flatnonzero(p.mask.mean(axis=1) > 0.72)
            if len(x) < 1 or len(y) < 2 or np.ptp(y) < 0.92 * p.ext[1]:
                continue
            a = p.lo[0] + x.mean() + 0.5
            b = p.hi[0] if a < p.mid[0] else p.lo[0]
            top, bottom = p.lo[1] + y.min() + len(x) / 2, p.lo[1] + y.max() + 1 - len(x) / 2
            coords = [(b, top), (a, top), (a, bottom), (b, bottom)]
            width = len(x)
        elif p.idx in bars:
            vec = 0.5 * np.where(p.ext == max(p.ext), p.ext, 0)
            coords = [p.mid - vec, p.mid + vec]
            width = min(p.ext)
        for a, b in zip(coords, coords[1:], strict=False):
            yield (
                p.idx,
                Vector(
                    kind="rule",
                    start=(np.asarray(a) / dims).round(7).tolist(),
                    end=(np.asarray(b) / dims).round(7).tolist(),
                    line_width=round(width / factor, 4),
                ),
            )


def _ccdc_panels(image, parts, chars, fs, bond):
    """Require both the printed deposition label and a shaded, coloured 3-D object."""
    words_here = words(chars, fs, gap=0.16)

    def text(row):
        return "".join(g.char for g in row)

    xrefs = [w for w in words_here if text(w).strip("(") == "CCDC"]
    if not xrefs:
        return
    rgb = np.asarray(image)
    for w in xrefs:
        numbers = [
            t
            for t in words_here
            if re.fullmatch(r"\d{5,8}\)?", text(t))
            and abs(t[0].base - w[0].base) < 0.24 * fs
            and 0 < t[0].pos[0] - w[-1].pos[0] < 1.3 * fs
        ]
        if len(numbers) != 1:
            continue
        centre = (w[0].pos + numbers[0][-1].pos) * 0.5
        anchors = [
            p
            for p in parts
            if min(p.ext) > 3.2 * bond
            and 0.06 < p.density < 0.4
            and 0.6 * bond < centre[1] - p.hi[1] < 2.6 * bond
            and abs(centre[0] - p.mid[0]) < 1.19 * bond
        ]
        if len(anchors) != 1:
            continue
        a = anchors[0]
        x, y = a.lo.astype(int)
        r, b = a.hi.astype(int)
        tile = rgb[y:b, x:r, :3]
        if (np.ptp(tile, axis=2) > 40).mean() < 0.005 or (tile.max(2) < 246).mean() < 0.58:
            continue
        lo, hi = a.lo - 0.52 * bond, a.hi + [0.52 * bond, 0.09 * bond]
        ids = {p.idx for p in parts if np.all(p.mid >= lo) and np.all(p.mid <= hi)}
        if len(ids) < 9:
            continue
        yield ("crystal illustration above a CCDC number", lo, hi, ids)


def _labelled_models(image, parts, fs, bond):
    """A shaded model next to an equivalence rule and above [X-Ray]."""
    from .glyphs import identify
    from .rasterink import equivalence_rules

    bars = equivalence_rules(parts, bond)
    if not bars:
        return
    for part in parts:
        if not (
            3.28 * bond < min(part.ext)
            and max(part.ext) < 10 * bond
            and 0.067 < part.density < 0.37
        ):
            continue
        near = [
            p
            for p in parts
            if p.idx in bars
            and 0.25 * bond < part.lo[0] - p.hi[0] < 2.2 * bond
            and abs(p.mid[1] - part.mid[1]) < 1.7 * bond
        ]
        if len(near) != 3:
            continue
        rgb = np.asarray(image.crop((*part.lo, *part.hi)))
        values = rgb.min(2)
        if ((values > 80) & (values < 218)).mean() < 0.045 or (
            np.ptp(rgb, axis=2) > 54
        ).mean() < 0.003:
            continue
        # A small italic R can look like P. Require its descending leg as
        # well as the remaining printed characters and independent shading.
        row = sorted(
            [
                p
                for p in parts
                if abs(p.mid[0] - part.mid[0]) < 2.4 * bond
                and 0.27 * bond < p.mid[1] - part.hi[1] < 1.47 * bond
                and max(p.ext) < 1.5 * fs
            ],
            key=lambda p: p.mid[0],
        )
        if not 7 <= len(row) <= 16:
            continue
        gray = 255 - np.asarray(image).min(2)
        chars = [identify(p.mark(), gray, 1, 1.21 * fs) for p in row]
        text = "".join(g.char if g and g.score < 0.41 else "?" for g in chars)
        hit = re.search(r"\[X-[RP]ay\]", text, re.I)
        if not hit:
            continue
        letter = row[hit.start() + 3].mask
        if letter[round(0.78 * len(letter)) :, round(0.68 * letter.shape[1]) :].mean() < 0.09:
            continue
        lo = part.lo - 0.20 * bond
        hi = part.hi + 0.14 * bond
        ids = {p.idx for p in parts if np.all(p.lo >= lo) and np.all(p.hi <= hi)}
        yield ("shaded X-ray model next to an equivalence sign", lo, hi, ids)


def _runs(indices):
    return [a for a in np.split(indices, np.flatnonzero(np.diff(indices) > 1) + 1) if len(a)]


def diagram_marks(parts, gray, fs, bond, factor, trace, omitted, vectors):
    """Separate long bent shafts and attached brackets from covalent ink."""
    dims = np.array(gray.shape[::-1])
    for p in parts:
        if p.idx in omitted or p.ext[0] < 3.2 * bond:
            continue
        width, height = p.ext / bond

        def line(a, b, *, stroke, arrow=False, p=p):
            v = Vector(
                kind="forward" if arrow else "rule",
                start=((p.lo + np.array(a)) / dims).tolist(),
                end=((p.lo + np.array(b)) / dims).tolist(),
                line_width=round(float(stroke / factor), 4),
                **(
                    dict(head_length=0.71 * bond / factor, head_halfwidth=0.20 * bond / factor)
                    if arrow
                    else {}
                ),
            )
            vectors.append(v)

        w, h = p.ext
        if width > 8 and 0.065 < height < 0.24 and p.density > 0.94:
            line([0, h / 2], [w, h / 2], stroke=h)
            omitted.add(p.idx)
            continue
        if not 1.2 < height < 10 or p.density > 0.17:
            continue
        horizontal = np.flatnonzero(p.mask.mean(1) > 0.80)
        if not 0.037 * bond < len(horizontal) < 0.17 * bond or np.ptp(horizontal) > len(horizontal):
            continue
        sides = _runs(np.flatnonzero(p.mask.sum(0) > 0.78 * bond))
        if len(sides) != 2:
            continue
        left, right = sides
        if left.min() > 0.13 * bond or w - right.max() > 0.61 * bond:
            continue
        x, y, z = left.mean() + 0.5, horizontal.mean() + 0.5, right.mean() + 0.5
        stroke = len(horizontal)
        if width > 8 and y < 0.6 * bond:
            ink = p.mask.copy()
            ink[horizontal] = False
            peaks = _runs(np.flatnonzero(ink.sum(0) > 0.102 * bond))
            if len(peaks) != 3:
                continue
            cross, head = peaks[1:]
            if not (
                0.28 * bond < len(cross) < 0.86 * bond
                and 0.22 * bond < len(head) < 0.61 * bond
                and abs(head.mean() - z) < 0.08 * bond
            ):
                continue
            yy, xx = np.nonzero(ink[:, cross])
            if np.ptp(yy) < 0.35 * bond or not yy.min() < y < yy.max():
                continue
            if not (abs(xx[yy < y].mean() - xx[yy > y].mean()) < 0.19 * bond):
                continue
            start = len(vectors)
            line([x, h], [x, y], stroke=stroke)
            line([x, y], [z, y], stroke=stroke)
            # Draw the crossed reaction as a layout annotation only.
            a, b = float(cross.min()), float(cross.max())
            line([a, yy.min()], [b, yy.max()], stroke=stroke)
            line([b, yy.min()], [a, yy.max()], stroke=stroke)
            rows = np.flatnonzero(p.mask[:, right].sum(1))
            line([z, y], [z, rows.max() + 0.5], stroke=stroke, arrow=True)
            trace.setdefault("crossed_paths", []).append([start, len(vectors) - 1])
            trace["warnings"].append(
                "Crossed bent arrow. Do not infer a successful reaction from this path."
            )
        elif 0.25 * h < y < 0.78 * h and 0.16 * bond < w - z < 0.58 * bond:
            side = p.mask[:, round(z) :]
            tips = _runs(np.flatnonzero(side.mean(1) > 0.78))
            if len(tips) != 2:
                continue
            a, b = [x.mean() + 0.5 for x in tips]
            if not (b - a > 3.0 * bond and a < y < b and h - b < 0.16 * bond):
                continue
            if p.mask[: int(y), left].mean() < 0.91 or p.mask[int(a) : int(b), right].mean() < 0.90:
                continue
            line([x, 0], [x, y], stroke=stroke)
            line([x, y], [z, y], stroke=stroke)
            line([w, a], [z, a], stroke=stroke)
            line([z, a], [z, b], stroke=stroke)
            line([z, b], [w, b], stroke=stroke)
        else:
            continue
        omitted.add(p.idx)


def paired_punctuation(parts, gray, fs):
    """Reject a spurious two-segment chain only in a parenthesized text group."""
    from .glyphs import identify

    ends = [
        p
        for p in parts
        if 0.79 * fs < p.ext[1] < 1.37 * fs
        and 0.18 * fs < p.ext[0] < 0.58 * fs
        and 0.21 < p.density < 0.52
    ]
    for left in ends:
        scale = left.ext[1] / 0.95
        a = identify(left.mark(), gray, 1, scale)
        if a is None or a.char != "(" or a.score > 0.31:
            continue
        for right in ends:
            if not 0.48 * scale < right.mid[0] - left.mid[0] < 1.89 * scale:
                continue
            if (
                abs(left.mid[1] - right.mid[1]) > 0.09 * scale
                or abs(left.ext[1] - right.ext[1]) > 0.09 * scale
            ):
                continue
            b = identify(right.mark(), gray, 1, scale)
            if not b or b.char != ")" or b.score > 0.31:
                continue
            inside = [
                p
                for p in parts
                if left.mid[0] < p.mid[0] < right.mid[0]
                and abs(p.mid[1] - left.mid[1]) < 0.29 * scale
            ]
            if not 1 <= len(inside) <= 2:
                continue
            marks = [identify(p.mark(), gray, 1, scale) for p in inside]
            if all(g and g.score < 0.32 and g.char in "+-0123456789" for g in marks):
                yield left.idx
                yield right.idx
