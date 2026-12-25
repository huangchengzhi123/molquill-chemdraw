"""Vector-PDF replication. Propose editable drafts, never certify chemical identity by appearance."""

import hashlib
from collections import Counter
from copy import deepcopy

import numpy as np

from .chemistry import canonical, resolve, unspecified
from .ink import estimate, read_paths
from .inkgraph import decode_sketch, ink_pose, measure
from .inktext import arrows, decorations, read_captions, subset
from .repeats import expand, pairs
from .schema import Canvas, Figure


def _font(marks, bond):
    # Modal height of a capital letter, ignoring the many small counters.
    cap = [
        float(m.ext[1])
        for m in marks
        if m.curved
        and 0.30 * bond < m.ext[1] < 0.68 * bond
        and 0.23 * m.ext[1] < m.ext[0] < 1.33 * m.ext[1]
    ]
    if len(cap) < 3:
        return round(bond * 0.68, 3)
    bins = Counter(round(h / bond * 75) for h in cap)
    best = max(bins, key=lambda i: (bins[i - 1] + bins[i] + bins[i + 1]) * (i**1.6))
    scale = [v for v in cap if abs(v / bond * 75 - best) < 1.54]
    return round(float(np.median(scale)) / 0.733, 3)


def _canvas(recipe, dims, bond, fs, items, captions, lines, trace):
    # Only a single translation is applied. Hidden atoms may extend outside
    # the printed crop, so make room for their chemically expandable groups.
    from .replica import _space_expansions

    pts = np.vstack([result[2] for _, result in items]) * bond
    shift = bond * 2.25 - np.minimum(pts.min(axis=0), 0)
    size = shift + np.maximum(pts.max(axis=0), dims) + 2.25 * bond
    poses = [
        ink_pose(sk, result, (result[2] * bond + shift).round(5).tolist()) for sk, result in items
    ]

    def absolute(point):
        return (dims * point + shift).round(5).tolist()

    captions = [t.model_copy(update={"at": absolute(t.at)}) for t in captions]
    lines = [
        v.model_copy(update={"start": absolute(v.start), "end": absolute(v.end)}) for v in lines
    ]
    thick = [
        max(e.w0, e.w1) * bond
        for sk, _ in items
        for _, _, e in sk.links
        if e.kind in ("wedge", "bold", "bars")
    ]
    width = round(float(np.median([sk.width for sk, _ in items])) * bond, 4)
    bold = round(float(np.median(thick)), 4) if thick else 3.2 * width
    pitches = [e.pitch * bond for sk, _ in items for _, _, e in sk.links if e.pitch]
    pitch = min(25.0, round(float(np.median(pitches)), 4)) if pitches else None
    # Label clearance shortens the rendered bond. With a two-bar source,
    # reusing the sampled gap verbatim can leave a single isolated speck.
    if pitch and any(
        e.pitch
        and len(e.ids) == 2
        and e.kind in ("hash", "bars")
        and (sk.nodes[a].label != "C" or sk.nodes[b].label != "C")
        for sk, _ in items
        for a, b, e in sk.links
    ):
        pitch = min(pitch, round(0.14 * bond, 3))
    canvas = Canvas(
        width=round(float(size[0]), 4),
        height=round(float(size[1]), 4),
        bond=bond,
        stroke=recipe.stroke or width,
        font=fs,
        bold_width=recipe.bold_width or min(20, round(bold, 4)),
        hash_spacing=recipe.hash_spacing or pitch,
        spacing=recipe.spacing,
        margin=recipe.margin,
        font_name=recipe.font_name,
        poses=poses,
        captions=captions,
        lines=lines,
    )
    trace["origin_pt"] = shift.round(5).tolist()
    molecules = [r[1] for _, r in items]
    trace["repositioned_hidden_atoms"] = [
        _space_expansions(item, pose, canvas) for item, pose in zip(molecules, poses, strict=True)
    ]
    return Figure(molecules=molecules, style=recipe.style, canvas=canvas)


def _outlined_source(src, c, recipe):
    if not c.width_pt or src.suffix.lower() != ".pdf":
        raise ValueError("Vector mode requires a vector PDF. Use optical replication for images.")
    data = src.read_bytes()
    if hashlib.sha256(data).hexdigest() != c.info["sha256"]:
        raise ValueError("The PDF changed during extraction")
    size = c.info["page_size_pt"]
    box = c.info["box"]
    dims = (np.array(box[2:]) - box[:2]) * size
    marks = read_paths(data, c.info["page"], box, size)
    if not marks:
        raise ValueError("No vector paths. Use optical replication for a raster scan.")
    bond = recipe.bond or round(estimate(marks), 5)
    return marks, dims, bond, recipe.font or _font(marks, bond)


def _discover(marks, used, gray, factor, fs, bond, dims, trace):
    """Propose molecular regions from connected strokes, retaining exact path IDs.

    A molecule's text can share a bounding rectangle with its neighbour or an
    arrow condition. Use stroke membership, not the enclosing rectangle, to
    avoid taking the other item's glyphs. Re-run the ordinary reader per group.
    """
    from .replica import Region

    art = [p.scaled(bond) for p in marks if p.idx not in used]
    sk = measure(art, gray, factor * bond, fs / bond)
    components = []
    assigned = set()
    for start in range(len(sk.nodes)):
        if start in assigned:
            continue
        stack = [start]
        vertices = set()
        while stack:
            pos = stack.pop()
            if pos in vertices:
                continue
            vertices.add(pos)
            stack.extend(j for j, _ in sk.nodes[pos].edges if j not in vertices)
        assigned.update(vertices)
        components.append(vertices)
    trace["isolated_stroke_paths"] = []
    selected = []
    for vertices in components:
        edges = [e for a, b, e in sk.links if a in vertices]
        ids = {i for e in edges for i in e.ids}
        if len(vertices) < 3 and len(components) > 1:
            trace["isolated_stroke_paths"].extend(sorted(ids))
            continue
        if len(selected) >= 32:
            raise ValueError("More than 32 connected structures. Use smaller crops.")
        # Include counter contours, dots, and each letter in a group, even
        # where only the attachment glyph owns the connection.
        for i in vertices:
            ident = sk.nodes[i].glyph
            if ident is None:
                continue
            lo, hi = sk.label_bounds[ident]
            ids.update(
                p.idx for p in art if np.all(p.mid >= lo - 0.02) and np.all(p.mid <= hi + 0.02)
            )
        for e in edges:
            if e.dot is not None:
                ids.update(p.idx for p in art if np.linalg.norm(p.mid - e.dot) < 0.035)
        part = [p for p in art if p.idx in ids]
        lo = np.min([p.lo for p in part], axis=0)
        hi = np.max([p.hi for p in part], axis=0)
        bounds = (
            (np.r_[lo - 0.12, hi + 0.12] * bond / np.tile(dims, 2)).clip(0, 1).round(7).tolist()
        )
        selected.append((Region(box=bounds), part))
    if not selected:
        raise ValueError("No connected structures found. Use explicit molecule regions.")
    # Order is spatial only, never an inferred reaction order.
    selected.sort(key=lambda pair: (pair[0].box[1], pair[0].box[0]))
    trace["automatic_regions"] = len(selected)
    if trace["isolated_stroke_paths"]:
        trace["isolated_warning"] = (
            "Single isolated strokes were not assigned to structures. Check small molecules and salts."
        )
    return selected


def _dangling_text(tokens, fs, bond, records):
    """Reject a free label that may actually be a bonded substituent.

    Use the unrepeated printed vertices. A graph roundtrip cannot detect a
    missing abbreviation rendered separately as text beside a methyl group.
    """
    from .ink import norm, perp, unit

    tips = []
    for index, record in enumerate(records):
        sketch = record.get("trace", {})
        nodes = sketch.get("vertices", [])
        for edge in sketch.get("bonds", []):
            for a, b in [("from", "to"), ("to", "from")]:
                node = nodes[edge[a]]
                if node["label"] != "C" or node["degree"] != 1:
                    continue
                pt = np.asarray(node["xy"])
                delta = pt - nodes[edge[b]]["xy"]
                if norm(delta) > 0.08:
                    tips.append((index, edge[a], pt, unit(delta)))
    if not tips:
        return []
    points = np.array([pt for _, _, pt, _ in tips])
    hits = []
    seen = set()
    for word in tokens:
        for letter in word:
            if not letter.char.isalpha() or letter.mark.ext[1] < 0.39 * fs:
                continue
            pos = letter.pos / bond
            for k in np.where((np.abs(points - pos) < 0.74).all(1))[0]:
                idx, vertex, pt, direction = tips[k]
                if (idx, vertex) in seen:
                    continue
                advance = (pos - pt) @ direction
                error = abs((pos - pt) @ perp(direction))
                if not (-0.02 < advance < 0.70 and error < min(0.235, 0.115 + 0.38 * advance)):
                    continue
                seen.add((idx, vertex))
                hits.append(
                    {
                        "position": idx + 1,
                        "vertex": vertex,
                        "path": letter.mark.idx,
                        "text": "".join(g.char for g in word)[:64],
                        "advance_bonds": round(float(advance), 4),
                        "perpendicular_bonds": round(float(error), 4),
                    }
                )
    return hits


def _guard_labels(free, gray, factor, fs, bond, records, trace):
    from .glyphs import glyphs, words

    if not free:
        return False
    gs = glyphs(free, gray, factor, fs)
    hits = _dangling_text(words(gs, fs, gap=0.20), fs, bond, records)
    if not hits:
        return False
    trace["unconnected_labels"] = hits
    for hit in hits:
        rec = records[hit["position"] - 1]
        rec.setdefault(
            "issue",
            f"Possible missing group at path {hit['path']}. "
            "An unconnected letter lies at a bond end. Check the label or supply landmarks.",
        )
        rec["confidence"] = "unresolved"
        rec.pop("selected", None)
    return True


def _no_reaction(captions, lines, dims, bond):
    """Find an X on a shaft paired with an explicit nearby negative result."""
    crosses = []
    negatives = []
    for t in captions:
        value = t.text.strip().casefold()
        if value not in {
            "x",
            "×",
            "no reaction",
            "no conversion",
            "n.r.",
            "n.r",
            "未反应",
            "不反应",
        }:
            continue
        center = np.array(t.at) * dims + [
            0.34 * t.size * len(value) if t.left else 0.0,
            -0.34 * t.size,
        ]
        (crosses if value in {"x", "×"} else negatives).append(center)
    out = []
    for i, v in enumerate(lines):
        if v.kind != "forward":
            continue
        p, q = np.array(v.start) * dims, np.array(v.end) * dims
        if not any(np.linalg.norm(n - q) < 2.15 * bond for n in negatives):
            continue
        direction = (q - p) / np.linalg.norm(q - p)
        for mark in crosses:
            t = (mark - p) @ direction
            if (
                0 < t < np.linalg.norm(q - p)
                and np.linalg.norm(mark - p - t * direction) < 0.25 * bond
            ):
                out.append(i)
                break
    return out


def vector_trace(src, c, recipe):
    hints = recipe.method == "landmarks"
    if hints:
        from .landmarks import read_landmarks, scale_for_hints

        dims, bond, scale = scale_for_hints(c, recipe)
        marks = []
        fs = recipe.font or round(bond * 2 / 3, 3)
    else:
        marks, dims, bond, fs = _outlined_source(src, c, recipe)
        scale = bond * c.info["dpi"] / 72
    trace = {
        "method": "assisted-landmarks" if hints else "outlined-pdf",
        "bond_pt": bond,
        "font_pt": fs,
        "coordinates": "Vertices are local top-left x,y in bond lengths. Captions and arrows use fractions of the crop.",
        "review": "These are candidate graphs, not a declaration of identity. Review every group, stereobond, line of type and arrow.",
    }
    gray = 255 - np.array(c.image).min(axis=2)
    found = arrows(marks, dims, bond)
    found.extend(decorations(marks, dims, bond))
    used = {i for _, ids in found for i in ids}
    items = []
    records = []
    factor = scale / bond
    brackets = list(pairs(marks, gray, bond, scale, fs))
    regions = (
        _discover(marks, used, gray, factor, fs, bond, dims, trace)
        if recipe.detect_regions
        else [(r, None) for r in recipe.molecules]
    )
    for r, group in regions:
        rec = {
            "box": r.box,
            "match": None,
            "expected": None,
            "confidence": "assisted-landmarks" if hints else "vector-candidate",
            "candidate_counts": {},
            "attempts": [],
        }
        if r.exclude:
            rec["excluded_from_reading"] = r.exclude
        ref = r.identity()
        if ref:
            rec["expected"] = resolve(ref).expected
        records.append(rec)
        if group is None:
            chosen = subset(marks, r, dims)
            region = [p.scaled(bond) for p in chosen if p.idx not in used]
            used.update(m.idx for m in chosen)
        else:
            region = group
            rec["paths"] = sorted(p.idx for p in group)
            used.update(rec["paths"])
        edits = {"labels": r.vector_labels, "stereo": r.vector_stereo}
        try:
            sk = (
                read_landmarks(r, gray, scale, rec)
                if hints
                else measure(region, gray, scale, fs / bond, edits=edits)
            )
            used.difference_update(sk.released)
            rec["trace"] = sk.summary()
            printed = deepcopy(sk) if brackets else None
            used.update(expand(sk, brackets, rec))
            if set(edits["labels"]) - {str(row["path"]) for row in sk.labels}:
                raise ValueError("Label override does not match a detected token")
            if set(edits["stereo"]) - {str(e.ids[0]) for _, _, e in sk.links}:
                raise ValueError("Stereo override does not match a detected bond")
            result = decode_sketch(
                sk,
                edits=edits,
                reference_stereo=resolve(ref).mol if r.complete_stereo else None,
                record=rec,
            )
            mol, item, *_ = result
            rec["trace"] = sk.summary()
            candidate = canonical(mol)
            rec["candidate_counts"] = {rec.get("stereo_completion", {}).get("traced", candidate): 1}
            rec["abbreviations"] = item.abbreviate
            rec["unspecified_stereo"] = unspecified(mol)
            if resolve(item).expected != candidate:
                raise ValueError("Graph changed when converted to isomeric SMILES")
            if ref:
                rec["match"] = candidate == rec["expected"]
                if not rec["match"]:
                    from .replica import _disagreements

                    rec["alternative_differences"] = [
                        {
                            "candidate": candidate,
                            "count": 1,
                            "differences": _disagreements(mol, resolve(ref).mol)[:24],
                        }
                    ]
                    raise ValueError(
                        "Vector graph differs from the supplied reference. Review labels and stereo."
                    )
            rec["selected"] = candidate
            if "expanded_repeat" in rec and not r.complete_stereo:
                try:
                    short = decode_sketch(printed, edits=edits)
                    short_pose = ink_pose(printed, short, short[2].round(6).tolist())
                    rec["expanded_repeat"]["notation"] = {
                        "warning": "Incomplete drawing template. Never use as the molecular identity. See selected.",
                        "item": short[1].model_dump(exclude_defaults=True),
                        "pose_in_bonds": short_pose.model_dump(exclude_defaults=True),
                        "atom_indices": [short[5][i] for i in range(len(printed.nodes))],
                    }
                except (RuntimeError, ValueError, IndexError):
                    sk.notes.append(
                        "The bracketed companion is unavailable. Review the expanded drawing."
                    )
            if edits["labels"] or edits["stereo"] or r.complete_stereo:
                rec["confidence"] = "reviewed-vector-input"
            items.append((sk, result))
        except (ValueError, RuntimeError, IndexError) as exc:
            rec["issue"] = str(exc)[:400]
            rec["confidence"] = "unresolved"
    free = [m for m in marks if m.idx not in used]
    read = read_captions(free, gray, factor, fs, dims) if recipe.read_captions and not hints else []
    trace["caption_candidates"] = [
        {**v, "caption": t.model_dump(exclude_defaults=True)} for t, v in read
    ]
    trace["arrow_candidates"] = [v.model_dump(exclude_defaults=True) for v, _ in found]
    trace["supplied_captions"] = bool(recipe.captions)
    trace["supplied_lines"] = bool(recipe.lines)
    captions = recipe.captions or [t for t, _ in read]
    lines = recipe.lines or ([v for v, _ in found] if recipe.read_arrows else [])
    crossed = _no_reaction(captions, lines, dims, bond)
    if crossed:
        trace["no_reaction_line_indices"] = crossed
        if any(lines[i].reactants for i in crossed):
            records[0]["issue"] = (
                "A no-reaction arrow has reaction roles. Review the crossed-out line."
            )
            return None, records, trace
    if any(v.kind == "curved_arrow" for v in lines):
        trace["curved_annotation_count"] = sum(v.kind == "curved_arrow" for v in lines)
    if not hints and _guard_labels(free, gray, factor, fs, bond, records, trace):
        return None, records, trace
    if len(items) != len(records):
        return None, records, trace
    return _canvas(recipe, dims, bond, fs, items, captions, lines, trace), records, trace
