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


def _foreshortened(marks, bond, fs):
    """O-rich projections may have many more C–O stubs than full bonds.
    Require a repeated full-length mode and multiple matching capital O outlines.
    """
    from .ink import outline

    if fs < 0.85 * bond:
        return bond
    round_caps = [
        p
        for p in marks
        if p.curved
        and 8 <= len(p.xy) <= 16
        and 0.73 * bond < p.ext[1] < 1.01 * bond
        and 0.83 < p.ext[0] / p.ext[1] < 1.06
    ]
    if len(round_caps) < 6:
        return bond
    cap = float(np.median([q.ext[1] for q in round_caps]))
    typical = [
        s.length
        for p in marks
        if (s := outline(p))
        and 1.69 * cap < s.length < 2.14 * cap
        and 0.02 < min(s.w0, s.w1) / s.length < 0.084
    ]
    if len(typical) < 8 or len(typical) < 0.25 * len(round_caps):
        return bond
    mode = np.median(typical)
    if np.median(abs(np.asarray(typical) - mode)) > 0.091 * mode:
        return bond
    return round(float(mode), 5)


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
    if recipe.method == "auto" and recipe.read_arrows and not recipe.lines:
        from .inktext import non_step_graphics

        lines = non_step_graphics(lines, trace, bond)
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
        ring_legend=trace.get("ring_legend", {}).get("abbreviation")
        if captions and lines
        else None,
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


def _outlined_source(src, c, recipe, *, insets=None):
    if not c.width_pt or src.suffix.lower() != ".pdf":
        raise ValueError("Vector mode requires a vector PDF. Use optical replication for images.")
    data = src.read_bytes()
    if hashlib.sha256(data).hexdigest() != c.info["sha256"]:
        raise ValueError("The PDF changed during extraction")
    size = c.info["page_size_pt"]
    box = c.info["box"]
    dims = (np.array(box[2:]) - box[:2]) * size
    marks = read_paths(data, c.info["page"], box, size, insets=insets)
    if not marks:
        raise ValueError("No vector paths. Use optical replication for a raster scan.")
    bond = recipe.bond or round(estimate(marks), 5)
    if recipe.method == "auto" and not recipe.bond and not recipe.font:
        bond = _foreshortened(marks, bond, _font(marks, bond))
    return marks, dims, bond, recipe.font or _font(marks, bond)


def _discover(marks, used, gray, factor, fs, bond, dims, trace, *, auto=False, legend=None):
    """Propose molecular regions from connected strokes, retaining exact path IDs.

    A molecule's text can share a bounding rectangle with its neighbour or an
    arrow condition. Use stroke membership, not the enclosing rectangle, to
    avoid taking the other item's glyphs. Re-run the ordinary reader per group.
    """
    from .inkfeatures import caption_hyphens
    from .replica import Region

    skip = caption_hyphens(marks, fs, gray, factor) if auto else set()
    art = [p.scaled(bond) for p in marks if p.idx not in used]
    sk = measure(art, gray, factor * bond, fs / bond, auto=auto, discovery=auto)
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
    if auto and legend is not None:
        from .benzyl import find_key

        if key := find_key(sk, components, art, fs / bond, dims / bond):
            legend.update(key)
            used.update(key["paths"])
            trace["ring_legend"] = {"abbreviation": key["label"], "paths": sorted(key["paths"])}
            trace.setdefault("annotation_only", []).append(
                {
                    "reason": "Benzyl substituent definition with a wavy attachment boundary.",
                    "paths": sorted(key["paths"]),
                }
            )
    trace["isolated_stroke_paths"] = []
    selected = []
    for vertices in components:
        if legend and vertices == legend["vertices"]:
            continue
        edges = [e for a, b, e in sk.links if a in vertices]
        ids = {i for e in edges for i in e.ids}
        if ids and ids.issubset(skip):
            # Only return a standalone hyphen run. Embedded hyphens can
            # be vital to a group name such as t-BuNH.
            continue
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
                    extended = (
                        edge.get("kind") == "hash"
                        and len(edge.get("paths", ())) >= 5
                        and norm(delta) > 1.06
                    )
                    tips.append((index, edge[a], pt, unit(delta), extended))
    if not tips:
        return []
    points = np.array([t[2] for t in tips])
    hits = []
    seen = set()
    for word in tokens:
        for letter in word:
            if not letter.char.isalpha() or letter.mark.ext[1] < 0.39 * fs:
                continue
            pos = letter.pos / bond
            for k in np.where((np.abs(points - pos) < 1.19).all(1))[0]:
                idx, vertex, pt, direction, extended = tips[k]
                if (idx, vertex) in seen:
                    continue
                advance = (pos - pt) @ direction
                error = abs((pos - pt) @ perp(direction))
                if not (
                    -0.02 < advance < 0.70 and error < min(0.235, 0.115 + 0.38 * advance)
                ) and not (extended and 0.70 <= advance < 1.16 and error < 0.10):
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


def _printed_condition(hit, record, trace):
    """A full-length methyl branch above a separate comma-delimited conditions line."""
    if hit["advance_bonds"] < 0.55 or hit["text"] not in (
        "DIC",
        "DCC",
        "THF",
        "DMF",
        "DMSO",
        "DIPEA",
    ):
        return False
    sketch = record["trace"]
    vertex = hit["vertex"]
    edges = [b for b in sketch["bonds"] if vertex in (b["from"], b["to"])]
    if len(edges) != 1 or edges[0]["kind"] != "plain" or edges[0]["double"]:
        return False
    edge = edges[0]
    delta = (
        np.asarray(sketch["vertices"][vertex]["xy"])
        - sketch["vertices"][edge["to"] if edge["from"] == vertex else edge["from"]]["xy"]
    )
    if not 0.96 < np.linalg.norm(delta) < 1.05 or delta[1] < 0.94:
        return False
    for v in trace.get("caption_candidates", []):
        first, sep, rest = v["caption"]["text"].partition(",")
        if (
            sep
            and rest.strip()
            and first == hit["text"]
            and isinstance(v.get("origin"), int)
            and v["origin"] < hit["path"] <= v["origin"] + 2 * len(first)
        ):
            return True
    return False


def _guard_labels(free, gray, factor, fs, bond, records, trace):
    from .glyphs import glyphs, words

    if not free:
        return False
    gs = glyphs(free, gray, factor, fs)
    hits = _dangling_text(words(gs, fs, gap=0.20), fs, bond, records)
    conditions = [h for h in hits if _printed_condition(h, records[h["position"] - 1], trace)]
    if conditions:
        trace["nearby_reagent_captions"] = conditions
        trace.setdefault("warnings", []).append(
            "Review reagent captions close to a full-length terminal bond."
        )
        hits = [h for h in hits if h not in conditions]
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


def vector_trace(src, c, recipe, *, choice=0):
    positional = None
    signals = []
    insets = []
    hints = recipe.method == "landmarks"
    if hints:
        from .landmarks import read_landmarks, scale_for_hints

        dims, bond, scale = scale_for_hints(c, recipe)
        marks = []
        fs = recipe.font or round(bond * 2 / 3, 3)
    else:
        marks, dims, bond, fs = _outlined_source(
            src, c, recipe, insets=insets if recipe.method == "auto" else None
        )
        scale = bond * c.info["dpi"] / 72
    trace = {
        "method": "assisted-landmarks" if hints else "outlined-pdf",
        "bond_pt": bond,
        "font_pt": fs,
        "coordinates": "Vertices are local top-left x,y in bond lengths. Captions and arrows use fractions of the crop.",
        "review": "These are candidate graphs, not a declaration of identity. Review every group, stereobond, line of type and arrow.",
    }
    gray = 255 - np.array(c.image).min(axis=2)
    framed = []
    notes = []
    if recipe.method == "auto" and recipe.detect_regions and recipe.read_captions:
        from .hypothesis import panels

        marks, framed, notes = panels(marks, gray, scale / bond, fs, bond, dims, trace)
    found = arrows(marks, dims, bond)
    found.extend(framed)
    barred = []
    if recipe.method == "auto":
        from .inktext import barred_arrows, dashed_arrows, shadow_frames

        barred = barred_arrows(marks, dims, bond, found)
        if recipe.read_arrows and not recipe.lines:
            before = len(found)
            found.extend(dashed_arrows(marks, dims, bond))
            dashed = [i for i in range(before, len(found)) if found[i][0].kind == "forward"]
            if dashed:
                trace["dashed_arrow_indices"] = dashed
                trace.setdefault("warnings", []).append(
                    "Dashed arrows are graphical indications only. Check the proposed sequence in the source."
                )
        found.extend(shadow_frames(marks, dims, bond))
    taken = {i for _, ids in found for i in ids}
    found.extend(decorations([p for p in marks if p.idx not in taken], dims, bond))
    if recipe.method == "auto":
        from .inktext import converging_tails, elbow_arrows, illustrative_marks

        found.extend(converging_tails(marks, dims, bond, found))
        found.extend(illustrative_marks(marks, dims, bond))
        found.extend(elbow_arrows(marks, dims, bond, {i for _, paths in found for i in paths}))
        from .inktext import connected_tails, curved_connections, orthogonal_rules, retro_rules

        found.extend(retro_rules(marks, dims, bond, {i for _, paths in found for i in paths}))
        found.extend(
            curved_connections(marks, dims, bond, {i for _, paths in found for i in paths})
        )
    used = {i for _, ids in found for i in ids}
    items = []
    records = []
    factor = scale / bond
    annotations = []
    extra = []
    from .inkgraph import Sketch

    auto = recipe.method == "auto"
    if auto:
        from .inkfeatures import apply_charges, charge_pairs
        from .mechanism import mechanism

        charges = charge_pairs(marks, gray, factor, fs, bond, used, trace)
        if recipe.detect_regions:
            from .inkfeatures import isolated_cyanide

            extra = list(isolated_cyanide(marks, gray, factor, fs, bond, dims, used))
        from .specialmarks import catalyst_layer, lone_pairs, single_electrons

        signals, fishhooks = single_electrons(marks, bond, dims, used, trace)
        found.extend(fishhooks)
        dots = lone_pairs(marks, bond, fs, dims, used)
        panel, metal = (
            catalyst_layer(marks, gray, factor, fs, bond, dims, used, trace)
            if recipe.detect_regions
            else ([], [])
        )
        found.extend(panel)
        vectors, annotations = mechanism(marks, dims, gray, factor, fs, bond, used, trace)
        annotations.extend(metal)
        annotations.extend(dots)
        found.extend(vectors)
        from .inktext import return_rules

        for detector in (connected_tails, return_rules, orthogonal_rules):
            for line, ids in detector(marks, dims, bond, found):
                found.append((line, ids))
                used.update(ids)
        if insets:
            from .inkfeatures import isolate_insets

            annotations.extend(
                isolate_insets(
                    insets,
                    [p for p in marks if p.idx not in used],
                    gray,
                    factor,
                    fs,
                    dims,
                    bond,
                    trace,
                )
            )
    if auto and recipe.detect_regions:
        from .positional import positional_evidence

        positional = positional_evidence(marks, used, bond, fs, dims, gray, factor)
    brackets = list(pairs(marks, gray, bond, scale, fs))
    legend = {}
    regions = (
        _discover(marks, used, gray, factor, fs, bond, dims, trace, auto=auto, legend=legend)
        if recipe.detect_regions
        else [(r, None) for r in recipe.molecules]
    )
    if legend:
        found.extend((line, []) for line in legend["lines"])
        annotations.extend(
            (c.model_copy(update={"size": fs}), note) for c, note in legend["captions"]
        )
    if extra:
        regions.extend(extra)
        regions.sort(key=lambda p: (p[0].box[1], p[0].box[0]))
        trace["automatic_regions"] = len(regions)
    table = None
    groups = []
    if auto and recipe.read_captions and recipe.detect_regions and recipe.read_arrows:
        from .variableink import free_groups, process

        groups = free_groups(marks, gray, factor, fs, bond, used, regions)
    if auto and recipe.read_captions and not positional:
        from .legends import find_table

        table = find_table(marks, gray, factor, fs, bond, dims, used, regions)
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
        if isinstance(group, Sketch):
            rec["paths"] = sorted(group.links[0][2].ids)
            rec["role"] = "explicit ionic reagent"
        elif group is None:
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
                group
                if isinstance(group, Sketch)
                else (
                    read_landmarks(r, gray, scale, rec)
                    if hints
                    else measure(region, gray, scale, fs / bond, edits=edits, auto=auto)
                )
            )
            if auto:
                from .benzyl import apply_key

                apply_key(sk, legend.get("label"))
            if auto and charges:
                apply_charges(sk, charges)
            used.difference_update(sk.released)
            if auto:
                from .printcheck import hydrochloride

                annotations.extend(
                    hydrochloride(sk, marks, used, gray, factor, fs, bond, dims, rec)
                )
            if (
                groups
                and isinstance(group, list)
                and process(
                    sk,
                    groups,
                    table,
                    rec,
                    trace,
                    choice,
                    used,
                    marks,
                    gray,
                    factor,
                    fs,
                    bond,
                    dims,
                    found,
                    annotations,
                )
            ):
                records.pop()
                continue
            if table and not table.get("stacked"):
                from .legends import apply_table

                apply_table(sk, table, rec, trace, choice, used)
            if signals:
                from .specialmarks import assign_electrons

                assign_electrons(sk, signals, rec)
            if positional:
                from .positional import apply_position

                apply_position(sk, positional, rec, trace, choice)
            rec["trace"] = sk.summary()
            printed = deepcopy(sk) if brackets else None
            used.update(expand(sk, brackets, rec, extended=auto))
            if "expanded_repeat" in rec:
                from .repeats import typography

                typography(rec["expanded_repeat"], marks, bond)
            if set(edits["labels"]) - {str(row["path"]) for row in sk.labels}:
                raise ValueError("Label override does not match a detected token")
            if set(edits["stereo"]) - {str(e.ids[0]) for _, _, e in sk.links}:
                raise ValueError("Stereo override does not match a detected bond")
            result = decode_sketch(
                sk,
                edits=edits,
                reference_stereo=resolve(ref).mol if r.complete_stereo else None,
                record=rec,
                perspective=recipe.method == "auto",
                check_occlusions=auto and bool(trace.get("equivalence_centers_pt")),
            )
            mol, item, *_ = result
            rec["trace"] = sk.summary()
            if rec.get("chair_projection"):
                rec["confidence"] = "projection-hypothesis"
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
    if not records:
        raise ValueError(
            "Only generic structures found. Supply identities before molecular export."
        )
    if signals:
        locations = [s["paths"][0] for r in records for s in r.get("single_electrons", [])]
        if sorted(locations) != sorted(ids[0] for _, ids in signals):
            raise ValueError("Unresolved dot and single-barb arrow. Review the radical position.")
    free = [m for m in marks if m.idx not in used]
    if auto and recipe.read_arrows and not recipe.lines:
        from .inktext import site_highlights

        for line, paths, site in site_highlights(free, records, dims, bond):
            found.append((line, paths))
            used.update(paths)
            trace.setdefault("site_highlights", []).append(site)
        if trace.get("site_highlights"):
            free = [m for m in free if m.idx not in used]
    read = read_captions(free, gray, factor, fs, dims) if recipe.read_captions and not hints else []
    read.extend(annotations)
    read.extend(notes)
    if table:
        from .legends import _check_range, highlight_table

        if table.get("numbered"):
            _check_range(table, records)
        if not trace.get("variant_tables"):
            raise ValueError("No supported bond end for the printed substituent table.")
        highlight_table(read, trace)
    if positional and recipe.read_captions:
        from .positional import highlight_position

        highlight_position(read, trace, choice)
    if auto and len(items) == len(records):
        from .occlusion import confirm
        from .printcheck import audit_printed

        confirm(items, records, trace, dims, bond)
        audit_printed(read, items, records, trace, dims, bond)
    trace["caption_candidates"] = [
        {**v, "caption": t.model_dump(exclude_defaults=True)} for t, v in read
    ]
    trace["arrow_candidates"] = [v.model_dump(exclude_defaults=True) for v, _ in found]
    trace["supplied_captions"] = bool(recipe.captions)
    trace["supplied_lines"] = bool(recipe.lines)
    captions = recipe.captions or [t for t, _ in read]
    lines = recipe.lines or ([v for v, _ in found] if recipe.read_arrows else [])
    crossed = _no_reaction(captions, lines, dims, bond)
    if barred and recipe.read_arrows and not recipe.lines:
        crossed = sorted(set(crossed + barred))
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
