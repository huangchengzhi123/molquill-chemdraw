"""Automatic raster draft with auditable stroke profiles. No anchors or reference SMILES."""

from dataclasses import replace

import numpy as np

from .chemistry import canonical, resolve, unspecified
from .inkgraph import Sketch, decode_sketch
from .pixels import components, extract_parts, remove_insets, scales
from .rastergraph import groups, labels, strokes
from .rastertext import read_raster_text
from .vectors import _canvas


def _mask(parts, gray, discard):
    result = gray.copy()
    for p in parts:
        if p.idx in discard:
            x, y = p.lo.astype(int)
            w, h = p.ext.astype(int)
            result[y : y + h, x : x + w][p.mask] = 0
    return result


def _sketch(nodes, indices, edges, details, by_id):
    ids = {i: k for k, i in enumerate(indices)}
    local = [replace(nodes[i], edges=[]) for i in indices]
    links = []
    review = []
    measures = []
    read = []
    issues = []
    for node in local:
        if node.glyph is not None:
            t = by_id[node.glyph]
            read.append(
                {
                    "path": node.glyph,
                    "reading": t.spelling,
                    "label": node.label,
                    "worst_error": round(max(c.score for c in t.chars), 4),
                    "components": t.ids,
                }
            )
    for i, j, e in edges:
        a, b = ids[i], ids[j]
        info = dict(details[e.ids[0]], pair=[a, b])
        if "review" in info:
            review.append(f"Check vertices {a} and {b} for {info['review']}.")
            if info["review"] not in ("possible wavy bond",):
                issues.append(review[-1])
        measures.append(info)
        edge = replace(e, ids=(len(measures) - 1,))
        if e.kind == "hash":
            edge.pitch = info.get("hatches", {}).get(
                "pitch", (0.64 if local[b].glyph is not None else 0.98) / (info["bars"] + 1)
            )
        local[a].edges.append((b, edge))
        local[b].edges.append((a, edge))
        links.append((a, b, edge))
    widths = [(e.w0 + e.w1) / 2 for a, b, e in links if e.kind == "plain" and not e.double]
    width = round(float(np.clip(np.median(widths) if widths else 0.052, 0.019, 0.115)), 5)
    return Sketch(local, links, review, read, [], width), measures, issues


def _text(parts, gray, used, accepted, bond, fs, factor, rgb, trace):
    import cv2

    from .rasterink import background_spill, caption_palette, colour_mark

    # Unconnected bars and double-bond insets must never be read as text.
    bonds = np.zeros_like(gray)
    for sk in accepted:
        for a, b, e in sk.links:
            start, end = [tuple(np.rint(sk.nodes[v].xy * bond).astype(int)) for v in (a, b)]
            cv2.line(bonds, start, end, 255, max(1, round(bond * (0.47 if e.double else 0.28))))
    free = []
    dropped = []
    from .rastertext import frame_marks

    for p in parts:
        if p.idx in used:
            if min(p.ext) > 2.3 * bond:
                free.extend(g.scaled(factor) for g in frame_marks(p, bond, fs, gray))
            continue
        x, y = p.lo.astype(int)
        w, h = p.ext.astype(int)
        if np.mean(bonds[y : y + h, x : x + w][p.mask]) > 38 and not (
            0.41 * fs < h < 0.84 * fs and 0.175 * fs < w < 0.78 * fs and p.density > 0.19
        ):
            continue
        # Keep all original pixels for bonds and stereochemistry. Only free
        # text is vulnerable to threshold islands around a colour gradient.
        if background_spill(rgb, p, fs):
            trace.setdefault("caption_background_components", []).append(p.idx)
            continue
        if max(w, h) > 1.42 * fs:
            dropped.append(p.idx)
            continue
        mark = colour_mark(rgb, p, p.mark())
        free.append(mark.scaled(factor))
    from .mixedtype import large_rows

    free = caption_palette(rgb, free, factor)
    titles = large_rows(free, gray, factor, fs / factor, np.array(gray.shape[::-1]) / factor, trace)
    return titles + read_raster_text(
        free, gray, factor, fs / factor, np.array(gray.shape[::-1]) / factor
    ), dropped


def bitmap_trace(c, recipe, *, choice=0):
    rgb = np.asarray(c.image)
    gray = 255 - rgb.min(2)
    from .rasterink import tint

    parts = components(gray)
    partmap = {p.idx: p for p in parts}
    unlabelled = False
    try:
        fs, bond = scales(parts)
    except ValueError:
        from .pixels import skeletal_scale

        bond = skeletal_scale(parts)
        if bond is None:
            raise
        fs = bond / 1.6
        unlabelled = True
    else:
        # Short rows of angled hatches can mimic small letters. Only test a
        # larger scale for very sparse drawings dominated by long strokes.
        if len(parts) <= 256 and sum(
            p.area for p in parts if max(p.ext) > 6 * bond and p.density < 0.16
        ) > 0.74 * sum(p.area for p in parts):
            from .pixels import skeletal_scale

            other = skeletal_scale(parts)
            if other and other > 1.8 * bond:
                fs, bond = other / 1.6, other
                unlabelled = True
    factor = c.image.width / c.width_pt if c.width_pt else bond / (recipe.bond or 14.4)
    from .scanmarks import cap_scale, separating_arrows

    corrected = None if unlabelled else cap_scale(parts, gray, fs, bond)
    overlap_arrows = []
    if corrected:
        fs, bond = scales(parts, font=corrected)
        gray, overlap_arrows = separating_arrows(rgb, gray, bond, factor)
        if overlap_arrows:
            parts = components(gray)
            partmap = {p.idx: p for p in parts}
    dims = np.array(gray.shape[::-1]) / factor
    trace = {
        "method": "raster-strokes",
        "bond_px": round(bond, 4),
        "bond_pt": round(bond / factor, 5),
        "font_pt": round(fs / factor, 4),
        "warnings": [],
        "coordinates": "Local top-left x,y in bond lengths. Component numbers are raster labels.",
        "review": "Inspect every stereo mark and printed label. A successful readback does not confirm chemical identity.",
    }
    if not 3 <= bond / factor <= 80:
        raise ValueError("Raster bond length outside the supported physical range.")
    lines, small, chars, vectors, decoration, _, bad = extract_parts(parts, gray, bond, fs, factor)
    if corrected:
        trace["label_scale_source"] = "Recurring methyl labels"
        if overlap_arrows:
            vectors.extend(overlap_arrows)
            trace["warnings"].append(
                "Separated overlapping coloured annotations. Check the direction of each curved arrow."
            )
    from .mixedtype import mixed_type

    mixed_type(parts, gray, fs, bond, lines, small, chars, trace)
    from .insets import extra_rules, insets, numbered_labels

    omit, annotations = insets(
        c.image, parts, lines, chars, fs, bond, factor, trace, vectors=vectors, small=small
    )
    from .equipment import apparatus
    from .mixedtype import headers

    annotations.extend(apparatus(parts, chars, rgb, bond, fs, factor, omit, vectors, trace))
    captions, boxes = headers(parts, gray, fs, bond, factor, trace, omit)
    annotations.extend(captions)
    vectors.extend(boxes)
    from .rasterink import dashed_frames, micro_arrows

    for ids, vec in dashed_frames(parts, bond, np.array(c.image.size), factor):
        omit.update(ids)
        vectors.append(vec)
    for idx, vec in micro_arrows(parts, rgb, bond, factor):
        if idx not in omit:
            vectors.append(vec)
            omit.add(idx)
    extras = [
        (i, v)
        for i, v in extra_rules(parts, bond, np.array(gray.shape[::-1]), factor)
        if i not in omit
    ]
    vectors.extend(v for i, v in extras)
    omit.update(i for i, v in extras)
    from .insets import diagram_marks, paired_punctuation

    diagram_marks(parts, gray, fs, bond, factor, trace, omit, vectors)
    punctuation = set(paired_punctuation(parts, gray, fs))
    bad = [i for i in bad if i not in omit]
    lines = [e for e in lines if (omit | punctuation).isdisjoint(e.ids)]
    chars = [g for g in chars if g.mark.idx not in omit]
    small = [p for p in small if p.idx not in omit]
    tokens = labels(chars, fs, bond)
    from .rasterpanels import separate

    prior = len(omit)
    annotations.extend(separate(parts, chars, tokens, rgb, fs, bond, factor, vectors, omit, trace))
    if len(omit) > prior:
        lines = [e for e in lines if not omit.intersection(e.ids)]
        small = [p for p in small if p.idx not in omit]
        tokens = [t for t in tokens if not omit.intersection(t.ids)]
        chars = [g for g in chars if g.mark.idx not in omit]
        bad = [i for i in bad if i not in omit]
    from .rasterterms import condensed_terms

    condensed_terms(parts, chars, tokens, fs, bond, gray)
    aliases = numbered_labels(parts, chars, gray, fs, bond, tokens, trace)
    from .variants import highlight, register, verify_pair

    keys = register(parts, chars, gray, fs, bond, tokens, trace, choice)
    from .singler import expand

    singles, names = expand(
        parts, chars, fs, bond, np.array(gray.shape[::-1]), factor, tokens, trace, choice, omit
    )
    keys.update(singles)
    annotations.extend(names)
    if singles:
        tokens = [t for t in tokens if omit.isdisjoint(t.ids)]
        small = [p for p in small if p.idx not in omit]
    by_id = {t.ids[0]: t for t in tokens}
    blocked = (
        set(decoration) | omit | {g.mark.idx for g in chars} | {i for t in tokens for i in t.ids}
    )
    mask = _mask(parts, gray, blocked)
    from .crossings import find_overpasses, validate

    overpasses = find_overpasses(lines, bad, partmap, bond, trace)
    nodes, links, details = strokes(remove_insets(lines), tokens, small, mask, bond)
    validate(nodes, links, details, overpasses)
    from .cageink import recover_cages
    from .landmarks import _measure_pair
    from .rasterink import small_arrows
    from .refine import fit

    omit.update(small_arrows(nodes, links, details, partmap, vectors, rgb, bond, factor, trace))
    from .bridgeink import resolve_bridges

    resolve_bridges(nodes, links, details, small, bond, mask, trace)
    recover_cages(nodes, links, details, tokens, parts, mask, bond, trace)
    from .foldink import recover_folds

    recover_folds(nodes, links, details, tokens, parts, mask, bond, rgb, trace)
    from .borate import borates

    borates(nodes, links, details, tokens, parts, mask, bond, rgb, factor, omit, vectors, trace)
    from .overlap import recover_overpasses

    recover_overpasses(nodes, links, details, tokens, parts, mask, bond, trace)
    from .interrupted import recover

    recover(nodes, links, details, tokens, parts, mask, bond, trace)
    from .azachair import recover as aza_chairs
    from .chairs import aromatic_flares

    aza_chairs(nodes, links, details, tokens, parts, mask, bond, lines, rgb, trace)
    aromatic_flares(nodes, links, details, trace)
    omit.update(hit["mark"] for hit in trace.get("printed_charges", []))
    orphans = {}
    joined = set()
    attached = {n.glyph for n in nodes if n.glyph is not None and n.edges}
    for n in nodes:
        if n.glyph is None or n.glyph in attached:
            continue
        for j, m in enumerate(nodes):
            if not m.edges or not 0.73 < np.linalg.norm(n.xy - m.xy) < 1.27:
                continue
            _, _, detail = _measure_pair(mask, m, n, bond, raster=True)
            if detail.get("coverage", 0) > 0.22:
                orphans.setdefault(j, []).append(n)
    drafts = []
    used = set(decoration) | omit
    for n in nodes:
        if (
            n.label != "N"
            or n.spelling != "N"
            or len(n.edges) != 2
            or any(e.double for _, e in n.edges)
        ):
            continue
        below = [
            m
            for m in nodes
            if m.label == "H"
            and not m.edges
            and m.glyph is not None
            and abs(m.xy[0] - n.xy[0]) < 0.13 * fs / bond
            and 0.68 * fs / bond < abs(m.xy[1] - n.xy[1]) < 1.13 * fs / bond
        ]
        protected = [
            m
            for m in nodes
            if m.label == "SO2Ph"
            and m.glyph is not None
            and not m.edges
            and abs(m.xy[0] - n.xy[0]) < 0.13 * fs / bond
            and 0.75 * fs / bond < m.xy[1] - n.xy[1] < 1.07 * fs / bond
        ]
        if len(protected) + len(below) > 1:
            raise ValueError("Two substituents compete for the same stacked N label.")
        if len(protected) == 1:
            from .ink import Stroke

            m = protected[0]
            i, j = (
                next(i for i, t in enumerate(nodes) if t is n),
                next(i for i, t in enumerate(nodes) if t is m),
            )
            e = Stroke((len(details),), n.xy, m.xy, "#000000", 0.041, 0.041)
            details.append(
                {
                    "pair": [i, j],
                    "candidate": "single",
                    "components": by_id[m.glyph].ids,
                    "recovered": "implicit attachment of the stacked phenylsulfonyl group",
                }
            )
            n.edges.append((j, e))
            m.edges.append((i, e))
            links.append((i, j, e))
            joined.add(m.glyph)
            trace.setdefault("stacked_groups", []).append(
                {"label": "SO2Ph", "attachment": n.glyph, "group": m.glyph}
            )
        if len(below) == 1:
            joined.add(below[0].glyph)
            n.spelling = "NH"
            by_id[n.glyph].chars.extend(by_id[below[0].glyph].chars)
            by_id[n.glyph].spelling = "NH"
    for indices, edges in groups(nodes, links):
        if len(indices) < 3:
            trace.setdefault("isolated_components", []).extend(
                z for a, b, e in edges for z in details[e.ids[0]]["components"]
            )
            continue
        if 2 <= len(edges) <= 4 and max(e.length for _, _, e in edges) < 0.553:
            components_used = {z for a, b, e in edges for z in details[e.ids[0]]["components"]}
            if len(components_used) == 1:
                p = next(p for p in parts if p.idx in components_used)
                if (
                    max(p.ext) < 1.29 * fs
                    and p.density > 0.228
                    and any(
                        abs(g.pos[0] - p.mid[0]) < 1.26 * fs
                        and abs(g.pos[1] - p.mid[1]) < 0.35 * fs
                        for g in chars
                    )
                ):
                    trace.setdefault("returned_to_text", []).append(p.idx)
                    continue
        if len(drafts) >= 32:
            raise ValueError("More than 32 connected structures. Use smaller crops.")
        if trace.get("smaller_type"):
            from .mixedtype import uniform_tree

            uniform_tree(nodes, indices, edges, details, set(trace["smaller_type"]))
        sk, observations, issues = _sketch(nodes, indices, edges, details, by_id)
        if any(i in orphans for i in indices):
            missing = sorted(
                {
                    n.spelling
                    for i in indices
                    if i in orphans
                    for n in orphans[i]
                    if n.glyph not in joined
                }
            )
            if missing:
                issues.append("Unattached label next to possible bond: " + ", ".join(missing))
        framed = any(n.perspective for n in sk.nodes) or any(e.rear for a, b, e in sk.links)
        if not framed:
            fit(sk, mask, bond)
        tint(sk, rgb, partmap, bond)
        from .refine import skewed_doubles

        if not framed:
            skewed_doubles(sk, observations, mask, bond)
            if unlabelled:
                from .refine import detached_doubles

                detached_doubles(sk, observations, parts, mask, bond)
        used.update(i for a in sk.labels for i in a["components"])
        used.update(i for m in observations for i in m["components"])
        pts = np.array([n.xy for n in sk.nodes])
        box = (
            np.r_[pts.min(0) - 0.31, pts.max(0) + 0.31] * bond / np.tile(gray.shape[::-1], 2)
        ).clip(0, 1)
        rec = {
            "box": box.round(7).tolist(),
            "confidence": "raster-candidate",
            "match": None,
            "expected": None,
            "measurements": observations,
            "attempts": [],
            "candidate_counts": {},
        }
        result = None
        try:
            if issues:
                raise ValueError(issues[0])
            verify_pair(sk, keys, rec)
            result = decode_sketch(sk, record=rec, perspective=True)
            mol, item, *_ = result
            if rec.get("chair_projection"):
                rec["confidence"] = "projection-hypothesis"
            display = {t["label"]: aliases[t["path"]] for t in sk.labels if t["path"] in aliases}
            if display:
                if any(t["label"] in display and t["path"] not in aliases for t in sk.labels):
                    raise ValueError("Conflicting display names for a numbered ether.")
                item.numbered_ethers = display
                rec["numbered_ethers"] = display
            candidate = canonical(mol)
            if resolve(item).expected != candidate:
                raise ValueError("Graph changed on isomeric SMILES conversion")
            rec.update(
                selected=candidate,
                candidate_counts={candidate: 1},
                abbreviations=item.abbreviate,
                unspecified_stereo=unspecified(mol),
            )
        except (ValueError, RuntimeError, IndexError) as exc:
            rec.update(issue=str(exc)[:400], confidence="unresolved")
            result = None
        rec["trace"] = sk.summary()
        drafts.append((rec, sk, result))
    if not drafts:
        raise ValueError(
            "No connected raster molecule was found. Use a clearer crop or reviewed landmarks."
        )
    drafts.sort(key=lambda t: (t[0]["box"][1], t[0]["box"][0]))
    if unlabelled:
        from .pixels import check_skeletal_ink

        check_skeletal_ink(gray, [sk for _, sk, _ in drafts], bond)
        trace["bond_scale_source"] = "Repeated skeletal turns without a confirmed letter scale"
        trace["warnings"].append(
            "Estimated scale from the carbon skeleton alone. Confirm that no atom labels or stereobonds are missing."
        )
    records = [r for r, _, _ in drafts]
    trace["automatic_regions"] = len(drafts)
    read, remainder = _text(
        [p for p in parts if p.idx not in omit],
        gray,
        used,
        [sk for _, sk, _ in drafts],
        bond,
        fs,
        factor,
        rgb,
        trace,
    )
    if keys:
        if not set(keys).issubset(used):
            raise ValueError("Unattached shared R group. Review the wedge endpoints.")
        highlight(read, trace["variant_tables"])
    read.extend(annotations)
    if all(r.get("selected") for r in records):
        from .printcheck import audit_printed

        audit_printed(
            read,
            [(sk, recovered) for _, sk, recovered in drafts],
            records,
            trace,
            dims,
            bond / factor,
        )
    if any(v.kind == "curved_arrow" for v in vectors):
        trace["curved_annotation_count"] = sum(v.kind == "curved_arrow" for v in vectors)
    from .vectors import _no_reaction

    crossed = _no_reaction([t for t, _ in read], vectors, dims, bond / factor)
    if crossed:
        trace["no_reaction_line_indices"] = crossed
    trace["caption_candidates"] = [
        {**v, "caption": t.model_dump(exclude_defaults=True)} for t, v in read
    ]
    trace["arrow_candidates"] = [v.model_dump(exclude_defaults=True) for v in vectors]
    trace["unassigned_components"] = sorted(set(bad + remainder))
    if trace["unassigned_components"]:
        trace["warnings"].append(
            "Unclassified large raster components. Verify omissions in recognition.json."
        )
    if any(not r.get("selected") for r in records):
        return None, records, trace
    figure = _canvas(
        recipe,
        dims,
        bond / factor,
        fs / factor,
        [(sk, r) for _, sk, r in drafts],
        [t for t, _ in read],
        vectors,
        trace,
    )
    return figure, records, trace
