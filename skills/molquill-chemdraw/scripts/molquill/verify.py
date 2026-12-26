"""Checks on serialized files. A successful export alone does not establish identity."""

import math
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

from rdkit import Chem, rdBase

from .abbreviations import printed_group
from .chemistry import Entry, canonical
from .layout import Page


class Mismatch(ValueError):
    """An editable output lost or changed information."""


def load_xml(data: bytes):
    if b"<!ENTITY" in data.upper() or len(data) > 12_000_000 or b"\0" in data:
        raise ValueError("Expected a plain UTF-8 CDXML file under 12 MB without entities")
    root = ET.fromstring(data)
    if root.tag != "CDXML":
        raise ValueError("Expected a ChemDraw CDXML root")
    return root


def decode(data: bytes, *, binary=False) -> list[Chem.Mol]:
    if binary:
        if not getattr(Chem, "HasChemDrawCDXSupport", lambda: False)():
            raise ValueError("This RDKit build has no CDX reader. Use CDXML instead.")
        params = Chem.CDXMLParserParams()
        params.format = Chem.CDXMLFormat.CDX
        payload = data
    else:
        root = load_xml(data)
        # ChemDraw uses text IDs for arrow conditions. Some RDKit readers assume they
        # must be molecules. Validate the reaction references separately below.
        for page in root.findall("page"):
            for scheme in page.findall("scheme"):
                page.remove(scheme)
        payload = ET.tostring(root, encoding="utf-8")
    with rdBase.BlockLogs():
        mols = Chem.MolsFromCDXML(payload, params) if binary else Chem.MolsFromCDXML(payload)
    if any(m is None for m in mols):
        raise Mismatch("An unreadable molecular fragment was found")
    return list(mols)


def _compare(mols, expect, stage):
    actual = [canonical(mol) for mol in mols]
    if actual != expect:
        pos = next(
            (i + 1 for i, (a, b) in enumerate(zip(actual, expect, strict=False)) if a != b),
            min(len(actual), len(expect)) + 1,
        )
        raise Mismatch(
            f"{stage} molecular identity or order differs at structure {pos}. "
            f"Expected {len(expect)}, recovered {len(actual)}."
        )
    if any(m.GetStereoGroups() for m in mols):
        raise Mismatch(f"{stage} introduced enhanced stereochemistry groups")


def _captions(root):
    # Compare every character with its subscript/superscript state, even if ChemDraw split a run.
    texts = Counter()
    for t in root.findall("./page/t"):
        chars = tuple(
            (c, int(run.get("face", "0")) & 96) for run in t.findall("s") for c in run.text or ""
        )
        texts[chars] += 1
    return texts


def _arrows(root):
    arrows = []
    for arrow in root.findall("./page/arrow"):
        if abs(float(arrow.get("AngularSize", "0"))) > 0.01:
            continue
        head = arrow.get("ArrowheadHead", "None")
        tail = arrow.get("ArrowheadTail", "None")
        if head == "None" and tail == "None":
            continue
        hx, hy, _ = map(float, arrow.attrib["Head3D"].split())
        tx, ty, _ = map(float, arrow.attrib["Tail3D"].split())
        arrows.append((head, tail, float(arrow.get("ArrowShaftSpacing", "0")) > 0, tx, ty, hx, hy))
    return Counter(arrows)


def _roles(root):
    positions = {f.get("id"): i for i, f in enumerate(root.findall("./page/fragment"))}
    result = []
    for step in root.findall("./page/scheme/step"):
        row = []
        for prop in ("ReactionStepReactants", "ReactionStepProducts"):
            ids = step.get(prop, "").split()
            if any(i not in positions for i in ids):
                raise Mismatch("Unknown reaction fragment reference")
            row.append(tuple(sorted(positions[i] for i in ids)))
        result.append(tuple(row))
    return Counter(result)


def _near(a, b, tolerance=0.15):
    return len(a) == len(b) and all(abs(u - v) < tolerance for u, v in zip(a, b, strict=True))


def _numbers(node, attribute):
    try:
        return tuple(float(s) for s in node.attrib[attribute].split())
    except (KeyError, ValueError) as exc:
        raise Mismatch(f"Invalid {attribute} coordinates") from exc


def _label(entry, group):
    conf = entry.mol.GetConformer()
    return printed_group(
        group, conf.GetAtomPosition(group.anchor).x, conf.GetAtomPosition(group.neighbour).x
    )


def _check_placement(root, page, stage):
    """A matching molecular graph alone cannot verify the placement of visible nodes."""
    fragments = root.findall("./page/fragment")
    if len(fragments) != len(page.graphs):
        raise Mismatch(f"{stage} changed the visible fragment count")
    total = 0
    for f, graph in zip(fragments, page.graphs, strict=True):
        entry = graph.entry
        grouped = {i for g in entry.groups for i in g.members}
        positions = []
        for node in f.findall("n"):
            label = (
                "".join(node.find("t").itertext()).strip()
                if node.find("fragment") is not None and node.find("t") is not None
                else ""
            )
            positions.append((_numbers(node, "p"), label))
        expected = [(a.GetIdx(), "") for a in entry.mol.GetAtoms() if a.GetIdx() not in grouped]
        expected.extend((g.anchor, _label(entry, g)) for g in entry.groups)
        conf = entry.mol.GetConformer()
        for i, label in expected:
            atom = conf.GetAtomPosition(i)
            point = (
                graph.x + atom.x * page.theme.bond / 1.5,
                graph.y - atom.y * page.theme.bond / 1.5,
            )
            hit = next((p for p in positions if p[1] == label and _near(p[0], point)), None)
            if hit is None:
                raise Mismatch(f"{stage} moved an atom or abbreviation anchor")
            positions.remove(hit)
            total += 1
        if positions:
            raise Mismatch(f"{stage} added a visible atom")
    return total


def _display_marks(root, page, stage):
    """Verify visible indications that a canonical SMILES cannot retain."""
    counts = Counter()
    graphics = root.findall("./page/graphic")
    circles = [
        e for e in graphics if e.get("GraphicType") == "Oval" and "Filled" in e.get("OvalType", "")
    ]
    for frag, graph in zip(root.findall("./page/fragment"), page.graphs, strict=True):
        item = graph.entry

        def at(index, graph=graph, item=item):
            pt = item.mol.GetConformer().GetAtomPosition(index)
            factor = page.theme.bond / 1.5
            return graph.x + pt.x * factor, graph.y - pt.y * factor

        nodes = {n.get("id"): _numbers(n, "p") for n in frag.findall("n")}
        for mark in item.bond_ink.values():
            if not (mark.projection or mark.wavy):
                continue
            i, j = mark.atoms
            for b in frag.findall("b"):
                p, q = nodes.get(b.get("B"), ()), nodes.get(b.get("E"), ())
                direction = None
                if _near(at(i), p) and _near(at(j), q):
                    direction = "Begin"
                if _near(at(j), p) and _near(at(i), q):
                    direction = "End"
                if not direction:
                    continue
                expected = (
                    "Wavy"
                    if mark.wavy
                    else ("Wedge" if mark.projection == "wedge" else "WedgedHash") + direction
                )
                if b.get("Display") == expected:
                    counts[
                        "wavy_bonds"
                        if mark.wavy
                        else "equivalent_projection_bonds"
                        if mark.equivalent_projection
                        else "allene_projection_bonds"
                    ] += 1
                    break
            else:
                raise Mismatch(f"{stage} changed a projection or wavy bond")
        for i in item.allene_dots:
            if sum(_near(at(i), _numbers(e, "Center3D")[:2]) for e in circles) != 2:
                raise Mismatch(f"{stage} lost or moved the allene centre mark")
            counts["allene_center_dots"] += 1
    # ChemDraw stores a simple rule as a headless arrow plus a legacy graphic.
    # Use the live object. Require a separate matching line for every segment.
    strokes = [
        (_numbers(g, "BoundingBox"), float(g.get("LineWidth", root.get("LineWidth", "0"))))
        for g in graphics
        if g.get("GraphicType") == "Line" and not g.get("SupersededBy")
    ]
    strokes.extend(
        (
            (*_numbers(a, "Tail3D")[:2], *_numbers(a, "Head3D")[:2]),
            float(a.get("LineWidth", root.get("LineWidth", "0"))),
        )
        for a in root.findall("./page/arrow")
        if abs(float(a.get("AngularSize", "0"))) <= 0.01
        and a.get("ArrowheadHead", "None") == a.get("ArrowheadTail", "None") == "None"
    )
    for rule in (s for s in page.shapes if s.kind == "rule"):
        p = (rule.start, rule.y, rule.end, rule.y if rule.end_y is None else rule.end_y)
        for box, width in strokes:
            if rule.line_width is not None and not abs(width - rule.line_width) < 0.024:
                continue
            if _near(p, box) or _near((*p[2:], *p[:2]), box):
                strokes.remove((box, width))
                counts["rules"] += 1
                break
        else:
            raise Mismatch(f"{stage} changed or lost a rule")
    palette = root.findall("./colortable/color")
    for mark in (s for s in page.shapes if s.kind == "disc"):
        expected = [int(mark.color[i : i + 2], 16) / 255 for i in (1, 3, 5)]
        for circle in circles:
            centre = _numbers(circle, "Center3D")[:2]
            end = _numbers(circle, "MajorAxisEnd3D")[:2]
            if not _near((mark.start, mark.y), centre) or len(end) != 2:
                continue
            if abs(math.dist(centre, end) - (mark.end - mark.start)) > 0.13:
                continue
            try:
                index = int(circle.get("color", "0")) - 2
                if not 0 <= index < len(palette):
                    continue
                actual = [float(palette[index].get(c, "0")) for c in "rgb"]
            except ValueError:
                continue
            if all(abs(a - b) < 0.009 for a, b in zip(actual, expected, strict=True)):
                counts["site_highlights"] += 1
                circles.remove(circle)
                break
        else:
            raise Mismatch(f"{stage} lost, moved or recoloured an atom highlight")
    frames = [s for s in page.shapes if s.kind == "frame"]
    for frame in frames:
        corners = (frame.start, frame.y, frame.end, frame.end_y)
        if not any(
            e.get("GraphicType") == "Rectangle" and _near(corners, _numbers(e, "BoundingBox"))
            for e in graphics
        ):
            raise Mismatch(f"{stage} changed a frame")
        counts["frames"] += 1
    arcs = [a for a in root.findall("./page/arrow") if abs(float(a.get("AngularSize", "0"))) > 0.01]
    for s in (s for s in page.shapes if s.kind in ("arc", "correlation", "curved_arrow")):
        cx, cy, _ = s.circle()
        head = "Full" if s.kind == "correlation" else "None"
        for a in arcs:
            if (
                a.get("ArrowheadHead", "None") == ("Full" if s.kind == "curved_arrow" else head)
                and a.get("ArrowheadTail", "None") == head
                and abs(float(a.get("AngularSize", "0")) - s.sweep) < 0.15
                and _near((s.start, s.y), _numbers(a, "Tail3D")[:2])
                and _near((s.end, s.end_y), _numbers(a, "Head3D")[:2])
                and _near((cx, cy), _numbers(a, "Center3D")[:2])
            ):
                arcs.remove(a)
                counts[s.kind + "s"] += 1
                break
        else:
            raise Mismatch(f"{stage} changed a curved annotation")
    if arcs:
        raise Mismatch(f"{stage} added unexpected curved annotations")
    return dict(counts)


def _check_links(root, page, stage, allow_inferred):
    # Some ChemDraw versions link a step to a legacy graphic superseded by its arrow.
    shapes = {s.tag: s for s in page.shapes if s.kind not in ("rule", "disc", "frame")}
    arrows = {a.get("id"): a for a in root.findall("./page/arrow")}
    aliases = {
        g.get("id"): g.get("SupersededBy")
        for g in root.findall("./page/graphic")
        if g.get("SupersededBy")
    }
    texts = {t.get("id"): i for i, t in enumerate(root.findall("./page/t"))}
    tags = {t.tag: i for i, t in enumerate(page.labels) if t.tag}
    declared = {spec["Arrows"][0]: spec for spec in page.steps}
    visible = {g.tag: n for n, g in enumerate(page.graphs)}
    fragments = {f.get("id"): n for n, f in enumerate(root.findall("./page/fragment"))}
    seen = set()
    inferred = []
    groups = {
        step: i
        for i, scheme in enumerate(root.findall("./page/scheme"))
        for step in scheme.findall("step")
    }
    observed = {}
    for element in root.findall("./page/scheme/step"):
        ref = element.get("ReactionStepArrows", "").strip()
        arrow = arrows.get(aliases.get(ref, ref))
        if arrow is None:
            raise Mismatch(f"{stage} has an unresolved reaction arrow")
        start, end = _numbers(arrow, "Tail3D")[:2], _numbers(arrow, "Head3D")[:2]
        matches = [
            tag
            for tag, s in shapes.items()
            if _near(start, (s.start, s.y))
            and _near(end, (s.end, s.end_y if s.end_y is not None else s.y))
        ]
        if len(matches) != 1:
            raise Mismatch(f"{stage} changed a step's arrow association")
        tag = matches[0]
        # A branching diagram can produce multiple inferred schemes sharing
        # a step. Never accept a repeat within one scheme, a conflict, or
        # any duplicate of a declared role. Keep shared inferences explicit.
        fingerprint = {k: v for k, v in element.attrib.items() if k != "id"}
        if tag in seen:
            previous, schemes, row = observed[tag]
            if (
                tag in declared
                or not allow_inferred
                or groups[element] in schemes
                or previous != fingerprint
                or list(element)
                or row is None
            ):
                raise Mismatch(f"{stage} changed a step's arrow association")
            schemes.add(groups[element])
            row["identical_inferred_schemes"] = sorted(schemes)
            continue
        seen.add(tag)
        observed[tag] = (fingerprint, {groups[element]}, None)
        roles = {}
        for side in ("Reactants", "Products"):
            indexes = element.get("ReactionStep" + side, "").split()
            if any(i not in fragments for i in indexes):
                raise Mismatch(f"{stage} has an unknown participant")
            roles[side] = sorted(fragments[i] for i in indexes)
        if tag not in declared:
            if not allow_inferred:
                raise Mismatch(f"{stage} added an unrequested reaction step")
            # The desktop application may infer relationships on unassigned
            # free arrows. They are reported separately and never count as verified.
            inferred.append({"arrow": tag, **roles})
            if not list(element):
                observed[tag] = (fingerprint, {groups[element]}, inferred[-1])
            continue
        spec = declared[tag]
        for side, got in roles.items():
            if got != sorted(visible[key] for key in spec[side]):
                raise Mismatch(f"{stage} changed a step's reaction participants")
        for key in ("ObjectsAboveArrow", "ObjectsBelowArrow"):
            got = [texts.get(n) for n in element.get("ReactionStep" + key, "").split()]
            if got != [tags[k] for k in spec.get(key, [])]:
                raise Mismatch(f"{stage} changed a step's caption association")
    if set(declared) - seen:
        raise Mismatch(f"{stage} removed a declared step")
    return inferred


def inspect_xml(
    data: bytes,
    entries: list[Entry],
    page: Page,
    stage="CDXML",
    original=None,
    *,
    compare_layout=True,
):
    root = load_xml(data)
    if root.findall(".//embeddedobject"):
        raise Mismatch(f"{stage} unexpectedly contains an embedded object")
    if any(el.get("EnhancedStereoType", "").lower() in {"and", "or"} for el in root.iter()):
        raise Mismatch(f"{stage} contains relative stereo groups")
    expect = [e.expected for e in entries if e.mol is not None]
    mols = decode(data)
    _compare(mols, expect, stage)
    # Fresh and native exports always check exact placement. A checksum-verified
    # saved grid may have been laid out using a different RDKit version.
    visible = (
        _check_placement(root, page, stage) if compare_layout or original is not None else None
    )
    inferred = _check_links(root, page, stage, allow_inferred=original is not None)
    target = Counter(
        tuple((ch, {-1: 32, 0: 0, 1: 64}[r.script]) for r in t.runs for ch in r.value)
        for t in page.labels
    )
    if _captions(root) != target:
        raise Mismatch(f"{stage} text or formula formatting changed")
    arrow_styles = {
        "forward": ("Full", "None", False),
        "equilibrium": ("HalfLeft", "HalfLeft", True),
        "resonance": ("Full", "Full", False),
    }
    expected_arrows = [
        (*arrow_styles[s.kind], s.start, s.y, s.end, s.y if s.end_y is None else s.end_y)
        for s in page.shapes
        if s.kind not in ("rule", "disc", "frame", "arc", "correlation", "curved_arrow")
    ]
    actual = list(_arrows(root).elements())
    for want in expected_arrows:
        hit = next(
            (
                a
                for a in actual
                if a[:3] == want[:3]
                and all(abs(u - v) < 0.15 for u, v in zip(a[3:], want[3:], strict=True))
            ),
            None,
        )
        if hit is None:
            raise Mismatch(f"{stage} changed an arrow or its direction")
        actual.remove(hit)
    if actual:
        raise Mismatch(f"{stage} added unexpected arrows")
    group_labels = Counter(
        "".join(n.find("t").itertext()).strip()
        for n in root.findall("./page/fragment/n")
        if n.find("fragment") is not None and n.find("t") is not None
    )
    if group_labels != Counter(_label(e, g) for e in entries for g in e.groups):
        raise Mismatch(f"{stage} changed abbreviation labels")
    indexes = {g.tag: i for i, g in enumerate(page.graphs)}
    expected_roles = Counter(
        tuple(
            tuple(sorted(indexes[tag] for tag in step[side])) for side in ("Reactants", "Products")
        )
        for step in page.steps
    )
    if not inferred and _roles(root) != expected_roles:
        raise Mismatch(f"{stage} changed reaction participants")
    if original is not None:
        before = load_xml(original)
        for previous, new in zip(before.findall("./page/t"), root.findall("./page/t"), strict=True):
            if "".join(previous.itertext()) != "".join(new.itertext()):
                raise Mismatch(f"{stage} changed caption order")
            dx, dy = (
                float(a) - float(b)
                for a, b in zip(previous.get("p").split(), new.get("p").split(), strict=True)
            )
            if abs(dx) > 1 or abs(dy) > 1:
                raise Mismatch(f"{stage} moved a caption")
    else:
        if sum(_roles(root).values()) != len(page.steps):
            raise Mismatch("Missing reaction roles")
        ids = [el.get("id") for el in root.iter() if el.get("id") and el.tag != "font"]
        if len(ids) != len(set(ids)):
            raise Mismatch("Duplicate CDXML object ID")
    _, _, width, height = (
        _numbers(root.find("page"), "BoundingBox")
        if not compare_layout
        else (0, 0, page.width, page.height)
    )
    for n in root.findall(".//n"):
        x, y = map(float, n.attrib["p"].split())
        if not (
            math.isfinite(x)
            and math.isfinite(y)
            and -0.1 <= x <= width + 1
            and -0.1 <= y <= height + 1
        ):
            raise Mismatch(f"{stage} atom outside the intended page")
    return {
        "structures": len(mols),
        "visible_positions_checked": visible,
        "display_marks": _display_marks(root, page, stage) if visible is not None else {},
        "captions": sum(target.values()),
        "reaction_arrows": sum(_arrows(root).values()),
        "reaction_steps": sum(_roles(root).values()),
        "declared_steps_verified": len(page.steps),
        "unassigned_arrows_with_inferred_roles": inferred,
        "isomeric_smiles_match": True if mols else None,
        "program": root.get("CreationProgram", "MolQuill"),
    }


def inspect_native(
    folder: Path,
    entries: list[Entry],
    page: Page,
    original: bytes,
    *,
    expanded_mol: str | None = None,
):
    expect = [e.expected for e in entries if e.mol is not None]
    fresh = (folder / "reopened.cdxml").read_bytes()
    report = inspect_xml(fresh, entries, page, "Reopened CDX", original)
    binary = (folder / "figure.cdx").read_bytes()
    if not binary.startswith(b"VjCD0100"):
        raise Mismatch("Missing ChemDraw binary signature")
    if expect and getattr(Chem, "HasChemDrawCDXSupport", lambda: False)():
        _compare(decode(binary, binary=True), expect, "Direct CDX")
        report["binary_graph_check"] = True
    if len(expect) == 1:
        with rdBase.BlockLogs():
            mol = Chem.MolFromMolBlock(
                (folder / "reopened.mol").read_text(encoding="utf-8", errors="replace")
            )
        if mol is None:
            raise Mismatch("Reopened MOL is not readable")
        # For explicit MultipleGroup objects ChemDraw writes the expanded
        # graph in MOL with a MUL record. RDKit reads only the depicted unit
        # from CDX. Require both representations to match their exact targets.
        if expanded_mol is not None:
            if not load_xml(original).findall(
                "./page/bracketedgroup[@BracketUsage='MultipleGroup']"
            ):
                raise Mismatch("Expanded MOL target requires a bracketed multiple group")
            try:
                _compare([mol], [expanded_mol], "Reopened expanded MOL")
            except Mismatch as exc:
                raise Mismatch(
                    f"{exc} Check repeat expansion and E/Z in the MOL export. "
                    "Use exchange on the explicit drawing for SDF."
                ) from exc
            report["expanded_mol_check"] = True
        else:
            _compare([mol], expect, "Reopened MOL")
        report["mol_graph_check"] = True
    return report
