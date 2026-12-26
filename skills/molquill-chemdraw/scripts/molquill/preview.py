"""Portable vector previews and padded, resolution-independent native exports."""

import io
import math
import re
from dataclasses import replace
from xml.etree import ElementTree as ET

import resvg_py
from PIL import Image, ImageChops
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D as Draw
from rdkit.Geometry import Point2D

from .abbreviations import abbreviated_view
from .cdxml import _orient_wedges, molecular_graph, rgb
from .layout import Page
from .verify import Mismatch

NS = "http://www.w3.org/2000/svg"
ET.register_namespace("", NS)
ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")


def _hatch_paths(svg, mol, pitch, width):
    """Match the physical spacing of a hashed wedge in portable previews.

    Only resample a complete, straight, uniformly spaced fan of disjoint
    strokes supplied by RDKit. Preserve the taper, endpoint and colour.
    A wavy bond, a plain dash, or an unknown SVG format is left untouched.
    """
    import numpy as np

    grouped = {}
    for line in svg:
        obj = line.get("class", "").split(" ")[0]
        if not obj.startswith("bond-") or not obj[5:].isdigit():
            continue
        idx = int(obj[5:])
        if mol.GetBondWithIdx(idx).GetBondDir() == Chem.BondDir.BEGINDASH:
            grouped.setdefault(idx, []).append(line)
    for lines in grouped.values():
        if not 5 <= len(lines) <= 120:
            continue
        raw = [
            re.fullmatch(
                r"M\s*([-.0-9]+),([-.0-9]+)\s*L\s*([-.0-9]+),([-.0-9]+)", e.get("d", "").strip()
            )
            for e in lines
        ]
        if not all(raw):
            continue
        xy = np.asarray([e.groups() for e in raw], float).reshape(-1, 2, 2)
        centers = xy.mean(axis=1)
        steps = np.diff(centers, axis=0)
        lengths = np.linalg.norm(xy[:, 1] - xy[:, 0], axis=1)
        if np.max(np.abs(steps - steps.mean(axis=0))) > 0.32 or min(np.diff(lengths)) < 0.12:
            continue
        if lengths[-1] < 2.2 * lengths[0] or np.max(abs(np.diff(xy, n=2, axis=0))) > 0.35:
            continue
        # Approximate the tip by linear extrapolation from the printed bars.
        tip = xy[0] - steps.mean(axis=0)
        length = float(np.linalg.norm(centers[-1] - tip.mean(axis=0)))
        count = max(3, min(len(lines), round(length / max(pitch, 1.95 * width))))
        if count >= len(lines):
            continue
        for i, line in enumerate(lines):
            if i >= count:
                svg.remove(line)
                continue
            t = ((i + 1) * len(lines) / count - 1) / (len(lines) - 1)
            (x, y), (u, v) = xy[0] * (1 - t) + xy[-1] * t
            line.set("d", f"M {x:.2f},{y:.2f} L {u:.2f},{v:.2f}")
            line.set(
                "style",
                re.sub(
                    r"stroke-width:[\d.]+px",
                    f"stroke-width:{min(width, length / count * 0.49):.2f}px",
                    line.get("style", ""),
                ),
            )


def _align_groups(drawing, mol, original, groups, drawer):
    """On a near-vertical bond, align a reversed group to its bonded letter.

    RDKit can centre the start of 'MeO' on the oxygen site. Only move
    an intact, single-row abbreviation if its opposite end is precisely
    where the attached atom should have been.
    """
    table = {g.anchor: g for g in groups if g.left}
    if not table:
        return
    for i, idx in enumerate(original):
        if idx not in table:
            continue
        a = mol.GetAtomWithIdx(i)
        if a.GetDegree() != 1:
            continue
        q = drawer.GetDrawCoords(i)
        neighbor = drawer.GetDrawCoords(a.GetNeighbors()[0].GetIdx())
        if abs(q.x - neighbor.x) > 0.61 * abs(q.y - neighbor.y):
            continue
        parts = [el for el in drawing if el.get("class") == f"atom-{i}"]
        if len(parts) < 2 or any(el.get("transform") is not None for el in parts):
            continue

        def mid(e):
            nums = [float(v) for v in re.findall(r"-?\d+(?:\.\d+)?", e.get("d", ""))]
            if not nums or len(nums) % 2:
                return None
            xs = nums[::2]
            return (min(xs) + max(xs)) / 2

        first, last = mid(parts[0]), mid(parts[-1])
        if (
            first is None
            or last is None
            or last <= first
            or abs(q.x - first) > 0.18 * (last - first)
        ):
            continue
        for el in parts:
            el.set("transform", f"translate({q.x - last:.2f} 0)")


def _molecule(target, graph, theme, spacing=18, margin=0.087, hash_spacing=None):
    e = graph.entry
    # Draw at a known physical scale. Do not rescale smaller molecules to fill their slot.
    unit = 72
    mol, unknown = molecular_graph(e.mol)
    from .chemistry import imine_at

    if any(t.projection for t in e.bond_ink.values()):
        for idx, ink in e.bond_ink.items():
            if ink.projection:
                mol.GetBondWithIdx(idx).SetIntProp("_mqWedgeFrom", ink.atoms[0])
        posed = _orient_wedges(mol)
        for bond in mol.GetBonds():
            posed.GetBondWithIdx(bond.GetIdx()).SetBondDir(bond.GetBondDir())
        mol = posed
    for idx, ink in e.bond_ink.items():
        if ink.projection:
            mol.GetBondWithIdx(idx).SetBondDir(
                Chem.BondDir.BEGINWEDGE if ink.projection == "wedge" else Chem.BondDir.BEGINDASH
            )
        if ink.wavy:
            bond = mol.GetBondWithIdx(idx)
            bond.SetBondDir(Chem.BondDir.UNKNOWN)
            if (adjacent := imine_at(bond)) is not None:
                unknown.discard(adjacent.GetIdx())
    for idx in unknown:
        b = mol.GetBondWithIdx(idx)
        b.SetStereo(Chem.BondStereo.STEREOANY)
        b.SetBondDir(Chem.BondDir.EITHERDOUBLE)
    mol, atom_ids, bond_ids = abbreviated_view(mol, e.groups)
    extent = max(abs(mol.GetConformer().GetPositions()[:, :2].flatten()), default=0) + 3
    size = math.ceil(extent) * 2 * unit
    drawer = Draw.MolDraw2DSVG(size, size)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.prepareMolsBeforeDrawing = False
    opts.includeMetadata = False
    opts.padding = 0
    # Match printed cap heights, leaving the editable point size unchanged.
    # The default RDKit vector font has smaller capitals than Arial at equal nominal sizes.
    nominal = theme.font * 1.125
    opts.fixedFontSize = round(nominal * unit * 1.5 / theme.bond)
    opts.maxFontSize = max(40, opts.fixedFontSize)
    opts.baseFontSize = 1.5 * nominal / theme.bond
    opts.bondLineWidth = theme.width * unit * 1.5 / theme.bond
    opts.additionalAtomLabelPadding = margin * 0.035 / 0.087
    opts.multipleBondOffset = spacing * 0.175 / 18
    opts.useBWAtomPalette()
    opts.updateAtomPalette({z: rgb(theme.atom(z)) for z in range(1, 119)})
    r = size / (unit * 2)
    drawer.SetScale(size, size, Point2D(-r, -r), Point2D(r, r))
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    scale = theme.bond / (unit * 1.5)
    group = ET.SubElement(
        target,
        "g",
        transform=f"translate({graph.x:.4f} {graph.y:.4f}) scale({scale:.7f}) translate({-size / 2} {-size / 2})",
    )
    drawing = ET.fromstring(drawer.GetDrawingText())
    _align_groups(drawing, mol, atom_ids, e.groups, drawer)
    _hatch_paths(drawing, mol, (hash_spacing or theme.bond * 0.14) / scale, theme.width / scale)
    for shape in drawing:
        cls = shape.get("class", "")
        kind, _, num = cls.split(" ")[0].partition("-")
        if kind == "bond":
            color = theme.highlight if bond_ids[int(num)] in e.marked_bonds else theme.ink
            style = e.bond_ink.get(bond_ids[int(num)])
            if style and style.color:
                color = style.color
            if style and style.bold and "style" in shape.attrib:
                shape.set(
                    "style",
                    re.sub(
                        r"stroke-width:[\d.]+px",
                        f"stroke-width:{opts.bondLineWidth * 3.2:.2f}px",
                        shape.get("style"),
                    ),
                )
        elif kind == "atom" and atom_ids[int(num)] in e.atom_ink:
            color = e.atom_ink[atom_ids[int(num)]]
        elif kind == "atom" and atom_ids[int(num)] in e.marks:
            color = theme.highlight
        elif not cls:
            color = theme.ink
        else:
            color = None
        if color:
            if "style" in shape.attrib:
                shape.set("style", re.sub(r"#[a-fA-F0-9]{6}", color, shape.get("style")))
            for key in ("fill", "stroke"):
                if shape.get(key, "").startswith("#"):
                    shape.set(key, color)
        group.append(shape)


def _line(root, x1, x2, y, w, col):
    ET.SubElement(
        root,
        "path",
        d=f"M{x1:.3f} {y:.3f}H{x2:.3f}",
        stroke=col,
        fill="none",
        **{"stroke-width": f"{w:.3f}"},
    )


def _arrow(root, s, theme):
    lw = s.line_width or theme.width * 1.1
    length = s.head_length or lw * 8.3

    def head(x, y, sign, half=False):
        start = x + sign * length
        end = y + sign * (s.head_halfwidth or length * 0.27)
        d = f"M{x:.3f} {y:.3f} L{start:.3f} {end:.3f} L{x + sign * length * 0.76:.3f} {y:.3f}"
        if not half:
            d += f" L{start:.3f} {2 * y - end:.3f}"
        ET.SubElement(root, "path", d=d + "Z", fill=s.color)

    if s.kind == "equilibrium":
        d = 1.6 * lw
        _line(root, s.start, s.end - length * 0.6, s.y - d, lw, s.color)
        _line(root, s.start + length * 0.6, s.end, s.y + d, lw, s.color)
        head(s.end, s.y - d, -1, True)
        head(s.start, s.y + d, 1, True)
    else:
        left = s.kind == "resonance"
        _line(
            root, s.start + (0.65 * length if left else 0), s.end - 0.65 * length, s.y, lw, s.color
        )
        head(s.end, s.y, -1)
        if left:
            head(s.start, s.y, 1)


def portable(page: Page) -> bytes:
    root = ET.Element(
        f"{{{NS}}}svg",
        width=f"{page.width}pt",
        height=f"{page.height}pt",
        viewBox=f"0 0 {page.width} {page.height}",
    )
    for graph in page.graphs:
        _molecule(root, graph, page.theme, page.spacing, page.margin, page.hash_spacing)
    for shape in page.shapes:
        target = root
        if shape.kind in ("arc", "correlation", "curved_arrow"):
            cx, cy, r = shape.circle()
            x, y, u, v = shape.start, shape.y, shape.end, shape.end_y
            large, sweep = int(abs(shape.sweep) > 180), int(shape.sweep < 0)
            lw = shape.line_width or page.theme.width * 1.15
            ET.SubElement(
                root,
                "path",
                d=f"M{x} {y} A{r} {r} 0 {large} {sweep} {u} {v}",
                stroke=shape.color,
                fill="none",
                **{"stroke-width": str(lw)},
            )
            if shape.kind in ("correlation", "curved_arrow"):
                ends = ((x, y, -1), (u, v, 1)) if shape.kind == "correlation" else ((u, v, 1),)
                for a, b, k in ends:
                    length = shape.head_length or lw * 8.5
                    w = shape.head_halfwidth or lw * 2.25
                    sign = k * (1 if shape.sweep > 0 else -1)
                    dx, dy = sign * (b - cy) / r, sign * (cx - a) / r
                    px, py = a - length * dx, b - length * dy
                    d = f"M{a} {b} L{px - w * dy} {py + w * dx} L{a - 0.78 * length * dx} {b - 0.78 * length * dy} L{px + w * dy} {py - w * dx}Z"
                    ET.SubElement(root, "path", d=d, fill=shape.color)
            continue
        if shape.kind == "disc":
            ET.SubElement(
                root,
                "circle",
                cx=str(shape.start),
                cy=str(shape.y),
                r=str(shape.end - shape.start),
                fill=shape.color,
            )
            continue
        if shape.kind == "frame":
            ET.SubElement(
                root,
                "rect",
                x=str(shape.start),
                y=str(shape.y),
                width=str(shape.end - shape.start),
                height=str(shape.end_y - shape.y),
                rx=str(shape.corner_radius or 0),
                **(
                    {"stroke-dasharray": str(6 * (shape.line_width or page.theme.width))}
                    if shape.dashed
                    else {}
                ),
                stroke=shape.color,
                fill="none",
                **{"stroke-width": str(shape.line_width or page.theme.width)},
            )
            continue
        if shape.end_y is not None and (shape.end_y != shape.y or shape.end < shape.start):
            dx, dy = shape.end - shape.start, shape.end_y - shape.y
            angle = math.degrees(math.atan2(dy, dx))
            target = ET.SubElement(root, "g", transform=f"rotate({angle} {shape.start} {shape.y})")
            shape = replace(shape, end=shape.start + math.hypot(dx, dy), end_y=None)
        if shape.kind == "rule":
            _line(
                target,
                shape.start,
                shape.end,
                shape.y,
                shape.line_width or page.theme.width * 0.68,
                shape.color,
            )
        else:
            _arrow(target, shape, page.theme)
    for text in page.labels:
        tx = ET.SubElement(
            root,
            "text",
            x=f"{text.x:.3f}",
            y=f"{text.y:.3f}",
            fill=text.color,
            **{
                "font-family": f"{page.font_name}, Liberation Sans, DejaVu Sans, Microsoft YaHei, sans-serif",
                "font-weight": "bold" if text.bold else "normal",
                "font-size": f"{text.size:.3f}",
                "text-anchor": "start" if text.left else "middle",
            },
        )
        baseline = 0
        for run in text.runs:
            shift = {0: 0, -1: 0.22, 1: -0.38}[run.script] * text.size
            ET.SubElement(
                tx,
                "tspan",
                dy=f"{shift - baseline:.3f}",
                **({"font-style": "italic"} if run.italic else {}),
                **({"font-weight": "bold"} if run.bold else {}),
                **{"font-size": f"{text.size * (0.74 if run.script else 1):.3f}"},
            ).text = run.value
            baseline = shift
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)


def trim_canvas(svg: bytes, page: Page) -> bytes:
    """Tighten only the portable SVG viewBox. Preserve every canvas coordinate."""
    root = ET.fromstring(svg)
    probe, _ = raster(svg, 1600)
    with Image.open(io.BytesIO(probe)) as im:
        bounds = ImageChops.difference(
            im.convert("RGB"), Image.new("RGB", im.size, "white")
        ).getbbox()
        x, y, u, v = bounds
        sx, sy = page.width / im.width, page.height / im.height
    pad = page.theme.bond * 0.8
    x0, y0 = max(0, x * sx - pad), max(0, y * sy - pad)
    w, h = min(page.width, u * sx + pad) - x0, min(page.height, v * sy + pad) - y0
    root.set("viewBox", f"{x0:.5f} {y0:.5f} {w:.5f} {h:.5f}")
    root.set("width", f"{w:.5f}pt")
    root.set("height", f"{h:.5f}pt")
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)


def native(svg: bytes, page: Page) -> bytes:
    """ChemDraw crops to ink. Add an outer margin without moving or redrawing objects."""
    root = ET.fromstring(svg)
    if root.tag != f"{{{NS}}}svg":
        raise Mismatch("ChemDraw returned invalid SVG")
    x, y, w, h = map(float, root.get("viewBox", "").split())
    if not (0 < w <= page.width * 3.5 and 0 < h <= page.height * 3.5):
        raise Mismatch("ChemDraw artwork bounds differ materially from the intended page")
    pad = page.theme.bond * 2
    root.set("viewBox", f"{x - pad} {y - pad} {w + 2 * pad} {h + 2 * pad}")
    root.set("width", f"{(w + 2 * pad) / 2:.3f}pt")
    root.set("height", f"{(h + 2 * pad) / 2:.3f}pt")
    for node in root.iter():
        if node.get("font-family") == "Arial":
            node.set(
                "font-family", "Arial, Liberation Sans, DejaVu Sans, Microsoft YaHei, sans-serif"
            )
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)


def raster(svg: bytes, pixels=1800) -> tuple[bytes, dict]:
    """Rasterize with a bounded long edge and reject blank or clipped output."""
    root = ET.fromstring(svg)
    _, _, w, h = map(float, root.get("viewBox").split())
    if not (w > 0 and h > 0 and 480 <= pixels <= 4800):
        raise ValueError("Preview size must be 480–4800 pixels on the long side")
    size = {"width": pixels} if w >= h else {"height": pixels}
    png = resvg_py.svg_to_bytes(
        svg_string=svg.decode("utf-8"), background="#ffffff", dpi=96, **size
    )
    with Image.open(io.BytesIO(png)) as img:
        diff = ImageChops.difference(img.convert("RGB"), Image.new("RGB", img.size, "white"))
        bbox = diff.getbbox()
        if not bbox:
            raise Mismatch("Preview is empty. Check local fonts and geometry.")
        gap = min(bbox[0], bbox[1], img.width - bbox[2], img.height - bbox[3])
        if gap < 1:
            raise Mismatch("Preview reaches the page edge. Check long labels or page sizing.")
        check = {"width": img.width, "height": img.height, "ink_margin_px": gap}
    return png, check
