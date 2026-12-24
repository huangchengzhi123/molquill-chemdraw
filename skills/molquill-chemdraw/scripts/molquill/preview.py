"""Portable vector previews and padded, resolution-independent native exports."""

import io
import math
import re
from xml.etree import ElementTree as ET

import resvg_py
from PIL import Image, ImageChops
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D as Draw
from rdkit.Geometry import Point2D

from .cdxml import molecular_graph, rgb
from .layout import Page
from .verify import Mismatch

NS = "http://www.w3.org/2000/svg"
ET.register_namespace("", NS)
ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")


def _molecule(target, graph, theme):
    e = graph.entry
    # Draw at a known physical scale. Do not rescale smaller molecules to fill their slot.
    unit = 72
    mol, unknown = molecular_graph(e.mol)
    for idx in unknown:
        b = mol.GetBondWithIdx(idx)
        b.SetStereo(Chem.BondStereo.STEREOANY)
        b.SetBondDir(Chem.BondDir.EITHERDOUBLE)
    extent = max(abs(mol.GetConformer().GetPositions()[:, :2].flatten()), default=0) + 3
    size = math.ceil(extent) * 2 * unit
    drawer = Draw.MolDraw2DSVG(size, size)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.prepareMolsBeforeDrawing = False
    opts.includeMetadata = False
    opts.padding = 0
    opts.fixedFontSize = round(theme.font * unit * 1.5 / theme.bond)
    opts.bondLineWidth = theme.width * unit * 1.5 / theme.bond
    opts.additionalAtomLabelPadding = 0.035
    opts.multipleBondOffset = 0.175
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
    for shape in ET.fromstring(drawer.GetDrawingText()):
        cls = shape.get("class", "")
        kind, _, num = cls.split(" ")[0].partition("-")
        if kind == "bond":
            color = theme.highlight if int(num) in e.marked_bonds else theme.ink
        elif kind == "atom" and int(num) in e.marks:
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
    lw = theme.width * 1.1
    length = lw * 8.3

    def head(x, y, sign, half=False):
        start = x + sign * length
        end = y + sign * length * 0.27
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
        _molecule(root, graph, page.theme)
    for shape in page.shapes:
        if shape.kind == "rule":
            _line(root, shape.start, shape.end, shape.y, page.theme.width * 0.68, shape.color)
        else:
            _arrow(root, shape, page.theme)
    for text in page.labels:
        tx = ET.SubElement(
            root,
            "text",
            x=f"{text.x:.3f}",
            y=f"{text.y:.3f}",
            fill=text.color,
            **{
                "font-family": "Arial, Liberation Sans, DejaVu Sans, Microsoft YaHei, sans-serif",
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
                **{"font-size": f"{text.size * (0.74 if run.script else 1):.3f}"},
            ).text = run.value
            baseline = shift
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
