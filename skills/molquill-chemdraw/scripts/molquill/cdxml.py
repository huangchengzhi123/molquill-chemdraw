"""CDXML primitives. Every atom, bond, caption and arrow remains a ChemDraw object."""

from itertools import count
from math import ceil
from xml.etree import ElementTree as ET

from rdkit import Chem

from .layout import Page


def rgb(color):
    return tuple(int(color[i : i + 2], 16) / 255 for i in (1, 3, 5))


def _p(*values):
    return " ".join(f"{v:.4f}" for v in values)


def molecular_graph(mol):
    # Reset imported drawing directions. Derive new wedging from the chosen 2D coordinates.
    m = Chem.Mol(mol)
    unknown = {
        int(si.centeredOn)
        for si in Chem.FindPotentialStereo(m)
        if str(si.type) == "Bond_Double" and str(si.specified) != "Specified"
    }
    for bond in m.GetBonds():
        bond.SetBondDir(Chem.BondDir.NONE)
    Chem.Kekulize(m, clearAromaticFlags=True)
    for bond in m.GetBonds():
        if bond.HasProp("_mqDrawOrder"):
            bond.SetBondType(
                {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE}[bond.GetIntProp("_mqDrawOrder")]
            )
    m.UpdatePropertyCache(strict=True)
    Chem.WedgeMolBonds(m, m.GetConformer())
    return m, unknown


def render(page: Page) -> bytes:
    theme = page.theme
    gen = count(10)
    ids = {}

    def uid(tag=""):
        n = str(next(gen))
        if tag:
            ids[tag] = n
        return n

    root = ET.Element(
        "CDXML",
        BondLength=str(theme.bond),
        LineWidth=str(theme.width),
        BoldWidth=str(round(theme.width * 3.2, 3)),
        BondSpacing="18",
        ChainAngle="120",
        HashSpacing=str(round(theme.bond * 0.14, 3)),
        MarginWidth=str(round(theme.bond * 0.087, 3)),
        LabelFont="3",
        CaptionFont="3",
        LabelSize=str(theme.font),
        LabelFace="96",
        CaptionSize=str(theme.font),
        LabelJustification="Auto",
        FractionalWidths="yes",
        ShowAtomQuery="no",
        ShowAtomStereo="no",
        ShowBondStereo="no",
        ShowAtomEnhancedStereo="yes",
        HideImplicitHydrogens="no",
        ShowTerminalCarbonLabels="no",
        ShowNonTerminalCarbonLabels="no",
        BoundingBox=_p(0, 0, page.width, page.height),
    )
    ct = ET.SubElement(root, "colortable")
    colors = {}

    def col(hexcode):
        if hexcode not in colors:
            colors[hexcode] = str(len(colors) + 2)
            r, g, b = rgb(hexcode)
            ET.SubElement(ct, "color", r=f"{r:.6f}", g=f"{g:.6f}", b=f"{b:.6f}")
        return colors[hexcode]

    col("#FFFFFF")
    col("#000000")
    ft = ET.SubElement(root, "fonttable")
    ET.SubElement(ft, "font", id="3", charset="iso-8859-1", name="Arial")
    body = ET.SubElement(
        root,
        "page",
        id="1",
        BoundingBox=_p(0, 0, page.width, page.height),
        WidthPages=str(max(1, ceil(page.width / 540))),
        HeightPages=str(max(1, ceil(page.height / 720))),
        PrintTrimMarks="no",
    )
    for graph in page.graphs:
        entry = graph.entry
        m, unknown = molecular_graph(entry.mol)
        f = ET.SubElement(body, "fragment", id=uid(graph.tag))
        indices = []
        for a in m.GetAtoms():
            i = a.GetIdx()
            z = a.GetAtomicNum()
            point = m.GetConformer().GetAtomPosition(i)
            x = graph.x + point.x * theme.bond / 1.5
            y = graph.y - point.y * theme.bond / 1.5
            if not (0 < x < page.width and 0 < y < page.height):
                raise ValueError("Atom outside the page")
            color = theme.highlight if i in entry.marks else theme.atom(z)
            props = {"id": uid(), "p": _p(x, y), "color": col(color)}
            indices.append(props["id"])
            if z != 6:
                props["Element"] = str(z)
            if a.GetIsotope():
                props["Isotope"] = str(a.GetIsotope())
            if a.GetFormalCharge():
                props["Charge"] = str(a.GetFormalCharge())
            if z != 6 or a.GetIsotope() or a.GetFormalCharge() or a.GetDegree() == 0:
                props["NumHydrogens"] = str(a.GetTotalNumHs())
            ET.SubElement(f, "n", **props)
        for bond in m.GetBonds():
            i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            props = {"id": uid(), "B": indices[i], "E": indices[j]}
            props["color"] = col(
                theme.highlight if bond.GetIdx() in entry.marked_bonds else theme.ink
            )
            order = int(bond.GetBondTypeAsDouble())
            if order != 1:
                props["Order"] = str(order)
            if bond.GetIdx() in unknown:
                props["Display"] = "Wavy"
            elif bond.GetBondDir() == Chem.BondDir.BEGINWEDGE:
                props["Display"] = "WedgeBegin"
            elif bond.GetBondDir() == Chem.BondDir.BEGINDASH:
                props["Display"] = "WedgedHashBegin"
            ET.SubElement(f, "b", **props)
    for text in page.labels:
        align = "Left" if text.left else "Center"
        node = ET.SubElement(
            body,
            "t",
            id=uid(text.tag),
            p=_p(text.x, text.y),
            CaptionJustification=align,
            Justification=align,
            LineHeight="auto",
            color=col(text.color),
            InterpretChemically="no",
        )
        for run in text.runs:
            face = int(text.bold) + {-1: 32, 0: 0, 1: 64}[run.script]
            ET.SubElement(
                node, "s", font="3", size=f"{text.size:.2f}", face=str(face), color=col(text.color)
            ).text = run.value
    for s in page.shapes:
        x0, x1, y = s.start, s.end, s.y
        if s.kind == "rule":
            ET.SubElement(
                body,
                "graphic",
                id=uid(),
                GraphicType="Line",
                color=col(s.color),
                LineWidth=f"{theme.width * 0.68:.2f}",
                BoundingBox=_p(x1, y, x0, y),
            )
            continue
        props = {
            "ArrowheadHead": "Full",
            "ArrowheadType": "Solid",
            "HeadSize": "850",
            "ArrowheadWidth": "225",
            "ArrowheadCenterSize": "650",
            "LineWidth": str(theme.width * 1.15),
            "color": col(s.color),
        }
        if s.kind == "equilibrium":
            props.update(
                ArrowheadHead="HalfLeft", ArrowheadTail="HalfLeft", ArrowShaftSpacing="330"
            )
        if s.kind == "resonance":
            props.update(ArrowheadTail="Full")
        ET.SubElement(
            body,
            "arrow",
            id=uid(s.tag),
            Head3D=_p(x1, y, 0),
            Tail3D=_p(x0, y, 0),
            Center3D=_p((x1 + x0) / 2, y, 0),
            BoundingBox=_p(x0, y - 3, x1, y + 3),
            **props,
        )
    for step in page.steps:
        scheme = ET.SubElement(body, "scheme", id=uid())
        refs = {"ReactionStep" + k: " ".join(ids[tag] for tag in tags) for k, tags in step.items()}
        ET.SubElement(scheme, "step", id=uid(), **refs)
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)
