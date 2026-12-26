"""CDXML primitives. Every atom, bond, caption and arrow remains a ChemDraw object."""

from itertools import count
from math import ceil
from xml.etree import ElementTree as ET

from rdkit import Chem

from .abbreviations import collapse
from .chemistry import imine_at, secondary_radical
from .layout import Page


def rgb(color):
    return tuple(int(color[i : i + 2], 16) / 255 for i in (1, 3, 5))


def _p(*values):
    return " ".join(f"{v:.4f}" for v in values)


def _orient_wedges(mol):
    """Place each narrow end on its chosen centre, preserving neighbour and bond order.

    RDKit WedgeBond sets a direction but may leave the begin atom at the
    opposite end. Both CDXML and RDKit's SVG drawer read BEGINWEDGE literally.
    """
    reverse = {
        b.GetIdx()
        for b in mol.GetBonds()
        if b.HasProp("_mqWedgeFrom") and b.GetIntProp("_mqWedgeFrom") != b.GetBeginAtomIdx()
    }
    if not reverse:
        return Chem.Mol(mol)
    result = Chem.RWMol()
    for atom in mol.GetAtoms():
        result.AddAtom(atom)
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if bond.GetIdx() in reverse:
            i, j = j, i
        result.AddBond(i, j, bond.GetBondType())
        other = result.GetBondWithIdx(bond.GetIdx())
        other.SetIsAromatic(bond.GetIsAromatic())
        other.SetIsConjugated(bond.GetIsConjugated())
        for name in ("_mqWedgeFrom", "_mqDrawOrder"):
            if bond.HasProp(name):
                other.SetIntProp(name, bond.GetIntProp(name))
    for bond in mol.GetBonds():
        other = result.GetBondWithIdx(bond.GetIdx())
        stereo = bond.GetStereoAtoms()
        if len(stereo) == 2:
            other.SetStereoAtoms(*stereo)
        other.SetStereo(bond.GetStereo())
    result.AddConformer(mol.GetConformer())
    result.UpdatePropertyCache(strict=True)
    Chem.GetSymmSSSR(result)
    return result.GetMol()


def molecular_graph(mol):
    # Reset imported drawing directions. Derive new wedging from the chosen 2D coordinates.
    m = _orient_wedges(mol)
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
    for bond in m.GetBonds():
        if bond.HasProp("_mqWedgeFrom"):
            Chem.WedgeBond(bond, bond.GetIntProp("_mqWedgeFrom"), m.GetConformer())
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
        BoldWidth=str(round(page.bold_width or theme.width * 3.2, 3)),
        BondSpacing=f"{page.spacing:g}",
        ChainAngle="120",
        HashSpacing=str(round(page.hash_spacing or theme.bond * 0.14, 3)),
        MarginWidth=str(round(theme.bond * page.margin, 3)),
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
    ET.SubElement(ft, "font", id="3", charset="iso-8859-1", name=page.font_name)
    body = ET.SubElement(
        root,
        "page",
        id="1",
        BoundingBox=_p(0, 0, page.width, page.height),
        WidthPages=str(max(1, ceil(page.width / 540))),
        HeightPages=str(max(1, ceil(page.height / 720))),
        PrintTrimMarks="no",
    )
    dots = []
    for graph in page.graphs:
        entry = graph.entry
        m, unknown = molecular_graph(entry.mol)
        for idx, style in entry.bond_ink.items():
            if style.wavy and (adjacent := imine_at(m.GetBondWithIdx(idx))) is not None:
                unknown.discard(adjacent.GetIdx())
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
            color = entry.atom_ink.get(i, color)
            if i in entry.allene_dots:
                dots.append((x, y, color))
            props = {"id": uid(), "p": _p(x, y), "color": col(color)}
            indices.append(props["id"])
            if z != 6:
                props["Element"] = str(z)
            if a.GetIsotope():
                props["Isotope"] = str(a.GetIsotope())
            if a.GetFormalCharge():
                props["Charge"] = str(a.GetFormalCharge())
            if secondary_radical(a):
                props.update(Radical="Doublet", NumHydrogens="1")
            if z != 6 or a.GetIsotope() or a.GetFormalCharge() or a.GetDegree() == 0:
                props["NumHydrogens"] = str(a.GetTotalNumHs())
            node = ET.SubElement(f, "n", **props)
            if i in entry.hydrogen_sides:
                # Use the printed order and anchor the element, not the H.
                # ChemDraw can reset an unanchored label while opening CDXML.
                left = entry.hydrogen_sides[i] == "left"
                align = "Right" if left else "Left"
                node.set("LabelDisplay", align)
                dx = theme.font * (0.389 if z == 8 else 0.334)
                tag = ET.SubElement(
                    node,
                    "t",
                    LabelJustification=align,
                    LabelAlignment=align,
                    Justification=align,
                    p=_p(x + dx if left else x - dx, y + 0.389 * theme.font),
                )
                ET.SubElement(
                    tag, "s", font="3", size=f"{theme.font:.2f}", color=props["color"], face="96"
                ).text = "H" + a.GetSymbol() if left else a.GetSymbol() + "H"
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
            ink = entry.bond_ink.get(bond.GetIdx())
            if ink:
                if ink.color:
                    props["color"] = col(ink.color)
                if ink.wavy:
                    if "Display" in props:
                        raise ValueError("Wavy bond would hide a stereobond")
                    props["Display"] = "Wavy"
                if ink.projection:
                    if "Display" in props:
                        raise ValueError("A projection cannot hide a required stereobond")
                    props["Display"] = ("Wedge" if ink.projection == "wedge" else "WedgedHash") + (
                        "Begin" if ink.atoms[0] == i else "End"
                    )
                if ink.bold:
                    if "Display" in props:
                        raise ValueError("A bold line would hide required stereo information")
                    props["Display"] = "Bold"
                if ink.double_position:
                    if order != 2:
                        raise ValueError("Set double_position on a double bond only")
                    side = ink.double_position
                    if i != ink.atoms[0]:
                        side = {"right": "left", "left": "right", "center": "center"}[side]
                    props["DoublePosition"] = side.capitalize()
            ET.SubElement(f, "b", **props)
        collapse(f, entry.groups, uid, theme)

    # A bullet as an atom label is reinterpreted by some ChemDraw versions as
    # an unknown atom. Draw the disc and its clearance above the real C=C=C.
    def filled_disc(x, y, radius, shade):
        ET.SubElement(
            body,
            "graphic",
            id=uid(),
            GraphicType="Oval",
            OvalType="Circle Filled",
            FillType="Solid",
            color=col(shade),
            LineWidth="0.05",
            BoundingBox=_p(x + radius, y, x, y),
            Center3D=_p(x, y, 0),
            MajorAxisEnd3D=_p(x + radius, y, 0),
            MinorAxisEnd3D=_p(x, y + radius, 0),
        )

    for x, y, color in dots:
        for scale, shade in ((0.185, "#FFFFFF"), (0.059, color)):
            filled_disc(x, y, theme.bond * scale, shade)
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
            face = (
                int(text.bold or run.bold) + 2 * int(run.italic) + {-1: 32, 0: 0, 1: 64}[run.script]
            )
            ET.SubElement(
                node, "s", font="3", size=f"{text.size:.2f}", face=str(face), color=col(text.color)
            ).text = run.value
    for s in page.shapes:
        x0, x1, y = s.start, s.end, s.y
        y1 = y if s.end_y is None else s.end_y
        if s.kind == "disc":
            filled_disc(x0, y, x1 - x0, s.color)
            continue
        if s.kind == "frame":
            ET.SubElement(
                body,
                "graphic",
                id=uid(),
                GraphicType="Rectangle",
                RectangleType=" ".join(
                    k for k, on in [("RoundEdge", s.corner_radius), ("Dashed", s.dashed)] if on
                )
                or "Plain",
                CornerRadius=str(round((s.corner_radius or 0) * 200)),
                LineWidth=str(s.line_width or theme.width),
                color=col(s.color),
                BoundingBox=_p(x0, y, x1, y1),
            )
            continue
        if s.kind == "rule":
            ET.SubElement(
                body,
                # A legacy GraphicType=Line silently reverts to the document
                # width on CDX save. Native headless arrows retain tapers.
                "arrow",
                id=uid(s.tag),
                ArrowheadHead="None",
                ArrowheadTail="None",
                Head3D=_p(x1, y1, 0),
                Tail3D=_p(x0, y, 0),
                Center3D=_p((x0 + x1) / 2, (y + y1) / 2, 0),
                color=col(s.color),
                LineWidth=f"{s.line_width or theme.width * 0.68:.3f}",
                BoundingBox=_p(min(x0, x1), min(y, y1), max(x0, x1), max(y, y1)),
            )
            continue
        props = {
            "ArrowheadHead": "Full",
            "ArrowheadType": "Solid",
            "HeadSize": str(round(s.head_length * 100 / (s.line_width or theme.width * 1.15)))
            if s.head_length
            else "850",
            "ArrowheadWidth": str(
                round(s.head_halfwidth * 100 / (s.line_width or theme.width * 1.15))
            )
            if s.head_halfwidth
            else "225",
            "ArrowheadCenterSize": str(
                round(s.head_length * 78 / (s.line_width or theme.width * 1.15))
            )
            if s.head_length
            else "650",
            "LineWidth": str(s.line_width or theme.width * 1.15),
            "color": col(s.color),
        }
        if s.kind == "equilibrium":
            props.update(
                ArrowheadHead="HalfLeft", ArrowheadTail="HalfLeft", ArrowShaftSpacing="330"
            )
        if s.kind == "resonance":
            props.update(ArrowheadTail="Full")
        if s.kind in ("arc", "correlation", "curved_arrow"):
            cx, cy, radius = s.circle()
            head = "Full" if s.kind == "correlation" else "None"
            props.update(
                ArrowheadHead="Full" if s.kind == "curved_arrow" else head,
                ArrowheadTail=head,
                AngularSize=str(round(s.sweep, 4)),
                MajorAxisEnd3D=_p(cx + radius, cy, 0),
                MinorAxisEnd3D=_p(cx, cy + radius, 0),
            )
            ET.SubElement(
                body,
                "arrow",
                id=uid(s.tag),
                Head3D=_p(x1, y1, 0),
                Tail3D=_p(x0, y, 0),
                Center3D=_p(cx, cy, 0),
                BoundingBox=_p(cx - radius, cy - radius, cx + radius, cy + radius),
                **props,
            )
            continue
        ET.SubElement(
            body,
            "arrow",
            id=uid(s.tag),
            Head3D=_p(x1, y1, 0),
            Tail3D=_p(x0, y, 0),
            Center3D=_p((x1 + x0) / 2, (y1 + y) / 2, 0),
            BoundingBox=_p(min(x0, x1), min(y, y1) - 3, max(x0, x1), max(y, y1) + 3),
            **props,
        )
    for step in page.steps:
        scheme = ET.SubElement(body, "scheme", id=uid())
        refs = {"ReactionStep" + k: " ".join(ids[tag] for tag in tags) for k, tags in step.items()}
        ET.SubElement(scheme, "step", id=uid(), **refs)
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)
