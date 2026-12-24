"""Checks on serialized files. A successful export alone does not establish identity."""

import math
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

from rdkit import Chem, rdBase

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
        head = arrow.get("ArrowheadHead", "None")
        tail = arrow.get("ArrowheadTail", "None")
        if head == "None" and tail == "None":
            continue
        hx, hy, _ = map(float, arrow.attrib["Head3D"].split())
        tx, ty, _ = map(float, arrow.attrib["Tail3D"].split())
        if not hx > tx or abs(hy - ty) > 0.1:
            raise Mismatch("Reaction arrow direction or horizontal alignment changed")
        arrows.append((head, tail, float(arrow.get("ArrowShaftSpacing", "0")) > 0))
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


def inspect_xml(data: bytes, entries: list[Entry], page: Page, stage="CDXML", original=None):
    root = load_xml(data)
    if any(el.get("EnhancedStereoType", "").lower() in {"and", "or"} for el in root.iter()):
        raise Mismatch(f"{stage} contains relative stereo groups")
    expect = [e.expected for e in entries if e.mol is not None]
    mols = decode(data)
    _compare(mols, expect, stage)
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
    expected_arrows = Counter(arrow_styles[s.kind] for s in page.shapes if s.kind != "rule")
    if _arrows(root) != expected_arrows:
        raise Mismatch(f"{stage} changed reaction arrows")
    indexes = {g.tag: i for i, g in enumerate(page.graphs)}
    expected_roles = Counter(
        tuple(
            tuple(sorted(indexes[tag] for tag in step[side])) for side in ("Reactants", "Products")
        )
        for step in page.steps
    )
    if page.steps and _roles(root) != expected_roles:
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
    for n in root.findall(".//n"):
        x, y = map(float, n.attrib["p"].split())
        if not (
            math.isfinite(x)
            and math.isfinite(y)
            and -0.1 <= x <= page.width + 1
            and -0.1 <= y <= page.height + 1
        ):
            raise Mismatch(f"{stage} atom outside the intended page")
    return {
        "structures": len(mols),
        "captions": sum(target.values()),
        "reaction_arrows": sum(_arrows(root).values()),
        "reaction_steps": sum(_roles(root).values()),
        "isomeric_smiles_match": True if mols else None,
        "program": root.get("CreationProgram", "MolQuill"),
    }


def inspect_native(folder: Path, entries: list[Entry], page: Page, original: bytes):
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
        _compare([mol], expect, "Reopened MOL")
        report["mol_graph_check"] = True
    return report
