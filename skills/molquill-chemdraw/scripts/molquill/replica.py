"""Reconstruct isolated structures or a reviewed scheme using coordinates from the reference."""

import io
import itertools
import math
from collections import Counter
from pathlib import Path
from typing import Annotated, Literal

import numpy as np
from PIL import Image
from pydantic import Field, model_validator
from rdkit import Chem

from . import preview
from .abbreviations import groups
from .capture import FULL, capture, check_box, fresh, pixels, png, save
from .chemistry import canonical, parse_smiles, resolve
from .compare import align, compare_images, html
from .geometry import _edges, _quality, _rotate
from .pipeline import check_folder, draw, json_bytes, plan
from .schema import Canvas, Caption, Figure, Input, Item, OneLine, Point, Pose, Spec, Style, Vector
from .scratch import temporary
from .typeset import caption_runs, text_width
from .vectorfit import letter_scale, refine
from .verify import Mismatch

Box = Annotated[list[float], Field(min_length=4, max_length=4)]


class Landmark(Spec):
    """A visible atom or the printed attachment letter of an expandable group."""

    at: Point
    label: OneLine = "C"
    color: Annotated[str, Field(pattern=r"^#[0-9A-Fa-f]{6}$")] = "#000000"


class LinkReview(Spec):
    atoms: Annotated[list[Annotated[int, Field(ge=0, le=239)]], Field(min_length=2, max_length=2)]
    kind: Literal[
        "omit",
        "single",
        "double",
        "double-left",
        "double-right",
        "triple",
        "hash",
        "wedge",
        "wavy",
        "bold",
    ]


class Region(Spec):
    """A single structure, with optional independent reference or manually reviewed atom positions."""

    box: Box = Field(default_factory=lambda: list(FULL))
    exclude: list[Box] = Field(default_factory=list, max_length=16)
    name: OneLine | None = None
    smiles: Input | None = None
    inchi: Input | None = None
    abbreviate: list[OneLine] | None = Field(default=None, max_length=16)
    points: list[Point] | None = Field(default=None, min_length=1, max_length=240)
    anchor_atoms: list[int] | None = Field(default=None, min_length=2, max_length=240)
    atom_order_sha256: str | None = Field(default=None, pattern=r"^[0-9a-f]{64}$")
    transfer_skeleton: bool = False
    complete_stereo: bool = Field(
        False,
        description="Vector only. Complete missing tetrahedral stereo from a separately verified identity. Requires a pinned crop and an exact, unambiguous graph correspondence.",
    )
    landmarks: list[Landmark] = Field(default_factory=list, max_length=240)
    reviewed_links: list[LinkReview] = Field(default_factory=list, max_length=320)
    vector_labels: dict[Annotated[str, Field(pattern=r"^\d{1,5}$")], OneLine] = Field(
        default_factory=dict, max_length=64
    )
    vector_stereo: dict[
        Annotated[str, Field(pattern=r"^\d{1,5}$")],
        Literal["plain", "wedge", "hash", "reverse-wedge", "reverse-hash"],
    ] = Field(default_factory=dict, max_length=64)
    highlight: Input | None = None

    @model_validator(mode="after")
    def validate_region(self):
        check_box(self.box)
        for area in self.exclude:
            check_box(area)
            if any(area[i] < self.box[i] or area[i + 2] > self.box[i + 2] for i in range(2)):
                raise ValueError("Each exclusion must sit inside its molecule box")
        n = sum(z is not None for z in (self.name, self.inchi, self.smiles))
        if n > 1 or ((self.points or self.transfer_skeleton or self.complete_stereo) and n != 1):
            raise ValueError(
                "Use one verified identity with reviewed coordinates, stereo completion or skeleton transfer"
            )
        if self.points and (self.transfer_skeleton or self.exclude):
            raise ValueError("Manual points do not use optical exclusions or skeleton transfer")
        if (self.anchor_atoms or self.atom_order_sha256) and not self.points:
            raise ValueError("Atom anchors and order fingerprints require coordinates")
        if self.anchor_atoms:
            indices = set(self.anchor_atoms)
            if (
                len(indices) != len(self.anchor_atoms)
                or min(indices) < 0
                or max(indices) >= len(self.points)
                or len(indices) == len(self.points)
            ):
                raise ValueError("Use distinct anchor indices and at least one fitted atom")
        if self.points:
            for pair in self.points:
                normal(pair)
        return self

    def identity(self):
        data = {
            k: v
            for k, v in self.model_dump().items()
            if k in {"name", "smiles", "inchi"} and v is not None
        }
        return Item(**data) if data else None


class Blueprint(Spec):
    """Every coordinate is relative to the selected crop. Font sizes and bond are in points."""

    molecules: list[Region] = Field(min_length=1, max_length=32)
    captions: list[Caption] = Field(default_factory=list, max_length=160)
    lines: list[Vector] = Field(default_factory=list, max_length=320)
    style: Style = "journal"
    bond: float | None = Field(default=None, ge=3, le=80)
    stroke: float | None = Field(default=None, ge=0.06, le=9)
    font: float | None = Field(default=None, ge=1, le=120)
    spacing: float = Field(default=18, ge=5, le=36)
    margin: float = Field(default=0.087, ge=0.01, le=0.3)
    font_name: Literal["Arial", "Helvetica", "Times New Roman", "Calibri", "Verdana"] = "Arial"
    source_sha256: str | None = Field(default=None, pattern=r"^[0-9a-f]{64}$")
    source_page: int | None = Field(default=None, ge=1)
    source_box: Box | None = None
    method: Literal["optical", "vector", "landmarks", "auto"] = "optical"
    scheme: int | None = Field(default=None, ge=1, le=9999)
    figure: int | None = Field(default=None, ge=1, le=9999)
    detect_regions: bool = False
    read_captions: bool = True
    read_arrows: bool = True
    bold_width: float | None = Field(default=None, ge=0.08, le=20)
    hash_spacing: float | None = Field(default=None, ge=0.08, le=25)

    @model_validator(mode="after")
    def verify_coordinates(self):
        if self.scheme and self.figure:
            raise ValueError("Specify a scheme or figure number, not both.")
        if (self.scheme or self.figure) and (self.method != "auto" or self.source_box):
            raise ValueError("Use numbered schemes or figures with auto mode and no crop override")
        if self.method == "auto" and (not self.detect_regions or self.lines or self.captions):
            raise ValueError("Use detect_regions and no supplied annotations in auto mode.")
        if self.detect_regions and (
            self.method not in ("vector", "auto") or self.molecules != [Region()]
        ):
            raise ValueError(
                "Automatic region detection uses vector mode and one empty region. Use a reviewed map for individual identities."
            )
        if self.source_box:
            check_box(self.source_box)
        for reg in self.molecules:
            if self.method == "landmarks":
                if not (self.source_box and self.source_sha256 and self.source_page):
                    raise ValueError("Landmarks need a pinned source digest, page and crop")
                if (
                    len(reg.landmarks) < 2
                    or reg.exclude
                    or reg.transfer_skeleton
                    or reg.points
                    or reg.highlight
                    or reg.abbreviate is not None
                ):
                    raise ValueError(
                        "Use at least two landmarks per region without optical overrides"
                    )
                for pt in reg.landmarks:
                    if not pt.label or not all(
                        reg.box[i] <= v <= reg.box[i + 2] for i, v in enumerate(pt.at)
                    ):
                        raise ValueError("Keep labelled landmarks inside their molecule box")
                seen = set()
                for link in reg.reviewed_links:
                    pair = frozenset(link.atoms)
                    if len(pair) != 2 or max(pair) >= len(reg.landmarks) or pair in seen:
                        raise ValueError("Use distinct, valid pairs of landmark indices")
                    seen.add(pair)
            elif reg.landmarks or reg.reviewed_links:
                raise ValueError("Set method to landmarks when supplying atom hints")
            if self.method == "vector" and (
                reg.transfer_skeleton or reg.abbreviate is not None or reg.points or reg.highlight
            ):
                raise ValueError(
                    "Vector mode reads the printed groups and positions. Use plain regions with optional reference identities."
                )
            reviewed_paths = reg.vector_labels or reg.vector_stereo or reg.complete_stereo
            if reviewed_paths and (
                self.method != "vector"
                or not (self.source_box and self.source_sha256 and self.source_page)
            ):
                raise ValueError(
                    "Path reviews need vector mode with a pinned PDF digest, page and crop"
                )
        for label in self.captions:
            normal(label.at)
        for line in self.lines:
            normal(line.start)
            normal(line.end)
        return self


def normal(pt):
    if not all(0 <= a <= 1 for a in pt):
        raise ValueError("Expected normalized coordinates inside the reference")
    return pt


def _skeleton(m):
    """Use only for an explicit layout-only transfer. The reviewed graph always wins."""
    other = Chem.Mol(m)
    Chem.RemoveStereochemistry(other)
    for b in other.GetBonds():
        b.SetIsAromatic(False)
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetBondDir(Chem.BondDir.NONE)
    for a in other.GetAtoms():
        a.SetIsAromatic(False)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(0)
    other.UpdatePropertyCache(strict=False)
    return other


def _mapping(raw, expected, *, transfer):
    if transfer:
        source, target = _skeleton(raw), _skeleton(expected)
        if (
            raw.GetNumBonds() != expected.GetNumBonds()
            or raw.GetNumAtoms() != expected.GetNumAtoms()
            or canonical(source) != canonical(target)
        ):
            return ()
        return source.GetSubstructMatch(target)
    if canonical(raw) != canonical(expected):
        return ()
    return raw.GetSubstructMatch(expected, useChirality=True)


def _disagreements(raw, target):
    """Point reviewers to differences, never use this diagnostic to edit a molecule."""
    if not _mapping(raw, target, transfer=True):
        return [{"kind": "connectivity-or-composition", "atoms": []}]
    matches = _skeleton(raw).GetSubstructMatches(_skeleton(target), uniquify=False, maxMatches=48)
    if not matches:
        return [{"kind": "unmapped", "atoms": []}]

    def centers(m):
        return dict(
            Chem.FindMolChiralCenters(
                Chem.Mol(m), includeUnassigned=True, useLegacyImplementation=False
            )
        )

    ref, obs = centers(target), centers(raw)

    def differences(mapping):
        flags = []
        for bond in target.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            other = raw.GetBondBetweenAtoms(mapping[a], mapping[b])
            if bond.GetBondType() != other.GetBondType():
                flags.append(
                    {
                        "kind": "bond-order",
                        "atoms": [a, b],
                        "expected": str(bond.GetBondType()),
                        "observed": str(other.GetBondType()),
                    }
                )
            elif bond.GetStereo() != other.GetStereo():
                flags.append(
                    {
                        "kind": "bond-stereo",
                        "atoms": [a, b],
                        "expected": str(bond.GetStereo()),
                        "observed": str(other.GetStereo()),
                    }
                )
        for i, j in enumerate(mapping):
            if ref.get(i) != obs.get(j):
                flags.append(
                    {
                        "kind": "stereocentre",
                        "atoms": [i],
                        "expected": ref.get(i, "?"),
                        "observed": obs.get(j, "?"),
                    }
                )
        return flags

    # Equivalent atoms can map in several ways. Only identify a specific atom if all
    # minimum-difference mappings agree. Otherwise report the ambiguity without a pin.
    options = [differences(m) for m in matches]
    best = min(options, key=len)
    if len(matches) == 48 or any(
        candidate != best for candidate in options if len(candidate) == len(best)
    ):
        return [{"kind": "ambiguous-correspondence", "atoms": []}]
    return best or [{"kind": "other-graph-difference", "atoms": []}]


def _geometry(raw, target, indices, transfer):
    coords = raw.GetConformer().GetPositions()[list(indices), :2] * [1, -1]
    links = np.array([(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in target.GetBonds()])
    scale = np.median(np.linalg.norm(coords[links[:, 0]] - coords[links[:, 1]], axis=1))
    if not 0.1 <= scale <= 10:
        raise ValueError("Unexpected dimensions for an optical structure")
    coords = (coords - np.min(coords, axis=0)) / scale
    inv = {source: dest for dest, source in enumerate(indices)}
    wedges = []
    double = []
    if not transfer:
        for b in raw.GetBonds():
            i, j = inv[b.GetBeginAtomIdx()], inv[b.GetEndAtomIdx()]
            if (
                b.HasProp("_MolFileBondStereo")
                and b.GetIntProp("_MolFileBondStereo") in (1, 6)
                and target.GetAtomWithIdx(i).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
                and i not in [p[0] for p in wedges]
            ):
                wedges.append([i, j])
            if b.GetIsAromatic() and b.HasProp("_mqSourceDouble"):
                double.append([i, j])
    return coords, wedges, double


def _alternatives(mol, labels):
    if labels is not None:
        groups(mol, labels)
        return [labels]
    possible = []
    for key in (
        "OAc",
        "COOH",
        "OMe",
        "CF3",
        "NO2",
        "COOMe",
        "COOEt",
        "NHBoc",
        "OBn",
        "OEt",
        "NHAc",
        "CN",
        "tBu",
    ):
        try:
            if groups(mol, [key]):
                possible.append(key)
        except ValueError:
            continue
        if len(possible) == 4:
            break
    return [
        list(part)
        for n in range(0, len(possible) + 1)
        for part in itertools.combinations(possible, n)
    ]


def _proxy(item, xy, wedges, doubles, recipe):
    # Only a placement proxy. Both deliverable graphs go through normal serialization checks.
    b = 16.0
    pts = (xy + 4) * b
    dims = pts.max(axis=0) + 4 * b
    pose = Pose(points=pts.tolist(), wedge_bonds=wedges, aromatic_doubles=doubles)
    canvas = Canvas(
        width=float(dims[0]),
        height=float(dims[1]),
        poses=[pose],
        bond=b,
        stroke=(recipe.stroke / recipe.bond * b if recipe.stroke and recipe.bond else 0.7),
        font=(recipe.font / recipe.bond * b if recipe.font and recipe.bond else 10.65),
        spacing=recipe.spacing,
        margin=recipe.margin,
        font_name=recipe.font_name,
    )
    _, page, _, _ = plan(Figure(molecules=[item], style=recipe.style, canvas=canvas))
    svg = preview.portable(page)
    img = Image.open(io.BytesIO(preview.raster(svg, 1100)[0])).convert("RGB")
    return img, pts * np.array(img.size) / dims, b * max(img.size) / max(dims)


def _choose(region, trials, reference, recipe):
    expected_item = region.identity()
    entry = resolve(expected_item) if expected_item else None
    votes = Counter(t["smiles"] for t in trials if t.get("smiles"))
    public = [{k: v for k, v in row.items() if k != "mol"} for row in trials]
    record = {
        "box": region.box,
        "attempts": public,
        "candidate_counts": dict(votes),
        "expected": entry.expected if entry else None,
        "match": None,
        "confidence": "unverified",
    }
    if not votes:
        record["issue"] = "No supported graph. Use a tighter crop or supply reviewed coordinates."
        return None, record
    transfer = False
    if entry:
        choice = entry.expected
        seen = set()
        for t in trials:
            if "mol" in t and t["smiles"] != choice and t["smiles"] not in seen:
                seen.add(t["smiles"])
                record.setdefault("alternative_differences", []).append(
                    {
                        "candidate": t["smiles"],
                        "count": votes[t["smiles"]],
                        "differences": _disagreements(t["mol"], entry.mol)[:24],
                    }
                )
        record["match"] = choice in votes
        if choice not in votes:
            if not region.transfer_skeleton:
                record["issue"] = (
                    "Optical graph disagrees with supplied identity. Check bond orders, stereo, salt and crop."
                )
                return None, record
            transfer = True
        target = entry.mol
    else:
        counts = votes.most_common()
        if len(counts) > 1:
            record["issue"] = "Conflicting optical candidates. Supply a verified identity."
            return None, record
        if len(trials) > 1 and counts[0][1] < 2:
            record["issue"] = (
                "Only one optical resampling returned a graph. Supply a verified identity or review the source vectors."
            )
            return None, record
        choice = counts[0][0]
        target = parse_smiles(choice)
    record["selected"] = choice
    options = _alternatives(target, region.abbreviate)
    best = None
    candidates = []
    for trial in trials:
        if "mol" not in trial:
            continue
        raw = trial["mol"]
        matches = _mapping(raw, target, transfer=transfer)
        if len(matches) != target.GetNumAtoms():
            continue
        try:
            candidates.append((_geometry(raw, target, matches, transfer), trial))
        except ValueError:
            continue
    errors = []
    identity = expected_item or Item(smiles=choice)
    for rank, ((xy, wedges, doubles), trial) in enumerate(candidates):
        # Evaluate abbreviations once, then refine the chosen pose at other resolutions.
        for labels in options if rank == 0 or best is None else [best[1].abbreviate]:
            try:
                item = Item(
                    **{**identity.model_dump(), "abbreviate": labels, "highlight": region.highlight}
                )
                template, pts, bond = _proxy(item, xy, wedges, doubles, recipe)
                scale, offset, score = align(reference, template)
                score -= 0.013 * len(labels)
                if best is None or score > best[0]:
                    best = (
                        score,
                        item,
                        pts * scale + offset,
                        bond * scale,
                        wedges,
                        doubles,
                        trial["ink_width_px"],
                    )
            except (ValueError, RuntimeError, KeyError, IndexError) as exc:
                errors.append(str(exc)[:140])
    if best is None:
        record["issue"] = "No matching layout could be serialized. " + (
            errors[0] if errors else "Check connectivity and atom labels."
        )
        return None, record
    score, item, pts, bond, wedges, doubles, width = best
    if not recipe.font:
        ratio = letter_scale(reference, item, pts, bond)
        if ratio is not None:
            record["label_size_in_bonds"] = ratio
            if abs(ratio - 2 / 3) > 0.06:
                # Realign the whole template once with measured glyph size. Preserve every
                # bond angle and all stereochemical directions from the chosen optical pose.
                template_recipe = recipe.model_copy(
                    update={"font": ratio * 16, "bond": 16.0, "stroke": 0.7}
                )
                template, points, model_bond = _proxy(
                    item, (pts - pts.min(axis=0)) / bond, wedges, doubles, template_recipe
                )
                scale, offset, similarity = align(reference, template)
                corrected = similarity - 0.013 * len(item.abbreviate)
                if corrected >= score:
                    pts = points * scale + offset
                    bond = model_bond * scale
                    score = corrected
    record.update(
        confidence="reference-match"
        if entry and not transfer
        else "reference-layout-transfer"
        if transfer
        else "optical-candidate",
        selected_ink_width=width,
        abbreviations=item.abbreviate,
        auto_abbreviated=bool(item.abbreviate and region.abbreviate is None),
        fit_objective=round(score, 4),
    )
    return (item, pts, bond, wedges, doubles), record


def _manual(region, size):
    item = region.identity()
    item = item.model_copy(
        update={"abbreviate": region.abbreviate or [], "highlight": region.highlight}
    )
    entry = resolve(item)
    if region.atom_order_sha256:
        from .trace_editor import check_order

        check_order(region, entry.mol)
    pts = np.array(region.points) * size
    if len(pts) != entry.mol.GetNumAtoms():
        raise ValueError(
            "Manual point count must equal the number of atoms in the supplied structure"
        )
    lengths = [
        math.dist(pts[b.GetBeginAtomIdx()], pts[b.GetEndAtomIdx()]) for b in entry.mol.GetBonds()
    ]
    return (item, pts, float(np.median(lengths)) if lengths else None, [], []), {
        "box": region.box,
        "confidence": "anchor-assisted-layout" if region.anchor_atoms else "manual-coordinates",
        "anchor_atoms": region.anchor_atoms,
        "selected": entry.expected,
        "match": None,
        "expected": entry.expected,
        "attempts": [],
        "abbreviations": item.abbreviate,
    }


def _canvas(parts, capture_data, recipe):
    size = np.array(capture_data.image.size)
    lengths = [r[2] for r in parts if r[2] is not None]
    median = float(np.median(lengths)) if lengths else min(size) / 5.0
    if not np.isfinite(median) or median < 2:
        raise ValueError("Insufficient resolution for a common bond scale")
    physical = median * 72 / capture_data.info["dpi"] if capture_data.width_pt else 0
    b = recipe.bond or (round(float(physical), 4) if 5 <= physical <= 42 else 14.4)
    scale = b / median
    unit = size * scale
    all_pts = np.vstack([r[1] for r in parts]) * scale
    margin = 3.6 * b
    offset = margin - np.minimum(all_pts.min(axis=0), 0)
    dims = offset + np.maximum(unit, all_pts.max(axis=0)) + margin

    def absolute(p):
        return (np.array(normal(p)) * unit + offset).round(5).tolist()

    poses = [
        Pose(
            points=(r[1] * scale + offset).round(5).tolist(),
            wedge_bonds=r[3],
            aromatic_doubles=r[4],
        )
        for r in parts
    ]
    canvas = Canvas(
        width=round(float(dims[0]), 4),
        height=round(float(dims[1]), 4),
        poses=poses,
        bond=b,
        stroke=recipe.stroke or round(b * 0.044, 4),
        bold_width=recipe.bold_width,
        hash_spacing=recipe.hash_spacing,
        font=recipe.font or round(b * (2 / 3), 3),
        margin=recipe.margin,
        spacing=recipe.spacing,
        font_name=recipe.font_name,
        captions=[t.model_copy(update={"at": absolute(t.at)}) for t in recipe.captions],
        lines=[
            s.model_copy(update={"start": absolute(s.start), "end": absolute(s.end)})
            for s in recipe.lines
        ],
    )
    return Figure(molecules=[r[0] for r in parts], style=recipe.style, canvas=canvas)


def _isolate(image, region, rect):
    """Omit explicitly annotated overlaps from OCR only. Never alter the audit image."""
    crop = image.crop(rect)
    for area in region.exclude:
        left, top, right, bottom = pixels(image.size, area)
        crop.paste("white", (left - rect[0], top - rect[1], right - rect[0], bottom - rect[1]))
    return crop


def _space_expansions(item, pose, canvas):
    """Keep every visible point fixed. Separate hidden atoms in optically inferred labels."""
    if not item.abbreviate:
        return []
    bond = canvas.bond
    entry = resolve(item)
    mol = entry.mol
    points = np.array(pose.points) / bond
    edges = _edges(mol)
    hetero = np.array([a.GetAtomicNum() != 6 for a in mol.GetAtoms()])
    rectangles = []
    for cap in canvas.captions:
        runs = caption_runs(cap)
        w = text_width(runs, cap.size, cap.bold)
        x, y = cap.at
        if not cap.left:
            x -= w / 2
        rectangles.append([x, y - cap.size, x + w, y + 0.24 * cap.size])
    hidden_atoms = sorted({i for g in entry.groups for i in g.members if i != g.anchor})
    if not hidden_atoms:
        return []
    if rectangles:
        boxes = np.array(rectangles) / bond
        lower, upper = boxes[:, :2], boxes[:, 2:]
    bounds = np.array([canvas.width, canvas.height]) / bond
    # A true hidden clash must outweigh a possible collision with a nearby
    # caption. Paper layouts may deliberately overlap visible ring vertices.
    hidden = np.asarray(hidden_atoms)
    nonbonded = np.ones((len(points), len(points)), bool)
    np.fill_diagonal(nonbonded, False)
    nonbonded[edges[:, 0], edges[:, 1]] = False
    nonbonded[edges[:, 1], edges[:, 0]] = False
    hidden_pairs = nonbonded[hidden]

    def crowding(coords):
        if (coords <= 0).any() or (coords >= bounds).any():
            return math.inf, math.inf
        _, q = _quality(coords, edges, hetero)
        distances = np.linalg.norm(coords[hidden_atoms, None, :] - coords[None, :, :], axis=2)
        close = float(np.maximum(0, 0.74 - distances[hidden_pairs]).sum())
        penalty = q["bond_proximity"] * 2 + q["crowding"] + 25 * close
        if rectangles:
            pts = coords[hidden_atoms, None, :]
            gap = np.linalg.norm(pts - np.clip(pts, lower, upper), axis=2)
            penalty += float(np.maximum(0, 0.5 - gap).sum()) * 0.55
        return q["crossings"], round(penalty, 4)

    score = crowding(points)
    if score == (0, 0):
        return []
    moved = set()
    for group in entry.groups:
        if score == (0, 0):
            break
        hidden = sorted(set(group.members) - {group.anchor})
        # The library contains achiral terminal fragments. Preserve stereo if extended.
        if not hidden or any(
            mol.GetAtomWithIdx(i).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
            for i in group.members
        ):
            continue
        if any(
            b.GetStereo() != Chem.BondStereo.STEREONONE
            for i in group.members
            for b in mol.GetAtomWithIdx(i).GetBonds()
        ):
            continue
        pivot = points[group.anchor]
        axis = pivot - points[group.neighbour]
        axis = axis / np.linalg.norm(axis)
        # Try the opposite branch of the single attachment and small changes in
        # direction. Keep linear groups straight and preserve internal lengths.
        linear = mol.GetAtomWithIdx(group.anchor).GetHybridization() == Chem.HybridizationType.SP
        offsets = (0,) if linear else (0, 12, -12, 18, -18, 24, -24, 34, -34, 45, -45, 56, -56)
        start = points[hidden] - pivot
        alternate = start @ (2 * np.outer(axis, axis) - np.eye(2))
        best = points
        candidate = score
        for offset in offsets:
            for d in (start, alternate):
                trial = points.copy()
                trial[hidden] = pivot + _rotate(d, math.radians(offset))
                value = crowding(trial)
                if value < candidate:
                    candidate, best = value, trial
            if candidate == (0, 0):
                break
        if candidate < score:
            changed = np.linalg.norm(best[hidden] - points[hidden], axis=1) > 1e-6
            moved.update(i for i, flag in zip(hidden, changed, strict=True) if flag)
            score, points = candidate, best
    for index in moved:
        pose.points[index] = (points[index] * bond).round(5).tolist()
    return sorted(moved)


def _trace(c, recipe):
    crops = {}
    for i, r in enumerate(recipe.molecules):
        if r.points is None:
            crops[i] = pixels(c.image.size, r.box)
    predictions = {}
    if crops:
        from .optics import recognize

        if sum((u - x) * (v - y) for x, y, u, v in crops.values()) > 72_000_000:
            raise ValueError("Use tighter regions or lower DPI for a combined maximum of 72 MP")
        guesses = recognize(
            [_isolate(c.image, recipe.molecules[i], rect) for i, rect in crops.items()]
        )
        predictions = dict(zip(crops, guesses, strict=True))
    records = []
    parts = []
    for i, r in enumerate(recipe.molecules):
        if r.points is not None:
            part, record = _manual(r, c.image.size)
        else:
            rect = crops[i]
            isolated = _isolate(c.image, r, rect)
            part, record = _choose(r, predictions[i], isolated, recipe)
            if r.exclude:
                record["excluded_from_ocr"] = r.exclude
            if part is not None:
                part[1][:] += np.array(rect[:2])
                part, vector_fit = refine(part, c)
                if vector_fit:
                    record["pdf_geometry"] = vector_fit
                if not recipe.font:
                    centers = {}
                    measured = letter_scale(
                        isolated,
                        part[0],
                        part[1] - np.array(rect[:2]),
                        part[2],
                        centers=centers if vector_fit else None,
                    )
                    if centers:
                        for atom, pos in centers.items():
                            part[1][atom] = pos + np.array(rect[:2])
                        record["measured_terminal_labels"] = sorted(centers)
                    if measured is not None:
                        record["label_size_in_bonds"] = measured
        if part is not None:
            for candidate in record.get("alternative_differences", []):
                for flag in candidate["differences"]:
                    if flag["atoms"]:
                        xy = part[1][flag["atoms"]].mean(axis=0) / np.array(c.image.size)
                        if ((xy >= 0) & (xy <= 1)).all():
                            flag["source_xy"] = xy.round(6).tolist()
        records.append(record)
        if part is not None:
            parts.append(part)
    if len(parts) != len(records):
        return None, records
    widths = [
        r["pdf_geometry"]["outline_width_in_bonds"]
        for r in records
        if "outline_width_in_bonds" in r.get("pdf_geometry", {})
    ]
    figure = _canvas(parts, c, recipe)
    for i, record in enumerate(records):
        if recipe.molecules[i].points is not None:
            continue
        changed = _space_expansions(figure.molecules[i], figure.canvas.poses[i], figure.canvas)
        if changed:
            record["repositioned_hidden_atoms"] = changed
    if widths and not recipe.stroke:
        figure.canvas.stroke = max(0.06, round(figure.canvas.bond * float(np.median(widths)), 4))
    letters = [r["label_size_in_bonds"] for r in records if "label_size_in_bonds" in r]
    if letters and not recipe.font:
        figure.canvas.font = max(1.0, round(figure.canvas.bond * float(np.median(letters)), 3))
    return figure, records


def _source(src, recipe, page, box, dpi, *, vectors):
    if page is None:
        page = recipe.source_page or 1
    if box is None:
        box = recipe.source_box or FULL
    if recipe.source_page and recipe.source_page != page:
        raise ValueError("Page differs from the reviewed blueprint")
    if recipe.source_box and list(box) != recipe.source_box:
        raise ValueError("Crop differs from the reviewed blueprint")
    c = capture(src, page, box, dpi, vectors=vectors)
    if recipe.source_sha256 and recipe.source_sha256 != c.info["sha256"]:
        raise ValueError("Source fingerprint does not match the blueprint")
    return c


def trace(src, out, recipe: Blueprint, *, page=None, box=None, dpi=480):
    from .trace_editor import editor

    fresh(out)
    c = _source(src, recipe, page, box, dpi, vectors=False)
    guide = editor(c, recipe)
    save(out, {"reference.png": png(c.image), "trace.html": guide})
    return {
        "ok": True,
        "status": "awaiting-coordinates",
        "path": str(out.resolve()),
        "editor": "trace.html",
        "editable_created": False,
    }


def replicate(
    src,
    out,
    recipe: Blueprint,
    *,
    page=None,
    box=None,
    dpi=480,
    engine="auto",
    resolution=1800,
    tolerance=3,
):
    fresh(out)
    if not 0 <= tolerance <= 12 or not 480 <= resolution <= 4800:
        raise ValueError("Use a 0–12 px tolerance and a 480–4800 px rendering")
    vector = recipe.method in ("vector", "landmarks", "auto")
    locator = None
    kind = "figure" if recipe.figure else "scheme"
    number = recipe.figure or recipe.scheme
    if number is not None:
        from .scheme import locate

        if box is not None:
            raise ValueError(f"Use a {kind} number or a crop, not both")
        locator = locate(src, number, page or recipe.source_page, dpi, kind=kind)
        page, box, dpi = locator["page"], locator["box"], locator["dpi"]
    c = _source(src, recipe, page, box, dpi, vectors=not vector)
    if locator:
        if locator["source_sha256"] != c.info["sha256"]:
            raise ValueError("Source changed after locating the scheme.")
        c.info.update({kind: number, "locator": locator["locator"]})
    return _replicate_captured(src, out, recipe, c, engine, resolution, tolerance)


def _replicate_captured(src, out, recipe, c, engine, resolution, tolerance, *, choice=0):
    vector = recipe.method in ("vector", "landmarks", "auto")
    variant = False
    if vector:
        from .scheme import raster_source
        from .vectors import vector_trace

        if recipe.method == "auto" and raster_source(src, c):
            from .resample import verify_raster

            c, figure, records, route = verify_raster(src, c, recipe, choice)
            variant = bool(route.get("variant_tables"))
        else:
            figure, records, route = vector_trace(src, c, recipe, choice=choice)
            variant = bool(route.get("variant_tables"))
    else:
        figure, records = _trace(c, recipe)
    # Full vector/text evidence is opt-in via scan. Do not duplicate it in the report.
    c.info.pop("pdf", None)
    evidence = {
        "source": c.info,
        "molecules": records,
        "review_required": True,
        "warning": "Matching several renders is not independent chemical evidence. Verify every label, stereocentre, bond and arrow against the source.",
    }
    if vector:
        evidence["vector_trace"] = route
        evidence["warning"] = (
            "Vector trace draft. Verify abbreviations, stereo, clipped bonds, text and reaction roles against the original. Geometry is not independent proof of identity."
        )
        if recipe.method == "auto":
            evidence["warning"] = (
                "Automatic reconstruction. Verify labels, connectivity, stereochemistry and omissions "
                "against the source. No independent chemical reference was supplied."
            )
        if recipe.method == "landmarks":
            evidence["warning"] = (
                "Assisted draft. All atom positions and labels were supplied. Bond estimates from pixels need review, including stereo, close marks and omitted bonds."
            )
    base = {
        "reference.png": png(c.image),
        "blueprint.json": json_bytes(recipe.model_dump(exclude_none=True)),
        "recognition.json": json_bytes(evidence),
    }

    def halt(failure=None):
        import re

        from .compare import unresolved

        if failure:
            evidence["readback_failure"] = failure
            pos = re.search(r"at structure (\d+)", failure)
            if pos and 0 < int(pos[1]) <= len(records):
                records[int(pos[1]) - 1]["issue"] = failure
            base["recognition.json"] = json_bytes(evidence)
        can_trace = any(row.identity() for row in recipe.molecules)
        if can_trace:
            from .trace_editor import editor

            base["trace.html"] = editor(c, recipe)
        base["review.html"] = unresolved(records, can_trace, failure)
        save(out, base)
        return {
            "ok": False,
            "status": "review-required",
            "path": str(out.resolve()),
            "editable_created": False,
            "files": list(base),
            "issues": [
                {"item": i, "issue": row["issue"]}
                for i, row in enumerate(records, 1)
                if "issue" in row
            ]
            or [{"issue": failure or "No structures could be recovered"}],
        }

    if not figure:
        return halt()
    matched = all(row["match"] is True for row in records)
    conflict = any(len(r.get("candidate_counts", {})) > 1 for r in records)
    state = "reference-matched" if matched and not conflict else "review-required"
    label = (
        "光学识别与给定结构一致。仍需目视核对原图。"
        if matched and not conflict
        else "各尺寸识别结果不同。已按给定结构选择候选，请逐键核对。"
        if conflict
        else "候选图稿。存在未经独立核对的识别结果或人工指定坐标。"
    )
    if vector:
        label = "PDF 矢量复刻候选。须复查缩写、立体键、重叠处、箭头及文字。结构回读只验证文件和候选图一致。"
        if recipe.method == "auto":
            label = "自动复刻候选。请对照原图核查缺失结构、键连、立体化学与标注。"
            if route.get("stereo_conflicts"):
                label += " 检出原图 R/S 标注和图示构型不一致。保留图中楔线，请复核。"
            if variant and route["variant_tables"][0].get("kind") == "positional_alkenes":
                label += " 虚线双键已分成环内和环外两页。未指定 a/b 对应关系，共用结构只计一次。"
            elif variant:
                label += f" 共用骨架按第 {choice + 1} 行展开，青色标明当前取代基。两张图中的共用产物请勿重复计数。"
            generic_count = sum("symbolic_smiles" in a for a in route.get("annotation_only", []))
            if generic_count:
                label += f" 另有 {generic_count} 个含 R 基的通式，只作图形保留。逐中心核对页可查看通式中的楔键。"
            if any(row.get("chair_projection") for row in records):
                label += " 部分构型按环的透视画法推断，未独立确证。"
        if recipe.method == "landmarks":
            label = "位图辅助稿。原子和标签来自标点，程序据笔画估计连接。请核对每根键、手性和文字。"
        state = "review-required"
    with temporary(prefix="mq-replica-") as td:
        folder = Path(td) / "bundle"
        try:
            result = draw(figure, folder, engine, resolution)
            check_folder(folder)
        except Mismatch as exc:
            if not vector:
                raise
            return halt(str(exc)[:500])
        with Image.open(folder / "figure.png") as rendered:
            metrics, art = compare_images(c.image, rendered, tolerance=tolerance)
        files = {p.name: p.read_bytes() for p in folder.iterdir()}
        extra = {
            **base,
            **art,
            "comparison.json": json_bytes(metrics),
            "review.html": html(metrics, label, records, stereo=recipe.method == "auto"),
        }
        import json

        from .pipeline import _digest

        report = json.loads(files["report.json"])
        report["replication"] = {
            "status": state,
            "visual_review_required": True,
            "stroke_f1": metrics["stroke_f1"],
            "expected_graphs_matched": matched,
            "sha256": {n: _digest(b) for n, b in extra.items()},
        }
        if recipe.method == "auto":
            from .stereosites import ledger
            from .stereoview import render

            evidence_map = ledger(records, route, c.info, metrics, report["engine"])
            extra["stereo.json"] = json_bytes(evidence_map)
            extra["stereo.html"] = render(evidence_map)
            report["replication"]["stereochemistry"] = evidence_map["counts"]
            report["replication"]["sha256"].update(
                {n: _digest(extra[n]) for n in ("stereo.json", "stereo.html")}
            )
            result["stereochemistry"] = evidence_map["counts"]
        report["warnings"].append(evidence["warning"])
        if vector and route.get("racemate_positions"):
            result["racemate_positions"] = route["racemate_positions"]
            report["warnings"].append(
                "A racemate label is associated with a single drawn hand. Verify the caption and do not infer enantiopurity."
            )
        if any(row.get("chair_projection") for row in records):
            report["warnings"].append(
                "Added provisional stereobonds from a perspective drawing. "
                "Check the convention and configurations against independent evidence."
            )
        if any(
            q.get("evidence") == "inside_angle"
            for r in records
            for q in r.get("stereo_audit", {}).get("sites", [])
        ):
            report["warnings"].append(
                "A wedge is inside the smaller angle of two bonds at an acyclic stereocentre. Check the assigned configuration independently (IUPAC ST-1.2.3)."
            )
        if any(
            q.get("split_paths")
            for r in records
            for q in r.get("stereo_audit", {}).get("sites", [])
        ):
            report["warnings"].append(
                "A split outline next to an alkyne was read as a provisional wedge. Inspect the independent site evidence and SI."
            )
        if vector and route.get("warnings"):
            report["warnings"].extend(route["warnings"])
        if vector and route.get("no_reaction_line_indices"):
            report["warnings"].append(
                "Crossed-out or barred arrow. Exclude it from productive steps. "
                "See no_reaction_line_indices in recognition.json."
            )
        if vector and route.get("curved_annotation_count"):
            report["warnings"].append(
                "Curved annotation arrows and graphical marks carry no assigned molecular identity "
                "or reaction roles. Disregard any native roles inferred on those marks."
            )
        if not matched and not vector:
            report["warnings"].append(
                "Optical identity not independently confirmed for every structure. Treat this drawing as a draft."
            )
        if any(r.get("anchor_atoms") for r in records):
            report["warnings"].append(
                "Some coordinates were fitted to marked anchor atoms. Check all projected atoms against the source."
            )
        if any(row.get("auto_abbreviated") for row in records):
            report["warnings"].append(
                "Check automatically selected terminal abbreviations against source glyphs."
            )
        if conflict:
            report["warnings"].append("Optical resamplings disagree. Check recognition.json.")
        if metrics["stroke_f1"] < 0.8:
            report["warnings"].append(
                "Large visual differences. Review differences.png before using this drawing."
            )
        alternate = None
        if variant and not choice:
            other = Path(td) / "variant-2"
            alt = _replicate_captured(
                src, other, recipe, c, report["engine"], resolution, tolerance, choice=1
            )
            if not alt.get("ok"):
                return halt("The other variant did not survive readback. Review both assignments.")
            check_folder(other)
            alternate = {p.name: p.read_bytes() for p in other.iterdir()}
            report["second_sheet"] = _digest(alternate["report.json"])
            report["warnings"].append(
                "Second structural assignment in variant-2. Check each sheet independently."
            )
        files["report.json"] = json_bytes(report)
        save(out, {**files, **extra})
        if alternate:
            save(out / "variant-2", alternate)
            check_folder(out)
            result["second_sheet"] = "variant-2"
            result["additional_structures"] = len(route["variant_tables"])
    return {
        **result,
        "path": str(out.resolve()),
        "status": state,
        "visual_review_required": True,
        "stroke_f1": metrics["stroke_f1"],
        "files": list(files)
        + list(extra)
        + (["variant-2/" + p for p in alternate] if alternate else []),
        "warnings": report["warnings"],
    }
