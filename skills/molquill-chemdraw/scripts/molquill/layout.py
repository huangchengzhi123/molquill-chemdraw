"""A common page model for the editable document and its portable preview."""

import math
from dataclasses import dataclass, field

import numpy as np

from .chemistry import Entry
from .schema import Figure
from .typeset import Run, formula_caption, formula_runs, text_width


@dataclass(frozen=True)
class Theme:
    bond: float
    width: float
    font: float
    ink: str
    accent: str
    quiet: str
    rule: str
    n: str
    o: str
    halo: str
    sulfur: str
    highlight: str

    def atom(self, z):
        return {
            7: self.n,
            8: self.o,
            9: self.halo,
            17: self.halo,
            35: self.halo,
            53: self.halo,
            15: self.sulfur,
            16: self.sulfur,
        }.get(z, self.ink)


THEMES = {
    "journal": Theme(14.4, 0.60, 9.6, *(["#000000"] * 9)),
    "studio": Theme(
        18,
        0.80,
        10.3,
        "#152C40",
        "#007665",
        "#47637A",
        "#AEC6CA",
        "#2053AD",
        "#C43827",
        "#007665",
        "#996209",
        "#B32061",
    ),
    "lecture": Theme(
        24,
        1.35,
        14,
        "#112439",
        "#1154A2",
        "#3F5772",
        "#95AEC2",
        "#244FD1",
        "#C3291A",
        "#03775F",
        "#9B5708",
        "#B60056",
    ),
}


@dataclass
class Text:
    x: float
    y: float
    runs: list[Run]
    size: float
    color: str
    bold: bool = False
    left: bool = False
    tag: str = ""

    @property
    def value(self):
        return "".join(r.value for r in self.runs)


@dataclass
class Shape:
    kind: str
    start: float
    end: float
    y: float
    color: str
    tag: str = ""
    end_y: float | None = None
    head_length: float | None = None
    head_halfwidth: float | None = None
    line_width: float | None = None
    corner_radius: float | None = None
    sweep: float | None = None
    dashed: bool = False

    def circle(self):
        if not self.sweep or self.end_y is None:
            raise ValueError("Missing angle or endpoint for the circular arc")
        x, y = self.start, self.y
        u, v = self.end, self.end_y
        cot = 0.5 / math.tan(math.radians(self.sweep / 2))
        cx = (x + u) / 2 + (v - y) * cot
        cy = (y + v) / 2 - (u - x) * cot
        return cx, cy, math.hypot(u - cx, v - cy)


@dataclass
class Structure:
    entry: Entry
    x: float
    y: float
    tag: str


@dataclass
class Page:
    theme: Theme
    width: float = 0
    height: float = 0
    labels: list[Text] = field(default_factory=list)
    shapes: list[Shape] = field(default_factory=list)
    graphs: list[Structure] = field(default_factory=list)
    steps: list[dict] = field(default_factory=list)
    spacing: float = 18
    margin: float = 0.087
    font_name: str = "Arial"
    bold_width: float | None = None
    hash_spacing: float | None = None

    def text(self, x, y, runs, size, color, bold=False, left=False, tag=""):
        if runs:
            if isinstance(runs, str):
                runs = [Run(runs)]
            self.labels.append(Text(x, y, runs, size, color, bold, left, tag))

    def rule(self, x1, x2, y):
        self.shapes.append(Shape("rule", x1, x2, y, self.theme.rule))


@dataclass
class Cell:
    entry: Entry
    width: float
    height: float
    labels: list[tuple]
    body: list[Run]
    offset: tuple[float, float]

    def draw(self, page, x, y, caption_y, tag):
        t = page.theme
        if self.body:
            page.text(x, y + t.font * 0.46, self.body, t.font * 1.35, t.ink, tag=tag)
        else:
            page.graphs.append(Structure(self.entry, x + self.offset[0], y + self.offset[1], tag))
        yy = caption_y
        for runs, size, color, bold in self.labels:
            yy += 1.17 * size
            page.text(x, yy, runs, size, color, bold)
            yy += 0.25 * size

    def caption_h(self):
        return sum(1.42 * s for _, s, _, _ in self.labels)


def _cell(entry, spec, t):
    b = t.bond
    item = entry.item
    labels = []
    if item.label:
        labels.append(([Run(item.label)], t.font, t.accent, True))
    if item.note:
        labels.append(([Run(item.note)], t.font * 0.88, t.quiet, False))
    if spec.show_formula and entry.mol is not None:
        labels.append((formula_caption(entry.formula), t.font * 0.88, t.quiet, False))
    offset = (0.0, 0.0)
    body = []
    if entry.mol is None:
        body = formula_runs(entry.formula)
        width = text_width(body, t.font * 1.35) + 0.55 * b
        height = 1.6 * b
    else:
        coords = entry.mol.GetConformer().GetPositions()[:, :2] * [b / 1.5, -b / 1.5]
        lo, hi = coords.min(axis=0), coords.max(axis=0)
        lo -= 0.16 * b
        hi += 0.16 * b
        for group in entry.groups:
            x, _ = coords[group.anchor]
            halo = text_width([Run(group.label)], t.font) + b * 0.15
            lo[0] = min(lo[0], x - halo)
            hi[0] = max(hi[0], x + halo)
        for i, atom in enumerate(entry.mol.GetAtoms()):
            if (
                atom.GetAtomicNum() == 6
                and atom.GetDegree()
                and not (atom.GetIsotope() or atom.GetFormalCharge())
            ):
                continue
            room = 0.47 if atom.GetAtomicNum() in (7, 8, 9) else 0.76
            room += (
                0.64 * bool(atom.GetTotalNumHs())
                + 0.35 * bool(atom.GetFormalCharge())
                + 0.55 * bool(atom.GetIsotope())
            )
            if atom.GetDegree() == 0:
                room += 0.45
            extra = np.array([room, 0.69]) * b
            lo = np.minimum(lo, coords[i] - extra)
            hi = np.maximum(hi, coords[i] + extra)
        if spec.align and not spec.steps:
            width, height = 2 * np.maximum(abs(lo), abs(hi))
        else:
            width, height = hi - lo
            offset = tuple(-(hi + lo) / 2)
    width = max(width, *(text_width(r, s, bold) + 0.3 * b for r, s, _, bold in labels), 1.55 * b)
    return Cell(entry, width, max(height, 1.36 * b), labels, body, offset)


def _grid(page, cells, spec, inner, y, left):
    b = page.theme.bond
    cols = min(len(cells), spec.columns or min(4, math.ceil(math.sqrt(len(cells) * 1.25))))
    if len(cells) == 4 and not spec.columns:
        cols = 2
    width = max(c.width for c in cells)
    gap = b * 1.15
    natural = cols * width + (cols - 1) * gap
    inner = max(inner, natural)
    start = left + (inner - natural) / 2
    common = max(c.height for c in cells)
    for idx in range(0, len(cells), cols):
        group = cells[idx : idx + cols]
        height = common if spec.align else max(c.height for c in group)
        if idx:
            y += b * 0.77
            if spec.style != "journal":
                page.rule(left, left + inner, y)
            y += b * 0.80
        cap = y + height + b * 0.23
        for j, cell in enumerate(group):
            cx = start + (cols - len(group)) * (width + gap) / 2 + width / 2 + j * (width + gap)
            cell.draw(page, cx, y + height / 2, cap, f"mol-{idx + j}")
        y += height
        caption = max(c.caption_h() for c in group)
        if caption:
            y += caption + b * 0.23
    return inner, y


def _scheme(page, cells, spec, inner, y, left):
    t = page.theme
    b = t.bond
    plus_space = 1.55 * b
    gap = 0.81 * b
    rows = []
    start = 0
    for step in spec.steps:
        halves = []
        for side in [step.reactants, step.products]:
            group = cells[start : start + len(side)]
            start += len(side)
            halves.append((group, sum(c.width for c in group) + (len(group) - 1) * plus_space))
        arrow = max(
            [b * 4.2]
            + [text_width([Run(x)], t.font * 0.93) + 0.85 * b for x in (step.above, step.below)]
        )
        block = halves[0][0] + halves[1][0]
        height = max(3.1 * b if step.above or step.below else 1.4 * b, max(c.height for c in block))
        rows.append((step, *halves, arrow, height, max(c.caption_h() for c in block)))
    # Align the arrow axes across rows without rescaling individual species.
    lw = max(r[1][1] for r in rows)
    rw = max(r[2][1] for r in rows)
    aw = max(r[3] for r in rows)
    width = lw + rw + aw + 2 * gap
    inner = max(width, inner)
    x1 = left + (inner - width) / 2 + lw + gap
    x2 = x1 + aw
    for i, (step, ls, rs, _, height, caption) in enumerate(rows):
        if i:
            y += 0.72 * b
            if spec.style != "journal":
                page.rule(left, left + inner, y)
            y += 0.72 * b
        cy = y + height / 2
        cap = y + height + 0.20 * b
        prefix = f"step-{i}-"
        role = {}
        for side, group, x in [
            ("Reactants", ls[0], x1 - gap - ls[1]),
            ("Products", rs[0], x2 + gap),
        ]:
            role[side] = []
            for j, cell in enumerate(group):
                if j:
                    page.text(x + plus_space / 2, cy + 0.23 * b, "+", 0.78 * b, t.ink)
                    x += plus_space
                tag = prefix + side + str(j)
                cell.draw(page, x + cell.width / 2, cy, cap, tag)
                if not cell.body:
                    role[side].append(tag)
                x += cell.width
        page.shapes.append(Shape(step.arrow, x1, x2, cy, t.ink, prefix + "arrow"))
        role["Arrows"] = [prefix + "arrow"]
        for text, level, dy in [(step.above, "Above", -0.46), (step.below, "Below", 0.84)]:
            if text:
                tag = prefix + level
                page.text((x1 + x2) / 2, cy + dy * b, text, 0.93 * t.font, t.ink, tag=tag)
                role["Objects" + level + "Arrow"] = [tag]
        if all(not c.body for c in ls[0] + rs[0]):
            page.steps.append(role)
        y += height + (caption + 0.2 * b if caption else 0)
    return inner, y


def layout(spec: Figure, entries: list[Entry]) -> Page:
    t = THEMES[spec.style]
    page = Page(t)
    cells = [_cell(e, spec, t) for e in entries]
    b = t.bond
    margin = b * 1.12
    y = margin
    inner = 0
    for caption, sz, col, bold in [
        (spec.title, t.font * 1.52, t.ink, True),
        (spec.subtitle, t.font * 0.94, t.quiet, False),
    ]:
        if caption:
            inner = max(inner, text_width([Run(caption)], sz, bold))
            y += sz * 0.95
            page.text(margin, y, caption, sz, col, bold, left=True)
            y += sz * 0.42
    header = y + 0.22 * b
    if inner:
        y += 1.10 * b
    render = _scheme if spec.steps else _grid
    inner, y = render(page, cells, spec, inner, y, margin)
    if spec.title or spec.subtitle:
        page.rule(margin, margin + inner, header)
    page.width = math.ceil(2 * margin + inner)
    page.height = math.ceil(margin + y)
    if max(page.width, page.height) > 2400:
        raise ValueError("Page too large. Use shorter labels, fewer columns or separate figures.")
    return page
