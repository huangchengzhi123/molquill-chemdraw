"""A figure contains data only. It cannot request files, shell commands or network access."""

from typing import Annotated, Literal, Self

from pydantic import BaseModel, ConfigDict, Field, StringConstraints, model_validator

OneLine = Annotated[str, StringConstraints(strip_whitespace=True, max_length=120)]
Input = Annotated[str, StringConstraints(strip_whitespace=True, min_length=1, max_length=4096)]
Style = Literal["journal", "studio", "lecture"]
Backend = Literal["auto", "portable", "native"]


class Spec(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True, allow_inf_nan=False)

    @model_validator(mode="after")
    def safe_text(self) -> Self:
        for key, value in vars(self).items():
            if (
                isinstance(value, str)
                and not value.isprintable()
                and key not in ("molblock", "xyz")
            ):
                raise ValueError(f"{key} must be a single printable line")
        return self


class Item(Spec):
    """Choose exactly one source. A formula is typeset text, never inferred connectivity."""

    smiles: Input | None = None
    inchi: Input | None = None
    name: OneLine | None = Field(None, description="Exact alias in the offline catalogue")
    sequence: Input | None = Field(None, description="Uppercase one-letter standard L-peptide")
    cyclic: bool = Field(False, description="Head-to-tail amide, for sequence only")
    molblock: str | None = Field(None, max_length=120_000)
    formula: OneLine | None = Field(None, description="Typeset only, e.g. CuSO4·5H2O or SO4^2-")
    label: OneLine = ""
    note: OneLine = ""
    highlight: Input | None = Field(None, description="Colour matches of this SMILES substructure")
    rotate: float = Field(0, ge=-360, le=360)
    keep_2d: bool = Field(False, description="Reuse input 2D orientation from a molblock")
    keep_hydrogens: bool = Field(False, description="Retain explicit [H] atoms in a SMILES drawing")
    abbreviation_sites: dict[OneLine, list[Annotated[int, Field(ge=0, le=239)]]] = Field(
        default_factory=dict, max_length=16
    )
    numbered_ethers: dict[OneLine, Annotated[int, Field(ge=1, le=9)]] = Field(
        default_factory=dict,
        max_length=9,
        description="Display a verified oxygen-linked group as OR with a numbered legend",
    )
    left_abbreviations: list[Annotated[int, Field(ge=0, le=239)]] = Field(
        default_factory=list,
        max_length=120,
        description="Group anchors with the attachment at the right of the printed abbreviation, such as AcO or PMBO",
    )
    abbreviate: list[OneLine] = Field(
        default_factory=list,
        max_length=16,
        description="Exact terminal group labels, e.g. OAc and COOH",
    )

    @model_validator(mode="after")
    def single_source(self) -> Self:
        sources = [self.smiles, self.inchi, self.name, self.sequence, self.molblock, self.formula]
        if sum(v is not None for v in sources) != 1 or not any(sources):
            raise ValueError("Supply one of smiles, inchi, name, sequence, molblock or formula")
        if self.cyclic and not self.sequence:
            raise ValueError("cyclic only applies to a peptide sequence")
        if self.keep_2d and not self.molblock:
            raise ValueError("keep_2d requires a 2D molblock")
        if self.keep_hydrogens and not self.smiles:
            raise ValueError("keep_hydrogens requires SMILES")
        if set(self.abbreviation_sites) - set(self.abbreviate):
            raise ValueError("Specify abbreviate before choosing abbreviation sites")
        if self.numbered_ethers:
            from .abbreviations import LEFT_FORMS

            if any(
                k not in self.abbreviate
                or not k.startswith("O")
                or not LEFT_FORMS.get(k, "").endswith("O")
                for k in self.numbered_ethers
            ) or len(set(self.numbered_ethers.values())) != len(self.numbered_ethers):
                raise ValueError(
                    "Use distinct R numbers with exact, reversible O-linked abbreviations"
                )
        if self.left_abbreviations and not self.abbreviate:
            raise ValueError("A left-facing label needs an abbreviation")
        if self.formula and (self.highlight or self.rotate or self.abbreviate):
            raise ValueError("A text formula has no graph to highlight or rotate")
        return self


Items = Annotated[list[Item], Field(min_length=1, max_length=48)]

Point = Annotated[list[float], Field(min_length=2, max_length=2)]
AtomPair = Annotated[list[Annotated[int, Field(ge=0, le=239)]], Field(min_length=2, max_length=2)]
HexColor = Annotated[str, StringConstraints(pattern=r"^#[0-9A-Fa-f]{6}$")]


class AtomInk(Spec):
    atom: int = Field(ge=0, le=239)
    color: HexColor
    hydrogen_side: Literal["left", "right"] | None = Field(
        None, description="ChemDraw text placement for neutral, terminal OH or SH only."
    )


class BondInk(Spec):
    atoms: AtomPair
    color: HexColor | None = None
    bold: bool = False
    wavy: bool = Field(
        False,
        description="Mark a bond beside an unassigned tetrahedral centre or an unspecified C=N geometry.",
    )
    allene_projection: Literal["wedge", "hash"] | None = Field(
        default=None,
        description="Visual only, from an allene terminal carbon to a substituent. Does not assert absolute axial chirality.",
    )
    equivalent_projection: Literal["wedge", "hash"] | None = Field(
        default=None,
        description="Paired display marks on equivalent ligands. No tetrahedral assignment.",
    )

    @property
    def projection(self):
        return self.allene_projection or self.equivalent_projection

    double_position: Literal["left", "right", "center"] | None = None


class Pose(Spec):
    """One x,y pair per RDKit atom in input order, in points from the upper left."""

    points: list[Point] = Field(min_length=1, max_length=240)
    wedge_bonds: list[AtomPair] = Field(default_factory=list, max_length=160)
    aromatic_doubles: list[AtomPair] = Field(default_factory=list, max_length=200)
    atom_ink: list[AtomInk] = Field(default_factory=list, max_length=240)
    bond_ink: list[BondInk] = Field(default_factory=list, max_length=320)
    allene_dots: list[Annotated[int, Field(ge=0, le=239)]] = Field(
        default_factory=list,
        max_length=24,
        description="Optional printed centre dots on C=C=C. Graphical indicators only.",
    )


class Caption(Spec):
    at: Point
    text: Annotated[str, StringConstraints(min_length=1, max_length=200)]
    size: float = Field(default=10, ge=1, le=140)
    bold: bool = False
    left: bool = False
    color: HexColor = "#000000"
    formula: bool = False
    markup: bool = False

    @model_validator(mode="after")
    def text_mode(self):
        if self.markup and self.formula:
            raise ValueError("Use either formula or inline script markup for one caption")
        if self.markup:
            from .typeset import inline_runs

            inline_runs(self.text)
        return self


class Vector(Spec):
    start: Point
    end: Point
    kind: Literal[
        "rule",
        "frame",
        "disc",
        "arc",
        "correlation",
        "curved_arrow",
        "forward",
        "equilibrium",
        "resonance",
    ] = "forward"
    sweep: float | None = Field(
        default=None,
        ge=-300,
        le=300,
        description="Signed degrees. A positive sweep from left to right bows down.",
    )
    dashed: bool = Field(default=False, description="Use a dashed frame.")
    corner_radius: float | None = Field(default=None, ge=0.0, le=200)
    color: HexColor = "#000000"
    head_length: float | None = Field(default=None, ge=0.25, le=50)
    head_halfwidth: float | None = Field(default=None, ge=0.1, le=25)
    line_width: float | None = Field(default=None, ge=0.05, le=9)
    reactants: list[int] = Field(default_factory=list, max_length=48)
    products: list[int] = Field(default_factory=list, max_length=48)

    @model_validator(mode="after")
    def references(self) -> Self:
        if self.kind in ("arc", "correlation", "curved_arrow"):
            if self.sweep is None or abs(self.sweep) < 8:
                raise ValueError("Supply a signed angle of at least 8 degrees for an arc.")
        elif self.sweep is not None:
            raise ValueError("Only a curved annotation can have a sweep.")
        if bool(self.reactants) != bool(self.products) or (
            self.kind in ("rule", "frame", "disc", "arc", "correlation", "curved_arrow")
            and self.reactants
        ):
            raise ValueError("Specify both molecular sides of a reaction arrow, or neither")
        if self.kind == "frame" and any(a >= b for a, b in zip(self.start, self.end, strict=True)):
            raise ValueError("Supply the upper left and lower right corners of a frame")
        if self.kind == "disc" and (self.end[0] <= self.start[0] or self.end[1] != self.start[1]):
            raise ValueError("A highlight disc needs a centre and a point to its right.")
        if self.dashed and self.kind != "frame":
            raise ValueError("Only frames support dashed outlines")
        if self.kind != "frame" and self.corner_radius is not None:
            raise ValueError("corner_radius requires a frame")
        if self.start == self.end:
            raise ValueError("A line must have nonzero length")
        return self


class Canvas(Spec):
    """Editable, source-positioned plate with a common physical style."""

    width: float = Field(gt=0, le=2400)
    height: float = Field(gt=0, le=2400)
    bond: float = Field(default=14.4, ge=3, le=120)
    stroke: float = Field(default=0.6, ge=0.06, le=9)
    bold_width: float | None = Field(default=None, ge=0.08, le=20)
    hash_spacing: float | None = Field(default=None, ge=0.08, le=25)
    font: float = Field(default=9.6, ge=1, le=120)
    spacing: float = Field(default=18, ge=5, le=36)
    margin: float = Field(default=0.087, ge=0.01, le=0.3)
    font_name: Literal["Arial", "Helvetica", "Times New Roman", "Calibri", "Verdana"] = "Arial"
    ring_legend: OneLine | None = Field(
        None, description="Exact positional benzyl group identified by the drawn ring legend"
    )
    poses: list[Pose] = Field(min_length=1, max_length=48)
    captions: list[Caption] = Field(default_factory=list, max_length=200)
    lines: list[Vector] = Field(default_factory=list, max_length=320)


class Step(Spec):
    reactants: Annotated[list[Item], Field(min_length=1, max_length=8)]
    products: Annotated[list[Item], Field(min_length=1, max_length=8)]
    above: OneLine = ""
    below: OneLine = ""
    arrow: Literal["forward", "equilibrium", "resonance"] = "forward"
    complete: bool = Field(
        False, description="Fail on atom or charge imbalance. No implicit reagents."
    )


class Figure(Spec):
    """Use molecules for a single drawing or a grid. Use steps for one or more scheme rows."""

    title: OneLine = ""
    subtitle: OneLine = ""
    style: Style = "studio"
    molecules: Items | None = None
    steps: list[Step] | None = Field(None, min_length=1, max_length=10)
    columns: int | None = Field(None, ge=1, le=8)
    align: Input | None = Field(
        None, description="Shared SMILES scaffold for a grid or matching species in a scheme"
    )
    highlight_changes: bool = Field(
        False, description="Colour atoms and bonds outside the aligned scaffold"
    )
    show_formula: bool = False
    canvas: Canvas | None = None

    def items(self) -> list[Item]:
        return self.molecules or [
            i for step in self.steps or [] for i in step.reactants + step.products
        ]

    @model_validator(mode="after")
    def layout(self) -> Self:
        if bool(self.molecules) == bool(self.steps):
            raise ValueError("Choose either molecules or steps")
        if self.steps and self.columns:
            raise ValueError("columns is a grid option")
        if self.canvas:
            if not self.molecules or len(self.molecules) != len(self.canvas.poses):
                raise ValueError("A canvas requires one pose per molecule")
            if (
                self.title
                or self.subtitle
                or self.align
                or self.columns
                or self.show_formula
                or any(
                    i.formula or i.rotate or i.keep_2d or i.label or i.note for i in self.molecules
                )
            ):
                raise ValueError("Canvas positions and captions replace grid layout options")
        if self.highlight_changes and not self.align:
            raise ValueError("highlight_changes requires align")
        if len(self.items()) > 48:
            raise ValueError("Split the job into figures of 48 items or fewer")
        if self.align and any(i.keep_2d or i.rotate or i.formula for i in self.items()):
            raise ValueError("align needs molecular graphs with free orientation")
        if self.style == "journal" and (
            self.highlight_changes or any(i.highlight for i in self.items())
        ):
            raise ValueError("Choose studio or lecture for coloured highlights")
        return self
