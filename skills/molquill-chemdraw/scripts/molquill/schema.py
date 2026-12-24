"""A figure contains data only. It cannot request files, shell commands or network access."""

from typing import Annotated, Literal, Self

from pydantic import BaseModel, ConfigDict, Field, StringConstraints, model_validator

OneLine = Annotated[str, StringConstraints(strip_whitespace=True, max_length=120)]
Input = Annotated[str, StringConstraints(strip_whitespace=True, min_length=1, max_length=4096)]
Style = Literal["journal", "studio", "lecture"]
Backend = Literal["auto", "portable", "native"]


class Spec(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)

    @model_validator(mode="after")
    def safe_text(self) -> Self:
        for key, value in vars(self).items():
            if isinstance(value, str) and not value.isprintable() and key != "molblock":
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

    @model_validator(mode="after")
    def single_source(self) -> Self:
        sources = [self.smiles, self.inchi, self.name, self.sequence, self.molblock, self.formula]
        if sum(v is not None for v in sources) != 1 or not any(sources):
            raise ValueError("Supply one of smiles, inchi, name, sequence, molblock or formula")
        if self.cyclic and not self.sequence:
            raise ValueError("cyclic only applies to a peptide sequence")
        if self.keep_2d and not self.molblock:
            raise ValueError("keep_2d requires a 2D molblock")
        if self.formula and (self.highlight or self.rotate):
            raise ValueError("A text formula has no graph to highlight or rotate")
        return self


Items = Annotated[list[Item], Field(min_length=1, max_length=48)]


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
