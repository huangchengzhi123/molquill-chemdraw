"""Caption metrics and explicit formula typography, shared by SVG and CDXML."""

import re
import unicodedata
from dataclasses import dataclass

from rdkit import Chem

ELEMENTS = {Chem.GetPeriodicTable().GetElementSymbol(i) for i in range(1, 119)} | {"D", "T"}


@dataclass(frozen=True)
class Run:
    value: str
    script: int = 0  # -1 subscript / +1 superscript
    bold: bool = False
    italic: bool = False


def inline_runs(value: str) -> list[Run]:
    """Opt-in typographic runs for arbitrary labels, with no chemistry inference."""
    result = []
    cursor = 0
    for match in re.finditer(r"([_^*~])\{([^{}]+)\}", value):
        literal = value[cursor : match.start()]
        if "{" in literal or "}" in literal:
            raise ValueError("Use non-nested _{...} and ^{...} groups")
        if literal:
            result.append(Run(literal))
        result.append(
            Run(
                match[2],
                {"_": -1, "^": 1}.get(match[1], 0),
                bold=match[1] == "*",
                italic=match[1] == "~",
            )
        )
        cursor = match.end()
    rest = value[cursor:]
    if "{" in rest or "}" in rest:
        raise ValueError("Use non-empty _{...} and ^{...} groups")
    if rest:
        result.append(Run(rest))
    return result


def caption_runs(label):
    if label.markup:
        return inline_runs(label.text)
    if label.formula:
        return formula_runs(label.text)
    return [Run(label.text)]


def formula_runs(value: str) -> list[Run]:
    """H2O, [Fe(CN)6]^3-, CuSO4·5H2O, ^13CH4. Text only, no valence inference."""
    value = value.replace(".", "·").replace("−", "-")
    if re.fullmatch(r"[A-Z][a-z]?\d+[+-]", value) or re.search(r"\]\d+[+-]$", value):
        raise ValueError("Ambiguous charge. Use Fe^3+ for charge or O2^- for a counted atom.")
    if re.search(r"\^0", value):
        raise ValueError("Use a positive isotope or charge magnitude")
    runs = []
    stack = []
    new = True
    can_count = False
    saw_atom = False
    pos = 0
    while pos < len(value):
        m = re.match(r"\^\d*[+-]$|[+-]$|\^\d+|[A-Z][a-z]?|[1-9]\d*|[()\[\]·]", value[pos:])
        if not m:
            raise ValueError("Invalid formula notation. Try CuSO4·5H2O, ^13CH4 or SO4^2-.")
        token = m[0]
        pos += len(token)
        if token[-1] in "+-":
            if not can_count and not (runs and runs[-1].script == -1):
                raise ValueError("Charge must follow a formula")
            runs.append(Run(token.lstrip("^").replace("-", "−"), 1))
        elif token.startswith("^"):
            if pos == len(value) or not value[pos].isupper():
                raise ValueError("Isotope must precede an element")
            runs.append(Run(token[1:], 1))
            new = can_count = False
        elif token.isdigit():
            if not can_count and not new:
                raise ValueError("Unexpected number in formula")
            runs.append(Run(token, 0 if new else -1))
            new = can_count = False
        elif token in "([":
            stack.append(token)
            new = can_count = False
            runs.append(Run(token))
        elif token in ")]":
            if not stack or stack.pop() != {")": "(", "]": "["}[token] or runs[-1].value in "([":
                raise ValueError("Unbalanced or empty formula group")
            runs.append(Run(token))
            can_count = True
        elif token == "·":
            if stack or new or not saw_atom or pos == len(value):
                raise ValueError("Misplaced hydrate separator")
            new = True
            can_count = saw_atom = False
            runs.append(Run("·"))
        else:
            if token not in ELEMENTS:
                raise ValueError(f"Unknown element symbol {token}")
            runs.append(Run(token))
            can_count = saw_atom = True
            new = False
    if stack or not saw_atom:
        raise ValueError("Incomplete formula or unbalanced brackets")
    merged = []
    for run in runs:
        if merged and merged[-1].script == run.script:
            run = Run(merged.pop().value + run.value, run.script)
        merged.append(run)
    return merged


def formula_caption(formula: str) -> list[Run]:
    # RDKit prints multi-charges as e.g. O4S-2.
    formula = re.sub(r"([+-])(\d+)$", r"^\2\1", formula)
    formula = re.sub(r"\[(\d+)([A-Z][a-z]?)\]", r"^\1\2", formula)
    formula = re.sub(r"(?<=\d)([+-])$", r"^\1", formula) if "^" not in formula else formula
    return formula_runs(formula)


def text_width(runs: list[Run], size: float, bold=False) -> float:
    def measure(ch):
        if unicodedata.east_asian_width(ch) in ("W", "F"):
            return 1.05
        if ch in "ilI1 .'’,:!|()[]":
            return 0.37
        if ch in "mMW@%&":
            return 0.95
        if ch.isupper():
            return 0.75
        return 0.59

    return (
        sum(sum(map(measure, r.value)) * (0.76 if r.script else 1) for r in runs)
        * size
        * (1.06 if bold else 1)
    )
