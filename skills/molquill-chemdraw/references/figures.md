# Figure recipes

The JSON object is the same for `draw --input`, `plan --input` and the MCP `spec` argument. Use UTF-8. Run `schema` for machine-readable fields. Unknown keys fail early.

## One structure, labels and styles

Choose one item source. Use `smiles` for plain isomeric SMILES, `inchi` for InChI, `name` for an exact offline English or Chinese alias or `cid:2244`, `sequence` for an L-peptide, `molblock` for inline MOL text, or `formula` for typesetting. A label is optional and independent of the identity. Use `note` for another short line, not as a verified property.

```json
{
  "style": "studio",
  "show_formula": true,
  "molecules": [{"name": "阿司匹林", "label": "Aspirin", "highlight": "CC(=O)O"}]
}
```

| Style | Intended use | Nominal bond | Stroke | Atom font |
| --- | --- | ---: | ---: | ---: |
| journal | Monochrome manuscript | 14.4 pt | 0.60 pt | 9.6 pt |
| studio | Colour comparison | 18 pt | 0.80 pt | 10.3 pt |
| lecture | Projector | 24 pt | 1.35 pt | 14 pt |

These are house styles. Check current journal requirements separately. Highlighting recolours all matching bonds and visible atoms using a SMILES substructure. It requires studio or lecture. Use `rotate` in degrees to adjust an orientation. Keep labels short and single-line.

## Matched series

```json
{
  "title": "Aromatic amino acids",
  "align": "N[C@@H](Cc1ccccc1)C(=O)O",
  "columns": 3, "show_formula": true, "highlight_changes": true,
  "molecules": [
    {"name": "L-phenylalanine", "label": "Phe"},
    {"name": "L-tyrosine", "label": "Tyr"},
    {"name": "levodopa", "label": "L-DOPA"}
  ]
}
```

Choose the largest chemically meaningful shared scaffold, with explicit stereo where it matters. Symmetric rings can admit several valid orientations. Inspect substituent positions. Alignment locks the common atom coordinates, so individual rotations and retained coordinates cannot be combined with it. For a batch, provide UTF-8 CSV/TSV with item fields as headers, one item per row. Quote SMILES that contain commas. Use true/false for Boolean values.

With `align`, use `highlight_changes: true` to colour substituents and their links to the chosen scaffold. This compares each drawing with the specified scaffold. It does not infer a reaction centre. For a grid, every structure must contain the scaffold. For `steps`, at least two participants must match. Small co-reactants can keep independent orientations. Use a connected scaffold and one connected molecule per matched item.

## Reaction rows

```json
{
  "style": "journal",
  "steps": [{
    "reactants": [{"smiles": "CC(=O)O"}, {"smiles": "CCO"}],
    "products": [{"smiles": "CCOC(C)=O"}, {"smiles": "O"}],
    "above": "H⁺", "below": "Δ", "arrow": "equilibrium", "complete": true
  }]
}
```

Add more steps to stack rows with aligned arrows. Choose `forward`, `equilibrium` or `resonance`. Conditions are editable text, not inputs to the atom inventory. The inventory counts implicit H, charge, isotopes and repeated structures. Include repeated molecules explicitly for stoichiometric coefficients. `complete: true` rejects imbalance or text-only participants. Omitting it permits explanatory partial schemes and reports the difference.

The CLI shorthand `--reaction 'A.B>>C.D'` interprets dots as separate species. Keep salts in one JSON item, for example `{"smiles":"[Na+].CC(=O)[O-]"}`. Atom mapping, dative bonds, radical mechanisms, polymer brackets and Markush claims are outside the supported graph model.

## Peptides and text formulas

```json
{"molecules":[{"sequence":"GFPAGL","cyclic":true,"label":"cyclo(GFPAGL)"}],"show_formula":true}
```

Use uppercase standard one-letter amino acids. The sequence builder models a neutral free-terminal chain or head-to-tail amide. Do not uppercase a D-residue shorthand. Use an explicit isomeric structure for D-residues, caps, disulfides, nonstandard residues, side-chain closures or specific ionization. A 2D ring is a connectivity diagram, not a predicted conformation.

```json
{"molecules":[{"formula":"CuSO4·5H2O"},{"formula":"[Fe(CN)6]^3-"},{"formula":"^13CH4"},{"formula":"NH4+"}]}
```

Use a caret for isotope prefixes and multi-charges, for example `Fe^3+`. A formula is formatted text only. Use `[Fe+3]` as SMILES for a disconnected iron ion with explicit charge.

## File import and limits

For exact terminal groups use `draw --name aspirin --abbreviate COOH --abbreviate OAc --style journal --out compact`. In JSON set `abbreviate` inside the item. Each collapsed group retains an internal CDXML fragment and external connection. Only true terminal subgraphs are eligible. Inspect how a label faces the parent. Supported spellings include `COOH`, `CO2H`, `CO2Me`, `CO2Et`, `COOMe`, `COOEt`, `OAc`, `Ac`, `Me`, `Et`, `OMe`, `OEt`, `Ph`, `Bn`, `OBn`, `Boc`, `NHBoc`, `CF3`, `NO2`, `NHAc`, `CHO`, `CN`, `CONH2`, `SO2Me`, `iPr` and `tBu`. Use the [reference workflow](paper.md) for a source with a specific orientation, ring pattern or arrow direction.

`--input` accepts JSON, CSV, TSV, MOL, SDF, CDXML and CDX when the RDKit build has a CDX reader. To use reviewed MOL coordinates, set `keep_2d: true` on an inline `molblock` item. Other inputs receive a fresh layout. For a chiral V2000 MOL with an unset absolute flag, ask for confirmation as isomeric SMILES or reviewed absolute MOL. Never set the flag just to pass the check. Importing an existing drawing cannot reproduce its page design. Never replace the source drawing.

The current limits are 48 items, 240 atoms per item, 1,400 atoms per sheet, 10 steps, 8 species per side and at most 32 standard residues subject to the atom limit. Split larger jobs into new directories. Files with enhanced stereo, aliases, query groups, complex coordination or unsupported bond types need expert review before simplification.
