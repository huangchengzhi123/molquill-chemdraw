![MolQuill · Editable chemistry for AI assistants](gallery/cover.svg)

# MolQuill for ChemDraw

[简体中文](README.zh-CN.md) · [Interactive tour](https://huangchengzhi123.github.io/molquill-chemdraw/?lang=en) · [One-page PDF with editable files](gallery/overview.pdf) · [Editable gallery](gallery/README.md) · [Agent Skill](skills/molquill-chemdraw/SKILL.md) · [Reconstruct a figure](skills/molquill-chemdraw/references/paper.md) · [MIT](LICENSE)

Ask an AI assistant to draw a molecule, compare a series or lay out a reaction. **Keep the atoms, bonds, arrows and captions editable in ChemDraw.** MolQuill produces a CDXML drawing, a vector SVG, a PNG preview and a record of what it checked. An idle Windows installation of ChemDraw can also save and reopen native CDX files.

> Align L-phenylalanine, L-tyrosine and L-DOPA in one row. Highlight the extra hydroxyl groups and show the molecular formulas. Check all three stereocentres.

![Three aligned aromatic amino acids with highlighted substituents](gallery/series.png)

[Edit this drawing](gallery/series.cdxml) · [Change the inputs](examples/series.json) · [Browse all nine examples](gallery/README.md)

## Get started

**[MolQuill 0.4.0](https://github.com/huangchengzhi123/molquill-chemdraw/releases/tag/v0.4.0)** finds numbered schemes in a PDF, reconstructs outlined or raster drawings and lets you inspect individual stereocentres and double bonds. Use `scripts/trial.py` for a disposable check that removes its own output.

[Source and installer](https://huangchengzhi123.github.io/molquill-chemdraw/downloads/molquill-chemdraw-0.4.0-source.zip) · [Standalone Skill](https://huangchengzhi123.github.io/molquill-chemdraw/downloads/molquill-chemdraw-0.4.0.zip) · [Python wheel](https://huangchengzhi123.github.io/molquill-chemdraw/downloads/molquill_chemdraw-0.4.0-py3-none-any.whl) · [Offline atlas](https://huangchengzhi123.github.io/molquill-chemdraw/downloads/MolQuill-0.4.0-atlas.zip) · [Checksums](https://huangchengzhi123.github.io/molquill-chemdraw/downloads/SHA256SUMS-0.4.0.txt)

### [Compare 69 drawings from 67 papers](https://huangchengzhi123.github.io/molquill-chemdraw/?lang=en#lab)

Slide between the original and an export from the CDX reopened in ChemDraw. Try [a divergent route with 28 positions](https://huangchengzhi123.github.io/molquill-chemdraw/?lang=en&scheme=65&view=pair#lab), [a D-ring contraction](https://huangchengzhi123.github.io/molquill-chemdraw/?lang=en&scheme=66#lab), [two C9 epimers](https://huangchengzhi123.github.io/molquill-chemdraw/?lang=en&scheme=68&view=pair&focus=1#lab) and [a dienoic acid with two R groups](https://huangchengzhi123.github.io/molquill-chemdraw/?lang=en&scheme=69&variant=2#lab). Locate molecules and stereo sites, zoom both drawings together, inspect the overlay or difference map and download credited CDX, CDXML and SDF files.

| After revision | Matches |
|---|---:|
| Four previously assisted schemes, including the whole of case 11 | 33/33 |
| Atom connectivity and bond order | 608/608 |
| Full stereo graphs including unspecified sites | 586/608 |
| Diagrams matching at every counted position | 66/69 |

**22 positions remain disputed.** Inspect [a narrow-angle wedge](https://huangchengzhi123.github.io/molquill-chemdraw/?lang=en&scheme=33&view=pair&focus=1#lab), [a bridgehead](https://huangchengzhi123.github.io/molquill-chemdraw/?lang=en&scheme=45&view=pair&focus=1#lab) and [an interrupted wedge near an alkyne](https://huangchengzhi123.github.io/molquill-chemdraw/?lang=en&scheme=48&view=pair&focus=1#lab). Visual overlap cannot establish chemical identity. Verify reaction roles, captions, generic drawings and insets separately.

These are development reruns on selected examples. The last three unfamiliar schemes yielded two exports and 21/26 matches on the first attempt. Handling split substituent rows brought the rerun to 26/26. See [the full results, source conflicts and method](skills/molquill-chemdraw/references/paper.md#validation-on-published-schemes).

[Individual credits and licences](https://huangchengzhi123.github.io/molquill-chemdraw/sources.html) apply to the paper artwork and derivatives, distributed separately from the MIT code. Cases marked **BY-NC** are for noncommercial use only.

### Installation prerequisites

Use Python 3.11+ and pip 22.3+ with wheels available for your platform. The first setup downloads dependencies. A normal drawing job runs locally. No API key is required.

```sh
git clone https://github.com/huangchengzhi123/molquill-chemdraw.git
cd molquill-chemdraw
```

Open `index.html` in the downloaded folder to try the Chinese interactive guide, nine sample downloads and the reference slider. To share the whole page offline, run `python tools/bundle_intro.py molquill-tour.html`. The HTML can be opened locally without a server.

### Use it as an AI skill

```sh
python install.py --client codex --scope user
```

For local PDF and image recognition, add `--paper` to that command. For an existing installation, enter the installed skill directory and run `python scripts/setup_env.py --paper`.

Reopen the client or start a new session. In Codex, try `$molquill-chemdraw Draw caffeine with its molecular formula. Return the editable file and check the preview.` The installer creates an isolated environment inside the skill and runs `doctor`. It leaves existing installations and client settings untouched.

Choose one client. The default project scope uses your **current working directory**. To install in a different project, run `python /path/to/molquill-chemdraw/install.py --client claude` from that project. For user scope, add `--scope user`.

| Client and official guide | `--client` | Project skills directory | User skills directory |
| --- | --- | --- | --- |
| [Codex](https://learn.chatgpt.com/docs/build-skills) | `codex` | `.agents/skills` | `~/.agents/skills` |
| [Claude Code](https://code.claude.com/docs/en/skills) | `claude` | `.claude/skills` | `~/.claude/skills` |
| [Gemini CLI](https://geminicli.com/docs/cli/skills/) | `gemini` | `.agents/skills` | `~/.agents/skills` |
| [GitHub Copilot](https://docs.github.com/en/copilot/concepts/customizations/agent-skills) | `copilot` | `.github/skills` | `~/.copilot/skills` |
| [Cursor](https://cursor.com/docs/context/skills) | `cursor` | `.cursor/skills` | `~/.cursor/skills` |

The same [Agent Skills](https://agentskills.io/specification) folder serves all five targets. Codex and Gemini CLI can share one installation. Use `--skills-dir PATH` for an explicit parent folder. Use `--without-env` when the host already provides Python dependencies or uv. Avoid committing the local `.venv`. Client discovery, execution permissions and sandboxing vary by host.

For a standalone ZIP, extract `molquill-chemdraw/` into a skills directory, enter that folder and run `python scripts/setup_env.py`. See [runtime notes](skills/molquill-chemdraw/references/runtime.md) for Windows, Unix and MCP commands.

### Use the command line

From the repository root in an active virtual environment, run the following. The CLI install is independent of the skill installer.

```sh
python -m pip install .
molquill doctor
molquill plan --input examples/series.json
molquill draw --input examples/series.json --out drawings/series
molquill check drawings/series
```

Open `drawings/series/figure.cdxml` in ChemDraw. Save personal edits as a separate copy. To check the molecular inventory after moving diagrams, run `molquill audit edited.cdxml --against drawings/series/source.json`. This counts isomeric graphs including salts and duplicates in any order. Review arrow roles, text and positions visually after manual changes.

| Engine | What happens |
| --- | --- |
| `auto` · CLI default | Uses registered, idle Windows ChemDraw when available. Otherwise writes portable files and reports why. A failed native check stops delivery. |
| `native` | Requires activated Windows desktop ChemDraw with COM support. Exports CDX, reopens it and reads back chemistry, labels and arrows. Single-structure jobs also check MOL. |
| `portable` · MCP default | Uses RDKit and a local SVG renderer. Writes editable CDXML and previews without launching ChemDraw. Desktop and portable previews may look different. |

Each run needs a fresh output folder. Read `report.json` for the engine, structures, charges, stereochemistry, balance, layout warnings and artifact checksums. `source.json` reproduces the request. Use installed fonts that cover your labels, especially for Chinese.

## Rebuild an editable drawing from a paper

![Editable reconstruction of the original two-molecule PDF](gallery/redraw.png)

[Original demonstration PDF](gallery/reference.pdf) · [Region map](gallery/recipe.json) · [Editable reconstruction](gallery/replica.cdxml) · [Exact overlay](gallery/overlay.png) · [Differences](gallery/differences.png)

```sh
python -m pip install ".[paper]"
molquill setup-paper
molquill recover --input gallery/overview.pdf --out drawings/attachments
molquill scan --input gallery/reference.pdf --out drawings/scan
molquill replicate --input gallery/reference.pdf --map gallery/recipe.json --out drawings/trace
molquill check drawings/trace
```

These two PDFs illustrate different starting points. The one-page introduction contains two editable CDXML attachments. The independent drawing in `reference.pdf` has no chemical attachment and needs reconstruction.

For a new paper, first try `molquill recover --input paper.pdf --out drawings/recovery`. Look for an original attachment. Otherwise open `map.html` in a scan folder to draw boxes, exclude overlaps, place text and arrows, and export a new recipe. For a clean single molecule, pass just the image and an independent isomeric SMILES to `replicate`. The optional [MolVec engine](https://github.com/ncats/molvec) works offline after installation.

Review `recognition.json` and `review.html`. In the example, both molecular graphs survived native CDX export and readback. At a normalized 1,200 px ink extent, stroke F1 with a 3 px tolerance was **0.999** while strict ink IoU was **0.788**. [Measured values](gallery/comparison.json) are for this illustration only. Even a high score can hide a reversed wedge. Conflicting optical results require review. A missing match normally stops editable export. See the [method and limits](skills/molquill-chemdraw/references/paper.md).

### Reconstruct a complex scheme

Check for an editable attachment first. To test automatic recognition, supply the printed number or a clean image without an answer map. Choose one command.

```sh
molquill replicate --input paper.pdf --scheme 3 --dpi 720 --out route
molquill replicate --input paper.pdf --figure 4 --dpi 720 --out fig4
molquill replicate --input scheme.png --auto --out route-image
```

Open `review.html` for the whole drawing and `stereo.html` for each site. Inspect inside-angle wedges, interrupted tapers, cages, wavy marks, printed descriptors and ± labels. A printed racemate can show one hand. The SDF field `MQ_STEREO_SCOPE` flags linked records for review. Check legends, reagents and insets for omissions. If a second sheet is present, inspect `variant-2` independently and count shared structures once.

Read `MQ_VARIANT` and `MQ_STEREO_REVIEW` on exported SDF records. The `stereo_review` list in `check` and `crosscheck` keeps printed-label conflicts visible, even when the comparison graph agrees. Open site links from the original drawing folder.

For a disposable test, run `python -B skills/molquill-chemdraw/scripts/trial.py replicate --input paper.pdf --scheme 3` from the repository root. Omit `--out`. Trials default to portable rendering. Add `--engine native` for a ChemDraw CDX check. Add `--verify-sdf` to test in-memory SDF transfer for all sheets. For [independent evidence](skills/molquill-chemdraw/references/paper.md#independent-evidence), supply `--against main.json` and optionally `--against-variant second.json`. `coverage` separates graph comparisons from file readback.

For repeated structures, the corresponding-site filter in `stereo.html` links uniquely mapped centres. It distinguishes a local inversion from a missing assignment without filling in unknowns. For example, [Scheme 8](https://www.beilstein-journals.org/bjoc/articles/10/15) shows a pair of C9 epimers. Open an available `review` link under `bond_order_check` to see a changed bond highlighted on both images. An endocyclic alkene and an exocyclic methylene can share a formula, as illustrated by [case 66](skills/molquill-chemdraw/references/paper.md#checking-the-identity-behind-a-drawing). Trials return the diagnostic indices without retaining the images.

### Select a crop manually

Where bonds and letters are vector outlines, select the complete diagram using fractions of the page from the upper left. Replace the example page and coordinates with the crop you checked.

```sh
molquill replicate --input paper.pdf --vector --page 3 --box 0.10 0.12 0.91 0.43 --dpi 720 --out draft
molquill check draft
```

For a raster scan open `landmarks.html` from a scan bundle. Mark the visible atoms and the attachment letters of groups. Export the map and run `replicate --map landmarks.json` on the original source. Review estimated bonds, manual corrections and reference-derived stereo separately.

Use `review.html` to check congested groups, carbonyls, short stereobonds, negative signs and multirow arrows. Supported repeat units appear in full. On Windows with ChemDraw, run `molquill notation draft --out typeset` to create a checked bracketed companion. Use the explicit drawing for data transfer. See the [reconstruction guide](skills/molquill-chemdraw/references/paper.md).

Use `molquill exchange draft --out records` to write and read back an explicit SDF. Avoid direct MOL export of bracketed repeats. Overlapping copies can reverse E/Z. To compare formulas, selected ions, InChIKeys, independent isomeric SMILES or complete XYZ geometries, prepare [an evidence file](skills/molquill-chemdraw/references/paper.md#independent-evidence) and run `molquill crosscheck draft --against evidence.json`. It reports discrepancies and leaves the drawing intact.

### Restore labels and arrows

After marking molecules, run `molquill annotate --input paper.pdf --map recipe.json --out labels`. Check `guide.png` and `map.html` in the new folder. When available, PDF text can fill caption proposals. Outlined glyphs and raster text leave empty fields. Fill these from the source, check subscripts and superscripts, and confirm arrow directions before exporting. The tool never assigns reaction participants from proximity.

### When the source is hard to read

For a known structure, skip optical recognition and choose a few atom positions by hand. The [offline exercise](gallery/practice.html) includes its own L-DOPA reference. Download the HTML, open it locally, and use atoms 0 and 7. Review all 14 positions before exporting `traced.json`.

```sh
molquill trace --input gallery/levodopa.png --name levodopa --out drawings/points
molquill replicate --input gallery/levodopa.png --map traced.json --out drawings/placed
molquill check drawings/placed
```

The first command builds a new `trace.html` for your own use. Select atoms on the numbered reference and mark them on the original. Two or more anchors permit rotation, translation and uniform scaling. Pin a point again to adjust it. The output marks fitted positions for review and binds the coordinates to both the source file and atom ordering. A different reference pose may require placing every atom.

## Draw more than a single molecule

![Two reaction rows with matching orientations and aligned arrows](gallery/route.png)

[Edit the reaction](gallery/route.cdxml) · [Read its JSON](examples/route.json)

```sh
molquill draw --name "阿司匹林" --label Aspirin --show-formula --style journal --out drawings/aspirin
molquill draw --smiles "C[C@H](O)C(=O)O" --out drawings/lactic-acid
molquill draw --input examples/chinese.csv --title 常见化合物 --columns 3 --show-formula --out drawings/grid
molquill draw --sequence GFPAGL --cyclic --show-formula --out drawings/ring
molquill draw --reaction "CC(=O)O.CCO>>CCOC(C)=O.O" --arrow equilibrium --complete --out drawings/ester
molquill draw --formula "CuSO4·5H2O" --style lecture --out drawings/hydrate
```

- **Series and schemes.** Set `align` to a shared SMILES scaffold. `highlight_changes` colours atoms and bonds beyond that scaffold. It does not predict reaction centres. In complete steps, explicit components must balance by atom, isotope and charge, including hydrogens. Conditions are text.
- **Inputs.** Use SMILES, InChI, a verified alias, L-peptide sequence, MOL/SDF, CSV/TSV or JSON. CDXML and supported CDX imports redraw readable graphs in a new grid. Annotations and layouts do not carry over. Use `molquill schema` for the full JSON contract.
- **Appearance.** Choose `journal` for monochrome, `studio` for colour or `lecture` for heavier strokes. All are house styles. Check the target journal's guidelines and review crowded diagrams at their final size.
- **Identity.** `molquill catalog` lists 96 compounds with English and Chinese aliases. `molquill lookup aspirin` is offline. Only `molquill lookup "compound name" --online` sends that query to [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest). Confirm the CID, isomer and salt before drawing. Keep private names offline.

## Connect a local MCP client

Install `python -m pip install ".[mcp]"` inside a virtual environment. Use `molquill mcp --root /absolute/path/to/drawings --engine portable` as the local stdio command. Use an absolute executable path if the client cannot see the environment. With the skill installer, add `--mcp` at install time and run `python scripts/setup_env.py --config /absolute/path/to/drawings` inside the installed skill to print a JSON configuration snippet.

The default tools are `molquill_status`, `lookup_compound`, `plan_figure`, `draw_figure`, `check_figure` and `preview_figure` via the [MCP Python SDK](https://github.com/modelcontextprotocol/python-sdk). Only drawings made during this connection can be reopened.

To work with papers, install both extras with `python -m pip install ".[mcp,paper]"` and run `molquill setup-paper`. Opt in with `--inbox /path/to/dedicated-inputs` on the server. This adds `recover_reference`, `scan_reference`, `annotate_reference`, `trace_reference`, `preview_reference`, `replicate_figure` and `preview_differences`. Put only approved copies in that directory. The server has no HTTP listener or web lookup tool. Preview images and tool responses go to the client and may reach its AI provider. Extracted caption text stays local unless `include_text` is enabled. A preview may itself include readable text.

For a chat-only assistant, use the [portable prompt](PROMPT.md) to obtain a JSON specification, then use the local CLI. A chat session without local tools cannot open desktop ChemDraw.

## Scope and verification

A round trip checks the supplied molecular graph. It cannot establish experimental identity, reaction feasibility or yield. A bare formula such as `C2H6O` is typeset as text because several structures fit. Sequences describe free-terminal standard L-peptides or head-to-tail amide rings. For other topologies supply a reviewed structure. Leave unspecified stereochemistry unspecified. Complex coordination, radical mechanisms, Markush groups and enhanced stereo are outside the validated scope. Check the [figure recipes](skills/molquill-chemdraw/references/figures.md) for expanded groups, reactions and layout options.

For a disposable test from the repository root, run `python -B skills/molquill-chemdraw/scripts/trial.py draw --name aspirin`. The runner verifies the drawing, cleans its private directory and prints a JSON summary. Run one case at a time. Use `draw.py` with `--out` for files you want to keep.

For development, run `python -m pip install ".[dev]"` and `python -B -m pytest -q`. Temporary drawings are removed after each test. On Windows, with licensed ChemDraw closed, set `$env:MOLQUILL_TEST_NATIVE="1"` in PowerShell to include desktop tests. The release was exercised with Python 3.12 and ChemDraw 23.1.1.3. Tests cover serialization, deliberate stereo and reaction corruption, client directory layouts and a real stdio exchange. The directory tests do not launch every AI client.

Built with [RDKit](https://www.rdkit.org/). Catalogue records include PubChem CIDs, molecular formulas and InChIKeys for cross-checking. Original code and documentation use the [MIT license](LICENSE). MolQuill is an independent project. ChemDraw is a separate commercial product and is not distributed here.
