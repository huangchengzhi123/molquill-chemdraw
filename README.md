# MolQuill · ChemDraw

[简体中文](README.zh-CN.md) · [Editable gallery](gallery/README.md) · [Get the skill](https://github.com/huangchengzhi123/molquill-chemdraw/releases) · [Figure recipes](skills/molquill-chemdraw/references/figures.md) · [MIT](LICENSE)

Ask an AI assistant to draw a molecule, compare a series or lay out a reaction. **Keep the atoms, bonds, arrows and captions editable in ChemDraw.** MolQuill produces a CDXML drawing, a vector SVG, a PNG preview and a record of what it checked. An idle Windows installation of ChemDraw can also save and reopen native CDX files.

> Align L-phenylalanine, L-tyrosine and L-DOPA in one row. Highlight the extra hydroxyl groups and show the molecular formulas. Check all three stereocentres.

![Three aligned aromatic amino acids with highlighted substituents](gallery/series.png)

[Edit this drawing](gallery/series.cdxml) · [Change the inputs](examples/series.json) · [Browse all nine examples](gallery/README.md)

## Get started

Use Python 3.11+ and pip 22.3+ with wheels available for your platform. The first setup downloads dependencies. A normal drawing job runs locally. No API key is required.

```sh
git clone https://github.com/huangchengzhi123/molquill-chemdraw.git
cd molquill-chemdraw
```

### Use it as an AI skill

```sh
python install.py --client codex --scope user
```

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

The server offers `molquill_status`, `lookup_compound`, `plan_figure`, `draw_figure`, `check_figure` and `preview_figure` via the [MCP Python SDK](https://github.com/modelcontextprotocol/python-sdk). A client can pass inline inputs and a new folder name. Only outputs created in that connection can be reopened. The preview tool returns the PNG to the calling client. The server has no HTTP listener or web lookup tool. Your AI host may process prompts and tool results remotely.

For a chat-only assistant, use the [portable prompt](PROMPT.md) to obtain a JSON specification, then use the local CLI. A chat session without local tools cannot open desktop ChemDraw.

## Scope and verification

A round trip checks the supplied molecular graph. It cannot establish experimental identity, reaction feasibility or yield. A bare formula such as `C2H6O` is typeset as text because several structures fit. Sequences describe free-terminal standard L-peptides or head-to-tail amide rings. For other topologies supply a reviewed structure. Leave unspecified stereochemistry unspecified. Complex coordination, radical mechanisms, Markush groups, enhanced stereo and automatic image recognition are outside this version.

For development, run `python -m pip install ".[dev]"` and `python -m pytest -q`. On Windows, with licensed ChemDraw closed, set `$env:MOLQUILL_TEST_NATIVE="1"` in PowerShell to include desktop tests. The release was exercised with Python 3.12 and ChemDraw 23.1.1.3. Tests cover serialization, deliberate stereo and reaction corruption, client directory layouts and a real stdio exchange. The directory tests do not launch every AI client.

Built with [RDKit](https://www.rdkit.org/). Catalogue records include PubChem CIDs, molecular formulas and InChIKeys for cross-checking. Original code and documentation use the [MIT license](LICENSE). MolQuill is an independent project. ChemDraw is a separate commercial product and is not distributed here.
