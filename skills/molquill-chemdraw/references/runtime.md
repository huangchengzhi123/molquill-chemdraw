# Local execution

Use Python 3.11 or newer with pip 22.3 or newer. All paths below are relative to the installed skill folder. If the host already has the dependencies, use its interpreter directly. The command `doctor` checks readiness, not activation or licensing.

## Isolated environment

```sh
python scripts/setup_env.py --mcp
```

This downloads dependencies and creates a private `.venv` in this skill. Omit `--mcp` for drawing alone. Use the printed interpreter and script paths. If the environment is incomplete, rerun the same setup. It refuses an unrelated existing environment.

```powershell
.\.venv\Scripts\python.exe .\scripts\draw.py doctor
.\.venv\Scripts\python.exe .\scripts\draw.py draw --sequence GFPAGL --cyclic --out ring --engine native
```

```sh
.venv/bin/python scripts/draw.py doctor
.venv/bin/python scripts/draw.py draw --name aspirin --out aspirin --engine portable
```

Alternatively use `uv run --script scripts/draw.py draw --smiles 'CCO' --out ethanol` for the drawing dependencies. PNG output requires installed system fonts for text. Include a CJK font for Chinese captions.

## Local MCP

After setup with `--mcp`, generate settings using an absolute, dedicated output path.

```sh
python scripts/setup_env.py --config /absolute/path/to/drawings --engine portable
```

This only prints a JSON snippet. Use the command and arguments in the client's local stdio configuration, preserving its existing servers. Use `--engine auto` to allow an idle Windows ChemDraw instance to start, or `native` to require it. The server has no HTTP listener or online lookup tool. It accepts inline data and an unused folder name, never a client-supplied filesystem path. PNG previews are sent back to the requesting MCP client only by the preview tool. Settings, working files and names can be sensitive.

## Troubleshooting

- **Busy desktop**. Do not attach to or close user documents. Use portable output, or let the user save their work and exit ChemDraw before requesting a new CDX.
- **Native unavailable**. The bridge needs an activated Windows desktop installation, registered COM server and pywin32. macOS and Linux can create CDXML for desktop editing. They cannot invoke this Windows COM bridge.
- **Native check failed**. Inspect the discrepancy. A new portable rendering can help diagnose it. Never label it as successful native verification.
- **Preview empty**. Check installed fonts and render a small test with `--label`. Explicitly report missing CJK glyphs.
- **Output exists**. Use a fresh folder. The program will not replace an earlier drawing.
- **Shared figures**. The output contains a replayable `source.json` and structure identities in `report.json`. Only share files intended for the recipient.

## Verify and revise

`check folder` verifies unchanged files against their local checksums, rebuilds the reference from the saved input, and reads the CDXML again. Where supported it reads CDX molecular graphs directly. It does not start ChemDraw. The report is local evidence, not a signed attestation.

Use `audit edited.cdx --against folder/source.json` after moving structures in a separate copy. CDXML, MOL and SDF are also accepted as the edited file. This audit compares complete molecular graphs including stereochemistry, salts and repeated occurrences in any order. It ignores text items, styling, reaction participant roles and page geometry. Exit code 3 means a mismatch, 2 signals an invalid request or execution error, and 0 indicates success.
