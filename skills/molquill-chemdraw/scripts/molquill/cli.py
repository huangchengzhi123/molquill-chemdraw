"""Machine-readable CLI and standalone Skill entry point."""

import argparse
import json
import platform
import sys
from importlib import metadata, util
from pathlib import Path
from xml.etree import ElementTree as ET

from pydantic import ValidationError
from rdkit import Chem, rdBase

from . import __version__, native
from .chemistry import catalogue, lookup
from .pipeline import check_folder, draw, plan
from .readers import reaction, read_spec
from .schema import Figure, Item
from .verify import Mismatch


def doctor():
    ready, note = native.availability()
    plan(Figure(molecules=[Item(smiles="C[C@H](O)C(=O)O")]))
    return {
        "ok": True,
        "version": __version__,
        "python": platform.python_version(),
        "platform": platform.system(),
        "rdkit": rdBase.rdkitVersion,
        "resvg_py": metadata.version("resvg-py"),
        "cdxml_roundtrip": True,
        "cdx_reader": getattr(Chem, "HasChemDrawCDXSupport", lambda: False)(),
        "native_available": ready,
        "native_probe": note,
        "native_launched": False,
        "mcp_installed": util.find_spec("mcp") is not None,
        "offline_names": len(catalogue()),
    }


def parser():
    p = argparse.ArgumentParser(
        prog="molquill", description="Editable ChemDraw figures, locally verified"
    )
    p.add_argument("--version", action="version", version=__version__)
    commands = p.add_subparsers(dest="command", required=True)
    commands.add_parser(
        "doctor", help="Check dependencies and COM registration without launching ChemDraw"
    )
    commands.add_parser("schema", help="Print the JSON Schema for one figure")
    commands.add_parser("catalog", help="List exact offline aliases and PubChem CIDs")
    look = commands.add_parser(
        "lookup", help="Resolve an exact offline name, or request public candidates"
    )
    look.add_argument("name")
    look.add_argument("--online", action="store_true", help="Send only this query to PubChem")
    check = commands.add_parser("check", help="Re-read a MolQuill output directory")
    check.add_argument("folder", type=Path)
    audit = commands.add_parser(
        "audit",
        help="Compare molecular identities in a separate edited file against a drawing spec",
    )
    audit.add_argument("file", type=Path)
    audit.add_argument(
        "--against", type=Path, required=True, help="Original figure JSON, table or structure file"
    )
    srv = commands.add_parser("mcp", help="Run an offline local stdio server")
    srv.add_argument("--root", type=Path, required=True)
    srv.add_argument("--engine", choices=["auto", "portable", "native"], default="portable")
    for name, desc in [
        ("draw", "Render into a new folder"),
        ("plan", "Validate and describe without saving"),
    ]:
        cmd = commands.add_parser(name, help=desc)
        source = cmd.add_mutually_exclusive_group(required=True)
        source.add_argument("--input", type=Path, help="JSON, CSV, TSV, SDF, MOL or ChemDraw file")
        source.add_argument("--smiles")
        source.add_argument("--inchi")
        source.add_argument("--name", help="Offline English or Chinese name, or cid:number")
        source.add_argument("--sequence", help="Uppercase standard L-peptide one-letter sequence")
        source.add_argument("--formula", help="Typeset only. Examples: CuSO4·5H2O or SO4^2-")
        source.add_argument("--reaction", help="Reaction SMILES, e.g. 'CCO.CC(=O)O>>CCOC(C)=O.O'")
        cmd.add_argument("--cyclic", action="store_true", help="Head-to-tail amide closure")
        cmd.add_argument("--label")
        cmd.add_argument("--note")
        cmd.add_argument("--highlight", help="Substructure SMILES")
        cmd.add_argument("--rotate", type=float)
        cmd.add_argument("--above")
        cmd.add_argument("--below")
        cmd.add_argument("--arrow", choices=["forward", "equilibrium", "resonance"])
        cmd.add_argument("--complete", action="store_true")
        cmd.add_argument("--title")
        cmd.add_argument("--subtitle")
        cmd.add_argument("--style", choices=["journal", "studio", "lecture"])
        cmd.add_argument("--columns", type=int)
        cmd.add_argument("--align", help="SMILES scaffold for an aligned series or scheme")
        cmd.add_argument(
            "--highlight-changes", action="store_true", help="Colour atoms and bonds beyond --align"
        )
        cmd.add_argument("--show-formula", action="store_true")
        if name == "draw":
            cmd.add_argument(
                "--out", "-o", required=True, type=Path, help="New folder, never overwritten"
            )
            cmd.add_argument("--engine", choices=["auto", "portable", "native"], default="auto")
            cmd.add_argument("--pixels", type=int, default=1800, help="PNG long edge, 480–4800 px")
    return p


def _figure(args):
    def fields(keys):
        return {
            key: getattr(args, key)
            for key in keys.split()
            if getattr(args, key) is not None and getattr(args, key) is not False
        }

    extras = fields("label note highlight rotate cyclic")
    modifiers = fields("above below arrow complete")
    if (args.input or args.reaction is not None) and extras:
        raise ValueError("Use item-level labels and settings inside the input spec")
    if args.reaction is None and modifiers:
        raise ValueError("Use arrow options with --reaction or inside each JSON step")
    if args.input:
        data = read_spec(args.input).model_dump(exclude_defaults=True)
    elif args.reaction is not None:
        data = {
            "steps": [{**reaction(args.reaction).model_dump(exclude_defaults=True), **modifiers}]
        }
    else:
        data = {"molecules": [{**fields("smiles inchi name sequence formula"), **extras}]}
    data.update(fields("title subtitle style columns align show_formula highlight_changes"))
    return Figure.model_validate(data)


def execute(args):
    if args.command == "doctor":
        return doctor()
    if args.command == "schema":
        return Figure.model_json_schema()
    if args.command == "catalog":
        return catalogue()
    if args.command == "lookup":
        if args.online:
            from .online import pubchem

            return {
                "candidates": pubchem(args.name),
                "review": "Confirm identity and stereochemistry before drawing.",
            }
        return lookup(args.name)
    if args.command == "check":
        return check_folder(args.folder)
    if args.command == "audit":
        from .readers import compare_file

        return compare_file(args.file, args.against)
    if args.command == "mcp":
        from .server import serve

        serve(args.root, args.engine)
        return None
    spec = _figure(args)
    if args.command == "plan":
        return plan(spec)[-1]
    result = draw(spec, args.out, args.engine, args.pixels)
    if args.input and args.input.suffix.lower() in (".cdx", ".cdxml"):
        result["warnings"].append(
            "ChemDraw import redraws molecular graphs only. Inspect the source for "
            "annotations, groups, arrows and layout lost on reflow."
        )
    return result


def message(exc):
    if isinstance(exc, ValidationError):
        return " | ".join(
            ".".join(map(str, e["loc"])) + " " + e["msg"]
            for e in exc.errors(include_input=False)[:4]
        )
    if isinstance(exc, ModuleNotFoundError) and exc.name == "mcp":
        return "Install the mcp extra, or pip install 'mcp>=1.18,<2' in this environment."
    return str(exc)


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        result = execute(args)
    except (ValueError, RuntimeError, KeyError, OSError, ImportError, ET.ParseError) as exc:
        print(
            json.dumps(
                {"ok": False, "error": message(exc), "type": type(exc).__name__}, ensure_ascii=True
            ),
            file=sys.stderr,
        )
        return 3 if isinstance(exc, Mismatch) else 2
    if result is not None:
        if hasattr(sys.stdout, "reconfigure"):
            sys.stdout.reconfigure(encoding="utf-8")
        print(json.dumps(result, indent=2, ensure_ascii=False))
    return 0
