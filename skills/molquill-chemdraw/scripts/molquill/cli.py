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
    from .optics import status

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
        "paper": status(),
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
    recovery = commands.add_parser(
        "recover", help="Recover original chemical files from a PDF, ZIP, PNG or editable drawing"
    )
    recovery.add_argument("--input", required=True, type=Path)
    recovery.add_argument("--out", "-o", required=True, type=Path)
    commands.add_parser("paper-schema", help="Print the source blueprint schema")
    setup = commands.add_parser(
        "setup-paper", help="Fetch the pinned MolVec release from Maven Central or use a local copy"
    )
    setup.add_argument("--jar", type=Path, help="Path to a local copy of the pinned dependency")
    for action, description in [
        ("scan", "Render a source region, guide grid and PDF vector/text evidence"),
        ("replicate", "Reconstruct editable structures with a traceable optical review"),
        ("trace", "Pin a verified graph onto the original figure in a local atom editor"),
        ("annotate", "Suggest caption positions and arrows outside reviewed molecule boxes"),
        ("compare", "Compare source strokes against a local rendered drawing"),
    ]:
        cmd = commands.add_parser(action, help=description)
        cmd.add_argument("--input", type=Path, required=True, help="Source PDF or image")
        cmd.add_argument("--out", "-o", type=Path, required=True, help="New output folder")
        cmd.add_argument(
            "--page",
            type=int,
            default=None if action in {"replicate", "trace", "annotate"} else 1,
            help="One-based page",
        )
        cmd.add_argument(
            "--box",
            type=float,
            nargs=4,
            metavar=("L", "T", "R", "B"),
            default=None if action in {"replicate", "trace", "annotate"} else [0, 0, 1, 1],
            help="Fractions from upper left, e.g. 0.10 0.20 0.70 0.50",
        )
        cmd.add_argument(
            "--dpi",
            type=int,
            default=240 if action == "scan" else None if action == "replicate" else 480,
        )
        if action == "annotate":
            cmd.add_argument(
                "--map", type=Path, required=True, help="Blueprint with reviewed molecule boxes"
            )
            cmd.add_argument(
                "--caption-size", type=float, help="Default estimated caption size in points"
            )
        if action in {"replicate", "compare"}:
            cmd.add_argument(
                "--tolerance",
                type=int,
                default=3,
                help="Pixel tolerance on a normalized 1200 px ink extent",
            )
        if action == "compare":
            cmd.add_argument(
                "--drawing", type=Path, required=True, help="Rendered PNG or other supported image"
            )
        if action in {"replicate", "trace"}:
            expected = cmd.add_mutually_exclusive_group(required=action == "trace")
            expected.add_argument("--name", help="Known reference identity in the offline table")
            expected.add_argument("--smiles", help="Independent isomeric reference")
            expected.add_argument("--inchi")
            expected.add_argument(
                "--map", type=Path, help="Reviewed positions for a multi-object scheme"
            )
            if action == "trace":
                continue
            strategy = cmd.add_mutually_exclusive_group()
            strategy.add_argument(
                "--auto",
                action="store_true",
                help="Detect molecules from outlined PDF paths or a bitmap scheme, without a map.",
            )
            caption = cmd.add_mutually_exclusive_group()
            caption.add_argument(
                "--figure", type=int, help="Locate Fig. or Figure in a PDF. Implies --auto."
            )
            caption.add_argument(
                "--scheme", type=int, help="Locate a numbered scheme in the PDF. Implies --auto."
            )
            strategy.add_argument(
                "--vector",
                action="store_true",
                help="Read outlined chemical paths and labels in a vector PDF. Review required.",
            )
            cmd.add_argument(
                "--transfer-skeleton",
                action="store_true",
                help="Allow coordinate transfer to a verified graph on exact element connectivity, flagged for review",
            )
            labels = cmd.add_mutually_exclusive_group()
            labels.add_argument("--abbreviate", action="append")
            labels.add_argument(
                "--expanded", action="store_true", help="Use the expanded structure"
            )
            cmd.add_argument("--engine", choices=["auto", "native", "portable"], default="auto")
            cmd.add_argument("--pixels", type=int, default=1800)
    commands.add_parser("catalog", help="List exact offline aliases and PubChem CIDs")
    look = commands.add_parser(
        "lookup", help="Resolve an exact offline name, or request public candidates"
    )
    look.add_argument("name")
    look.add_argument("--online", action="store_true", help="Send only this query to PubChem")
    check = commands.add_parser("check", help="Re-read a MolQuill output directory")
    check.add_argument("folder", type=Path)
    crosscheck = commands.add_parser(
        "crosscheck",
        help="Check independent formulas, ions, InChIKeys or isomeric SMILES against a drawing",
    )
    crosscheck.add_argument("folder", type=Path)
    crosscheck.add_argument("--against", type=Path, required=True)
    exchange = commands.add_parser(
        "exchange", help="Write and read back an explicit molecular SDF in a fresh directory"
    )
    exchange.add_argument("folder", type=Path)
    exchange.add_argument("--out", type=Path, required=True)
    notation = commands.add_parser(
        "notation",
        help="Add a verified, bracketed ChemDraw companion for a vector replica with expanded repeats",
    )
    notation.add_argument("folder", type=Path)
    notation.add_argument("--out", type=Path, required=True)
    notation.add_argument("--pixels", type=int, default=2400)
    notation.add_argument("--engine", choices=["auto", "native", "portable"], default="auto")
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
    srv.add_argument(
        "--inbox", type=Path, help="Opt in to named PDF/image reads in a dedicated folder"
    )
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
        cmd.add_argument(
            "--abbreviate", action="append", help="Condense a terminal group, repeat for more"
        )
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

    extras = fields("label note highlight rotate cyclic abbreviate")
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
    if args.command == "recover":
        from .recover import recover

        return recover(args.input, args.out)
    if args.command == "setup-paper":
        from .optics import setup

        return setup(args.jar)
    if args.command == "paper-schema":
        from .replica import Blueprint

        return Blueprint.model_json_schema()
    if args.command == "scan":
        from .capture import scan

        return scan(args.input, args.out, args.page, args.box, args.dpi)
    if args.command == "compare":
        from .compare import compare_files

        return compare_files(
            args.input, args.drawing, args.out, args.page, args.box, args.dpi, args.tolerance
        )
    if args.command in {"replicate", "trace", "annotate"}:
        from .replica import Blueprint, Region, replicate, trace

        if args.map:
            if args.command == "replicate" and (
                args.abbreviate or args.expanded or args.transfer_skeleton
            ):
                raise ValueError("Supply these options per molecule in the map")
            if not args.map.is_file() or args.map.stat().st_size > 2_000_000:
                raise ValueError("Expected a JSON blueprint under 2 MB")
            recipe = Blueprint.model_validate_json(args.map.read_text(encoding="utf-8-sig"))
        else:
            recipe = Blueprint(
                molecules=[
                    Region(
                        name=args.name,
                        smiles=args.smiles,
                        inchi=args.inchi,
                        abbreviate=[]
                        if getattr(args, "expanded", False)
                        else getattr(args, "abbreviate", None),
                        transfer_skeleton=getattr(args, "transfer_skeleton", False),
                    )
                ]
            )
        if args.command == "annotate":
            from .annotations import annotate

            return annotate(
                args.input,
                args.out,
                recipe,
                page=args.page,
                box=args.box,
                dpi=args.dpi,
                caption_size=args.caption_size,
            )
        if args.command == "trace":
            return trace(args.input, args.out, recipe, page=args.page, box=args.box, dpi=args.dpi)
        if args.auto or args.scheme is not None or args.figure is not None:
            if args.map or recipe.molecules != [Region()] or args.vector:
                raise ValueError("Automatic schemes do not accept manual maps or structural hints")
            recipe = Blueprint(
                molecules=[Region()],
                method="auto",
                detect_regions=True,
                scheme=args.scheme,
                figure=args.figure,
            )
        if args.vector:
            auto = not args.map and recipe.molecules == [Region()]
            recipe = Blueprint.model_validate(
                {
                    **recipe.model_dump(),
                    "method": "vector",
                    "detect_regions": auto or recipe.detect_regions,
                }
            )
        return replicate(
            args.input,
            args.out,
            recipe,
            page=args.page,
            box=args.box,
            dpi=args.dpi if args.dpi is not None else (720 if recipe.method == "auto" else 480),
            engine=args.engine,
            resolution=args.pixels,
            tolerance=args.tolerance,
        )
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
    if args.command == "crosscheck":
        from .crosscheck import References, crosscheck

        if args.against.stat().st_size > 1_000_000:
            raise ValueError("Evidence file is too large")
        return crosscheck(args.folder, References.model_validate_json(args.against.read_bytes()))
    if args.command == "exchange":
        from .exchange import exchange

        return exchange(args.folder, args.out)
    if args.command == "notation":
        from .notation import companion

        return companion(args.folder, args.out, args.pixels, engine=args.engine)
    if args.command == "audit":
        from .readers import compare_file

        return compare_file(args.file, args.against)
    if args.command == "mcp":
        from .server import serve

        serve(args.root, args.engine, args.inbox)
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
    if isinstance(exc, ModuleNotFoundError) and exc.name in {
        "cv2",
        "pdfplumber",
        "pypdfium2",
        "jdk4py",
    }:
        from .optics import HELP

        return HELP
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
        if isinstance(result, dict) and result.get("ok") is False:
            return 3
    return 0
