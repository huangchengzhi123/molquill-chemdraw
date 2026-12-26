"""Run one MolQuill test, verify its drawing and discard all generated files.

Usage: python -B scripts/trial.py draw --name aspirin
       python -B scripts/trial.py replicate --input paper.pdf --page 1 --vector

Use the same input arguments as draw.py. Omit --out. Trials use the portable
engine unless --engine native is requested. Use draw.py for delivery.
"""

import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ACTIONS = (
    "draw",
    "replicate",
    "scan",
    "compare",
    "trace",
    "annotate",
    "exchange",
    "notation",
    "recover",
)


def run(argv):
    """Return text-friendly evidence only after the private directory is gone."""
    from molquill import cli

    if not argv or argv[0] not in ACTIONS:
        raise ValueError("Select one trial command: " + ", ".join(ACTIONS))
    command, *options = argv
    with TemporaryDirectory(prefix="mq-trial-") as folder:
        out = Path(folder) / "case"
        args = cli.parser().parse_args([command, "--out", str(out), *options])
        # argparse accepts aliases and abbreviated/repeated options. Validate the
        # actual destination before dispatch, regardless of how it was written.
        if args.out != out:
            raise ValueError("Trials own their output. Omit --out and -o.")
        if getattr(args, "engine", None) == "auto":
            args.engine = "portable"
        result = cli.execute(args)
        if result["ok"] and command in {"draw", "replicate"}:
            result["readback"] = cli.check_folder(out)
        summary = {
            k: v
            for k, v in result.items()
            if k not in {"path", "files", "editor", "second_sheet", "entries"}
        }
        if "entries" in result:
            summary["entry_count"] = len(result["entries"])
        if "second_sheet" in result:
            summary["has_second_sheet"] = True
        size = sum(f.stat().st_size for f in out.rglob("*") if f.is_file())
    return {**summary, "trial": True, "output_bytes_removed": size}


def main(argv):
    if argv[:1] in (["--help"], ["-h"]):
        print(__doc__)
        print("Commands:", ", ".join(ACTIONS))
        return 0
    try:
        result = run(argv)
    except KeyboardInterrupt:
        return 130
    except (ValueError, RuntimeError, KeyError, OSError, ImportError) as exc:
        print(json.dumps({"ok": False, "trial": True, "error": str(exc)}), file=sys.stderr)
        return 2
    print(json.dumps(result))
    return 0 if result["ok"] else 3


if __name__ == "__main__":
    sys.dont_write_bytecode = True
    raise SystemExit(main(sys.argv[1:]))
