"""Run one MolQuill test, verify its drawing and discard all generated files.

Usage: python -B scripts/trial.py draw --name aspirin
       python -B scripts/trial.py replicate --input paper.pdf --page 1 --vector

For draw or replicate add --verify-sdf to check every sheet in memory.
Use --against FILE or --against-variant FILE for independent, CDXML-bound
evidence on the corresponding sheet. Supplying evidence implies --verify-sdf.
A successful round trip alone does not establish chemical identity.

Use the same input arguments as draw.py. Omit --out. Trials use the portable
engine unless --engine native is requested. Use draw.py for delivery.
"""

import argparse
import json
import sys
from pathlib import Path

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


def _audit_options(command, options):
    """Separate trial options before invoking the unmodified drawing command."""
    if command not in {"draw", "replicate"}:
        return None, options
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    parser.add_argument("--verify-sdf", action="store_true")
    parser.add_argument("--against", type=Path, action="append")
    parser.add_argument("--against-variant", type=Path, action="append")
    audit, other = parser.parse_known_args(options)
    if not (audit.verify_sdf or audit.against or audit.against_variant):
        return None, options
    if any(len(paths or []) > 1 for paths in (audit.against, audit.against_variant)):
        raise ValueError("Use one evidence file per sheet. Combine evidence rows in that file.")
    return audit, other


def _verify_sheet(folder, checked, evidence):
    """Check explicit graphs in RAM and keep only counts and risk positions."""
    from molquill import crosscheck, exchange
    from molquill.pipeline import _digest
    from molquill.verify import decode, load_xml

    raw = (folder / "figure.cdxml").read_bytes()
    if load_xml(raw).findall(".//bracketedgroup"):
        raise ValueError("SDF trials need an explicit drawing with expanded repeats.")
    data, rows = exchange.inventory(
        decode(raw),
        reviewed=bool(checked["replication"]),
        racemates=checked.get("racemate_positions", []),
        stereo_review=checked.get("stereo_review", []),
        variants=checked.get("variants", []),
    )
    result = {
        "source_cdxml_sha256": _digest(raw),
        "sdf_records": len(rows),
        "sdf_bytes_in_memory": len(data),
        "readback_isomeric_smiles_match": True,
        "molfile_inchi_checks": sum(r["molfile_inchi"] == "matched" for r in rows),
        "stereo_review_positions": [r["position"] for r in rows if r.get("stereo_review")],
        "unspecified_sites": sum(r["unspecified_count"] for r in rows),
        "generic_diagrams_excluded": checked.get("generic_diagrams", 0),
        "variants": checked.get("variants", []),
        "evidence": None,
    }
    if evidence:
        if evidence[0].stat().st_size > 1_000_000:
            raise ValueError("Evidence file exceeds 1 MB")
        refs = crosscheck.References.model_validate_json(evidence[0].read_bytes())
        check = crosscheck.crosscheck(folder, refs)
        result["evidence"] = {
            key: check[key]
            for key in (
                "ok",
                "status",
                "positions_checked",
                "discrepant_positions",
                "stereo_graph_positions_checked",
                "stereo_graph_positions_unchecked",
                "mirror_positions",
                "bridge_discrepancies",
                "bond_order_discrepancies",
            )
        }
        if check["bond_order_discrepancies"]:
            # A trial discards both HTML views. Preserve the canonical indices
            # in the result, never links into a directory that no longer exists.
            result["evidence"]["bond_order_checks"] = [
                {
                    "position": row["position"],
                    "evidence_row": i,
                    "same_formula": order["same_formula"],
                    "minimum_changed_bonds": order["minimum_changed_bonds"],
                    "ambiguous": order["ambiguous"],
                    "canonical_drawn_smiles": row["structure_check"]["observed"],
                    "changes": [
                        {k: v for k, v in item.items() if k not in ("review", "reference_atoms")}
                        for item in order.get("changes", [])
                    ],
                }
                for i, row in enumerate(check["comparisons"], 1)
                if (order := row.get("structure_check", {}).get("bond_order_check"))
            ]
    return result, rows


def _verify_trial(out, checked, audit):
    first, rows = _verify_sheet(out, checked, audit.against)
    sheets = {"primary": first}
    if "second_sheet" in checked:
        second, variants = _verify_sheet(
            out / "variant-2", checked["second_sheet"], audit.against_variant
        )
        for a, b in zip(rows, variants, strict=True):
            if bool(a.get("variant")) != bool(b.get("variant")) or (
                not a.get("variant") and a["smiles"] != b["smiles"]
            ):
                raise ValueError("A shared structure changed on the second sheet.")
        sheets["variant-2"] = second
    elif audit.against_variant:
        raise ValueError("Variant evidence supplied for a drawing without a second sheet.")
    return sheets


def _coverage(sheets):
    """Count common graphs once, using primary evidence for shared positions."""
    total = compared = 0
    for name, sheet in sheets.items():
        positions = set(range(1, sheet["sdf_records"] + 1))
        if name == "variant-2":
            positions = {v["position"] for v in sheet["variants"]}
        total += len(positions)
        if ref := sheet["evidence"]:
            compared += len(positions.difference(ref["stereo_graph_positions_unchecked"]))
    return {
        "counted_positions": total,
        "graph_positions_compared": compared,
        "graph_positions_unchecked": total - compared,
        "warning": (
            "File readback checks the exported graphs only. Formula matches do not count as "
            "graph evidence. Check the source and stereo_review, including shared positions "
            "on the primary sheet."
        ),
    }


def run(argv):
    """Return text-friendly evidence only after the private directory is gone."""
    from molquill import cli
    from molquill.scratch import trial_workspace

    if not argv or argv[0] not in ACTIONS:
        raise ValueError("Select one trial command: " + ", ".join(ACTIONS))
    command, *options = argv
    audit, options = _audit_options(command, options)
    with trial_workspace() as folder:
        out = folder / "case"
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
            if audit:
                sheets = _verify_trial(out, result["readback"], audit)
                result["coverage"] = _coverage(sheets)
                result["chemical_checks"] = sheets
                result["ok"] = all(
                    s["evidence"] is None or s["evidence"]["ok"] for s in sheets.values()
                )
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
