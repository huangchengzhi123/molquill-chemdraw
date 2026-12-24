# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "rdkit>=2025.9.6", "numpy>=1.26", "pydantic>=2.10,<3", "resvg-py>=0.5", "Pillow>=10",
#   "pywin32>=308; sys_platform == 'win32'",
# ]
# ///
"""Standalone Agent Skills entry point. Also runs with uv run --script draw.py ..."""

if __name__ == "__main__":
    from molquill.cli import main

    raise SystemExit(main())
