"""Optional, offline recognition of isolated structures. Download only on explicit setup."""

import hashlib
import importlib.util
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from PIL import Image, ImageOps
from rdkit import Chem, rdBase

from .chemistry import canonical, check_scope

VERSION = "1.0.1"
JAR = f"molvec-{VERSION}-jar-with-dependencies.jar"
URL = f"https://repo.maven.apache.org/maven2/gov/nih/ncats/molvec/{VERSION}/{JAR}"
SHA = "9dc21c72c25f4be53eae1515d702adfd8d1c6dd9e3aa9f2bcd426e0a6b823900"
MODULES = ("pypdfium2", "pdfplumber", "cv2", "jdk4py")
HELP = "Install the paper extra, then run setup-paper. For a standalone skill run scripts/setup_env.py --paper."


def engine_file():
    return Path(os.environ.get("MOLQUILL_MOLVEC") or Path(sys.prefix) / "share" / "molquill" / JAR)


def pinned(path):
    return (
        path.is_file()
        and 0 < path.stat().st_size < 3_000_000
        and hashlib.sha256(path.read_bytes()).hexdigest() == SHA
    )


def status():
    missing = [m for m in MODULES if importlib.util.find_spec(m) is None]
    return {
        "installed": not missing and pinned(engine_file()),
        "missing": missing,
        "molvec_verified": pinned(engine_file()),
        "version": VERSION,
    }


def setup(local: Path | None = None):
    dst = engine_file()
    if status()["missing"]:
        raise ValueError(HELP)
    if dst.exists() or dst.is_symlink():
        if not pinned(dst):
            raise ValueError(
                "An existing engine differs from the pinned release. It was left untouched."
            )
    else:
        if os.environ.get("MOLQUILL_MOLVEC"):
            raise ValueError("Point MOLQUILL_MOLVEC to an existing verified JAR")
        if local is None:
            from urllib.request import urlopen

            with urlopen(URL, timeout=35) as r:
                data = r.read(3_000_000)
        else:
            if not pinned(local):
                raise ValueError("Unexpected MolVec file or checksum")
            data = local.read_bytes()
        if hashlib.sha256(data).hexdigest() != SHA:
            raise ValueError("MolVec checksum mismatch. Nothing installed.")
        dst.parent.mkdir(parents=True, exist_ok=True)
        with dst.open("xb") as f:
            f.write(data)
    with tempfile.TemporaryDirectory() as tmp:
        _run(Path(tmp), ["-h"], 15)
    return {"ok": True, "engine": "NCATS MolVec", "version": VERSION, "sha256": SHA, "source": URL}


def _run(cwd, args, timeout):
    import jdk4py

    jar = engine_file()
    if not pinned(jar):
        raise ValueError(HELP)
    env = {
        k: v
        for k, v in os.environ.items()
        if k.upper() not in {"JAVA_TOOL_OPTIONS", "JDK_JAVA_OPTIONS", "_JAVA_OPTIONS", "CLASSPATH"}
    }
    cmd = [
        str(jdk4py.JAVA),
        "-Djava.awt.headless=true",
        "-Dfile.encoding=UTF-8",
        "-XX:ActiveProcessorCount=2",
        "-Xmx512m",
        "-jar",
        str(jar.resolve()),
        *args,
    ]
    try:
        p = subprocess.run(
            cmd,
            timeout=timeout,
            cwd=cwd,
            env=env,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(
            "Optical recognition timed out. Try one tighter structure crop."
        ) from exc
    if p.returncode:
        raise RuntimeError("MolVec did not finish. Check the Java runtime and image crop.")


def read_mol(file):
    if not file.is_file() or file.stat().st_size > 260_000:
        return None
    text = file.read_text(encoding="utf-8", errors="replace")
    with rdBase.BlockLogs():
        raw = Chem.MolFromMolBlock(text, sanitize=False, removeHs=False)
        mol = Chem.MolFromMolBlock(text)
        if raw is None or mol is None or not mol.GetNumBonds():
            return None
        check_scope(mol)
        if len(Chem.GetMolFrags(mol)) > 1:
            raise ValueError(
                "Multiple disconnected graphs. Review the crop or specify the complete salt manually."
            )
        if any(a.HasProp("molFileAlias") for a in raw.GetAtoms()):
            raise ValueError("Unresolved atom alias in optical output")
        if raw.GetNumAtoms() == mol.GetNumAtoms():
            for b in raw.GetBonds():
                if b.GetBondType() == Chem.BondType.DOUBLE:
                    mol.GetBondWithIdx(b.GetIdx()).SetBoolProp("_mqSourceDouble", True)
    return mol


def recognize(crops: list[Image.Image], scales=(440, 650, 900, 320)):
    """Run four resamplings in one headless process. Never choose by name."""
    if not status()["installed"]:
        raise ValueError(HELP)
    if not 1 <= len(crops) <= 16:
        raise ValueError("Use 1–16 isolated structures per optical job")
    result = []
    with tempfile.TemporaryDirectory(prefix="mq-ocr-") as td:
        folder = Path(td)
        src = folder / "input"
        dst = folder / "mols"
        src.mkdir()
        dst.mkdir()
        for i, image in enumerate(crops):
            # Fresh rendered pixels deliberately exclude source metadata and filenames.
            ink = ImageOps.invert(image.convert("L"))
            bbox = ink.point(lambda v: 255 if v > 65 else 0).getbbox()
            if not bbox or min(bbox[2] - bbox[0], bbox[3] - bbox[1]) < 6:
                raise ValueError(f"Region {i + 1} has insufficient isolated ink for recognition")
            obj = image.convert("L").crop(bbox)
            for width in scales:
                ratio = width / max(obj.size)
                small = obj.resize(
                    tuple(max(1, round(t * ratio)) for t in obj.size), Image.Resampling.LANCZOS
                )
                frame = ImageOps.expand(small, border=round(width * 0.065), fill=255)
                frame.convert("RGB").save(src / f"m{i}_{width}.png")
        _run(
            folder,
            ["-dir", "input", "-outDir", "mols", "-parallel", "1"],
            min(240, 28 + 12 * len(crops)),
        )
        for i in range(len(crops)):
            trials = []
            for width in scales:
                row = {"ink_width_px": width}
                try:
                    mol = read_mol(dst / f"m{i}_{width}.png.mol")
                    if mol is not None:
                        row.update(mol=mol, smiles=canonical(mol))
                    else:
                        row["issue"] = "No readable graph"
                except (ValueError, RuntimeError, IndexError, KeyError) as ex:
                    row["issue"] = str(ex)[:180]
                trials.append(row)
            result.append(trials)
    return result
