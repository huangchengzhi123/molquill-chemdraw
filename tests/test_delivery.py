import json
import os
import tempfile
from pathlib import Path
from xml.etree import ElementTree as ET

import pytest
from molquill import native
from molquill.cli import main
from molquill.pipeline import check_folder, draw, plan
from molquill.readers import compare_file, read_spec
from molquill.schema import Figure, Item
from molquill.verify import Mismatch, decode, load_xml
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = sorted((ROOT / "examples").glob("*.*"))


@pytest.mark.parametrize("example", EXAMPLES, ids=lambda p: p.name)
def test_portable_examples(tmp_path, example):
    spec = read_spec(example)
    out = tmp_path / "output"
    result = draw(spec, out, "portable", 740)
    assert result["ok"] and result["engine"] == "portable"
    assert {f.name for f in out.iterdir()} == {
        "figure.cdxml",
        "source.json",
        "figure.svg",
        "figure.png",
        "report.json",
    }
    assert check_folder(out)["hashes_checked"] == 4
    assert read_spec(out / "source.json") == spec
    doc = ET.parse(out / "figure.cdxml")
    assert len(doc.findall("./page/fragment")) == result["structures"]
    assert (out / "figure.png").read_bytes().startswith(b"\x89PNG")
    assert result["checks"]["preview"]["ink_margin_px"] > 1
    if result["structures"]:
        assert len(read_spec(out / "figure.cdxml").items()) == result["structures"]


@pytest.mark.native
@pytest.mark.skipif(
    os.environ.get("MOLQUILL_TEST_NATIVE") != "1",
    reason="Requires opt-in and idle licensed desktop",
)
@pytest.mark.parametrize("example", EXAMPLES, ids=lambda p: p.name)
def test_native_examples(tmp_path, example):
    spec = read_spec(example)
    out = tmp_path / "native"
    result = draw(spec, out, "native", 980)
    assert result["engine"] == "native"
    checks = result["checks"]["native"]
    assert checks["structures"] == result["structures"]
    assert "ChemDraw" in checks["program"]
    assert checks["reaction_arrows"] == len(spec.steps or [])
    if result["structures"] == 1:
        assert checks["mol_graph_check"]
    assert check_folder(out)["hashes_checked"] == 5


def test_no_source_modification_or_overwrite(tmp_path):
    src = tmp_path / "demo.csv"
    data = "name,label\n咖啡因,Caffeine\n".encode()
    src.write_bytes(data)
    out = tmp_path / "existing"
    out.mkdir()
    (out / "figure.png").write_bytes(b"mine")
    with pytest.raises(FileExistsError):
        draw(read_spec(src), out, "portable")
    assert src.read_bytes() == data
    assert (out / "figure.png").read_bytes() == b"mine"


def test_manifest_detects_changes(tmp_path):
    out = tmp_path / "figure"
    draw(Figure(molecules=[Item(name="aspirin")]), out, "portable", 500)
    with (out / "figure.cdxml").open("ab") as f:
        f.write(b" ")
    with pytest.raises(Mismatch, match="differs"):
        check_folder(out)


def test_audit_accepts_reordering_and_detects_stereo_charge_and_counts(tmp_path, capsys):
    reference = tmp_path / "source.json"
    salt = "CC(=O)[O-].[Na+]"
    lactic = "C[C@H](O)C(=O)O"

    def spec(*seq):
        return Figure(molecules=[Item(smiles=s) for s in seq])

    reference.write_text(spec(salt, lactic, lactic).model_dump_json(), encoding="utf-8")
    edited = tmp_path / "edited.cdxml"
    edited.write_bytes(plan(spec(lactic, salt, lactic))[2])
    assert main(["audit", str(edited), "--against", str(reference)]) == 0
    assert json.loads(capsys.readouterr().out)["matched_graphs"] == 3
    for wrong in (
        spec(salt, lactic),
        spec(salt, lactic, lactic.replace("@", "@@")),
        spec("CC(=O)O", lactic, lactic),
    ):
        edited.write_bytes(plan(wrong)[2])
        with pytest.raises(Mismatch, match="inventory differs"):
            compare_file(edited, reference)
    reference.write_text('{"molecules":[{"formula":"C3H6O3"}]}', encoding="utf-8")
    with pytest.raises(ValueError, match="Text-only"):
        compare_file(edited, reference)


def test_no_silent_absolute_chirality_assignment():
    m = Chem.MolFromSmiles("C[C@H](O)C(=O)O")
    m.SetIntProp("_MolFileChiralFlag", 0)
    with pytest.raises(ValueError, match="absolute flag"):
        plan(Figure(molecules=[Item(molblock=Chem.MolToMolBlock(m))]))
    m.SetIntProp("_MolFileChiralFlag", 1)
    assert "@" in plan(Figure(molecules=[Item(molblock=Chem.MolToMolBlock(m))]))[0][0].expected
    with pytest.raises(ValueError, match="stereocentre"):
        plan(Figure(molecules=[Item(smiles="C[C@H](C)O")]))


def test_auto_and_native_do_not_touch_active_instance(tmp_path, monkeypatch):
    monkeypatch.setattr(native, "availability", lambda: (False, "busy"))
    monkeypatch.setattr(native, "export", lambda *_: pytest.fail("must not launch"))
    spec = Figure(molecules=[Item(smiles="CCO")])
    default = draw(spec, tmp_path / "default", pixels=490)
    assert default["engine"] == "portable" and "busy" in default["warnings"][-1]
    with pytest.raises(RuntimeError, match="busy"):
        draw(spec, tmp_path / "must", "native")
    assert not (tmp_path / "must").exists()


def test_failed_native_check_never_delivers(tmp_path, monkeypatch):
    monkeypatch.setattr(native, "availability", lambda: (True, "ready"))

    def corrupt(folder, single):
        assert single
        (folder / "reopened.cdxml").write_bytes(b"<CDXML><page/></CDXML>")

    monkeypatch.setattr(native, "export", corrupt)
    with pytest.raises(Mismatch, match="identity"):
        draw(Figure(molecules=[Item(smiles="C#N")]), tmp_path / "bad", "native")
    assert not (tmp_path / "bad").exists()


@pytest.mark.parametrize("ext,field,sep", [("csv", "smiles", ","), ("tsv", "smiles", "\t")])
def test_table_bom(tmp_path, ext, field, sep):
    src = tmp_path / ("t." + ext)
    src.write_text(f"{field}{sep}label\nCCO{sep}乙醇\nC{sep}Methane\n", encoding="utf-8-sig")
    spec = read_spec(src)
    assert spec.items()[0].label == "乙醇"
    assert len(plan(spec)[0]) == 2


def test_sdf_mol_and_keep_2d(tmp_path):
    from rdkit.Chem import rdDepictor

    path = tmp_path / "structures.sdf"
    with Chem.SDWriter(str(path)) as writer:
        for s in ["F/C=C/F", "N[C@@H](C)C(=O)O"]:
            m = Chem.MolFromSmiles(s)
            rdDepictor.Compute2DCoords(m)
            m.SetIntProp("_MolFileChiralFlag", 1)
            m.SetProp("_Name", s)
            writer.write(m)
    e = plan(read_spec(path))[0]
    assert [x.item.label for x in e] == ["F/C=C/F", "N[C@@H](C)C(=O)O"]
    mol = tmp_path / "structure.mol"
    mol.write_text(Chem.MolToMolBlock(m), encoding="utf-8")
    spec = read_spec(mol)
    spec.molecules[0].keep_2d = True
    assert plan(spec)[0][0].geometry["layout"] == "source-2d"


def test_special_text_escaped(tmp_path):
    item = Item(smiles="C", label="<A & B>", note="Q 'a' ~ (0.2%)")
    spec = Figure(molecules=[item], title="x < y & z")
    draw(spec, tmp_path / "escape", "portable", 650)
    for suffix in (".cdxml", ".svg"):
        data = (tmp_path / "escape" / ("figure" + suffix)).read_bytes()
        assert b"&lt;" in data and b"&amp;" in data
        ET.fromstring(data)


@pytest.mark.parametrize(
    "fields",
    [
        {"molecules": []},
        {"molecules": [{"smiles": "CC", "name": "Hexane"}]},
        {"molecules": [{"file": "some_file.mol"}]},
        {"molecules": [{"name": "乙醇", "cyclic": True}]},
        {"molecules": [{"name": "乙醇", "label": "x\ny"}]},
        {"molecules": [{"name": "Water"}], "columns": 0},
        {"molecules": [{"name": "Water"}], "highlight_changes": True},
        {"molecules": [{"name": "Water"}], "postprocess": "command"},
        {"molecules": [{"name": "Caffeine", "highlight": "c1ccccc1"}], "style": "journal"},
        {"molecules": [{"name": "Water"}] * 49},
    ],
)
def test_invalid_spec(fields):
    with pytest.raises(ValueError):
        Figure.model_validate(fields)


def test_no_untrusted_entities():
    with pytest.raises(ValueError):
        load_xml(b'<!DOCTYPE CDXML [<!ENTITY example "text">]><CDXML/>')
    with pytest.raises(ValueError):
        decode(b"<not_a_drawing/>")


@pytest.mark.parametrize("error", [None, RuntimeError, KeyboardInterrupt])
def test_trial_cleans_partially_written_cases(tmp_path, monkeypatch, error):
    from molquill import cli
    from trial import run

    keep = tmp_path / "keep"
    keep.write_bytes(b"original")
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))

    def interrupted(args):
        assert args.out.parent.parent == tmp_path
        args.out.mkdir()
        (args.out / "partial.png").write_bytes(b"ink")
        if error:
            raise error()
        return {"ok": False, "status": "review-required", "path": str(args.out)}

    monkeypatch.setattr(cli, "execute", interrupted)
    if error:
        with pytest.raises(error):
            run(["draw", "--name", "aspirin"])
    else:
        result = run(["draw", "--name", "aspirin"])
        assert not result["ok"] and result["output_bytes_removed"] == 3
        assert "path" not in result
    assert list(tmp_path.iterdir()) == [keep] and keep.read_bytes() == b"original"


def test_trial_never_writes_a_user_destination(tmp_path, monkeypatch):
    from trial import run

    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    for flag in ("--out", "-o", "--ou"):
        with pytest.raises(ValueError, match="Omit --out"):
            run(["draw", "--name", "aspirin", flag, str(tmp_path / "keep")])
        assert not list(tmp_path.iterdir())


def test_cli(tmp_path, capsys):
    dest = tmp_path / "中文 draft"
    assert (
        main(
            [
                "draw",
                "--name",
                "咖啡因",
                "--out",
                str(dest),
                "--engine",
                "portable",
                "--pixels",
                "560",
            ]
        )
        == 0
    )
    assert json.loads(capsys.readouterr().out)["structures"] == 1
    assert main(["check", str(dest)]) == 0
    assert json.loads(capsys.readouterr().out)["ok"]
    assert main(["plan", "--formula", "C2H6O"]) == 0
    assert json.loads(capsys.readouterr().out)["entries"][0]["source"] == "typeset text"
    assert main(["plan", "--name", "unlisted-example"]) == 2
    assert not json.loads(capsys.readouterr().err)["ok"]


def test_reject_bad_alignment_or_highlight():
    item = Item(smiles="CCO")
    for spec in (
        Figure(molecules=[item], align="c1ccccc1"),
        Figure(molecules=[Item(smiles="CCO", highlight="Cl")]),
    ):
        with pytest.raises(ValueError):
            plan(spec)


def test_public_lookup_requires_its_own_call(monkeypatch):
    from molquill import online

    def fail(*args, **kwargs):
        pytest.fail("unexpected network request")

    monkeypatch.setattr(online, "urlopen", fail)
    with pytest.raises(ValueError):
        plan(Figure(molecules=[Item(name="this name is not in the offline table")]))


def test_owned_trial_recovers_after_forced_exit_only(tmp_path, monkeypatch):
    """Use a real subprocess so the owner cannot run any finally blocks."""
    import os
    import subprocess
    import sys

    from molquill import scratch

    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    env = {**os.environ, "PYTHONPATH": str(Path(scratch.__file__).parents[1])}
    child = r"""
import os, tempfile, sys
from molquill.scratch import temporary, trial_workspace
tempfile.tempdir = sys.argv[1]
with trial_workspace() as here, temporary(prefix="mq-replica-") as nested:
    (here / "case").mkdir()
    (here / "case" / "partial.png").write_bytes(b"partial")
    assert os.path.dirname(nested)==str(here)
    print(here,flush=True)
    os._exit(42)
"""
    result = subprocess.run(
        [sys.executable, "-B", "-c", child, str(tmp_path)],
        capture_output=True,
        text=True,
        env=env,
        timeout=30,
    )
    assert result.returncode == 42, result.stderr
    abandoned = Path(result.stdout.strip())
    assert abandoned.parent == tmp_path and (abandoned / "case" / "partial.png").is_file()
    unowned = tmp_path / "mq-trial-abcdefgh"
    unowned.mkdir()
    (unowned / "case").mkdir()
    (unowned / "case" / "original").write_bytes(b"keep")
    with scratch.trial_workspace() as active:
        assert not abandoned.exists()
        with scratch.temporary() as path:
            assert Path(path).parent == active
            with scratch.trial_workspace():
                assert active.exists() and Path(path).exists()
    assert (unowned / "case" / "original").read_bytes() == b"keep"
    assert list(tmp_path.iterdir()) == [unowned]


@pytest.mark.parametrize(
    ("ends", "timeout", "expected"), [(0, 90, 0), (37, 90, 37), (300, 90, 75), (300, 5, 5)]
)
def test_native_post_export_grace_is_bounded_and_never_touches_a_document(
    monkeypatch, ends, timeout, expected
):
    from types import SimpleNamespace

    clock = [0.0]

    def delay(seconds):
        assert 0 < seconds <= 1.2
        clock[0] += seconds

    monkeypatch.setattr(native, "time", SimpleNamespace(monotonic=lambda: clock[0], sleep=delay))
    monkeypatch.setattr(native, "_busy", lambda: clock[0] < ends)
    native._wait_after_export(timeout)
    assert expected <= clock[0] < expected + 1.21


def test_trial_rejects_a_mirror_and_ez_change_without_retaining_the_sheet(tmp_path, monkeypatch):
    from trial import run

    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    sm = "C[C@H](O)/C=C/C"
    args = ["draw", "--smiles", sm, "--pixels", "740"]
    result = run([*args, "--verify-sdf"])
    sheet = result["chemical_checks"]["primary"]
    assert result["ok"] and result["coverage"]["graph_positions_unchecked"] == 1
    assert sheet["sdf_records"] == sheet["molfile_inchi_checks"] == 1
    assert sheet["evidence"] is None and sheet["sdf_bytes_in_memory"] > 0
    assert not list(tmp_path.iterdir())
    doc = tmp_path / "independent.json"
    for other, same, mirror in (
        (sm, True, []),
        (sm.replace("@", "@@"), False, [1]),
        (sm.replace("/C=C/", "/C=C\\"), False, []),
        ("C[C@H](O)C=CC", False, []),
        ("C[C@H](O)CC=C", False, []),
        ("C[C@H](O)/C=C/CC", False, []),
    ):
        binding = {
            "source_cdxml_sha256": sheet["source_cdxml_sha256"],
            "evidence": [{"position": 1, "source": "test control", "smiles": other}],
        }
        data = json.dumps(binding).encode()
        doc.write_bytes(data)
        result = run([*args, "--against", str(doc)])
        assert result["ok"] == same
        assert result["coverage"]["graph_positions_compared"] == 1
        evidence = result["chemical_checks"]["primary"]["evidence"]
        assert evidence["discrepant_positions"] == ([] if same else [1])
        assert evidence["mirror_positions"] == mirror
        if other == "C[C@H](O)CC=C":
            assert evidence["bond_order_discrepancies"] == [1]
            (diagnostic,) = evidence["bond_order_checks"]
            assert diagnostic["same_formula"] and not diagnostic["ambiguous"]
            assert diagnostic["minimum_changed_bonds"] == len(diagnostic["changes"]) == 2
            assert "stereo.html" not in json.dumps(diagnostic)
        else:
            assert not evidence["bond_order_discrepancies"]
        assert list(tmp_path.iterdir()) == [doc] and doc.read_bytes() == data


def test_trial_cannot_rebind_evidence_or_count_a_formula_as_a_graph(tmp_path, monkeypatch):
    from trial import run

    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    args = ["draw", "--smiles", "CCC", "--pixels", "740"]
    doc = tmp_path / "ion.json"
    first = run([*args, "--verify-sdf"])["chemical_checks"]["primary"]
    binding = {
        "source_cdxml_sha256": first["source_cdxml_sha256"],
        "evidence": [{"position": 1, "source": "test control", "formula": "C3H8"}],
    }
    doc.write_text(json.dumps(binding), "utf8")
    result = run([*args, "--against", str(doc)])
    assert result["ok"] and result["coverage"]["graph_positions_compared"] == 0
    assert result["coverage"]["graph_positions_unchecked"] == 1
    with pytest.raises(Mismatch, match="another CDXML"):
        run(["draw", "--smiles", "CCCC", "--against", str(doc)])
    with pytest.raises(ValueError, match="without a second sheet"):
        run([*args, "--against-variant", str(doc)])
    with pytest.raises(ValueError, match="one evidence"):
        run([*args, "--against", str(doc), "--against", str(doc)])
    assert list(tmp_path.iterdir()) == [doc]


def test_trial_coverage_uses_primary_for_shared_positions():
    from trial import _coverage

    sheets = {
        "primary": {"sdf_records": 3, "evidence": {"stereo_graph_positions_unchecked": [1]}},
        "variant-2": {
            "sdf_records": 3,
            "variants": [{"position": 2}, {"position": 3}],
            "evidence": {"stereo_graph_positions_unchecked": [2]},
        },
    }
    result = _coverage(sheets)
    assert result["counted_positions"] == 5
    assert result["graph_positions_compared"] == 3
    assert result["graph_positions_unchecked"] == 2
