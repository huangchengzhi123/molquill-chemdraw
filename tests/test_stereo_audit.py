"""Small original molecules. No paper files, reference edits, or network calls."""

import hashlib

import numpy as np
import pytest
from molquill.crosscheck import References, crosscheck
from molquill.parity import check_local, wedge_sign
from molquill.pipeline import draw
from molquill.schema import Figure, Item
from molquill.stereocheck import difference
from molquill.verify import Mismatch
from rdkit import Chem


@pytest.mark.parametrize(
    "smiles",
    [
        "C[C@H](F)Cl",
        "CO[C@H](C)C/C=C/Cl",
        "C/C=C/C=C/C",
        "C/C(F)=C(/Br)I",
        r"F/C=C\C[C@@H](Br)I",
        "C[C@H]1CC[C@@H](Cl)CC1",
        "F[C@](Br)(Cl)I",
        "C[C@H](F)C([2H])(F)F",
        "[O-][N+](=O)c1ccccc1.Cl",
        "CC(=O)[CH]C",
        "[C@H](N)(C)C(=O)O",
    ],
)
def test_parity_is_independent_of_atom_numbering(smiles):
    m = Chem.MolFromSmiles(smiles)
    for i in range(min(4, m.GetNumAtoms())):
        order = np.roll(np.arange(m.GetNumAtoms())[::-1], i).tolist()
        another = Chem.MolToSmiles(Chem.RenumberAtoms(m, order), canonical=False)
        assert difference(smiles, another)["exact"]
    for atom in m.GetAtoms():
        if not atom.GetChiralTag():
            continue
        m2 = Chem.Mol(m)
        m2.GetAtomWithIdx(atom.GetIdx()).InvertChirality()
        Chem.AssignStereochemistry(m2, cleanIt=True, force=True)
        d = difference(smiles, Chem.MolToSmiles(m2, canonical=False))
        assert d["skeleton"] and not d["exact"]
        assert d["counts"]["tetrahedral_inverted"] == 1


@pytest.mark.parametrize(
    "observed,reason",
    [
        ("C[C@@H](F)C/C=C/Br", "tetrahedral_inverted"),
        ("CC(F)C/C=C/Br", "tetrahedral_missing"),
        ("C[C@H](F)CC=CBr", "double_missing"),
        (r"C[C@H](F)C/C=C\Br", "double_inverted"),
    ],
)
def test_stereo_only_error_does_not_pass_as_correct_formula(observed, reason):
    s = "C[C@H](F)C/C=C/Br"
    d = difference(s, observed)
    assert d["skeleton"] and not d["exact"]
    assert d["counts"][reason] == 1
    if reason.endswith("missing"):
        assert difference(observed, s)["counts"][reason.replace("missing", "added")] == 1


@pytest.mark.parametrize(
    "a,b",
    [
        ("[13CH3]O", "CO"),
        ("COC", "CCO"),
        ("C#CC", "C=CC"),
        ("C[NH3+]", "CN"),
        ("CCN.Cl", "CCN"),
        ("C[CH]C", "CCC"),
        ("F[CH2]O", "FCO.[Na+]"),
    ],
)
def test_chemistry_mismatch_is_distinct_from_stereo(a, b):
    d = difference(a, b)
    assert not d["skeleton"] and not d["exact"]
    assert d["issue"].startswith("connectivity")


def test_unspecified_is_never_completed_by_silence():
    d = difference("CC(Cl)C=CF", "FC=CC(Cl)C")
    assert d["exact"]
    assert d["counts"] == {"tetrahedral_retained_unknown": 1, "double_retained_unknown": 1}


@pytest.mark.parametrize(
    "bad",
    [
        "F/C=C",
        "CC/C",
        "F/C=C(/C)C",
        "F/C=C(/C)/Cl",
        "[C@H](C)(C)O",
        "CC |$alias$|",
        "CO text",
        "C" * 241,
    ],
)
def test_lossy_or_invalid_evidence_rejected(bad):
    with pytest.raises(ValueError):
        difference(bad, bad)


def test_remote_automorphisms_do_not_obscure_a_local_change():
    # >512 permutations of spectator methyls with no effect at the centre.
    chain = "CO[Si](C)(C)C(C)(C)C"
    s = f"Cl[C@H](C(C({chain}){chain})F)C({chain})CC{chain}"
    d = difference(s, s.replace("@", "@@"))
    assert d["counts"]["tetrahedral_inverted"] == 1
    assert not d["ambiguous_positions"]


def test_equivalent_ends_report_ambiguous_site():
    d = difference("CC(F)CC(F)C", "C[C@H](F)CC(F)C")
    assert d["skeleton"] and not d["exact"]
    assert d["counts"]["tetrahedral_added"] == 1
    assert d["ambiguous_positions"]


@pytest.mark.parametrize(
    "s,points",
    [
        ("C[C@H](F)Cl", [[0, 1], [0, 0], [-1, -1], [1, -1]]),
        ("C[C@](F)(Cl)Br", [[0, 1], [0, 0], [-1, -0.6], [1, -0.6], [1, 1]]),
    ],
)
def test_source_wedge_reversal_reflection_and_translation(s, points):
    mol = Chem.MolFromSmiles(s)
    xy = np.array(points, float)
    mark = (
        "wedge"
        if (wedge_sign(mol, xy, 1, 0, "wedge") < 0)
        == (mol.GetAtomWithIdx(1).GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW)
        else "hash"
    )
    flip = "hash" if mark == "wedge" else "wedge"
    assert not check_local(mol, xy * 3 + 42, [(1, 0, mark, 57)])["issues"]
    assert check_local(mol, xy, [(1, 0, flip, 57)])["issues"]
    assert check_local(mol, xy * [-1, 1], [(1, 0, mark, 57)])["issues"]
    assert not check_local(mol, xy * [-1, 1], [(1, 0, flip, 57)])["issues"]
    assert check_local(mol, np.zeros_like(xy), [(1, 0, mark, 57)])["issues"]


def test_ligand_half_planes_near_collinear_and_mirror():
    mol = Chem.MolFromSmiles("F/C=C/Cl")
    points = np.array([[-1, 1], [0, 0], [1, 0], [2, -1]], float)
    for xy in (points, points * [-1, 1], points + 5):
        c = check_local(mol, xy, [])
        assert not c["issues"] and c["double_bonds"][0]["consistent"]
    for y in [1, 0, -0.04]:
        points[-1, 1] = y
        assert check_local(mol, points, [])["issues"]


def test_post_export_reference_digest_and_formula_collision(tmp_path):
    d = tmp_path / "out"
    draw(Figure(molecules=[Item(smiles="C[C@H](F)Cl"), Item(smiles="CC")]), d, engine="portable")
    doc = (d / "figure.cdxml").read_bytes()
    evidence = dict(
        position=1, source="independent example 1", smiles="C[C@@H](F)Cl", formula="C2H4ClF"
    )
    refs = References(source_cdxml_sha256=hashlib.sha256(doc).hexdigest(), evidence=[evidence])
    result = crosscheck(d, refs)
    assert result["stereo_graph_positions_checked"] == 1
    assert result["discrepant_positions"] == [1] and result["unchecked_positions"] == [2]
    row = result["comparisons"][0]
    assert row["formula_match"] and row["structure_check"]["counts"]["tetrahedral_inverted"] == 1
    assert (d / "figure.cdxml").read_bytes() == doc
    bad = refs.model_copy(update={"source_cdxml_sha256": "0" * 64})
    with pytest.raises(Mismatch):
        crosscheck(d, bad)


def _xyz(smiles, *, reflect=False, planar=False):
    from rdkit.Chem import AllChem

    model = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(model, randomSeed=11) == 0
    conformer = model.GetConformer()
    for index, (x, y, z) in enumerate(conformer.GetPositions()):
        conformer.SetAtomPosition(index, (-x if reflect else x, y, 0 if planar else z))
    return Chem.MolToXYZBlock(model)


def test_all_atom_coordinates_are_checks_and_never_instructions(tmp_path):
    smiles = "C[C@H](F)[C@@H](Br)CC/C=C/Cl"
    folder = tmp_path / "export"
    draw(Figure(molecules=[Item(smiles=smiles)]), folder, "portable")
    original = (folder / "figure.cdxml").read_bytes()
    refs = References(
        source_cdxml_sha256=hashlib.sha256(original).hexdigest(),
        evidence=[
            dict(position=1, source="Independent model", xyz=_xyz(smiles)),
            dict(position=1, source="Reflected model", xyz=_xyz(smiles, reflect=True)),
        ],
    )
    report = crosscheck(folder, refs)
    same, other = report["comparisons"]
    assert same["match"] and "xyz" not in same
    assert same["coordinate_model"]["atom_count"] > 8
    assert not report["ok"] and report["mirror_positions"] == [1]
    assert report["discrepant_positions"] == [1]
    assert not other["match"]
    calc = other["structure_check"]
    assert calc["counts"] == {"double_correct": 1, "tetrahedral_inverted": 2}
    assert calc["mirror"]["assigned_tetrahedra"] == 2 and not calc["mirror"]["incomplete"]
    assert (folder / "figure.cdxml").read_bytes() == original


def test_mirror_does_not_cover_a_local_flip_or_an_alkene_change():
    s = "C[C@H](O)[C@@H](F)C/C=C/Cl"
    reflected = "C[C@@H](O)[C@H](F)C/C=C/Cl"
    assert difference(s, reflected)["mirror"]["assigned_tetrahedra"] == 2
    for wrong in (reflected.replace("/Cl", r"\Cl"), s.replace("@@", "@"), s.replace("@@", "")):
        assert "mirror" not in difference(s, wrong)
    assert difference("CC(F)[C@H](Cl)Br", "CC(F)[C@@H](Cl)Br")["mirror"]["incomplete"]
    assert "mirror" not in difference("C[C@H](Cl)[C@H](Cl)C", "C[C@@H](Cl)[C@@H](Cl)C")


@pytest.mark.parametrize(
    "bad",
    [
        "4\nmissing row\nC 0 0 0\nF 1 0 0\nH 0 1 0\n",
        "3\nbad element\nC 0 0 0\nLi 1 0 0\nH 0 1 0\n",
        "3\nNaN\nC nan 0 0\nC 1 1 1\nH 0 0 0\n",
        "3\nbad units\nC 0 0 0\nH 1 1 1\nH 1 1 1\n",
        "3\nno hydrogens\nC 0 0 0\nC 1.4 0 0\nO 2.8 0 0\n",
        "3\nbroken graph\nC 0 0 0\nC 10 10 10\nH 15 0 0\n",
    ],
)
def test_malformed_xyz_is_never_accepted_as_a_reference(bad):
    from molquill.evidence3d import infer_xyz

    with pytest.raises(ValueError):
        infer_xyz(bad)


def test_cartesian_reference_rejects_flattened_tetrahedron_and_missing_hydrogen():
    from molquill.evidence3d import infer_xyz

    text = _xyz("C[C@@H](F)Cl")
    with pytest.raises(ValueError):
        infer_xyz(_xyz("C[C@@H](F)Cl", planar=True))
    with pytest.raises(ValueError):
        infer_xyz("7\n" + "\n".join(text.splitlines()[1:-1]))
    with pytest.raises(ValueError):
        References(
            source_cdxml_sha256="a" * 64,
            evidence=[dict(position=1, source="mixed", smiles="C", xyz=text)],
        )


def test_racemate_hint_requires_a_single_clear_numbered_caption():
    from types import SimpleNamespace

    from molquill.printcheck import _racemate_labels
    from molquill.schema import Caption

    def hint(s, centres, err=0.13):
        records = [{} for _ in centres]
        trace = {}
        items = [
            (
                SimpleNamespace(
                    nodes=[SimpleNamespace(xy=np.array([x + a, 3.0 + a])) for a in [-1, 1]]
                ),
                None,
            )
            for x in centres
        ]
        read = [
            (Caption(text=s, at=[0.5, 0.53], size=1), dict(x0=4, x1=6, worst_error=err, origin=82))
        ]
        _racemate_labels(read, items, records, trace, np.array([10.0, 10.0]), 1.0)
        return records, trace

    rows, trace = hint("(~{±})-*{12a}", [2.0, 5.0])
    assert trace["racemate_positions"] == [2]
    assert not rows[0] and rows[1]["racemate_hint"]["compound"] == "12a"
    assert hint("rac-21", [5])[1]["racemate_positions"] == [1]
    assert hint("(~{±})-testinol B (*{230})", [5])[0][0]["racemate_hint"]["compound"] == "230"
    assert hint("(±)-compound (*{17a})", [4.8, 5.2])[1]["unlinked_racemate_labels"] == 1
    assert hint("(+)-compound (*{17a})", [5])[1] == {}
    assert hint("(±)-4", [4.8, 5.2])[1]["unlinked_racemate_labels"] == 1
    for s in ("(−)-21", "(+)-21", "±", "10 ± 2", "1 ± 2%", "(±)-3 equiv"):
        assert hint(s, [5])[1] == {}
    assert hint("(±)-7", [5], 0.44)[1]["unlinked_racemate_labels"] == 1


def test_racemate_hint_belongs_to_only_the_active_variant():
    from types import SimpleNamespace

    from molquill.printcheck import _racemate_labels

    items = [(SimpleNamespace(nodes=[SimpleNamespace(xy=np.ones(2))]), None)]
    rows = [
        dict(compound="6", racemate=True, origin=12),
        dict(compound="7", racemate=False, origin=13),
    ]
    for n in ("6", "7"):
        rec = dict(variant=dict(compound=n, rows=rows))
        _racemate_labels([], items, [rec], {}, np.ones(2), 1.0)
        assert ("racemate_hint" in rec) == (n == "6")


def test_racemate_review_survives_sdf_without_reversing_or_duplicating_the_drawing():
    import io

    from molquill.exchange import inventory

    one = "C[C@H](F)Cl"
    other = "C[C@@H](F)Cl"
    payload, rows = inventory(
        [Chem.MolFromSmiles(s) for s in (one, other)], reviewed=True, racemates=[1]
    )
    assert rows[0]["stereo_scope"] == "printed-racemate-review" and "stereo_scope" not in rows[1]
    with Chem.ForwardSDMolSupplier(io.BytesIO(payload)) as supplier:
        a, b = list(supplier)
        assert a.GetProp("MQ_STEREO_SCOPE") == "printed-racemate-review"
        assert not b.HasProp("MQ_STEREO_SCOPE")
        assert difference(one, Chem.MolToSmiles(a))["exact"]
        assert difference(other, Chem.MolToSmiles(b))["exact"]


def test_review_link_requires_an_unambiguous_drawn_site_in_the_verified_order():
    from molquill.crosscheck import _review_links

    change = difference("F/C=C/Cl", r"Cl/C=C\F")
    c = change["changes"][0]
    assert c["observed_atoms"] == [1, 2]
    group = {
        "smiles": change["observed"],
        "sites": [
            {"type": "tetrahedral", "canonical_atoms": [1]},
            {"type": "double", "canonical_atoms": [1, 2]},
        ],
    }
    _review_links(change, 1, [group])
    assert c["review"] == "stereo.html?mol=1&site=1"
    d = difference("C[C@H](F)CC(F)C", "CC(F)CC(F)C")
    assert d["changes"][0]["ambiguous_observed_atoms"]
    _review_links(d, 1, [dict(group, smiles=d["observed"])])
    assert "review" not in d["changes"][0]
    wrong = difference("F/C=C/Cl", r"Cl/C=C\F")
    _review_links(wrong, 1, [dict(group, smiles="F/C=C/Cl")])
    assert "review" not in wrong["changes"][0]


@pytest.mark.parametrize("hydrogen,remaining", [("[H]", False), ("[2H]", True)])
def test_sketch_to_canonical_indices_treats_isotopes_separately(hydrogen, remaining):
    from molquill.stereosites import _canonical_indices

    parser = Chem.SmilesParserParams()
    parser.removeHs = False
    mol = Chem.MolFromSmiles(hydrogen + "[C@](Cl)(F)C", parser)
    mapping = _canonical_indices(mol)
    assert (0 in mapping) == remaining
    canonical = Chem.MolFromSmiles(Chem.MolToSmiles(Chem.RemoveHs(mol)))
    assert len(mapping) == canonical.GetNumAtoms()
    for old, new in mapping.items():
        a, b = mol.GetAtomWithIdx(old), canonical.GetAtomWithIdx(new)
        assert (a.GetAtomicNum(), a.GetIsotope()) == (b.GetAtomicNum(), b.GetIsotope())
        assert a.HasProp("_CIPCode") == b.HasProp("_CIPCode")
        assert not a.HasProp("_mqSketchVertex")


def test_formula_only_does_not_count_as_structural_evidence(tmp_path):
    out = tmp_path / "two"
    draw(Figure(molecules=[Item(smiles="C[C@H](F)Cl"), Item(smiles="CC")]), out, engine="portable")
    references = References(
        source_cdxml_sha256=hashlib.sha256((out / "figure.cdxml").read_bytes()).hexdigest(),
        evidence=[
            dict(position=1, source="element analysis", formula="C2H4ClF"),
            dict(position=2, source="reference graph", smiles="CC"),
        ],
    )
    result = crosscheck(out, references)
    assert result["ok"] and result["unchecked_positions"] == []
    assert result["stereo_graph_positions_unchecked"] == [1]


def test_review_flags_survive_2d_relayout_without_reassigning_atoms():
    import io

    from molquill.exchange import inventory
    from molquill.stereosites import review_flags

    flags = review_flags(
        [
            {"position": 1, "sites": []},
            {
                "position": 2,
                "sites": [
                    dict(
                        specified=True,
                        evidence="inside_angle",
                        printed=dict(match=False, printed="S", computed="R"),
                    )
                ],
            },
            {"position": 3, "sites": [dict(specified=False, evidence="wavy")]},
            {
                "position": 4,
                "sites": [dict(specified=True, evidence="projection")],
                "short_bridges": [dict(path_order="review")],
            },
        ]
    )
    assert [x["position"] for x in flags] == [2, 3, 4]
    assert flags[0]["conflicts"] == [
        {"printed": "S", "computed": "R", "review": "stereo.html?mol=2&site=0"}
    ]
    assert flags[2]["flags"] == ["bridge-order", "projection"]
    refs = ["CCC", "C[C@H](F)Cl", "CC(F)Cl"]
    payload, rows = inventory(
        [Chem.MolFromSmiles(t) for t in refs], reviewed=True, stereo_review=flags[:2]
    )
    assert "stereo_review" not in rows[0]
    with Chem.ForwardSDMolSupplier(io.BytesIO(payload)) as stream:
        a, b, c = list(stream)
    assert not a.HasProp("MQ_STEREO_REVIEW")
    assert b.GetProp("MQ_STEREO_REVIEW") == "inside-angle,printed-cip-conflict"
    assert c.GetProp("MQ_STEREO_REVIEW") == "unspecified,wavy"
    assert [Chem.MolToSmiles(m) for m in (a, b, c)] == refs


@pytest.mark.parametrize(
    ("row", "label"),
    [
        (
            dict(
                compound="18b",
                assignment="Bn",
                rows=[dict(compound="18a", group="Me"), dict(compound="18b", group="Bn")],
            ),
            "18b (R=Bn)",
        ),
        (
            dict(compound="36", rows=[dict(compound="36", groups={"2": "Me", "1": "H"})]),
            "36 (R1=H, R2=Me)",
        ),
        (dict(compound="10-exo", rows=[dict(compound="10-exo")]), "10-exo"),
    ],
)
def test_variant_label_follows_only_the_assigned_sdf_record(row, label):
    import io

    from molquill.exchange import inventory
    from molquill.stereosites import variant_name

    assert variant_name(row) == label
    payload, records = inventory(
        [Chem.MolFromSmiles("CC"), Chem.MolFromSmiles("CN(C)Cc1ccccc1")],
        variants=[dict(position=2, name=label)],
    )
    with Chem.ForwardSDMolSupplier(io.BytesIO(payload)) as stream:
        a, b = list(stream)
    assert not a.HasProp("MQ_VARIANT") and "variant" not in records[0]
    assert b.GetProp("MQ_VARIANT") == records[1]["variant"] == label
    with pytest.raises(ValueError, match="unique"):
        variant_name(dict(row, rows=row["rows"] * 2))


def test_mixed_variant_label_and_active_group_are_rejected():
    from molquill.stereosites import variant_name

    row = dict(compound="18b", assignment="Bn", rows=[dict(compound="18b", group="Me")])
    with pytest.raises(ValueError, match="disagree"):
        variant_name(row)


def _peer_row(number, text):
    from molquill.stereocheck import positions

    smiles = Chem.MolToSmiles(Chem.MolFromSmiles(text))
    marks = positions(Chem.MolFromSmiles(smiles))
    sites = [
        {"type": t, "canonical_atoms": ids, "specified": sign is not None}
        for (t, *ids), sign in reversed(marks.items())
    ]
    return {"position": number, "smiles": smiles, "sites": sites}


@pytest.mark.parametrize(
    "left, opposite, unspecified",
    [
        ("C[C@H](F)Cl", "C[C@@H](F)Cl", "CC(F)Cl"),
        ("F/C=C/Cl", r"Cl/C=C\F", "FC=CCl"),
    ],
)
def test_corresponding_sites_preserve_opposition_and_unknown(left, opposite, unspecified):
    from collections import Counter

    from molquill.stereosites import _link_corresponding_sites

    rows = [_peer_row(i, s) for i, s in enumerate((left, opposite, unspecified, left), 1)]
    counts = Counter()
    _link_corresponding_sites(rows, counts)
    assert counts == {"linked_sites": 4}
    assert [s["relation"] for s in rows[0]["sites"][0]["counterparts"]] == [
        "opposite",
        "only_here",
        "same",
    ]
    other = rows[2]["sites"][0]
    assert not other["specified"] and "cip" not in other
    assert other["counterparts"][0] == {"position": 1, "site": 0, "relation": "only_there"}


def test_corresponding_sites_do_not_pair_by_formula_or_ambiguous_symmetry():
    from collections import Counter

    from molquill.stereosites import _link_corresponding_sites

    a, b = "C[C@H](F)[C@@H](F)C", "C[C@H](F)[C@H](F)C"
    structures = [a, b, "C[C@H](F)CCC", "CC[C@H](C)CF"]
    rows = [_peer_row(i, s) for i, s in enumerate(structures, 1)]
    _link_corresponding_sites(rows, Counter())
    assert all("counterparts" not in q for r in rows for q in r["sites"])


def test_corresponding_site_link_uses_canonical_atoms_not_site_list_order():
    from collections import Counter

    from molquill.stereosites import _link_corresponding_sites

    a, b = "C[C@H](Cl)C[C@@H](F)C", "C[C@H](Cl)CC(F)C"
    first, second = _peer_row(1, a), _peer_row(2, b)
    second["sites"].reverse()
    _link_corresponding_sites([first, second], Counter())
    assert len(first["sites"]) == 2
    for q in first["sites"]:
        (link,) = q["counterparts"]
        other = second["sites"][link["site"]]
        assert link["relation"] == ("same" if other["specified"] else "only_here")
        assert other["counterparts"][0]["site"] == first["sites"].index(q)


@pytest.mark.parametrize(
    "ref, observed, changes, same_formula",
    [
        ("CC=C(F)CCCl", "C=CC(F)CCCl", 2, True),
        ("CC(=O)CCO", "C=C(O)CCO", 2, True),
        ("C#CCl", "C=CCl", 1, False),
    ],
)
def test_bond_order_diagnostics_do_not_accept_double_bond_migration(
    ref, observed, changes, same_formula
):
    from molquill.crosscheck import _review_links

    audit = difference(ref, observed)
    assert not audit["skeleton"] and not audit["exact"]
    order = audit["bond_order_check"]
    assert order["same_formula"] == same_formula
    assert not order["ambiguous"]
    assert len(order["changes"]) == order["minimum_changed_bonds"] == changes
    original = Chem.MolFromSmiles(audit["expected"])
    candidate = Chem.MolFromSmiles(audit["observed"])
    assert original is not None and candidate is not None
    for row in order["changes"]:
        assert (
            row["expected_order"]
            == original.GetBondBetweenAtoms(*row["reference_atoms"]).GetBondTypeAsDouble()
        )
        assert (
            row["observed_order"]
            == candidate.GetBondBetweenAtoms(*row["observed_atoms"]).GetBondTypeAsDouble()
        )
        assert row["expected_order"] != row["observed_order"]
    # Only the first bond is physically visible in this synthetic record.
    key = "-".join(map(str, order["changes"][0]["observed_atoms"]))
    sheet = {"smiles": audit["observed"], "visible_bonds": {key: [[0, 0], [1, 0]]}}
    _review_links(audit, 1, [sheet])
    assert order["changes"][0]["review"] == f"stereo.html?mol=1&bond={key}"
    assert all("review" not in r for r in order["changes"][1:])


@pytest.mark.parametrize(
    "reference, candidate",
    [
        ("CC(C)O", "CCCO"),
        ("CCO", "C[13CH2]O"),
        ("CC[NH3+]", "CCN"),
        ("COC1=CC=CC=C1", "COc1ccccc1"),
        ("FC=CO", "F/C=C/O"),
    ],
)
def test_bond_order_review_rejects_unrelated_changes(reference, candidate):
    assert "bond_order_check" not in difference(reference, candidate)


def test_symmetric_edit_does_not_create_a_spurious_link():
    result = difference("C1=CCCCC1", "C1CCCCC1")
    assert not result["exact"]
    diagnosis = result["bond_order_check"]
    assert diagnosis["ambiguous"]
    assert diagnosis["minimum_changed_bonds"] == 1
    assert "changes" not in diagnosis


def test_spectator_methyl_symmetry_cannot_hide_a_moved_double_bond():
    # Four trimethylsilyl groups admit 6**4 permutations of remote methyls.
    # The change itself has a single correspondence.
    tail = "C(O[Si](C)(C)C)" * 4 + "C#N"
    ref, observed = "CC=C" + tail, "C=CC" + tail
    for left, right in [(ref, observed), (observed, ref)]:
        order = difference(left, right)["bond_order_check"]
        assert order["same_formula"] and not order["ambiguous"]
        assert order["minimum_changed_bonds"] == len(order["changes"]) == 2
        assert {c["expected_order"] for c in order["changes"]} == {1, 2}
    # Two methyl ends at the edited alkene remain alternative matches.
    twin = difference("CC(C)=C" + tail, "C=C(C)C" + tail)["bond_order_check"]
    assert twin["ambiguous"] and "changes" not in twin
