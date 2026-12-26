"""Synthetic controls for abbreviated attachments, bridges and printed stereo."""

from types import SimpleNamespace

import numpy as np
import pytest
from molquill.abbreviations import PATTERNS
from molquill.cageink import Repair
from molquill.chairs import foreground
from molquill.chemistry import equivalent_ligand
from molquill.crossings import _behind
from molquill.elbows import elbows
from molquill.ink import Stroke
from molquill.inkgraph import Node, Sketch
from molquill.landmarks import _isolate_ridge
from molquill.pixels import Part
from molquill.rastergraph import Token, _attach
from molquill.stereocheck import difference
from molquill.stereosites import _inside_angle
from PIL import Image, ImageDraw
from rdkit import Chem


def line(a, b, kind="plain", idx=1):
    return Stroke((idx,), np.asarray(a, float), np.asarray(b, float), "#000000", 0.05, 0.05, kind)


def test_explicit_terminal_imine_hydrogen_is_not_a_new_heavy_atom():
    plain = "CC(OC)=N"
    e = "C/C(OC)=N/[H]"
    z = r"C/C(OC)=N\[H]"
    assert difference(plain, e)["counts"] == {"double_added": 1}
    assert difference(e, plain)["counts"] == {"double_missing": 1}
    assert difference(e, z)["counts"] == {"double_inverted": 1}
    assert not difference(plain, e.replace("[H]", "[2H]"))["skeleton"]


@pytest.mark.parametrize(
    "printed,tail,head",
    [
        ("CN", "C#N", "[N+]#[C-]"),
        ("NC", "[N+]#[C-]", "C#N"),
        ("NCS", "N=C=S", "SC#N"),
        ("SCN", "SC#N", "N=C=S"),
    ],
)
def test_direction_of_abbreviation_changes_bonded_atom(printed, tail, head):
    start = np.array([0.0, 0.0])
    end = np.array([0.47 * (len(printed) - 1), 0.0])
    token = Token([SimpleNamespace(mark=SimpleNamespace(idx=42))], printed, printed, [start, end])
    for i, origin, delta, expected in (
        (0, start, [-1.0, 0.0], tail),
        (1, end, [1.0, 0.0], head),
        (1, end, [0.0, -1.0], head),
        (0, start, [0.0, 1.0], tail),
    ):
        d = np.array(delta)
        nodes, refs, _ = _attach([line(origin + d, origin + 0.32 * d)], [token])
        assert len(refs) == 1
        assert nodes[1].glyph == 42
        assert PATTERNS[nodes[1].label] == expected, i
        assert difference("CC" + expected, "CC" + PATTERNS[nodes[1].label])["exact"]
    assert not difference("CC" + tail, "CC" + head)["skeleton"]


def test_centered_nitrile_without_bonded_end_is_not_guessed():
    p = np.array([0.0, 0.0])
    t = Token(
        [SimpleNamespace(mark=SimpleNamespace(idx=1))],
        "CN",
        "CN",
        [np.array([-0.15, 0.0]), np.array([0.15, 0.0])],
    )
    with pytest.raises(ValueError, match="bonded letter"):
        _attach([line(p + [0, 1], p + [0, 0.33])], [t])


@pytest.mark.parametrize(
    "separate,both,expected", [(False, False, 1), (True, False, None), (False, True, None)]
)
def test_token_identity_precedes_alternate_anchor_positions(separate, both, expected):
    nodes = [
        Node(np.array([a, 0.0]), "Me", glyph=g) for a, g in [(0.0, 1), (0.49, 2 if separate else 1)]
    ]
    nodes[1].edges = [(9, None)]
    if both:
        nodes[0].edges = [(8, None)]
    repair = Repair(nodes, [], [], [], [], None, 100)
    assert repair.substituent(np.array([1.44, 0.0]), "Me", 1.98) == expected


def test_stereochemical_warning_uses_the_angle_at_the_marked_vertex():
    m = Chem.MolFromSmiles("C[C@H](Br)F")
    v = m.GetAtomWithIdx(1)
    xy = np.array([[-1.0, 0.4], [0.0, 0.0], [0.0, 1.0], [1.0, 0.4]])
    for sign in (1, -1):
        for angle in (0, 0.41, 1.88):
            c, s = np.cos(angle), np.sin(angle)
            coords = xy @ np.array([[c, -s], [sign * s, sign * c]]) + [5.0, 8.0]
            assert _inside_angle(v, coords, [dict(target=2)])
            assert not _inside_angle(v, coords, [dict(target=3)])
            assert not _inside_angle(v, coords, [dict(target=2), dict(target=3)])
    xy[2, 1] = -1
    assert not _inside_angle(v, xy, [dict(target=2)])
    ring = Chem.MolFromSmiles("C1[C@H](Br)C(F)CC1")
    assert not _inside_angle(ring.GetAtomWithIdx(1), -xy, [dict(target=2)])


def test_isotopes_and_unequal_esters_make_different_ligands():
    for side, want in [("C(=O)OC", True), ("C(=O)OCC", False), ("C(=O)O[13CH3]", False)]:
        m = Chem.MolFromSmiles(f"C1(C(=O)OC)({side})CC(O)CC1")
        assert equivalent_ligand(m, 0, 1) == want
        assert not equivalent_ligand(m, 0, m.GetNumAtoms() - 1)


def test_chair_depth_requires_both_inward_flares_and_an_oxygen():
    p = np.array(
        [[1.23, -0.20], [0.47, 0.48], [-0.47, 0.12], [-1.23, 0.20], [-0.47, -0.48], [0.47, -0.12]]
    )
    nodes = [Node(q, "O" if i == 5 else "C") for i, q in enumerate(p)]
    edges = []

    def add(i, j, kind):
        e = line(nodes[i].xy, nodes[j].xy, kind, len(edges))
        nodes[i].edges.append((j, e))
        nodes[j].edges.append((i, e))
        edges.append((i, j, e))

    for i, j, kind in [
        (0, 1, "wedge"),
        (1, 2, "bold"),
        (3, 2, "wedge"),
        (3, 4, "plain"),
        (4, 5, "plain"),
        (5, 0, "plain"),
    ]:
        add(i, j, kind)
    for i in range(5):
        nodes.append(Node(p[i] + [0.0, 1 if i % 2 else -1]))
        add(i, len(nodes) - 1, "plain")
    sk = Sketch(nodes, edges, [], [], [], 0.06)
    assert foreground(sk) == {frozenset(range(6)): [0, 1, 2]}
    edges[2] = (2, 3, edges[2][2])
    assert not foreground(sk)
    edges[2] = (3, 2, edges[2][2])
    nodes[5].label = "C"
    assert not foreground(sk)
    nodes[5].label = "O"
    edges[1][2].kind = "plain"
    assert not foreground(sk)


def test_crossing_needs_a_gap_two_distal_attachments_and_no_intersection_vertex():
    front = line((-1.0, 0.0), (1.0, 0.0))
    rear = [line((0.0, 0.65), (0.0, 0.14)), line((0.0, -0.65), (0.0, -0.14))]
    connected = [line((0.0, 0.65), (1.0, 1.0)), line((0.0, -0.65), (1.0, -1.0))]
    assert _behind(front, rear + connected)
    assert not _behind(front, rear + connected[:1])
    assert not _behind(front, rear + connected + [line((0.0, 0.14), (0.64, 0.31))])
    rear[1].a[0] = 0.16
    assert not _behind(front, rear + connected)


@pytest.mark.parametrize("backwards", [True, False])
def test_a_clipped_taper_is_distinct_from_the_adjacent_ridge(backwards):
    t = np.linspace(0, 1, 82)
    side = np.arange(-40, 41)[None, :]
    strip = (abs(side) < (0.039 + 0.065 * t[:, None]) * 100) & (t[:, None] < 0.81)
    other = (side > 19) & (side < 25)
    carbon, bromine = Node(np.zeros(2)), Node(np.ones(2), "Br", spelling="Br")
    args = (bromine, carbon) if backwards else (carbon, bromine)
    result = _isolate_ridge((strip | other)[:: -1 if backwards else 1], t, *args, {})
    assert result and result[:2] == ("wedge", backwards)
    parallel = (abs(side) <= 3) | other
    assert not _isolate_ridge(np.repeat(parallel, len(t), axis=0), t, *args, {})


@pytest.mark.parametrize("turns", range(4))
@pytest.mark.parametrize("tip", ["filled", "flat", "decoy"])
def test_elbow_arrow_has_one_editable_head_and_no_false_molecular_bond(turns, tip):
    img = Image.new("1", (344, 190))
    draw = ImageDraw.Draw(img)
    draw.line([(1, 189), (1, 6), (343, 6)], fill=1, width=3)
    if tip == "filled":
        draw.polygon([(343, 6), (322, 0), (322, 12)], fill=1)
    elif tip == "decoy":
        draw.line([(341, 6), (324, 0)], fill=1, width=3)
    arr = np.rot90(np.asarray(img), turns)
    part = Part(7, np.array([25.0, 25.0]), np.array(arr.shape[::-1]), int(arr.sum()), arr)
    out = elbows(part, 50, np.array([450.0, 450.0]), 10)
    if tip != "filled":
        assert not out
        return
    assert sorted(v.kind for v in out) == ["forward", "rule"]
    arrow = next(v for v in out if v.kind == "forward")
    dx, dy = np.array(arrow.end) - arrow.start
    assert (dx, dy)[turns % 2] * [1, -1, -1, 1][turns] > 0.60


def test_real_crossing_needs_two_gutters_and_a_continuous_foreground():
    from molquill.azachair import _interrupted
    from molquill.interrupted import _gap

    pattern = np.ones(101, dtype=bool)
    pattern[37:45] = False
    pattern[56:64] = False
    paths = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, -0.7], [0.5, 0.7]])

    def crossing(values):
        probe = SimpleNamespace(xy=paths, profile=lambda *args: values)
        return _gap(probe, 0, 1, 2, 3)

    assert _interrupted(pattern)
    assert crossing(pattern)[-1] == [0.071, 0.071]
    for lo, hi, tone in ((37, 45, True), (56, 64, True), (45, 56, False), (0, 37, False)):
        wrong = pattern.copy()
        wrong[lo:hi] = tone
        assert not _interrupted(wrong)
        assert crossing(wrong) is None
    # A continuous vertex is not an interrupted line.
    assert crossing(np.ones_like(pattern)) is None
    paths[2:, 0] = 1.2
    assert crossing(pattern) is None


def _piperidone(mirror=1, explicit=True):
    from molquill.azachair import centres

    params = Chem.SmilesParserParams()
    params.removeHs = False
    mol = Chem.MolFromSmiles("N1C([H])(C)CC(=O)C=C1", params)
    coords = [
        (0, 0),
        (1, -0.26),
        (1, -1.38),
        (1.4, 0.58),
        (2, 0),
        (1.5, -0.87),
        (2, -1.75),
        (0.5, -1.12),
        (-0.5, -0.87),
    ]
    nodes = [
        Node(np.array([x * mirror, y]), atom.GetSymbol())
        for atom, (x, y) in zip(mol.GetAtoms(), coords, strict=True)
    ]
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        edge = line(nodes[i].xy, nodes[j].xy)
        if b.GetBondType() == Chem.BondType.DOUBLE:
            edge.double = "center"
        nodes[i].edges.append((j, edge))
        nodes[j].edges.append((i, edge))
    if not explicit:
        nodes[2].label = "C"
    refs = {
        "aza_" + k: i
        for k, i in zip(
            ("N", "alpha", "tip", "keto", "rear", "junction"), [0, 1, 4, 5, 7, 8], strict=True
        )
    }
    info = centres(mol, SimpleNamespace(nodes=nodes), refs)
    assert len(info) == 1 and info[0]["outside"] == 2 and info[0]["position"] == "axial up"
    return Chem.MolToSmiles(Chem.RemoveHs(mol))


def test_chair_reflection_inverts_local_parity_and_missing_h_blocks_assignment():
    normal = _piperidone()
    reflected = _piperidone(-1)
    assert difference(normal, reflected)["counts"] == {"tetrahedral_inverted": 1}
    with pytest.raises(ValueError, match="vertical ligand"):
        _piperidone(explicit=False)


@pytest.mark.parametrize("broken", ["", "wavy", "single", "element"])
def test_only_an_alternating_aza_ring_can_explain_a_depth_flare(broken):
    from molquill.chairs import aromatic_flares

    nodes = [Node(np.array([i, 0.0]), s, spelling=s) for i, s in enumerate("NCCCCC")]
    if broken == "element":
        nodes[4].label = "O"
    links = []
    for i in range(6):
        j = (i + 1) % 6
        e = line([i, 0], [j, 0], "wedge" if i == 1 else "plain", i)
        if i % 2 == 0:
            e.double = "center"
        if i == 2 and broken == "single":
            e.double = None
        if i == 3 and broken == "wavy":
            e.kind = "wavy"
        nodes[i].edges.append((j, e))
        nodes[j].edges.append((i, e))
        links.append((i, j, e))
    trace = {}
    aromatic_flares(nodes, links, [{} for _ in nodes], trace)
    assert links[1][2].kind == ("wedge" if broken else "bold")
    assert bool(trace) == (not broken)


def test_fragmented_taper_provenance_survives_the_site_audit():
    from molquill.stereosites import site_evidence

    mol = Chem.MolFromSmiles("C#C[C@H](Br)Cl")
    xy = np.array([[-2, 0], [-1, 0], [0, 0], [0.6, -0.8], [0.6, 0.8]], float)
    mark = line(xy[2], xy[1], "wedge", 18)
    mark.split_outline = [18, 19]
    sketch = SimpleNamespace(links=[(2, 1, mark)], notes=[])
    site = site_evidence(mol, xy, sketch, [(2, 1, "wedge", 18)], {})["sites"][0]
    assert site["evidence"] == "split_outline" and site["split_paths"] == [[18, 19]]
    assert site["review"] and site["specified"] and site["cip"] in ("R", "S")


def _synthetic_cycle(graph, xy):
    nodes = [
        Node(np.array(p, dtype=float), a.GetSymbol(), spelling=a.GetSymbol())
        for a, p in zip(graph.GetAtoms(), xy, strict=True)
    ]
    links = {}
    for b in graph.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        e = line(xy[i], xy[j], idx=b.GetIdx() + 1)
        if b.GetBondType() == Chem.BondType.DOUBLE:
            e.double = "left"
        nodes[i].edges.append((j, e))
        nodes[j].edges.append((i, e))
        links[frozenset((i, j))] = e
    return nodes, links


@pytest.mark.parametrize("key", ["Boc", "TIPS"])
@pytest.mark.parametrize("state", ["ring", "two captions", "acyclic", "empty", "weak"])
def test_detached_protecting_group_must_be_unambiguous_on_a_ring_nitrogen(key, state):
    from molquill.inkgraph import _protecting_ends

    graph = Chem.MolFromSmiles("N(C)(CC)CC" if state == "acyclic" else "N1(C)CCCC1")
    xy = np.array([[0, 0], [0, -0.62], [-1, 0.3], [-0.7, 1.3], [0.7, 1.3], [1, 0.3]])
    nodes, _ = _synthetic_cycle(graph, xy)
    group = Node(np.array([0.0, -1.0]), key, glyph=44, spelling=key)
    options = [group]
    if state == "two captions":
        options.append(Node(np.array([0.0, -1.0]), "Ac", glyph=45, spelling="Ac"))
    boxes = {g.glyph: np.array([[-0.52, -1.2], [0.52, -0.8]]) for g in options}
    labels = [dict(path=g.glyph, worst_error=0.31 if state == "weak" else 0.12) for g in options]
    notes = []
    _protecting_ends(nodes, options if state != "empty" else [], boxes, labels, notes)
    assert nodes[1].label == (key if state == "ring" else "C")
    assert bool(notes) == bool(group.edges) == (state == "ring")


@pytest.mark.parametrize(
    "smiles,name",
    [
        ("CCc1c(Cl)cc(Cl)cc1", "O(2,4-Cl2Bn)"),
        ("CCc1c(Cl)cccc1Cl", "O(2,6-Cl2Bn)"),
        ("CCc1cc(Cl)cc(Cl)c1", "O(3,5-Cl2Bn)"),
        ("CCc1cc(Cl)ccc1", None),
        ("CCc1c(Cl)cc(F)cc1", None),
    ],
)
def test_benzyl_legend_uses_ring_positions_and_both_chlorines(smiles, name):
    from molquill.benzyl import definition, find_key

    graph = Chem.MolFromSmiles(smiles)
    Chem.Kekulize(graph, clearAromaticFlags=True)
    xy = np.column_stack((np.arange(graph.GetNumAtoms()), np.ones(graph.GetNumAtoms())))
    nodes, _ = _synthetic_cycle(graph, xy)
    vertices = set(range(len(nodes)))
    assert definition(nodes, vertices, 0) == name
    # A ring drawn elsewhere on the page is not a definition.
    nodes.append(Node(np.zeros(2), "OBnCl2"))
    assert (
        find_key(Sketch(nodes, [], [], [], [], 0.05), [vertices], [], 0.5, np.ones(2) * 10) is None
    )


def _sugar(case):
    from molquill.chairs import _furanose

    mol = Chem.MolFromSmiles(
        "C1(O)C(=O)C(O)C(C)O1" if case == "ketone" else "C1(O)C(O)(F)C(O)C(C)O1"
    )
    xy = [[1.2, 0], [1.2, -1], [0.6, 0.55], [0.6, 1.55]]
    if case != "ketone":
        xy.append([1.05, 1.25 if case == "same" else -0.25])
    xy.extend([[-0.6, 0.55], [-0.6, 1.55], [-1.2, 0], [-1.2, -1], [0, -0.50]])
    xy = np.array(xy)
    if case == "reflect":
        xy[:, 0] *= -1
    nodes, links = _synthetic_cycle(mol, xy)
    if case == "wave":
        links[frozenset((0, 1))].kind = "wavy"
    found = _furanose(mol, nodes, xy, links, mol.GetRingInfo().AtomRings()[0])
    return mol, found


def test_four_coordinate_furanose_keeps_anomer_unknown_and_requires_opposite_faces():
    normal, sites = _sugar("normal")
    assert len(sites) == 4
    reflected, other = _sugar("reflect")
    assert len(other) == 4
    for i in (0, 2, 5, 7):
        assert normal.GetAtomWithIdx(i).GetChiralTag() != reflected.GetAtomWithIdx(i).GetChiralTag()
    wavy, subset = _sugar("wave")
    assert len(subset) == 3 and not wavy.GetAtomWithIdx(0).GetChiralTag()
    ketone, three = _sugar("ketone")
    assert len(three) == 3 and not ketone.GetAtomWithIdx(2).GetChiralTag()
    invalid, empty = _sugar("same")
    assert empty == [] and not any(a.GetChiralTag() for a in invalid.GetAtoms())


@pytest.mark.parametrize("count,slashes,expected", [(2, True, 2), (1, True, 0), (2, False, 0)])
def test_apparatus_requires_repeated_complete_symbols(count, slashes, expected):
    from molquill.equipment import _pumps
    from molquill.pixels import components

    im = Image.new("RGB", (500, 240), "white")
    pen = ImageDraw.Draw(im)
    for j in range(count):
        x, y = 120 + 250 * j, 120
        for a, b, r in [(x, y, 99), (x - 60, y, 24), (x + 60, y, 24)]:
            pen.ellipse((a - r, b - r, a + r, b + r), outline="black", width=4)
        if slashes:
            for cy, d in ((y, 41), (y - 60, 16), (y + 60, 16)):
                pen.line((x - d, cy + d, x + d, cy - d), fill="black", width=3)
    rgb = np.asarray(im)
    found = _pumps(components(255 - rgb.min(2)), rgb, 100)
    assert len(found) == expected
    for ids, loops, diagonals, width in found:
        assert len(ids) == 5 and len(loops) == len(diagonals) == 3 and width > 0


@pytest.mark.parametrize("canonical", [False, True])
def test_conjugated_unknown_cannot_be_overwritten_by_neighboring_slashes(canonical):
    from molquill.alkenes import serialize_checked

    mol = Chem.MolFromSmiles(r"C/C=C/C=C\C=C\Cl")
    known = serialize_checked(mol, canonical=canonical)
    assert difference(known, r"C/C=C/C=C\C=C\Cl")["exact"]
    mol.GetBondWithIdx(3).SetStereo(Chem.BondStereo.STEREONONE)
    with pytest.raises(ValueError, match="partial E/Z"):
        serialize_checked(mol, canonical=canonical)


def test_caption_colour_is_robust_to_compression_and_separate_from_chemical_ink():
    from molquill.pixels import components
    from molquill.rasterink import caption_palette

    palette = [(19, 26, 121), (30, 31, 117), (15, 15, 15), (143, 39, 35), (160, 45, 40)]
    rgb = np.full((15, 100, 3), 255, np.uint8)
    for j, v in enumerate(palette):
        rgb[2:12, j * 18 + 1 : j * 18 + 8] = v
    marks = [p.mark() for p in components(255 - rgb.min(2))]
    tinted = caption_palette(rgb, marks, 1.0)
    assert tinted[0].color == tinted[1].color != tinted[2].color
    assert tinted[3].color == tinted[4].color != tinted[0].color
    assert all(m.color == "#000000" for m in marks)


def _project_pinene(case):
    from molquill.cagestereo import _front_methylene

    mol = Chem.MolFromSmiles("C12C(C)=CCC(C1)C2(C)C")
    xy = np.array(
        [
            (1, 0),
            (0.5, 0.866),
            (1, 1.732),
            (-0.5, 0.866),
            (-1, 0),
            (-0.5, -0.866),
            (0, 0),
            (0.5, -0.866),
            (1.49, -1.03),
            (0.26, -1.79),
        ]
    )
    if case == "reflect":
        xy[:, 0] *= -1
    if case == "outside":
        xy[6] = [0.1, -1.73]
    nodes, edges = _synthetic_cycle(mol, xy)
    links = []
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        e = edges[frozenset((i, j))]
        if 6 in (i, j) and not (case == "single" and 0 in (i, j)):
            e.kind = "bold"
            if case == "tint":
                e.color = "#0077CC"
        links.append((i, j, e))
    return mol, _front_methylene(mol, Sketch(nodes, links, [], [], [], 0.05))


def test_foreground_methylene_requires_two_arms_and_a_convex_rim():
    m, sites = _project_pinene("normal")
    mirror, reflected = _project_pinene("reflect")
    assert len(sites) == len(reflected) == 2
    for v in (0, 5):
        assert m.GetAtomWithIdx(v).GetChiralTag() != mirror.GetAtomWithIdx(v).GetChiralTag()
    for case in ("single", "tint", "outside"):
        graph, missing = _project_pinene(case)
        assert not missing and not any(a.GetChiralTag() for a in graph.GetAtoms())


def _bare_n():
    graph = Chem.MolFromSmiles("CNC")
    nodes, edges = _synthetic_cycle(graph, [(-0.866, -0.5), (0, 0), (0.866, -0.5)])
    nodes[1].glyph = 21
    return Sketch(
        nodes,
        [(0, 1, edges[frozenset((0, 1))]), (1, 2, edges[frozenset((1, 2))])],
        [],
        [],
        [],
        0.05,
    )


@pytest.mark.parametrize(
    "text, reference", [("Bn", "CN(C)Cc1ccccc1"), ("Boc", "CN(C)C(=O)OC(C)(C)C")]
)
def test_under_n_text_must_be_bonded_and_baseline_aligned(text, reference):
    from molquill.inkgraph import decode_sketch
    from molquill.variableink import attach, matching_groups

    sk = _bare_n()
    g = dict(text=text, pos=np.array([0.02, 0.59]), path=91)
    assert [i for i, _ in matching_groups(sk, [g], 0.68)] == [1]
    assert not list(matching_groups(sk, [dict(g, pos=np.array([0.34, 0.59]))], 0.68))
    assert not list(matching_groups(sk, [dict(g, pos=np.array([0.02, 1.14]))], 0.68))
    attach(sk, 1, g, text)
    assert Chem.MolToSmiles(decode_sketch(sk)[0]) == Chem.MolToSmiles(Chem.MolFromSmiles(reference))


def test_generic_n_keeps_one_wildcard_outside_molecule_scope():
    from molquill.chemistry import check_scope
    from molquill.legends import _assignment
    from molquill.variableink import _symbolic

    assert _assignment("*{17a} (R −− Boc)") == ("17a", "Boc", False)
    assert _assignment("17b (R=Bn)") == ("17b", "Bn", False)
    for line in ("17b (R=Br)", "17b (R-Bn)", "17b (R = Bn); also Boc", "(R=Boc)"):
        assert _assignment(line) is None
    smi, parity = _symbolic(_bare_n(), 1, dict(text="R"))
    assert smi == "*N(C)C" and not parity["issues"]
    with pytest.raises(ValueError, match="R-groups"):
        check_scope(Chem.MolFromSmiles(smi))


def test_carboxyl_carbon_and_silyl_ether_use_the_written_bond_end():
    from molquill.abbreviations import LEFT_FORMS
    from molquill.inkgraph import REVERSED

    for text, normal, ref in (
        ("HOOC", "COOH", "CC(=O)O"),
        ("t-BuPh2SiO", "OSiPh2t-Bu", "CO[Si](c1ccccc1)(c1ccccc1)C(C)(C)C"),
    ):
        assert REVERSED[text] == (normal, -1)
        assert LEFT_FORMS[normal] == text
        assert difference("C" + PATTERNS[normal], ref)["exact"]
    assert not difference(
        "CO[Si](c1ccccc1)(c1ccccc1)C(C)(C)C", "C[Si](c1ccccc1)(c1ccccc1)C(C)(C)C"
    )["skeleton"]


def test_shared_key_requires_two_bounds_and_an_explicit_assignment():
    from molquill.legends import _range_assignment

    assert _range_assignment("*{13}−*{15a} R −− Bn") == (13, 15, "a", "Bn")
    assert _range_assignment("13–15b R=Me") == (13, 15, "b", "Me")
    for doubtful in (
        "13–15 R=Me",
        "13–15b R-Me",
        "13–15b R=Br",
        "13–15b R=Me 87%",
        "13–13b R=Bn",
        "15–13b R=Me",
        "13a-15b R=Bn",
    ):
        assert _range_assignment(doubtful) is None


def _nitrogen_series():
    graph = Chem.MolFromSmiles("N(C)(C)C")
    nodes, edges = _synthetic_cycle(graph, [(2, 2), (2, 1.46), (1.134, 2.5), (2.866, 2.5)])
    nodes[0].glyph = 4
    sketch = Sketch(nodes, [(0, j, edges[frozenset((0, j))]) for j in (1, 2, 3)], [], [], [], 0.04)
    key = dict(
        numbered=True,
        dims=np.array([10, 10]),
        slots=[dict(x=2, y=3.5, origin=18, number=13)],
        tips=[dict(pos=np.asarray([2.0, 1.0]), path=8, paths=[8, 9])],
        rows=[
            dict(group=group, interval=[13, 15], suffix=suffix)
            for suffix, group in (("a", "Me"), ("b", "Bn"))
        ],
    )
    return sketch, key, dict(box=[0.10, 0.14, 0.30, 0.28], paths=[4])


@pytest.mark.parametrize(("choice", "expected"), [(0, "CN(C)C"), (1, "CN(C)Cc1ccccc1")])
def test_range_expansion_connects_nitrogen_to_benzyl_methylene(choice, expected):
    from molquill.inkgraph import decode_sketch
    from molquill.legends import _check_range, apply_table

    sk, key, rec = _nitrogen_series()
    used = set()
    trace = {}
    apply_table(sk, key, rec, trace, choice, used)
    assert used == {8, 9} and rec["variant"]["compound"] == ("13a", "13b")[choice]
    actual = Chem.MolToSmiles(decode_sketch(sk)[0])
    assert difference(expected, actual)["exact"]
    if choice:
        # A directly N-linked tolyl group has the same formula.
        assert not difference(actual, "CN(C)c1ccccc1C")["skeleton"]
    rec["selected"] = actual
    _check_range(key, [rec, rec])
    with pytest.raises(ValueError, match="Inconsistent"):
        _check_range(key, [rec, {**rec, "selected": "CN(C)c1ccccc1C"}])


@pytest.mark.parametrize("defect", ["ambiguous", "missing", "duplicate", "shift", "omitted"])
def test_unreliable_range_is_blocked(defect):
    from molquill.legends import _check_range, apply_table

    sk, key, rec = _nitrogen_series()
    if defect == "ambiguous":
        key["slots"].append(dict(key["slots"][0], origin=24, number=14))
    if defect == "missing":
        key["slots"][0]["x"] += 3
    if defect == "duplicate":
        key["tips"][0]["taken"] = True
    if defect == "shift":
        key["tips"][0]["pos"][0] += 0.24
    if defect == "omitted":
        key["tips"].append(dict(pos=np.array([6.0, 3.0]), path=25, paths=[25]))
    with pytest.raises(ValueError, match="Ambiguous|Repeated|Unresolved"):
        apply_table(sk, key, rec, {}, 0, set())
        _check_range(key, [rec])


def _chair_pair(*, mirror=False, branch="axial", cut=None):
    # A synthetic haloether. Use independent paths for the two crossing cues.
    xy = np.asarray(
        [
            [0, 0],
            [1, 0.28],
            [2, 0],
            [1.5, 0.9],
            [0.5, 0.62],
            [-0.5, 0.9],
            [0, 1.5],
            [1, 1.22],
            [2, 1.5],
            [2.5, 0.62],
            [0.5, -0.38],
            [1.5, 1.95],
            [-0.5, 1.93],
            [2.5, -0.38],
            [3.5, 0.9],
            [4, 1.5],
            [3, 1.22],
            [3.76, 2.5],
            [5, 1.32],
            [2, 2.5],
        ],
        float,
    )
    if branch == "equatorial":
        xy[12] = [-1.36, 0.42]
    if mirror:
        xy[:, 0] *= -1
    g = Chem.RWMol()
    for a in [
        "C",
        "C",
        "C",
        "C",
        "C",
        "C",
        "C",
        "C",
        "C",
        "C",
        "C",
        "H",
        "Cl",
        "F",
        "C",
        "C",
        "O",
        "H",
        "C",
        "H",
    ]:
        g.AddAtom(Chem.Atom(a))
    for path in (
        (0, 1, 2, 3, 4, 5, 0),
        (4, 6, 7, 8, 9, 3),
        (4, 10),
        (3, 11),
        (5, 12),
        (9, 13),
        (9, 14, 15, 16, 8),
        (15, 17),
        (15, 18),
        (8, 19),
    ):
        for i, j in zip(path, path[1:], strict=False):
            g.AddBond(i, j, Chem.BondType.SINGLE)
    Chem.SanitizeMol(g)
    nodes, edges = _synthetic_cycle(g, xy)
    for k, (rear, front) in enumerate([((0, 1), (4, 10)), ((3, 11), (7, 8))]):
        if k != cut:
            edges[frozenset(rear)].obscured_by = edges[frozenset(front)].ids[0]
    links = [
        (
            b.GetBeginAtomIdx(),
            b.GetEndAtomIdx(),
            edges[frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))],
        )
        for b in g.GetBonds()
    ]
    return g, Sketch(nodes, links, [], [], [], 0.05)


def test_both_crossings_are_needed_to_assign_fused_projection():
    from molquill.bridge import crossed_chairs

    original, graph = _chair_pair()
    assert {s["vertex"] for s in crossed_chairs(original, graph)} == {3, 4, 5, 8, 9, 15}
    reflection, other = _chair_pair(mirror=True)
    assert len(crossed_chairs(reflection, other)) == 6
    for i in (3, 4, 5, 8, 9, 15):
        assert (
            reflection.GetAtomWithIdx(i).GetChiralTag() != original.GetAtomWithIdx(i).GetChiralTag()
        )
    flipped, other = _chair_pair(branch="equatorial")
    marks = crossed_chairs(flipped, other)
    assert [s["vertex"] for s in marks if s["position"] == "equatorial"] == [5]
    assert [
        i
        for i, a in enumerate(original.GetAtoms())
        if a.GetChiralTag() != flipped.GetAtomWithIdx(i).GetChiralTag()
    ] == [5]
    for cut in (0, 1):
        raw, missing = _chair_pair(cut=cut)
        assert not crossed_chairs(raw, missing)
        assert all(not atom.GetChiralTag() for atom in raw.GetAtoms())


def test_fused_chairs_preserve_wavy_ether_and_ignore_an_ambiguous_axis():
    from molquill.bridge import crossed_chairs

    mol, sk = _chair_pair()
    next(e for k, e in sk.nodes[15].edges if k == 18).kind = "wavy"
    assert len(crossed_chairs(mol, sk)) == 5
    assert not mol.GetAtomWithIdx(15).GetChiralTag()
    mol, sk = _chair_pair()
    sk.nodes[10].xy = sk.nodes[4].xy + np.array([0, 1.0])
    assert not crossed_chairs(mol, sk)
    assert all(not atom.GetChiralTag() for atom in mol.GetAtoms())


def test_junction_note_requires_an_asymmetric_core_and_repeated_sites():
    from molquill.bridge import crossed_chairs
    from molquill.printcheck import _junction_changes

    def run(methyl_at):
        items = []
        rows = []
        for k in range(3):
            mol, sk = _chair_pair()
            if k == 2:
                mol.ReplaceAtom(methyl_at, Chem.Atom(6))
                Chem.SanitizeMol(mol)
                sk.nodes[methyl_at].label = "C"
                sk.nodes[methyl_at].spelling = ""
            items.append((sk, [mol]))
            rows.append(dict(chair_projection=dict(centres=crossed_chairs(mol, sk))))
        state = {}
        before = [Chem.MolToSmiles(item[1][0]) for item in items]
        _junction_changes(items, rows, state)
        assert before == [Chem.MolToSmiles(item[1][0]) for item in items]
        return state

    assert run(19)["junction_series"] == [{"H": [1, 2], "Me": [3]}]
    # A symmetric saturated hydrocarbon cannot identify which junction is which.
    assert not run(11)
