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
