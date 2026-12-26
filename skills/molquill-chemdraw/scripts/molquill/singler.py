"""Two-row terminal R legends on a scan, including disconnected label columns.

Insist on the printed number, both parentheses, two aligned equality
strokes, an explicit group spelling and a unique nearby pair of rows.
Never form a Cartesian product of assignments on separate structures.
"""

import numpy as np

from .glyphs import words
from .ink import norm
from .rastergraph import Token
from .schema import Caption


def _letter(g, part):
    if g.char not in ("P", "R") or g.score > 0.311:
        return g.char
    # A sans-serif R may be read as P. Check for a separate lower leg.
    m = part.mask
    h, w = m.shape
    section = m[round(0.82 * h) : round(0.98 * h)].mean(0)
    if (
        section[: max(1, round(0.25 * w))].mean() > 0.48
        and section[round(0.75 * w) :].mean() > 0.41
        and section[round(0.37 * w) : round(0.57 * w) + 1].mean() < 0.36
    ):
        return "R"
    return "P"


def _scan(parts, chars, fs):
    lookup = {p.idx: p for p in parts}
    rows = words(chars, fs, gap=0.15)

    def text(row):
        return "".join(_letter(g, lookup[g.mark.idx]) for g in row)

    numbers = [
        r for r in rows if text(r).isdigit() and len(r) <= 4 and max(a.score for a in r) < 0.292
    ]
    bodies = [r for r in rows if text(r) in ("H)", "Ac)", "CS2Me)", "Me)", "Et)")]
    bars = [
        p
        for p in parts
        if 0.37 * fs < p.ext[0] < 0.67 * fs
        and 0.052 * fs < p.ext[1] < 0.151 * fs
        and p.density > 0.65
    ]
    matches = []
    for r in rows:
        if text(r) != "(R":
            continue
        pt = r[-1].pos
        digits = [
            g
            for g in numbers
            if 0.24 * fs < r[0].left - g[-1].pos[0] < 1.19 * fs
            and abs(g[-1].pos[1] - pt[1]) < 0.147 * fs
        ]
        suffix = [
            g
            for g in bodies
            if 1.05 * fs < g[0].pos[0] - pt[0] < 1.63 * fs and abs(g[0].pos[1] - pt[1]) < 0.153 * fs
        ]
        equals = sorted(
            (
                p
                for p in bars
                if 0.49 * fs < p.mid[0] - pt[0] < 0.85 * fs and abs(p.mid[1] - pt[1]) < 0.35 * fs
            ),
            key=lambda p: p.mid[1],
        )
        if len(digits) != 1 or len(suffix) != 1 or len(equals) != 2:
            continue
        a, b = equals
        if abs(a.mid[0] - b.mid[0]) > 0.052 * fs or not 0.13 * fs < b.mid[1] - a.mid[1] < 0.3 * fs:
            continue
        head, tail = digits[0], suffix[0]
        if text(tail) == "CS2Me)" and tail[2].pos[1] - pt[1] < 0.17 * fs:
            continue
        group = head + r + tail
        matches.append(
            dict(
                compound=text(head),
                group=text(tail)[:-1],
                ids=[g.mark.idx for g in group] + [a.idx, b.idx],
                left=head[0].left,
                end=tail[-1].right,
                x=pt[0],
                y=pt[1],
                base=head[0].base,
            )
        )
    return matches, [(text(row), row) for row in rows if text(row) in ("RHN", "OR")]


def expand(parts, chars, fs, bond, dims, factor, tokens, trace, choice, omit):
    if not any(g.char in "PR" for g in chars):
        return {}, []
    matches, anchors = _scan(parts, chars, fs)
    keys = {}
    captions = []
    mapping = {
        "RHN": {"H": ("H2N", "N"), "Ac": ("AcHN", "NHAc"), "Me": ("MeHN", "NHMe")},
        "OR": {
            "H": ("OH", "O"),
            "Ac": ("OAc", "OAc"),
            "CS2Me": ("OCS2Me", "OCS2Me"),
            "Me": ("OMe", "OMe"),
            "Et": ("OEt", "OEt"),
        },
    }
    for label, row in anchors:
        pt = row[-1 if label == "RHN" else 0].pos
        possible = []
        for a in matches:
            for b in matches:
                if (
                    not 0.85 * fs < b["y"] - a["y"] < 5.25 * fs
                    or a["compound"] == b["compound"]
                    or a["group"] == b["group"]
                ):
                    continue
                if min(abs(a["left"] - b["left"]), abs(a["end"] - b["end"])) > 0.36 * fs:
                    continue
                if any(norm(pt - [t["x"], t["y"]]) > 7.5 * fs for t in (a, b)):
                    continue
                if a["group"] not in mapping[label] or b["group"] not in mapping[label]:
                    continue
                possible.append([a, b])
        if not possible:
            continue
        if len(possible) != 1:
            raise ValueError("Several printed R legends compete for the same substituent.")
        pair = possible[0]
        name, target = mapping[label][pair[choice]["group"]]
        if target == "NHMe":
            raise ValueError("Check methylation of a shared amine.")
        t = Token(row, name, target, [pt / bond])
        tab = dict(
            kind="terminal_group",
            rows=[
                dict(compound=m["compound"], groups={"R": m["group"]}, components=m["ids"])
                for m in pair
            ],
            compound=pair[choice]["compound"],
            paths=t.ids,
            active_row=choice + 1,
        )
        if any(omit.intersection(m["ids"]) for m in pair):
            raise ValueError("One legend cannot silently replace groups on two structures.")
        keys[t.ids[0]] = tab
        trace.setdefault("variant_tables", []).append(tab)
        tokens[:] = [q for q in tokens if not set(q.ids).intersection(t.ids)]
        tokens.append(t)
        for m in matches:
            if (
                m["compound"] not in {x["compound"] for x in pair}
                or norm(pt - [m["x"], m["y"]]) > 7.5 * fs
            ):
                continue
            if not any(m["compound"] == x["compound"] and m["group"] == x["group"] for x in pair):
                raise ValueError("Conflicting assignments for one compound.")
            omit.update(m["ids"])
            active = pair[choice]["compound"] == m["compound"]
            group = m["group"].replace("2", "_{2}")
            caption = Caption(
                text=m["compound"] + " (R=" + group + ")",
                at=(np.array([m["left"], m["base"]]) / dims).clip(0, 1).round(7).tolist(),
                size=round(fs / factor, 5),
                bold=active,
                markup=True,
                color="#006B63" if active else "#87909D",
                left=True,
            )
            captions.append((caption, dict(annotation=True, origin=m["ids"][0])))
    if keys:
        trace["warnings"].append(
            f"Terminal R groups expanded from row {choice + 1} of two. Verify assignments and the attachment atom. Count shared structures once."
        )
    return keys, captions
