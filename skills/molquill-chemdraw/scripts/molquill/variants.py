"""A conservative reader for two rows swapping H and methyl at one carbon."""

import re

import numpy as np

from .ink import norm
from .rastergraph import Token
from .rastertext import read_raster_text

_PAIR = re.compile(
    r"^(\d{1,4}[a-zA-Z]?)\(R_\{([1-9])\}=(CH_\{3\}|Me|H),R_\{([1-9])\}=(CH_\{3\}|Me|H)\)(?:,|$)"
)


def parse_key(text):
    s = re.sub(r"\*\{(\d+[a-zA-Z]?)\}", r"\1", text.replace(" ", ""))
    m = _PAIR.match(s)
    if not m or m[2] == m[4] or (m[3] == "H") == (m[5] == "H"):
        return None
    return {
        "compound": m[1],
        "groups": {m[2]: "H" if m[3] == "H" else "Me", m[4]: "H" if m[5] == "H" else "Me"},
    }


def register(parts, chars, gray, fs, bond, tokens, trace, choice):
    rs = [r for r in chars if r.char == "R" and r.score < 0.30]
    if not rs:
        return {}
    anchors = []
    for r in rs:
        numbers = [
            d
            for d in chars
            if d.char in "123456789"
            and d.score < 0.31
            and 0.53 * fs < d.size < 0.88 * fs
            and 0.34 * fs < d.pos[0] - r.pos[0] < 0.71 * fs
            and 0.145 * fs < d.pos[1] - r.pos[1] < 0.47 * fs
        ]
        if len(numbers) == 1:
            anchors.append((r, numbers[0]))
    result = {}
    for left, a in anchors:
        options = [
            (r, d)
            for r, d in anchors
            if 0.77 * bond < r.pos[0] - left.pos[0] < 1.17 * bond
            and abs(r.pos[1] - left.pos[1]) < 0.076 * bond
            and a.char != d.char
        ]
        if len(options) != 1:
            continue
        right, b = options[0]
        row = [
            p.mark()
            for p in parts
            if -13.25 * fs < p.mid[0] - left.pos[0] < 3.81 * fs
            and 0.79 * fs < p.mid[1] - left.pos[1] < 4.20 * fs
            and max(p.ext) < 1.32 * fs
        ]
        rows = []
        for caption, info in read_raster_text(row, gray, 1, fs, np.asarray(gray.shape[::-1])):
            parsed = parse_key(caption.text)
            if parsed and set(parsed["groups"]) == {a.char, b.char}:
                rows.append(dict(parsed, origin=info["origin"], at=caption.at))
        rows.sort(key=lambda t: t["at"][1])
        if (
            len(rows) != 2
            or rows[0]["groups"] == rows[1]["groups"]
            or rows[0]["compound"] == rows[1]["compound"]
            or abs(rows[0]["at"][0] - rows[1]["at"][0]) * gray.shape[1] > 0.31 * fs
            or not 0.85 * fs < (rows[1]["at"][1] - rows[0]["at"][1]) * gray.shape[0] < 1.79 * fs
        ):
            raise ValueError("Ambiguous shared R-group table. Review both rows before expansion.")
        group = {
            "rows": rows,
            "active_row": choice + 1,
            "compound": rows[choice]["compound"],
            "paths": [left.mark.idx, right.mark.idx],
        }
        trace.setdefault("variant_tables", []).append(group)
        for r, d in ((left, a), (right, b)):
            target = rows[choice]["groups"][d.char]
            token = Token([r, d], target, target, [r.pos / bond])
            if token.ids[0] in result:
                raise ValueError("An R group has two nearby legends.")
            result[token.ids[0]] = group
            tokens[:] = [t for t in tokens if not set(t.ids).intersection(token.ids)]
            tokens.append(token)
    if result:
        trace["warnings"].append(
            f"Shared R groups expanded from row {choice + 1} of 2. Check both drawings and legend assignments. Unshared structures occur on both sheets."
        )
    return result


def verify_pair(sk, keys, rec):
    linked = [(i, n) for i, n in enumerate(sk.nodes) if n.glyph in keys]
    if not linked:
        return
    if len(linked) == 1 and keys[linked[0][1].glyph].get("kind") == "terminal_group":
        _, g = linked[0]
        if len(g.edges) != 1 or g.edges[0][1].double or sk.nodes[g.edges[0][0]].label != "C":
            raise ValueError("Expected a terminal R substituent on a single carbon bond.")
        rec["variant"] = keys[g.glyph]
        return
    if len(linked) != 2 or any(len(n.edges) != 1 for i, n in linked):
        raise ValueError("An R group is detached or has extra neighbours.")
    (i, x), (j, y) = linked
    a, e = x.edges[0]
    b, f = y.edges[0]
    if (
        keys[x.glyph] is not keys[y.glyph]
        or a != b
        or sk.nodes[a].label != "C"
        or len(sk.nodes[a].edges) != 4
        or {e.kind, f.kind} != {"hash", "wedge"}
        or norm(x.xy - y.xy) < 0.72
    ):
        raise ValueError(
            "Need opposing, resolved wedges from one tetrahedral carbon to its two R labels."
        )
    if not all(u == a for u, v, k in sk.links if i in (u, v) or j in (u, v)):
        raise ValueError("Retain the narrow ends at the substituted carbon.")
    rec["variant"] = keys[x.glyph]


def highlight(read, tables):
    """Use colour only for the row actually represented on this sheet."""
    for key in tables:
        if key.get("kind") == "terminal_group":
            continue
        for row in key["rows"]:
            hits = [(i, c, d) for i, (c, d) in enumerate(read) if d.get("origin") == row["origin"]]
            if len(hits) != 1 or parse_key(hits[0][1].text) != {
                "compound": row["compound"],
                "groups": row["groups"],
            }:
                raise ValueError("The R-group assignment and displayed row disagree.")
            i, caption, info = hits[0]
            active = row["compound"] == key["compound"]
            read[i] = (
                caption.model_copy(
                    update={"color": "#006B63" if active else "#87909D", "bold": active}
                ),
                info,
            )
