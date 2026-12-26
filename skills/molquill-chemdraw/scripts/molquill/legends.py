"""Use only complete two-line substituent tables anchored to a single printed R."""

import re

import numpy as np

from .glyphs import glyphs, identify, words
from .ink import norm, perp, unit
from .inktext import read_captions


def _assignment(text):
    value = re.sub(r"[\s*~{}_]", "", text.partition(";")[0])
    protected = re.fullmatch(r"(\d{1,4}[a-zA-Z])\(R(?:=|−−)(Boc|Bn)\)", value)
    if protected and ";" not in text:
        return protected[1], protected[2], False
    m = re.fullmatch(r"(\([+±−-]\)[-−]?)?(\d{1,4}[a-zA-Z]?)R(?:=|−−)(H|Me|CH3)", value)
    if m is None:
        # A terminal OR can be defined by "R = TBS 16, 42%" or by
        # "R = Me; product name (16) 42% ...". Insist on a numbered
        # product and an actual yield. Never infer it from a spacer.
        v = re.sub(r"[\s*~{}_]", "", text)
        a = re.fullmatch(r"R(?:=|−−)(TBS|H|Me)(\d{1,4}[a-zA-Z]?),\d{1,3}(?:\.\d+)?%", v)
        if not a:
            a = re.fullmatch(
                r"R(?:=|−−)(TBS|H|Me);[a-zA-Z0-9-]{1,38}\((\d{1,4}[a-zA-Z]?)\)\d{1,3}(?:\.\d+)?%(?:for[a-zA-Z0-9]+)?",
                v,
            )
        return (a[2], a[1], False) if a else None
    return m[2], "H" if m[3] == "H" else "Me", bool(m[1] and "±" in m[1])


def _yield_group(text):
    value = re.sub(r"[\s*~{}_]", "", text)
    m = re.fullmatch(r"\(R(?:=|−−)(TBS|H|Me):(\d{1,3}(?:\.\d+)?)%\)", value)
    return m[1] if m and 0 < float(m[2]) <= 100 else None


def _number_text(text):
    value = text.strip()
    bold = re.fullmatch(r"\*\{([^{}]+)\}", value)
    match = re.fullmatch(r"([1-9]\d{0,3}[a-zA-Z]?)", bold[1] if bold else value)
    return match[1] if match else None


def _paired_rows(read, pairs, fs, bond, dims):
    """Two aligned pairs, each a compound number over a full R assignment."""
    measured = []
    for cap, info in read:
        if not {"x0", "x1", "origin"} <= info.keys():
            continue
        x = (info["x0"] + info["x1"]) / 2
        y = cap.at[1] * dims[1] - 0.36 * fs
        measured.append((cap.text, info, x, y))
    rows = []
    for text, info, x, y in measured:
        group = _yield_group(text)
        if not group:
            continue
        eq = [
            p
            for p in pairs
            if info["x0"] < p.mid[0] < info["x1"] and -0.34 * fs < p.mid[1] - y < 0.04 * fs
        ]
        numbers = [
            (n, meta)
            for t, meta, x0, y0 in measured
            if (n := _number_text(t)) and abs(x - x0) < 0.24 * fs and 0.84 * fs < y - y0 < 1.54 * fs
        ]
        if len(eq) != 1 or len(numbers) != 1:
            return None
        n, above = numbers[0]
        if max(info.get("worst_error", 1), above.get("worst_error", 1)) > 0.16:
            return None
        rows.append(
            dict(
                compound=n,
                group=group,
                origin=info["origin"],
                number_origin=above["origin"],
                equals=eq[0].idx,
                racemate=False,
                xy=[float(x / bond), float(y / bond)],
            )
        )
    if len(rows) != 2:
        return None
    rows.sort(key=lambda r: r["xy"][1])
    first, second = rows
    if (
        {first["group"], second["group"]} not in ({"H", "TBS"}, {"H", "Me"})
        or first["compound"] == second["compound"]
        or len({r[k] for r in rows for k in ("origin", "number_origin")}) != 4
        or first["equals"] == second["equals"]
        or abs(first["xy"][0] - second["xy"][0]) * bond > 0.25 * fs
        or not 1.75 * fs < (second["xy"][1] - first["xy"][1]) * bond < 3.08 * fs
    ):
        return None
    return rows


def _oxygen_table(read, free, gray, factor, fs, bond, dims, pairs):
    rows = _paired_rows(read, pairs, fs, bond, dims)
    if not rows:
        return None
    x, y = rows[0]["xy"]
    candidates = []
    for w in words(glyphs(free, gray, factor, fs), fs, gap=0.20):
        text = "".join(g.char for g in w)
        if (
            text not in {"RO", "OR"}
            or max(g.score for g in w) > 0.14
            or abs(w[0].base - w[1].base) > 0.07 * fs
        ):
            continue
        anchor = w[text.index("O")]
        a, b = anchor.pos / bond
        if abs(x - a) < 3.5 and 1.75 < y - b < 9:
            candidates.append((w, anchor, text))
    if len(candidates) != 1:
        return None
    w, anchor, text = candidates[0]
    lo = np.min([g.mark.lo for g in w], 0)
    hi = np.max([g.mark.hi for g in w], 0)
    ids = [p.idx for p in free if np.all(p.lo >= lo - 0.01 * fs) and np.all(p.hi <= hi + 0.01 * fs)]
    return dict(
        path=anchor.mark.idx,
        pos=anchor.pos / bond,
        paths=ids,
        rows=rows,
        ether=True,
        reading=text,
        numbered_ether=True,
        dims=dims,
        bond=bond,
    )


def find_table(marks, gray, factor, fs, bond, dims, used, regions):
    assigned = {p.idx for _, part in regions if isinstance(part, list) for p in part}
    free = [p for p in marks if p.idx not in used and p.idx not in assigned]
    bars = [
        p
        for p in free
        if 0.32 * fs < p.ext[0] < 0.67 * fs
        and 0.035 * fs < p.ext[1] < 0.146 * fs
        and not p.curved
        and len(p.xy) <= 6
    ]
    pairs = []
    for p in bars:
        if any(
            abs(q.mid[0] - p.mid[0]) < 0.045 * fs
            and 0.12 * fs < q.mid[1] - p.mid[1] < 0.355 * fs
            and abs(q.ext[0] - p.ext[0]) < 0.038 * fs
            for q in bars
        ):
            pairs.append(p)
    if len(pairs) < 2:
        return None
    rows = []
    read = read_captions(free, gray, factor, fs, dims)
    if any(_range_assignment(cap.text) for cap, _ in read):
        return _range_table(read, free, gray, factor, fs, bond, dims, pairs)
    if any(_yield_group(cap.text) for cap, _ in read):
        if any(_assignment(cap.text) for cap, _ in read):
            return None
        return _oxygen_table(read, free, gray, factor, fs, bond, dims, pairs)
    for cap, info in read:
        match = _assignment(cap.text)
        if not match or info.get("worst_error", 1) > 0.18:
            continue
        x = info["x0"]
        y = cap.at[1] * dims[1] - 0.36 * fs
        eq = [
            p for p in pairs if x < p.mid[0] < info["x1"] and -0.34 * fs < p.mid[1] - y < 0.04 * fs
        ]
        if len(eq) != 1:
            continue
        rows.append(
            {
                "origin": info["origin"],
                "leading_r": cap.text.lstrip().startswith("R"),
                "compound": match[0],
                "group": match[1],
                "racemate": match[2],
                "equals": eq[0].idx,
                "xy": [float((eq[0].mid[0] - 0.9 * fs) / bond), float(y / bond)],
            }
        )
    if (
        len(rows) == 2
        and {r["group"] for r in rows} == {"Boc", "Bn"}
        and rows[0]["compound"][:-1] == rows[1]["compound"][:-1]
        and rows[0]["compound"][-1].lower() != rows[1]["compound"][-1].lower()
        and abs(rows[0]["xy"][0] - rows[1]["xy"][0]) < 0.34
        and 0.73 * fs < (rows[1]["xy"][1] - rows[0]["xy"][1]) * bond < 1.89 * fs
    ):
        return {"stacked": True, "rows": rows}
    if (
        len(rows) != 2
        or rows[0]["compound"] == rows[1]["compound"]
        or {r["group"] for r in rows} not in ({"H", "Me"}, {"H", "TBS"})
        or rows[0]["leading_r"] != rows[1]["leading_r"]
        or abs(rows[0]["xy"][0] - rows[1]["xy"][0]) > 0.53
        or not 0.45 < rows[1]["xy"][1] - rows[0]["xy"][1] < 2.55
    ):
        return None
    x, y = rows[0]["xy"]
    if rows[0]["leading_r"]:
        possible = []
        for w in words(glyphs(free, gray, factor, fs), fs, gap=0.20):
            if "".join(g.char for g in w) != "OR" or max(g.score for g in w) > 0.14:
                continue
            a, b = w[0].pos / bond
            if abs(x - a) < 6.0 and 1.5 < y - b < 9 and abs(w[0].base - w[1].base) < 0.07 * fs:
                possible.append(w)
        if len(possible) != 1:
            return None
        w = possible[0]
        lo = np.min([g.mark.lo for g in w], 0)
        hi = np.max([g.mark.hi for g in w], 0)
        ids = [
            p.idx for p in free if np.all(p.lo >= lo - 0.01 * fs) and np.all(p.hi <= hi + 0.01 * fs)
        ]
        return dict(path=w[0].mark.idx, pos=w[0].pos / bond, paths=ids, rows=rows, ether=True)
    if any(r["group"] == "TBS" for r in rows):
        return None
    # Carboxylate legends can have an intervening arrow. The carbon,
    # not the R, is the actual bonded glyph. Never scan across panels.
    ester = []
    for word in words(glyphs(free, gray, factor, fs), fs, gap=0.20):
        if "".join(g.char for g in word) != "CO2R" or max(g.score for g in word) > 0.18:
            continue
        a, b = word[0].pos / bond
        if abs(x - a) < 3.25 and 1.1 < y - b < 9.0 and word[2].pos[1] - word[1].pos[1] > 0.11 * fs:
            ester.append(word)
    if len(ester) == 1:
        word = ester[0]
        lo = np.min([g.mark.lo for g in word], 0)
        hi = np.max([g.mark.hi for g in word], 0)
        ids = [
            p.idx for p in free if np.all(p.lo >= lo - 0.01 * fs) and np.all(p.hi <= hi + 0.01 * fs)
        ]
        return {
            "path": word[0].mark.idx,
            "pos": word[0].pos / bond,
            "paths": ids,
            "rows": rows,
            "ester": True,
        }
    if ester or rows[1]["xy"][1] - y >= 1.79:
        return None
    rs = []
    for p in free:
        a, b = p.mid / bond
        if not (abs(x - a) < 2.4 and 1.32 < y - b < 7.8 and 0.52 * fs < p.ext[1] < 0.9 * fs):
            continue
        g = identify(p, gray, factor, fs)
        if g and g.char == "R" and g.score < 0.136:
            rs.append(p)
    if len(rs) != 1:
        return None
    p = rs[0]
    ids = [
        q.idx for q in free if np.all(q.lo >= p.lo - 0.01 * fs) and np.all(q.hi <= p.hi + 0.01 * fs)
    ]
    return {"path": p.idx, "pos": p.mid / bond, "paths": ids, "rows": rows}


def apply_table(sk, table, rec, trace, choice, used):
    numbered = table.get("numbered")
    if numbered:
        target = _range_target(sk, table, rec)
        if target is None:
            return
        i, table = target
    else:
        if table.get("numbered_ether"):
            left, _, right, bottom = (
                np.array(rec["box"]) * np.tile(table["dims"], 2) / table["bond"]
            )
            x, y = table["rows"][0]["xy"]
            if not left - 0.25 < x < right + 0.25 or not 0.25 < y - bottom < 2.3:
                return
        targets = []
        for i, n in enumerate(sk.nodes):
            if n.glyph is not None or n.label != "C" or len(n.edges) != 1:
                continue
            j, e = n.edges[0]
            if (
                e.kind not in (("plain", "wedge", "hash") if table.get("ether") else ("plain",))
                or e.double
            ):
                continue
            if table.get("ester") or table.get("ether"):
                if sk.nodes[j].label != "C" or not 2 <= len(sk.nodes[j].edges) <= 4:
                    continue
            elif sk.nodes[j].label != "N" or len(sk.nodes[j].edges) != 3:
                continue
            start = sk.nodes[j].xy
            tip = unit(n.xy - start)
            if table.get("numbered_ether"):
                direction = -1 if table["reading"] == "RO" else 1
                if direction * tip[0] < 0.15:
                    continue
            delta = table["pos"] - n.xy
            if (
                0.17 < delta @ tip < 0.62
                and abs(delta @ perp(tip)) < 0.103
                and 0.72 < norm(table["pos"] - start) < 1.32
            ):
                targets.append(i)
        if not targets:
            return
        if len(targets) != 1 or trace.get("variant_tables"):
            raise ValueError("Multiple possible attachments for one substituent key.")
        i = targets[0]
    node = sk.nodes[i]
    row = table["rows"][choice]
    node.xy = table["pos"].copy()
    node.label = node.spelling = ("CO2" if table.get("ester") else "") + row["group"]
    if table.get("ether"):
        node.label = {"Me": "OMe", "H": "O", "TBS": "OTBS"}[row["group"]]
        node.spelling = "OH" if node.label == "O" else node.label
        if table.get("reading") == "RO":
            node.spelling = {"O": "HO", "OMe": "MeO", "OTBS": "TBSO"}[node.label]
    node.glyph = table["path"]
    used.update(table["paths"])
    record = {
        "kind": "single_R",
        "compound": row["compound"],
        "vertex": i,
        "path": node.glyph,
        "assignment": row["group"],
        "rows": table["rows"],
    }
    sk.labels.append(
        {
            "path": node.glyph,
            "label": node.label,
            "reading": "CO2R"
            if table.get("ester")
            else table.get("reading", "OR")
            if table.get("ether")
            else "R",
            "source": "legend",
        }
    )
    rec["variant"] = record
    if numbered:
        record.update(kind="numbered_range_N", number_origin=table["origin"])
        rec["paths"] = sorted(set(rec["paths"]) | set(table["paths"]))
        trace.setdefault("variant_tables", []).append(record)
        if len(trace["variant_tables"]) == 1:
            trace.setdefault("warnings", []).append(
                "Expanded two rows across a numbered N–R series. Review each occurrence and both sheets. A specific drawing alone does not establish enantiopurity."
            )
        return
    trace["variant_tables"] = [record]
    trace.setdefault("warnings", []).append(
        "One R position expanded from two numbered rows. Common compounds repeat. Check the highlighted row."
    )


def highlight_table(read, trace):
    table = trace["variant_tables"][0]
    for row in table["rows"]:
        matches = [j for j, (cap, info) in enumerate(read) if info.get("origin") == row["origin"]]
        if len(matches) != 1:
            raise ValueError("Missing substituent table in the final drawing.")
        j = matches[0]
        cap, info = read[j]
        if table["kind"] == "numbered_range_N":
            if _range_assignment(cap.text) != (*row["interval"], row["suffix"], row["group"]):
                raise ValueError("Printed range no longer matches the selected R groups.")
        elif "number_origin" in row:
            numbered = [
                i for i, (_, meta) in enumerate(read) if meta.get("origin") == row["number_origin"]
            ]
            if (
                len(numbered) != 1
                or _number_text(read[numbered[0]][0].text) != row["compound"]
                or _yield_group(cap.text) != row["group"]
            ):
                raise ValueError("The oxygen substituent or its separate compound number changed.")
            index = numbered[0]
            title, meta = read[index]
            color = "#006B63" if table["compound"] == row["compound"] else "#87909D"
            read[index] = (title.model_copy(update={"color": color}), meta)
        elif _assignment(cap.text) != (row["compound"], row["group"], row["racemate"]):
            raise ValueError("The displayed legend changed after substituent assignment.")
        active = table["compound"] == row["compound"]
        read[j] = (
            cap.model_copy(
                update={
                    "text": cap.text.replace("−−", "="),
                    "bold": active,
                    "color": "#006B63" if active else "#87909D",
                }
            ),
            info,
        )


def _range_assignment(text):
    """Two numbered bounds and a suffix, explicitly followed by an R assignment."""
    letters = re.sub(r"[\s*~{}_]", "", text)
    m = re.fullmatch(
        r"([1-9]\d{0,2})[-–−]([1-9]\d{0,2})([a-z])R(?:=|−−)(Me|Bn|PMB|Boc|Cbz|Ac|Ts)", letters
    )
    if not m or not 1 <= int(m[2]) - int(m[1]) <= 23:
        return None
    return int(m[1]), int(m[2]), m[3], m[4]


def _range_table(read, free, gray, factor, fs, bond, dims, pairs):
    """Use a shared N-substituent key only when *all* printed numbers can be accounted for."""
    parsed = [(cap, info, m) for cap, info in read if (m := _range_assignment(cap.text))]
    if len(parsed) != 2:
        return None
    rows = []
    letters = glyphs(free, gray, factor, fs)
    for cap, info, (start, end, suffix, group) in parsed:
        x0, x1 = info["x0"], info["x1"]
        y = cap.at[1] * dims[1] - 0.36 * fs
        # Confirm the real equals sign and recheck each letter. The dash
        # between numbers can have a relatively high text-template error.
        bars = [p for p in pairs if x0 < p.mid[0] < x1 and -0.31 * fs < p.mid[1] - y < 0.01 * fs]
        gs = sorted(
            (
                g
                for g in letters
                if x0 < g.pos[0] < x1 and abs(g.pos[1] - y) < 0.24 * fs and g.char.isalnum()
            ),
            key=lambda g: g.pos[0],
        )
        if (
            len(bars) != 1
            or "".join(g.char for g in gs) != f"{start}{end}{suffix}R{group}"
            or max(g.score for g in gs) > 0.155
        ):
            return None
        pivot = len(gs) - len(group)
        if not gs[pivot - 1].pos[0] < bars[0].mid[0] < gs[pivot].pos[0]:
            return None
        rows.append(
            dict(
                origin=info["origin"],
                group=group,
                interval=[start, end],
                suffix=suffix,
                equals=bars[0].idx,
                xy=[float(bars[0].mid[0] / bond), float(y / bond)],
            )
        )
    a, b = rows
    if (
        a["interval"] != b["interval"]
        or a["group"] == b["group"]
        or a["suffix"] == b["suffix"]
        or abs(a["xy"][0] - b["xy"][0]) * bond > 0.39 * fs
        or not 0.7 * fs < (b["xy"][1] - a["xy"][1]) * bond < 1.8 * fs
    ):
        return None
    first, last = a["interval"]
    slots = []
    tips = []
    for cap, info in read:
        if info.get("worst_error", 1) > 0.15 or "x0" not in info:
            continue
        y = (cap.at[1] * dims[1] - 0.36 * fs) / bond
        if y >= a["xy"][1] - 0.34:
            continue
        x = (info["x0"] + info["x1"]) * 0.5 / bond
        m = re.fullmatch(r"\*\{([1-9]\d{0,2})\}", cap.text.strip())
        if m and first <= int(m[1]) <= last:
            slots.append(dict(number=int(m[1]), origin=info["origin"], x=x, y=y))
        if cap.text == "R":
            p = next((p for p in free if p.idx == info["origin"]), None)
            if p is not None:
                ids = [
                    q.idx
                    for q in free
                    if np.all(q.lo >= p.lo - 0.01 * fs) and np.all(q.hi <= p.hi + 0.01 * fs)
                ]
                tips.append(dict(pos=p.mid / bond, path=p.idx, paths=ids))
    if {slot["number"] for slot in slots} != set(range(first, last + 1)) or len(slots) != len(tips):
        return None
    return dict(rows=rows, numbered=True, slots=slots, tips=tips, dims=dims / bond)


def _range_target(sk, table, rec):
    possible = []
    for i, n in enumerate(sk.nodes):
        if n.glyph is not None or n.label != "C" or len(n.edges) != 1:
            continue
        j, e = n.edges[0]
        anchor = sk.nodes[j]
        if (
            e.kind != "plain"
            or e.double
            or anchor.label != "N"
            or anchor.spelling != "N"
            or len(anchor.edges) != 3
        ):
            continue
        ray = unit(n.xy - anchor.xy)
        for tip in table["tips"]:
            delta = tip["pos"] - n.xy
            if (
                0.17 < delta @ ray < 0.62
                and abs(delta @ perp(ray)) < 0.103
                and 0.72 < norm(tip["pos"] - anchor.xy) < 1.32
            ):
                possible.append((i, tip))
    if not possible:
        return None
    x, _, right, bottom = np.array(rec["box"]) * np.tile(table["dims"], 2)
    below = [
        p
        for p in table["slots"]
        if x - 0.18 < p["x"] < right + 0.18 and -0.11 < p["y"] - bottom < 1.52
    ]
    if len(below) != 1 or len(possible) != 1:
        raise ValueError("Ambiguous R attachment or printed number for a shared range.")
    (i, tip), slot = possible[0], below[0]
    if slot.get("taken") or tip.get("taken"):
        raise ValueError("Repeated use of one printed number or R glyph.")
    slot["taken"] = tip["taken"] = True
    rows = [
        dict(row, compound=f"{slot['number']}{row['suffix']}", racemate=False)
        for row in table["rows"]
    ]
    return i, dict(tip, rows=rows, origin=slot["origin"])


def _check_range(table, records):
    """Repeated drawings of the same intermediate must agree, including stereochemistry."""
    if not all(p.get("taken") for p in table["slots"] + table["tips"]):
        raise ValueError(
            "Unresolved member of a shared R range. Review the complete legend and numbered drawings."
        )
    checked = {}
    for rec in records:
        variant = rec.get("variant")
        if not variant or not rec.get("selected"):
            continue
        label = variant["compound"]
        if checked.setdefault(label, rec["selected"]) != rec["selected"]:
            raise ValueError("Inconsistent structures printed for the same numbered R variant.")
