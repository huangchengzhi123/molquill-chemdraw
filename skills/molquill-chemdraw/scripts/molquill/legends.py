"""Use only complete two-line substituent tables anchored to a single printed R."""

import re

import numpy as np

from .glyphs import glyphs, identify, words
from .ink import norm, perp, unit
from .inktext import read_captions


def _assignment(text):
    value = re.sub(r"[\s*~{}_]", "", text.partition(";")[0])
    m = re.fullmatch(r"(\([+±−-]\)[-−]?)?(\d{1,4}[a-zA-Z]?)R(?:=|−−)(H|Me|CH3)", value)
    if m is None:
        # A terminal OR can be defined by "R = TBS 16, 42%" or by
        # "R = Me; product name (16) 42% ...". Insist on a numbered
        # product and an actual yield. Never infer it from a spacer.
        v=re.sub(r"[\s*~{}_]", "", text)
        a=re.fullmatch(r"R(?:=|−−)(TBS|H|Me)(\d{1,4}[a-zA-Z]?),\d{1,3}(?:\.\d+)?%",v)
        if not a:
            a=re.fullmatch(r"R(?:=|−−)(TBS|H|Me);[a-zA-Z0-9-]{1,38}\((\d{1,4}[a-zA-Z]?)\)\d{1,3}(?:\.\d+)?%(?:for[a-zA-Z0-9]+)?",v)
        return (a[2],a[1],False) if a else None
    return m[2], "H" if m[3] == "H" else "Me", bool(m[1] and "±" in m[1])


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
    for cap, info in read_captions(free, gray, factor, fs, dims):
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
        len(rows) != 2
        or rows[0]["compound"] == rows[1]["compound"]
        or {r["group"] for r in rows} not in ({"H","Me"},{"H","TBS"})
        or rows[0]["leading_r"] != rows[1]["leading_r"]
        or abs(rows[0]["xy"][0] - rows[1]["xy"][0]) > 0.53
        or not 0.45 < rows[1]["xy"][1] - rows[0]["xy"][1] < 2.55
    ):
        return None
    x, y = rows[0]["xy"]
    if rows[0]["leading_r"]:
        possible=[]
        for w in words(glyphs(free,gray,factor,fs),fs,gap=0.20):
            if "".join(g.char for g in w)!="OR" or max(g.score for g in w)>0.14:
                continue
            a,b=w[0].pos/bond
            if abs(x-a) < 6.0 and 1.5<y-b<9 and abs(w[0].base-w[1].base)<0.07*fs:
                possible.append(w)
        if len(possible)!=1:return None
        w=possible[0]
        lo=np.min([g.mark.lo for g in w],0)
        hi=np.max([g.mark.hi for g in w],0)
        ids=[p.idx for p in free if np.all(p.lo>=lo-0.01*fs) and np.all(p.hi<=hi+0.01*fs)]
        return dict(path=w[0].mark.idx,pos=w[0].pos/bond,paths=ids,rows=rows,ether=True)
    if any(r["group"]=="TBS" for r in rows):return None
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
    targets = []
    for i, n in enumerate(sk.nodes):
        if n.glyph is not None or n.label != "C" or len(n.edges) != 1:
            continue
        j, e = n.edges[0]
        if e.kind not in (("plain","wedge","hash") if table.get("ether") else ("plain",)) or e.double:
            continue
        if table.get("ester") or table.get("ether"):
            if sk.nodes[j].label != "C" or not 2 <= len(sk.nodes[j].edges) <= 4:
                continue
        elif sk.nodes[j].label != "N" or len(sk.nodes[j].edges) != 3:
            continue
        start = sk.nodes[j].xy
        tip = unit(n.xy - start)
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
        node.label={"Me":"OMe","H":"O","TBS":"OTBS"}[row["group"]]
        node.spelling="OH" if node.label=="O" else node.label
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
            "reading": "CO2R" if table.get("ester") else "OR" if table.get("ether") else "R",
            "source": "legend",
        }
    )
    rec["variant"] = record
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
        if _assignment(cap.text) != (row["compound"], row["group"], row["racemate"]):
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
