"""Keep clearly titled transition-state panels out of the molecular inventory.

This is deliberately a drawing layer. Neither a Newman projection nor a
partial bond in a proposed TS constitutes a specified tetrahedral centre.
"""

import re

import numpy as np

from .ink import norm, outline
from .inktext import arrows, read_captions
from .schema import Vector


def _plain(s):
    return re.sub(r"[~*{}^_]", "", s).strip()


def _boxes(marks, bond):
    groups = {}
    for p in marks:
        if p.width <= 0 or p.curved or len(p.xy) != 4 or min(p.ext) < 4.5 * bond:
            continue
        if np.any(np.min(abs(np.roll(p.xy, 1, axis=0) - p.xy), axis=1) > 0.01 * bond):
            continue
        if not all(
            np.min(np.linalg.norm(p.xy - v, axis=1)) < 0.015 * bond
            for v in (p.lo, p.hi, (p.lo[0], p.hi[1]), (p.hi[0], p.lo[1]))
        ):
            continue
        key = tuple(np.r_[p.lo, p.hi].round(3))
        groups.setdefault(key, []).append(p)
    return groups.values()


def _proof(group, p, gray, factor, fs, bond, dims):
    header = [q for q in group if q.hi[1] < p.lo[1] + 2.65 * fs]
    if len(header) < 10:
        return False
    words = [
        _plain(t.text).casefold()
        for t, _ in read_captions(header, gray, factor, fs, dims, local=True, panel=True)
    ]
    if not any(
        re.match(r"^(hypothesis|transition[- ]state model|proposed transition[- ]state)\b", t)
        for t in words
    ):
        return False
    # Do not swallow a conventional reaction inside a titled box.
    if any(v.kind == "forward" for v, _ in arrows(group, dims, bond)):
        return False
    words = [
        _plain(t.text)
        for t, _ in read_captions(group, gray, factor, fs, dims, local=True, panel=True)
    ]
    return any(re.search(r"\b(TS|transition[- ]state|Newman projection)\b", w) for w in words)


def _draw(group, frames, gray, factor, fs, bond, dims, *, face=False):
    lines = []
    letters = []
    p = frames[0]

    def line(a, b, w, mark, kind="rule", **options):
        if norm(a - b) < 0.02 * bond:
            return
        lines.append(
            (
                Vector(
                    kind=kind,
                    start=(a / dims).round(7).tolist(),
                    end=(b / dims).round(7).tolist(),
                    line_width=round(float(np.clip(w, 0.05, 9)), 4),
                    color=mark.color,
                    **options,
                ),
                {mark.idx},
            )
        )

    line(p.lo, p.hi, p.width, p, "frame", corner_radius=0, dashed=p.dashed)
    for q in group:
        if q.color == "#FFFFFF":
            continue
        w, h = q.ext
        if q.curved and len(q.xy) == 4 and abs(w - h) < 0.024 * bond:
            if 0.64 * bond < w < 2.6 * bond and q.width:
                for a in (-180, 180):
                    line(q.xy[0], q.xy[2], q.width, q, "arc", sweep=a)
            elif 0.09 * bond < w < 0.47 * bond and not q.width:
                line(q.mid - [0, h * 0.33], q.mid + [0, h * 0.33], 0.84 * w, q)
            continue
        e = outline(q)
        if not face and q.hi[1] < p.lo[1] + 2.65 * fs:
            letters.append(q)
            continue
        if e and (
            max(e.w0, e.w1) < 0.075 * fs
            or e.length > 0.81 * fs
            or abs(e.u[0]) > 0.28
            and abs(e.u[1]) > 0.19
            and max(e.w0, e.w1) < 0.32 * bond
        ):
            # Approximate a filled wedge by progressively wider rules.
            n = 6 if abs(e.w0 - e.w1) > 0.064 * bond else 1
            for i in range(n):
                t = (i + 0.5) / n
                line(
                    e.a + (e.b - e.a) * max(0, i - 0.09) / n,
                    e.a + (e.b - e.a) * min(n, i + 1.09) / n,
                    (1 - t) * e.w0 + t * e.w1,
                    q,
                )
            continue
        if not q.curved and len(q.xy) == 4 and max(w, h) < 0.20 * bond and min(w, h) > 0.032 * bond:
            if min(w, h) > 0.078 * fs and min(w, h) > 0.77 * max(w, h) and w < 0.18 * fs:
                letters.append(q)
            else:
                j = int(np.argmin(np.linalg.norm(q.xy - np.roll(q.xy, 1, axis=0), axis=1)))
                line(
                    (q.xy[j - 1] + q.xy[j]) / 2,
                    (q.xy[j - 2] + q.xy[(j + 1) % 4]) / 2,
                    norm(q.xy[j - 1] - q.xy[j]),
                    q,
                )
            continue
        # Outlined curved clash marks consist of two opposed, narrow contours.
        if (
            q.curved
            and len(q.xy) in (9, 14)
            and norm(q.xy[0] - q.xy[1]) < 0.01 * bond
            and max(w, h) > 0.43 * bond
        ):
            a = q.xy[0]
            b = q.xy[np.argmax(np.linalg.norm(q.xy - a, axis=1))]
            line(a, b, 0.043 * bond, q, "arc", sweep=55 if len(q.xy) == 9 else -55)
            continue
        letters.append(q)
    labels = read_captions(letters, gray, factor, fs, dims, local=True, panel=True)
    for c, _ in labels:
        if c.at[1] * dims[1] < p.lo[1] + 2.65 * fs and "*{" in c.text:
            c.bold = True
    return lines, labels


def panels(marks, gray, factor, fs, bond, dims, trace):
    consumed = set()
    drawing = []
    captions = []
    for frames in _boxes(marks, bond):
        p = frames[0]
        group = [q for q in marks if np.all(q.lo > p.lo) and np.all(q.hi < p.hi)]
        if any(q.idx in consumed for q in group) or not 32 < len(group) < 1150:
            continue
        face = _face_panel(group, p, gray, factor, fs, bond, dims)
        if not face and (
            min(p.ext) < 5 * bond or not _proof(group, p, gray, factor, fs, bond, dims)
        ):
            continue
        lines, labels = face or _draw(group, frames, gray, factor, fs, bond, dims)
        ids = {q.idx for q in group + frames}
        consumed.update(ids)
        drawing.extend(lines)
        captions.extend(labels)
        trace.setdefault("annotation_only", []).append(
            dict(
                box=(np.r_[p.lo, p.hi] / np.tile(dims, 2)).round(7).tolist(),
                paths=sorted(ids),
                reason="Re/Si face illustration with severed bonds. Editable graphical marks only. No molecule assigned."
                if face
                else "Titled transition-state model. Approximate editable lines and type only. No molecular graph, stereochemistry or reaction asserted.",
            )
        )
        trace.setdefault("warnings", []).append(
            "Review the separate stereochemical illustration. Projection, typography, curves, hatching and frame are approximate. No molecular exchange for this panel."
        )
    return [p for p in marks if p.idx not in consumed], drawing, captions


def _face_panel(group, p, gray, factor, fs, bond, dims):
    """Keep a labelled pair of faces with two open wavy cuts as illustration."""
    from .mechanism import _bent, wave

    waves = [s for q in group if (s := wave(q.scaled(bond), 0.043)) is not None]
    if len(waves) != 2 or any(v.kind == "forward" for v, _ in arrows(group, dims, bond)):
        return None
    arrows_in = list(_bent(group, dims, bond))
    if len(arrows_in) != 2:
        return None
    words = read_captions(group, gray, factor, fs, dims, local=True, panel=True)
    cues = {_plain(c.text).casefold().replace(" ", "").replace("−", "-") for c, _ in words}
    if not {"re-face", "si-face"}.issubset(cues):
        return None
    removed = {i for _, ids in arrows_in for i in ids} | {w.ids[0] for w in waves}
    lines, _ = _draw(
        [q for q in group if q.idx not in removed], [p], gray, factor, fs, bond, dims, face=True
    )
    lines.extend(arrows_in)
    for w in waves:
        for i in range(6):
            a, b = (w.a + (w.b - w.a) * (j / 6) for j in (i, i + 1))
            lines.append(
                (
                    Vector(
                        kind="arc",
                        start=(a * bond / dims).round(7).tolist(),
                        end=(b * bond / dims).round(7).tolist(),
                        color=w.color,
                        sweep=146 * (-1) ** i,
                        line_width=round(max(0.05, 0.043 * bond), 4),
                    ),
                    set(w.ids),
                )
            )
    return lines, words
