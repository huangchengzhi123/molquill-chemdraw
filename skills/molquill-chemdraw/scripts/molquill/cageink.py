"""Restore interrupted strokes at perspective crossings of a bicyclo[2.2.2] cage.

Detection requires a printed reference H, three independent ink paths
between bridgeheads, an aligned back edge, and a repeat elsewhere in the
same panel. It never uses a chemical reference or paper identifiers.
"""

from dataclasses import dataclass

import numpy as np

from .ink import Stroke, norm, perp, unit


def _alone(xs):
    seq = list(xs)
    return seq[0] if len(seq) == 1 else None


def _frames(nodes):
    """Fit local axes from two vertical bonds and the two near-side branches."""
    for hydrogen, h in enumerate(nodes):
        if h.label != "H" or len(h.edges) != 1:
            continue
        anchor, _ = h.edges[0]
        p = nodes[anchor]
        if len(p.edges) != 4 or p.label != "C":
            continue
        down = p.xy - h.xy
        if not (0.68 < norm(down) < 1.20 and unit(down)[1] > 0.94):
            continue
        for sign in (1, -1):
            axis = np.array([sign, 0])

            def direction(j, base=p.xy, axis=axis):
                return (nodes[j].xy - base) @ axis

            flank = _alone(j for j, _ in p.edges if direction(j) < -0.46)
            front = _alone(j for j, _ in p.edges if direction(j) > 0.79)
            top = _alone(j for j, _ in p.edges if 0.24 < direction(j) < 0.76)
            if None in (front, flank, top):
                continue
            if (
                nodes[top].xy[1] >= p.xy[1] - 0.41
                or nodes[front].xy[1] <= p.xy[1] + 0.23
                or len(nodes[front].edges) != 3
            ):
                continue
            far = _alone(j for j, _ in nodes[top].edges if j != anchor)
            foot = _alone(
                j for j, _ in nodes[front].edges if nodes[j].xy[1] - nodes[front].xy[1] > 0.68
            )
            lower = _alone(
                j for j, _ in nodes[front].edges if direction(j) - direction(front) > 0.79
            )
            if None in (far, foot, lower):
                continue
            remote = _alone(
                j
                for j, _ in nodes[foot].edges
                if j != front
                and direction(j) > direction(foot) + 0.20
                and nodes[j].xy[1] < nodes[foot].xy[1] - 0.2
                and norm(nodes[j].xy - nodes[foot].xy) < 0.99
            )
            upper = _alone(
                j
                for j, _ in nodes[lower].edges
                if abs(direction(j) - direction(lower)) < 0.19
                and nodes[lower].xy[1] - nodes[j].xy[1] > 0.57
            )
            if None in (remote, upper):
                continue
            ring = [far, upper, lower, front, anchor, top]
            if len(set([*ring, foot, remote])) != 8 or any(
                nodes[j].label != "C" for j in (*ring, foot, remote)
            ):
                continue
            farpoint = nodes[top].xy + nodes[front].xy - p.xy
            if not (
                norm(farpoint - nodes[far].xy) < 0.46
                and 0.72 < norm(nodes[foot].xy - nodes[front].xy) < 1.31
                and 0.45 < norm(nodes[foot].xy - nodes[remote].xy) < 0.99
                and abs((farpoint - nodes[remote].xy)[0]) < 0.24
                and 0.75 < nodes[remote].xy[1] - farpoint[1] < 1.55
            ):
                continue
            outside = []
            for joint in (upper, lower):
                side = _alone(
                    j
                    for j, _ in nodes[joint].edges
                    if 0.35 < direction(j) - direction(joint) < 1.54
                )
                if side is None or nodes[side].label != "C":
                    break
                outside.append(side)
            if len(outside) == 2:
                yield Frame(sign, ring, hydrogen, flank, foot, remote, farpoint, *outside)


@dataclass
class Frame:
    sign: int
    ring: list
    hydrogen: int
    flank: int
    foot: int
    remote: int
    farpoint: np.ndarray
    above: int
    below: int


class Repair:
    def __init__(self, nodes, links, details, tokens, parts, mask, bond):
        self.nodes = nodes
        self.tokens = {t.ids[0]: t for t in tokens}
        self.details = details
        self.links = links
        self.parts = parts
        self.mask = mask
        self.bond = bond
        self.xy = np.array([n.xy for n in nodes])
        self.metrics = []
        self.components = []

    def profile(self, a, b, radius=0.086):
        offsets = np.linspace(0.055, 0.945, 48)[:, None, None]
        span = np.linspace(-radius, radius, 13)[None, :, None]
        points = a + (b - a) * offsets + perp(unit(b - a)) * span
        x, y = np.clip((points * self.bond).astype(int), 0, np.array(self.mask.shape[::-1]) - 1).T
        return self.mask[y, x].max(0) > 100

    def coverage(self, i, j):
        return float(self.profile(self.xy[i], self.xy[j]).mean())

    def near(self, point, label, limit):
        return [
            j
            for j in np.flatnonzero(np.linalg.norm(self.xy - point, axis=1) < limit).tolist()
            if self.nodes[j].label == label
        ]

    def substituent(self, point, label, limit):
        """Two alternative letter anchors can represent one printed group.

        Resolve only a single token. Prefer its actual bonded endpoint
        and keep ambiguity between two physical groups as a hard stop.
        """
        candidates = self.near(point, label, limit)
        if len(candidates) < 2:
            return _alone(candidates)
        ids = {self.nodes[j].glyph for j in candidates}
        if len(ids) != 1 or None in ids:
            return None
        joined = [j for j in candidates if self.nodes[j].edges]
        if joined:
            return _alone(joined)
        return min(candidates, key=lambda j: norm(self.xy[j] - point))

    def move(self, i, p):
        self.xy[i] = p
        self.nodes[i].xy = np.array(p)

    def drop(self, vertices):
        self.links[:] = [
            (i, j, e) for i, j, e in self.links if i not in vertices and j not in vertices
        ]

    def connect(
        self,
        i,
        j,
        *,
        kind="plain",
        double=None,
        min_ink=0.7,
        proof="visible cage path",
        parts=None,
        ink=None,
    ):
        if i == j:
            raise ValueError("Folded drawing has a degenerate edge.")
        if ink is None:
            ink = self.coverage(i, j)
        if ink < min_ink:
            raise ValueError(
                f"Insufficient evidence for {proof} ({i}, {j}, {ink:.2f}). Inspect the projection."
            )
        edge_id = len(self.details)
        width = 0.158 if kind == "bold" else 0.054
        start = self.xy[i].copy()
        end = self.xy[j].copy()
        e = Stroke((edge_id,), start, end, "#000000", width, width, kind=kind, double=double)
        self.links.append((i, j, e))
        self.details.append(
            dict(
                pair=[i, j],
                candidate=double or kind,
                coverage=round(float(ink), 4),
                components=sorted(set(parts if parts is not None else self.components)),
                widths=[width, width],
                length=round(e.length, 4),
                recovered=proof,
            )
        )
        self.metrics.append(edge_id)

    def reset(self):
        for n in self.nodes:
            n.edges = []
        for i, j, e in self.links:
            self.nodes[i].edges.append((j, e))
            self.nodes[j].edges.append((i, e))

    def hint(self, i, role):
        self.nodes[i].perspective = role

    def tag(self, i, t):
        # Associate a condensed group with the actual attachment end,
        # using a visible baseline and never a neighbouring compound name.
        target = self.nodes[i]
        target.label = t.label
        target.spelling = t.spelling
        target.glyph = t.ids[0]

    def remove(self, i, j):
        self.links[:] = [(a, b, e) for a, b, e in self.links if {a, b} != {i, j}]

    def terminals(self):
        """Join open ends to a unique glyph, preserving any printed double."""
        n = self.nodes
        xy = self.xy
        for i, tip in enumerate(n):
            if tip.glyph is not None or len(tip.edges) != 1 or tip.perspective:
                continue
            j, e = tip.edges[0]
            if not n[j].edges or len(n[j].edges) < 2:
                continue
            if e.kind != "plain" or norm(xy[i] - xy[j]) > 1.10:
                continue
            if any(
                n[k].perspective == "bridgeO" and unit(xy[k] - xy[j]) @ unit(xy[i] - xy[j]) > 0.98
                for k, _ in n[j].edges
            ):
                self.drop({i})
                continue
            matches = {}
            bound = {atom.glyph for atom in n if atom.edges and atom.glyph is not None}
            for k, m in enumerate(n):
                if m.glyph is None or k == j or m.perspective or norm(xy[k] - xy[i]) > 1.1:
                    continue
                if (
                    m.label == "O"
                    and not m.edges
                    and e.double
                    and m.spelling == "O"
                    or m.label == "Ph"
                    and m.glyph not in bound
                    and not e.double
                    or (
                        m.label == "N"
                        and m.spelling == "N"
                        and len(m.edges) == 2
                        and not e.double
                        and any(n[h].label == "O" and f.double for h, f in n[j].edges)
                    )
                ):
                    pass
                else:
                    continue
                pos = min(self.tokens[m.glyph].centres, key=lambda p: norm(p - xy[i]))
                gap = norm(xy[i] - pos)
                distance = norm(xy[j] - pos)
                if not (
                    0.14 < gap < 0.53
                    and 0.77 < distance < 1.49
                    and unit(xy[i] - xy[j]) @ unit(pos - xy[j]) > 0.967
                    and distance > norm(xy[j] - xy[i]) + 0.12
                ):
                    continue
                # Two ends of the same two-letter label are alternate
                # anchor positions. Count the token once, just as for a
                # two-sided dashed bond in rastergraph.
                matches[m.glyph] = (k, pos)
            if len(matches) != 1:
                continue
            k, pos = next(iter(matches.values()))
            self.move(k, pos)
            self.drop({i})
            self.connect(
                j,
                k,
                min_ink=0.57,
                double="center" if e.double else None,
                parts=self.details[e.ids[0]]["components"],
                proof="aligned terminal and glyph",
            )
            self.reset()
        self.reset()

    def secondary(self, m, tail):
        """Follow an interrupted back bond behind a foreground ring."""
        n = self.nodes
        xy = self.xy
        a, b = m.above, m.below
        for j in (a, b):
            # A wide-to-narrow taper at an sp2 carbon or a two-coordinate
            # saturated ring carbon cannot encode chirality at either end.
            for k, e in list(n[j].edges):
                if e.kind != "wedge" or n[k].label != "C":
                    continue
                info = self.details[e.ids[0]]
                if (
                    len(n[k].edges) == 2
                    and all(not h.double for _, h in n[k].edges)
                    and (j == tail == a or any(h.double for _, h in n[j].edges))
                    and info["coverage"] > 0.9
                    and min(info["widths"]) < 0.11
                ):
                    self.remove(j, k)
                    self.connect(j, k, min_ink=0.86, proof="junction flare on a nonstereogenic end")
                elif (
                    info.get("review") == "unusual intervertex distance"
                    and 1.22 < e.length < 1.49
                    and info["coverage"] > 0.94
                    and any(
                        h.kind == "hash" and self.details[h.ids[0]]["bars"] >= 3
                        for _, h in n[j].edges
                    )
                    and info["pair"][0] == j
                    and info["widths"][1] > info["widths"][0] * 1.33
                ):
                    info["recovered"] = "extended wedge opposite an independent hashed substituent"
                    del info["review"]
        self.reset()
        if tail != b or any(e.kind == "hash" for _, e in n[b].edges):
            return
        foreground = _alone(k for k, e in n[b].edges if e.kind == "bold")
        if foreground is None:
            raise ValueError("Missing foreground stroke in a folded ring.")
        stub = _alone(
            k
            for k, e in n[a].edges
            if n[k].glyph is None
            and len(n[k].edges) == 1
            and not e.double
            and 0.32 < norm(xy[k] - xy[a]) < 0.72
        )
        if stub is None:
            raise ValueError("Missing back stroke at a projected crossing.")
        far = _alone(
            j
            for k, e in n[b].edges
            if k != foreground and not n[k].perspective and n[k].label == "C"
            for j, h in n[k].edges
            if j != b
            and n[j].label == "C"
            and len(n[j].edges) == 1
            and 0.87 < norm(xy[j] - xy[a]) < 1.39
            and unit(xy[j] - xy[a]) @ unit(xy[stub] - xy[a]) > 0.973
        )
        if far is None:
            raise ValueError("No unique exit from a projected crossing.")
        directions = np.array([xy[far] - xy[a], xy[b] - xy[foreground]]).T
        if abs(float(np.linalg.det(directions))) < 0.25:
            raise ValueError("Unclear crossing angle.")
        x, y = np.linalg.solve(directions, xy[b] - xy[a])
        if not (0.26 < x < 0.93 and 0.12 < y < 0.89):
            raise ValueError("Projected bonds do not cross.")
        self.drop({stub})
        self.connect(a, far, min_ink=0.73, proof="occluded ring closure at foreground crossing")
        self.remove(b, foreground)
        self.connect(
            b, foreground, min_ink=0.92, kind="bold", proof="wide foreground bond at crossing"
        )
        # In a small raster ring the short inset of a double bond may
        # resemble a capital I. It must be isolated, wholly inside the
        # edge span and point along a specific carbon-carbon edge.
        for k, _ in list(n[far].edges):
            if k == a or n[k].label != "C" or len(n[k].edges) != 2:
                continue
            vec = unit(xy[far] - xy[k])
            length = norm(xy[far] - xy[k])
            inside = []
            for glyph in self.near((xy[far] + xy[k]) / 2, "I", 0.37):
                if n[glyph].edges or n[glyph].glyph is None:
                    continue
                p = next(p for p in self.parts if p.idx == n[glyph].glyph)
                delta = p.coords() / self.bond - xy[k]
                along = delta @ vec
                lateral = delta @ perp(vec)
                if (
                    0.38 * length < np.ptp(along) < 0.84 * length
                    and along.min() > 0.07
                    and along.max() < length - 0.033
                    and 0.13 < abs(np.mean(lateral)) < 0.25
                    and np.ptp(lateral) < 0.115
                    and (xy[b] - xy[k]) @ perp(vec) * np.mean(lateral) > 0
                    and p.density > 0.64
                ):
                    inside.append((glyph, p.idx, "left" if np.mean(lateral) > 0 else "right"))
            if len(inside) > 1:
                raise ValueError("Two possible insets at a folded ring.")
            if inside:
                glyph, cid, side = inside[0]
                n[glyph].glyph = None
                self.remove(k, far)
                self.connect(
                    k,
                    far,
                    min_ink=0.82,
                    double=side,
                    parts=[*self.components, cid],
                    proof="isolated parallel inset inside folded ring",
                )
        self.hint(foreground, "foreground")
        self.reset()

    def frame(self, m):
        a, u, v, b, c, t = m.ring
        x, y = m.foot, m.remote
        n = self.nodes
        xy = self.xy
        self.components = sorted(
            {cid for j, e in n[b].edges for cid in self.details[e.ids[0]]["components"]}
        )
        # Restore the obscured rear junction by translating the visible,
        # opposing edge. Every reconstructed stroke is checked below.
        self.move(a, m.farpoint)
        if not (
            self.coverage(a, t) > 0.8 and self.coverage(a, y) > 0.77 and self.coverage(a, u) > 0.74
        ):
            raise ValueError("A projected bridge is interrupted or ambiguous.")
        lo = min(xy[c, 0], xy[v, 0]) - 0.2
        hi = max(xy[c, 0], xy[v, 0]) + 0.2
        core = {*m.ring, x, y, m.hydrogen, m.flank}
        middle = {
            i
            for i, p in enumerate(xy)
            if lo < p[0] < hi
            and xy[u, 1] - 0.68 < p[1] < xy[x, 1] + 0.12
            and n[i].label in ("H", "C")
        }
        if any(n[i].label not in ("C", "H") for i in middle - core):
            raise ValueError("Unresolved projection label.")
        # The two endocyclic π bonds of a quinone, when present, are
        # outside this three-bridge test. Do not infer them from the cage.
        me = self.substituent(xy[y], "Me", 1.98)
        if me is None:
            raise ValueError("Detached or ambiguous substituent at a foreshortened bridge.")
        self.move(me, min(self.tokens[n[me].glyph].centres, key=lambda p: norm(p - xy[y])))
        vec = unit(xy[x] - xy[y])
        inset = []
        for p in self.parts:
            if not 0.21 < max(p.ext) / self.bond < 0.52:
                continue
            mid = p.mid / self.bond - (xy[x] + xy[y]) / 2
            if not (0.09 < abs(mid @ perp(vec)) < 0.23 and abs(mid @ vec) < 0.315):
                continue
            pts = p.coords() / self.bond
            if 0.21 < np.ptp(pts @ vec) < 0.52 and np.ptp(pts @ perp(vec)) < 0.134:
                inset.append(p.idx)
        right = (xy[me, 0] - xy[y, 0]) * m.sign > 0
        if len(inset) != int(right):
            raise ValueError(
                "Short parallel stroke at a bridge is ambiguous. Review the bond order."
            )
        if n[m.flank].glyph is None:
            groups = [
                (tok, min(tok.centres, key=lambda pos: norm(xy[m.flank] - pos)))
                for tok in self.tokens.values()
                if tok.label in ("iPr", "tBu", "Et", "Ph", "Me")
            ]
            groups = [
                (tok, pos)
                for tok, pos in groups
                if norm(xy[m.flank] - pos) < 0.49
                and 0.86 < norm(xy[c] - pos) < 1.42
                and unit(xy[c] - pos) @ unit(xy[c] - xy[m.flank]) > 0.977
            ]
            if len(groups) != 1:
                raise ValueError("Ambiguous abbreviated group at a projected bridge.")
            self.tag(m.flank, groups[0][0])
            self.move(m.flank, groups[0][1])
        self.drop(core | middle | {me})
        for i, role in zip(m.ring, ("far", "upper", "lower", "front", "flank", "top"), strict=True):
            self.hint(i, role)
        self.hint(x, "foot")
        self.hint(y, "remote")
        self.hint(me, "methyl")
        self.hint(m.hydrogen, "flankH")
        self.hint(m.flank, "substituent")
        self.connect(c, m.flank, min_ink=0.56)
        self.connect(c, m.hydrogen, min_ink=0.46)
        self.connect(c, t, min_ink=0.83)
        self.connect(t, a, min_ink=0.80)
        self.connect(a, u, min_ink=0.74)
        self.connect(u, v, min_ink=0.84)
        self.connect(v, b, min_ink=0.86, kind="bold" if not right else "plain")
        self.connect(b, c, min_ink=0.85, kind="bold" if not right else "plain")
        self.connect(b, x, min_ink=0.82)
        self.connect(
            x,
            y,
            double="left" if right and m.sign == 1 else "right" if right else None,
            parts=self.components + inset,
            min_ink=0.8,
        )
        self.connect(y, a, min_ink=0.77, proof="interrupted rear edge at a crossing")
        self.connect(y, me, min_ink=0.54)
        self.hint(m.above, "above")
        self.hint(m.below, "below")
        self.connect(u, m.above, min_ink=0.73)
        self.connect(v, m.below, min_ink=0.74)
        # Explicit hydrogen on the far junction is separate from the
        # enclosed letter at the lower bridge. Keep the latter implicit
        # if its glyph touches a stroke and cannot be isolated reliably.
        for site, role in ((u, "upperH"), (v, "lowerH")):
            candidates = [
                j
                for j in self.near(xy[site], "H", 1.33)
                if 0.59 < xy[site, 1] - xy[j, 1] < 1.1
                and 0.24 < (xy[site, 0] - xy[j, 0]) * m.sign < 0.85
                and j != m.hydrogen
            ]
            if len(candidates) == 1 and self.coverage(site, candidates[0]) > 0.42:
                h = candidates[0]
                self.drop({h})
                self.hint(h, role)
                self.connect(site, h, min_ink=0.41)
        tail = None
        if not right:
            oxygen = _alone(
                j
                for j in self.near(xy[y], "O", 1.76)
                if (xy[j, 0] - xy[y, 0]) * m.sign > 0.92
                and abs(xy[j, 1] - xy[y, 1]) < 0.96
                and self.coverage(y, j) > 0.61
            )
            if oxygen is None:
                raise ValueError("Unclear rear oxygen bridge.")
            hashed = {
                j
                for j, e in n[oxygen].edges
                if e.kind == "hash"
                and self.details[e.ids[0]].get("hatches", {}).get("bars", 0) >= 3
            }
            targets = []
            for dest in (m.above, m.below):
                distance = norm(xy[oxygen] - xy[dest])
                if 1.02 < distance < 1.59 and (
                    self.coverage(dest, oxygen) > 0.51 or dest in hashed
                ):
                    targets.append(dest)
            if len(targets) != 1:
                raise ValueError("Cannot locate both ends of an oxygen bridge.")
            tail = targets[0]
            self.hint(oxygen, "bridgeO")
            if tail not in hashed:
                self.drop({oxygen})
                self.connect(tail, oxygen, min_ink=0.51)
            self.connect(y, oxygen, min_ink=0.61)
            self.drop(
                {
                    j
                    for j in self.near(xy[oxygen], "C", 0.57)
                    if j not in core and j not in (m.above, m.below)
                }
            )
        self.reset()
        return tail


def recover_cages(nodes, links, details, tokens, parts, mask, bond, trace):
    frames = list(_frames(nodes))
    if len(frames) < 2:
        return
    work = Repair(nodes, links, details, tokens, parts, mask, bond)
    pending = []
    for frame in frames:
        work.metrics = []
        tail = work.frame(frame)
        pending.append((frame, tail, work.components))
        trace.setdefault("projected_cages", []).append(
            {
                "ink_components": work.components,
                "minimum_ink": min(details[i]["coverage"] for i in work.metrics),
                "oxygen_bridge": tail is not None,
            }
        )
    work.terminals()
    for frame, tail, cids in pending:
        work.components = cids
        work.secondary(frame, tail)
    trace["warnings"].append(
        "Repeated bicyclic perspective. Review every occluded edge and assumed near face independently."
    )
