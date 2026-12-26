"""Six-membered carbon chairs with a short front bridge and a fused five-ring.

Identify both visible cycles in the stroke graph and measure the broken
rear zigzag. No database lookup or alignment to a reference structure.
All assignments in a folded system are provisional, including mirrors.
"""

from dataclasses import dataclass

import numpy as np

from .cageink import Repair, _alone
from .ink import norm, perp, unit


@dataclass(frozen=True)
class Fold:
    joint: int
    top: int
    shoulder: int
    corner: int
    head: int
    near: int
    cap: int
    rear: int
    elbow: int
    turn: int
    crown: int
    hip: int
    sign: int


def frames(nodes):
    """A sloping front edge, rear gap, and parallel uprights are all required."""

    def carb(i):
        return nodes[i].label == "C" and nodes[i].glyph is None

    def around(i):
        return {j for j, e in nodes[i].edges if carb(j)}

    xy = np.array([n.xy for n in nodes])
    for a in range(len(nodes)):
        if not carb(a) or len(around(a)) != 4:
            continue
        top = _alone(
            j
            for j in around(a)
            if abs(xy[j, 0] - xy[a, 0]) < 0.19 and -0.999 < xy[j, 1] - xy[a, 1] < -0.54
        )
        if top is None:
            continue
        for sign in (1, -1):

            def across(i, j, sg=sign):
                return (xy[j, 0] - xy[i, 0]) * sg

            def below(i, j):
                return xy[j, 1] - xy[i, 1]

            near = _alone(
                i for i in around(a) if 0.27 < across(a, i) < 0.8 and 0.62 < below(a, i) < 1.26
            )
            if near is None:
                continue
            b = _alone(
                i
                for i in around(near)
                if 0.85 < across(near, i) < 1.44 and -0.55 < below(near, i) < 0.06
            )
            if b is None:
                continue
            corner = _alone(
                i for i in around(b) if abs(across(b, i)) < 0.27 and -1.62 < below(b, i) < -0.98
            )
            if corner is None:
                continue
            shoulder = _alone(
                i
                for i in around(corner) & around(top)
                if 0.61 < across(top, i) < 1.31 and -0.55 < below(top, i) < -0.12
            )
            if shoulder is None:
                continue
            cap = _alone(
                i for i in around(b) if 0.68 < across(b, i) < 1.31 and -0.06 < below(b, i) < 0.48
            )
            rear = _alone(
                i for i in around(a) if 0.77 < across(a, i) < 1.36 and -0.05 < below(a, i) < 0.56
            )
            hip = _alone(
                i for i in around(a) if -1.49 < across(a, i) < -0.62 and 0.18 < below(a, i) < 1.1
            )
            crown = _alone(
                i
                for i in around(top)
                if -1.33 < across(top, i) < -0.46 and -1.21 < below(top, i) < -0.14
            )
            if None in (cap, rear, hip, crown):
                continue
            turn = _alone(around(hip) & around(crown))
            elbow = _alone(
                i
                for i in around(cap)
                if -0.78 < across(cap, i) < -0.23 and -1.28 < below(cap, i) < -0.53
            )
            if None in (turn, elbow):
                continue
            if not (0.8 < across(rear, elbow) < 1.45 and -0.57 < below(rear, elbow) < 0.072):
                continue
            ring = (a, top, shoulder, corner, b, near, cap, rear, elbow, turn, crown, hip)
            if len(set(ring)) != len(ring):
                continue
            if not any(
                e.kind in ("wedge", "bold")
                for i in (near, b, cap)
                for j, e in nodes[i].edges
                if j in ring
            ):
                continue
            yield Fold(*ring, sign)


class FoldWork(Repair):
    def find_hydrogen(self, t, sign):
        """Require more than one disconnected bar between the H and the junction."""
        vec = np.array([sign, 0])
        h = _alone(
            i
            for i in self.near(self.xy[t], "H", 1.30)
            if 0.29 < (self.xy[i] - self.xy[t]) @ vec < 0.84
            and self.xy[i, 1] < self.xy[t, 1] - 0.67
        )
        if h is None:
            raise ValueError("Unclear reference hydrogen on a folded ring.")
        u = unit(self.xy[h] - self.xy[t])
        bars = []
        for p in self.parts:
            d = p.mid / self.bond - self.xy[t]
            if not (
                0.076 < d @ u < 0.85
                and abs(d @ perp(u)) < 0.10
                and 0.052 < max(p.ext) / self.bond < 0.41
            ):
                continue
            pts = p.coords() / self.bond
            span = np.ptp(pts @ perp(u))
            if np.ptp(pts @ u) < 0.187 and 0.075 < span < 0.39:
                bars.append((d @ u, span, p.idx))
        bars.sort()
        if not (
            2 <= len(bars) <= 6
            and 0.17 < bars[-1][0] - bars[0][0] < 0.72
            and bars[-1][1] > 1.32 * bars[0][1]
        ):
            raise ValueError("No unambiguous taper in the rear hydrogen hatching.")
        return h, bars

    def inset(self, i, j):
        u = unit(self.xy[j] - self.xy[i])
        mid = (self.xy[i] + self.xy[j]) / 2
        out = []
        for p in self.parts:
            if not 0.34 < max(p.ext) / self.bond < 1.1:
                continue
            d = p.mid / self.bond - mid
            if not 0.105 < abs(d @ perp(u)) < 0.34 or abs(d @ u) > 0.29:
                continue
            pts = p.coords() / self.bond
            if 0.43 < np.ptp(pts @ u) < 1.04 and np.ptp(pts @ perp(u)) < 0.175:
                out.append((p.idx, "left" if d @ perp(u) > 0 else "right"))
        if len(out) > 1:
            raise ValueError("Two possible insets on a projected five-ring.")
        return out[0] if out else (None, None)

    def restore(self, f):
        a, t, s, k, b, c, p, r, e, d, q, h = (
            f.joint,
            f.top,
            f.shoulder,
            f.corner,
            f.head,
            f.near,
            f.cap,
            f.rear,
            f.elbow,
            f.turn,
            f.crown,
            f.hip,
        )
        xy = self.xy
        n = self.nodes
        main = {a, t, s, k, b, c, p, r, e, d, q, h}

        def old(i, j):
            return _alone(edge for m, edge in n[i].edges if m == j)

        def width(i, j):
            return np.mean(self.details[old(i, j).ids[0]]["widths"])

        self.metrics = []
        self.components = sorted(
            {
                z
                for i in main
                for m, mark in n[i].edges
                if m in main
                for z in self.details[mark.ids[0]]["components"]
            }
        )
        if max(width(b, c), width(a, c), width(b, p)) < 1.33 * width(a, r):
            raise ValueError("Foreground of a folded ring is uncertain.")
        # Verify the crossing and its visible stubs, not just the two endpoints.
        bar = xy[b] - xy[k]
        raw = xy[e] - xy[r]
        u, v = np.linalg.solve(np.stack([raw, -bar], axis=1), xy[k] - xy[r])
        rear = self.profile(xy[r], xy[e])
        if not (
            0.26 < u < 0.81
            and 0.27 < v < 0.9
            and rear[:9].mean() > 0.69
            and rear[-9:].mean() > 0.69
            and 0.52 < rear.mean() < 0.97
            and (not rear[int(u * 48)].item() or not rear[8:-8].all())
        ):
            raise ValueError("Cannot verify the interrupted rear bond of the folded ring.")
        top_h, bars = self.find_hydrogen(t, f.sign)
        tip_h = _alone(
            i
            for i in self.near(xy[p], "H", 1.41)
            if 0.74 < f.sign * (xy[i, 0] - xy[p, 0]) < 1.4 and abs(xy[i, 1] - xy[p, 1]) < 0.67
        )
        if tip_h is None:
            raise ValueError("Check the outward H at a bridge cap.")
        oxy = _alone(
            j for j in self.near(xy[p] + [0, 1.2], "O", 0.48) if n[j].spelling in ("OH", "HO")
        )
        ac = []
        for j in self.near(xy[p] + [0, 1.2], "OAc", 1.25):
            tok = self.tokens[n[j].glyph]
            hits = [
                g.pos / self.bond
                for g in tok.chars
                if abs(g.pos[0] / self.bond - xy[p, 0]) < 0.26
                and 0.86 < g.pos[1] / self.bond - xy[p, 1] < 1.5
            ]
            if len(hits) == 1:
                ac.append((j, hits[0]))
        if len(ac) + int(oxy is not None) != 1:
            raise ValueError("Ambiguous oxygen label at a projected ring end.")
        if ac:
            oxy, pos = ac[0]
            if norm(xy[oxy] - pos) > 0.49:
                self.move(oxy, pos)
        me = self.substituent(xy[b] + [f.sign * 0.21, 0.96], "Me", 0.49)
        if me is None:
            raise ValueError("Expected one methyl group below the projected bridgehead.")
        mp = np.mean(self.tokens[n[me].glyph].centres, axis=0)
        if norm(mp - xy[b]) < 0.75 or (mp[0] - xy[b, 0]) * f.sign < 0.075:
            raise ValueError("Unclear methyl direction at a bridge.")
        self.move(me, mp)
        keep = {top_h, me, tip_h, oxy}
        # Two small ends of an interrupted line or of shortened label
        # bonds are not separate atoms. Never discard an extended branch.
        detached = set()
        for i, targets in (
            (b, {c, p, k, me}),
            (r, {a, e}),
            (e, {p, r}),
            (p, {b, e, tip_h, oxy}),
            (t, {a, q, s, top_h}),
        ):
            for j, stroke in n[i].edges:
                if j in targets:
                    continue
                if j in main or n[j].glyph is not None or len(n[j].edges) != 1 or stroke.double:
                    raise ValueError("Unexpected substituent on the rear face of a chair.")
                if i in (r, e):
                    if abs((xy[j] - xy[r]) @ perp(unit(raw))) > 0.147 or norm(xy[i] - xy[j]) > 0.61:
                        raise ValueError("Misaligned ends of a broken chair bond.")
                elif i in (p, b):
                    if not any(
                        norm(xy[j] - xy[y]) < 0.72
                        and unit(xy[j] - xy[i]) @ unit(xy[y] - xy[i]) > 0.89
                        for y in targets
                    ):
                        raise ValueError("Unmatched carbon branch on a folded ring.")
                else:
                    raise ValueError("Unmatched branch at the junction hydrogen.")
                detached.add(j)
        extras = {j for j, _ in n[c].edges if j not in (a, b)}
        if len(extras) > 1:
            raise ValueError("More than one branch at a one-carbon bridge.")
        pendant = next(iter(extras), None)
        double = None
        if pendant is not None:
            double = old(c, pendant).double
            if n[pendant].glyph is None:
                if not double or len(n[pendant].edges) != 1:
                    raise ValueError("Unresolved bridge substituent.")
                detached.add(pendant)
                pendant = _alone(j for j in self.near(xy[pendant], "O", 0.69) if not n[j].edges)
            if pendant is None or n[pendant].label not in ("O", "OCS2Me", "OAc", "OMe", "OEt"):
                raise ValueError("Ambiguous oxygen on the short bridge.")
            if double and n[pendant].spelling != "O":
                raise ValueError("Check double bond to a substituted oxygen.")
            keep.add(pendant)
        elif any(self.coverage(c, j) > 0.42 for j in self.near(xy[c], "O", 1.43)):
            raise ValueError("Unattached oxygen below a projected bridge.")
        # The optional carbonyl of the five-ring can end in a short
        # detached stroke. Require a printed O in line with both strokes.
        for j, link in list(n[h].edges):
            if j in main or n[j].glyph is not None:
                continue
            if not link.double or len(n[j].edges) != 1:
                raise ValueError("Unresolved terminal branch of fused ring.")
            z = _alone(
                v
                for v in self.near(xy[j], "O", 0.66)
                if not n[v].edges
                and n[v].spelling == "O"
                and unit(xy[v] - xy[h]) @ unit(xy[j] - xy[h]) > 0.935
            )
            if z is None:
                raise ValueError("Unclear carbonyl at the end of a fused ring.")
            self.drop({j})
            self.connect(
                h, z, double="center", min_ink=0.48, proof="Carbonyl pair aligned with a detached O"
            )
        inset, order = self.inset(q, d)
        extra, bottom = self.inset(d, h)
        if order and bottom:
            raise ValueError("Two possible alkene marks in the same projection.")
        if (old(q, d).double and not order) or (old(d, h).double and not bottom):
            raise ValueError("Review the second stroke of a fused ring double bond.")
        for i in keep:
            if any(j not in main for j, _ in n[i].edges):
                raise ValueError("A label is shared between competing fragments.")
        self.drop(detached)
        self.drop(keep)
        self.links[:] = [(i, j, mark) for i, j, mark in self.links if not (i in main and j in main)]
        for i, role in [
            (a, "joint"),
            (t, "top"),
            (s, "shoulder"),
            (k, "corner"),
            (b, "head"),
            (c, "near"),
            (p, "cap"),
            (r, "rear"),
            (e, "elbow"),
            (d, "turn"),
            (q, "crown"),
            (h, "hip"),
            (top_h, "topH"),
            (tip_h, "capH"),
            (me, "axialMe"),
            (oxy, "capO"),
        ]:
            self.hint(i, "fold_" + role)
        for i, j in [(a, t), (t, s), (s, k), (k, b), (a, r), (t, q), (h, a)]:
            self.connect(i, j, min_ink=0.765)
        for i, j in [(a, c), (c, b), (b, p), (p, e)]:
            self.connect(i, j, min_ink=0.77, kind="bold")
        self.connect(r, e, proof="Gap in rear bond at the upright crossing", min_ink=0.52)
        for i, j, inside, piece in [(q, d, order, inset), (d, h, bottom, extra)]:
            if piece is not None:
                self.components.append(piece)
            self.connect(
                i, j, double=inside, kind="bold" if j == h and not inside else "plain", min_ink=0.76
            )
        if pendant is not None:
            self.hint(pendant, "fold_pendant")
            self.connect(c, pendant, min_ink=0.46, double="center" if double else None)
        self.connect(p, tip_h, min_ink=0.45)
        self.connect(p, oxy, min_ink=0.45)
        self.connect(
            b,
            me,
            kind="bold",
            min_ink=0.437,
            proof="Taper below a projected bridgehead. Resolve depth from both closed rings.",
        )
        self.connect(
            t,
            top_h,
            kind="hash",
            parts=[i for _, _, i in bars],
            min_ink=0.31,
            proof="Tapered bars leading to printed hydrogen",
        )
        self.details[-1]["bars"] = len(bars)
        self.details[-1]["hatches"] = {
            "bars": len(bars),
            "pitch": round(np.mean(np.diff([v for v, _, _ in bars])), 5),
        }
        self.reset()
        return dict(
            components=self.components,
            front_width_ratio=round(float(max(width(b, c), width(a, c)) / width(a, r)), 3),
            rear_coverage=round(float(rear.mean()), 4),
            hatch_components=[z for _, _, z in bars],
            mirror=f.sign < 0,
        )


def marker(xy, rgb, bond):
    # A coloured disc at an unsaturated carbon sometimes widens its
    # adjacent line. Require a full annulus and no colour further out.
    a = np.arange(32) * np.pi / 16
    rays = np.stack([np.sin(a), np.cos(a)], 1)

    def fraction(radius):
        x, y = np.rint((xy + rays * radius) * bond).astype(int).T
        if min(x.min(), y.min()) < 0 or x.max() >= rgb.shape[1] or y.max() >= rgb.shape[0]:
            return 0
        return float(np.mean(np.ptp(rgb[y, x], axis=1) > 66))

    return (
        max(fraction(r) for r in [0.01, 0.41]) < 0.18
        and min(fraction(r) for r in [0.219, 0.253]) > 0.89
    )


def recover_folds(nodes, links, details, tokens, parts, mask, bond, rgb, trace):
    found = list(frames(nodes))
    if len(found) < 2:
        return
    w = FoldWork(nodes, links, details, tokens, parts, mask, bond)
    done = set()
    for f in found:
        if done.intersection((f.joint, f.head)):
            raise ValueError("More than one perspective frame fits a bridgehead.")
        done.update((f.joint, f.head))
        info = w.restore(f)
        for j, e in nodes[f.crown].edges:
            if j in (f.turn, f.top) or nodes[j].glyph is not None:
                continue
            if any(mark.double for _, mark in nodes[j].edges) and marker(w.xy[j], rgb, bond):
                if e.kind == "wedge":
                    e.kind = "plain"
                    details[e.ids[0]].update(
                        candidate="single", recovered="Coloured annulus touching an sp2 junction"
                    )
                info["coloured_disc"] = w.xy[j].round(6).tolist()
        trace.setdefault("folded_rings", []).append(info)
    trace["warnings"].append(
        "Repeated folded ring with a rear gap and short bridge. Check each projection independently, including both hydrogen directions and the ring-end substituents."
    )
