"""Compare separate PDF renders without consulting any reference chemistry."""

import math

import numpy as np

from .capture import MAX_AREA, capture


def _pair_rows(first, later):
    """One-to-one matches by page position only. Never choose by identity."""
    if len(first) != len(later) or not first:
        return []
    a = np.asarray([r["box"] for r in first])
    b = np.asarray([r["box"] for r in later])
    span = np.maximum(a[:, 2:] - a[:, :2], 0.008)
    distance = np.max(
        abs(a[:, None, :] - b[None, :, :]) / np.tile(span, (1, 2))[:, None, :], axis=2
    )
    nearest = np.argmin(distance, axis=1)
    if len(set(nearest)) != len(first) or any(
        row[j] > 0.22 for row, j in zip(distance, nearest, strict=True)
    ):
        return []
    return [int(j) for j in nearest]


def _compare_rows(first, later):
    order = _pair_rows(first, later)
    if not order:
        return {"issue": "count or drawing regions differ"}
    changes = []
    for pos, (a, i) in enumerate(zip(first, order, strict=True), 1):
        b = later[i]
        if a.get("selected") != b.get("selected") or a.get("variant", {}).get("compound") != b.get(
            "variant", {}
        ).get("compound"):
            row = {"position": pos, "other_position": i + 1, "other_graph": b.get("selected")}
            if a.get("selected") and b.get("selected"):
                from .stereocheck import difference

                row["comparison"] = difference(a["selected"], b["selected"])
            changes.append(row)
    return {"issue": "identity or substituent differs", "changes": changes} if changes else {}


def _scales(c):
    w, h = c.image.size
    dpi = c.info["dpi"]
    safe = min(1200, int(dpi * min(11990 / max(w, h), math.sqrt((MAX_AREA - 30000) / (w * h)))))
    yield dpi
    emitted = [dpi]
    for target in (720, 660, 780, 600, int(0.91 * dpi), int(0.83 * dpi)):
        n = min(target, safe)
        if n < 72 or any(abs(n - t) < 0.052 * t for t in emitted):
            continue
        yield n
        emitted.append(n)
        if len(emitted) >= 3:
            break


def verify_raster(src, c, recipe, choice):
    """If possible, require two matching complete readings of PDF raster art."""
    from .bitmap import bitmap_trace

    if src.suffix.lower() != ".pdf":
        fig, rows, trace = bitmap_trace(c, recipe, choice=choice)
        trace["warnings"].append("Single raster image. No independent PDF re-render is available.")
        return c, fig, rows, trace
    checks = []
    first = None
    stopped = None
    comparison = None
    for k, dpi in enumerate(_scales(c)):
        test = c if not k else capture(src, c.info["page"], c.info["box"], dpi, vectors=False)
        if test.info["sha256"] != c.info["sha256"]:
            raise ValueError("Source changed between automatic readings.")
        check = {"dpi": dpi}
        checks.append(check)
        try:
            fig, rows, trace = bitmap_trace(test, recipe, choice=choice)
        except ValueError as exc:
            check.update(complete=False, reason=str(exc)[:260])
            continue
        check.update(complete=bool(fig), regions=len(rows))
        if not fig:
            if stopped is None:
                stopped = (test, fig, rows, trace)
            check["reasons"] = [r["issue"] for r in rows if r.get("issue")][:6]
            continue
        if first is None:
            first = test, fig, rows, trace
        else:
            comparison = _compare_rows(first[2], rows)
            break
    if first is None and stopped is None:
        raise ValueError(
            "Raster readings stopped. " + checks[0].get("reason", "Review the original artwork.")
        )
    chosen, fig, rows, trace = first or stopped
    for k in ("scheme", "figure", "locator"):
        if k in c.info:
            chosen.info[k] = c.info[k]
    trace["render_checks"] = {
        "requested_dpi": c.info["dpi"],
        "used_dpi": chosen.info["dpi"],
        "attempts": checks,
        "agreed": comparison == {},
    }
    if chosen.info["dpi"] != c.info["dpi"]:
        trace["warnings"].append(
            f"Used a new {chosen.info['dpi']} dpi rendering of the same PDF crop."
        )
    if not first:
        return chosen, None, rows, trace
    if comparison:
        trace["render_checks"]["disagreement"] = comparison
        rows[0].update(
            issue="Different PDF renderings give conflicting graphs. Review the listed regions before export.",
            confidence="unresolved",
        )
        return chosen, None, rows, trace
    if comparison is None:
        if len(checks) > 1:
            rows[0].update(
                issue="Only one complete reading. Check the other PDF renderings before accepting the graph.",
                confidence="unresolved",
            )
            return chosen, None, rows, trace
        trace["warnings"].append(
            "A second resolution would exceed the local image limits. Check this single reading independently."
        )
    return chosen, fig, rows, trace
