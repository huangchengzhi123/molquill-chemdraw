"""Visual evidence, independent from graph validation. Never warp individual atoms to raise a score."""

from html import escape

import numpy as np
from PIL import Image

from .capture import capture, fresh, png, save
from .pipeline import json_bytes


def ink(image):
    return (np.asarray(image.convert("L")) < 185).astype(np.uint8)


def _frame(mask):
    import cv2

    x, y, w, h = cv2.boundingRect(mask)
    if not w or not h:
        raise ValueError("No foreground ink to compare")
    return np.array([x + w / 2, y + h / 2]), max(w, h)


def _warp(a, ratio, offset, edge, bg=0, mode=None):
    import cv2

    mat = np.array([[ratio, 0, offset[0]], [0, ratio, offset[1]]], dtype=np.float64)
    return cv2.warpAffine(
        a, mat, (edge, edge), flags=cv2.INTER_LINEAR if mode is None else mode, borderValue=bg
    )


def _peak(score, point):
    """Parabolic peak interpolation avoids whole-pixel jumps on the smaller fit grid."""
    x, y = point
    result = np.array([x, y], dtype=float)
    if not (0 < x < score.shape[1] - 1 and 0 < y < score.shape[0] - 1):
        return result
    for i, row in enumerate((score[y, x - 1 : x + 2], score[y - 1 : y + 2, x])):
        a, b, c = map(float, row)
        curvature = a - 2 * b + c
        if curvature < -1.0e-8:
            result[i] += float(np.clip((a - c) / (2 * curvature), -0.5, 0.5))
    return result


def align(reference, candidate, *, fit=True, precise=False):
    """Map candidate pixels to reference pixels by scale and translation, with no reflection."""
    import cv2

    left = ink(reference)
    right = ink(candidate)
    a, L = _frame(left)
    b, R = _frame(right)
    if left.shape == right.shape and np.array_equal(left, right):
        return 1.0, np.zeros(2), 1.0
    match = 0.0
    best = (L / R, a - b * L / R)
    if fit:
        # A blurred correlation objective locates matching strokes despite differences in font metrics.
        extent = 292
        offset = np.array([208.0, 208.0])
        norm = extent / L

        def blur(data, s):
            sigma = max(0.75, 1.9 / s)
            if sigma > 10:
                # Large pages: reduce before smoothing, then map back to the same frame.
                ratio = 10 / sigma
                size = tuple(max(1, round(d * ratio)) for d in data.shape[::-1])
                small = cv2.resize(data.astype(np.float32), size, interpolation=cv2.INTER_AREA)
                return cv2.resize(cv2.GaussianBlur(small, (0, 0), 10), data.shape[::-1])
            return cv2.GaussianBlur(data.astype(np.float32), (0, 0), sigma)

        target = _warp(blur(left, norm), norm, offset - a * norm, 416)
        template = blur(right, extent / R)
        trial = 1.0
        stages = [np.arange(0.84, 1.161, 0.04), np.arange(-0.035, 0.036, 0.007)]
        if precise:
            stages.append(np.arange(-0.006, 0.0061, 0.001))
        for stage in stages:
            start = trial
            for delta in stage:
                factor = delta if delta > 0.5 else start + delta
                scale = factor * extent / R
                crop = _warp(template, scale, offset - b * scale - 22, 372)
                if not crop.any():
                    continue
                sim = cv2.matchTemplate(target, crop, cv2.TM_CCORR_NORMED)
                _, value, _, pt = cv2.minMaxLoc(sim)
                if value > match:
                    match = value
                    trial = factor
                    ratio = scale / norm
                    peak = _peak(sim, pt) if precise else np.array(pt)
                    best = (ratio, a - b * ratio + (peak - 22) / norm)
    return *best, round(float(match), 5)


def _differences(ref, cand, tolerance):
    import cv2

    a = ink(ref)
    b = ink(cand)

    def distance_to(mask):
        return cv2.distanceTransform(1 - mask, cv2.DIST_L2, cv2.DIST_MASK_PRECISE)

    only_a = (a == 1) & (distance_to(b) > tolerance)
    only_b = (b == 1) & (distance_to(a) > tolerance)
    recall = 1 - only_a.sum() / max(int(a.sum()), 1)
    precision = 1 - only_b.sum() / max(int(b.sum()), 1)
    f1 = 2 * recall * precision / max(recall + precision, 1e-10)
    strict = (a & b).sum() / max(int((a | b).sum()), 1)
    overlay = np.full((*a.shape, 3), 255, dtype=np.uint8)
    overlay[(a | b) > 0] = [27, 50, 65]
    overlay[(a > b)] = [202, 55, 104]
    overlay[(b > a)] = [0, 147, 157]
    diff = np.full_like(overlay, 255)
    diff[(a | b) > 0] = [225, 231, 234]
    diff[only_a] = [193, 26, 82]
    diff[only_b] = [0, 131, 144]
    zones = (only_a | only_b).astype(np.uint8)
    fat = cv2.dilate(zones, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (13, 13)))
    _, _, stats, _ = cv2.connectedComponentsWithStats(fat)
    hotspots = []
    for x, y, w, h, _ in stats[1:].tolist():
        count = int(zones[y : y + h, x : x + w].sum())
        if count > 5:
            hotspots.append({"error_pixels": count, "box_px": [x, y, x + w, y + h]})
    metric = {
        "tolerance_px": tolerance,
        "recall": round(float(recall), 5),
        "precision": round(float(precision), 5),
        "stroke_f1": round(float(f1), 5),
        "exact_ink_iou": round(float(strict), 5),
        "regions": sorted(hotspots, key=lambda h: -h["error_pixels"])[:16],
    }
    return metric, Image.fromarray(overlay), Image.fromarray(diff)


def compare_images(ref, cand, *, tolerance=3):
    """Use one coordinate frame for all overlays, preserving aspect ratios and all unmatched ink."""
    import cv2

    if not 0 <= tolerance <= 12:
        raise ValueError("Choose a tolerance from 0 to 12 px")
    cv2.setNumThreads(1)
    ratio, offset, score = align(ref, cand, precise=True)
    # Include the union of both extents. Nothing can improve the score by cropping a mismatch.
    points = []
    for img, scale, shift in [(ref, 1, np.zeros(2)), (cand, ratio, offset)]:
        x, y, w, h = cv2.boundingRect(ink(img))
        points.extend([scale * np.array([x, y]) + shift, scale * np.array([x + w, y + h]) + shift])
    lo = np.min(points, axis=0)
    size = np.max(points, axis=0) - lo
    scale = 1200.0 / max(size)
    margin = 36
    width, height = np.ceil(size * scale + 2 * margin).astype(int)

    def render(img, mul, shift):
        rgb = np.array(img.convert("RGB"))
        edge = max(width, height)
        space = _warp(rgb, scale * mul, (shift - lo) * scale + margin, int(edge), (255, 255, 255))
        return Image.fromarray(space[:height, :width])

    one = render(ref, 1, np.zeros(2))
    two = render(cand, ratio, offset)
    metrics, overlay, residual = _differences(one, two, tolerance)
    metrics.update(
        {
            "alignment": "uniform scale and translation only",
            "ink_long_edge": 1200,
            "comparison_size": list(one.size),
            "correlation": score,
            "candidate_to_reference": {"scale": float(ratio), "xy": offset.tolist()},
            "notice": "Image metrics are not chemical confidence or proof of identity. Inspect all atoms, labels, wedges and arrows.",
        }
    )
    for r in metrics["regions"]:
        x, y, u, v = r["box_px"]
        mapped = (np.array([x, y, u, v]) - margin) / scale + np.tile(lo, 2)
        r["source_box"] = (mapped / np.array(ref.size * 2)).clip(0, 1).round(6).tolist()
    return metrics, {
        "original.png": png(one),
        "redraw.png": png(two),
        "overlay.png": png(overlay),
        "differences.png": png(residual),
    }


def _flag_panel(records):
    labels = {
        "stereocentre": "手性中心",
        "bond-order": "键级",
        "bond-stereo": "双键构型",
        "connectivity-or-composition": "连接关系或组成不同",
        "ambiguous-correspondence": "存在多种原子对应方式",
    }
    pins = []
    rows = []
    for index, record in enumerate(records or [], 1):
        for alternative in record.get("alternative_differences", []):
            for flag in alternative["differences"]:
                if len(rows) >= 24:
                    break
                n = len(rows) + 1
                label = labels.get(flag["kind"], "结构差异")
                if "source_xy" in flag:
                    x, y = flag["source_xy"]
                    pins.append(
                        f'<b class="pin" style="left:{100 * x:.4f}%;top:{100 * y:.4f}%">{n}</b>'
                    )
                detail = ""
                if flag["atoms"]:
                    atoms = "、".join(str(i) for i in flag["atoms"])
                    detail = (
                        f" · 原子 {atoms} · 给定 {flag['expected']}，另一候选 {flag['observed']}"
                    )
                rows.append("<li>" + escape(f"结构 {index} · {label}{detail}") + "</li>")
    if not rows:
        return ""
    return (
        "<details open><summary>需要核对的化学差异</summary>"
        "<p>部分尺寸的识别结果与给定结构不符。圈出的位置为近似坐标，原子序号按输入顺序从 0 开始。"
        '完整记录见 <a href="recognition.json">识别报告</a>。</p>'
        '<section style="overflow:hidden"><img src="reference.png" alt="原图中的候选差异">'
        + "".join(pins)
        + "</section><ol>"
        + "".join(rows)
        + "</ol></details>"
    )


def _candidate(smiles, title):
    """Illustrative layout only. Canonical optical strings do not retain source coordinates."""
    import base64

    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D

    try:
        mol = Chem.MolFromSmiles(smiles)
        drawer = rdMolDraw2D.MolDraw2DCairo(600, 320)
        drawer.drawOptions().includeMetadata = False
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        rendered = base64.b64encode(drawer.GetDrawingText()).decode("ascii")
        img = f'<img src="data:image/png;base64,{rendered}" alt="候选结构示意图">'
    except (ValueError, RuntimeError, TypeError):
        img = ""
    return f"<article><strong>{escape(title)}</strong>{img}<code>{escape(smiles)}</code></article>"


def unresolved(records, can_trace, failure=None):
    """Distinguish hypotheses from a verified drawing when optical reconstruction stops."""
    sections = ["<h2>文件回读未通过</h2><p>" + escape(failure) + "</p>"] if failure else []
    boxes = []
    for i, r in enumerate(records, 1):
        if "issue" not in r:
            continue
        left, top, right, bottom = r["box"]
        boxes.append(
            f'<b class="box" style="left:{100 * left:.4f}%;top:{100 * top:.4f}%;'
            f'width:{100 * (right - left):.4f}%;height:{100 * (bottom - top):.4f}%"><i>{i}</i></b>'
        )
        cards = []
        if r.get("expected"):
            cards.append(_candidate(r["expected"], "给定参照"))
        for smiles, count in r["candidate_counts"].items():
            cards.append(_candidate(smiles, f"识别候选 · {count} 次"))
        sections.append(
            f'<h2>分子 {i}</h2><p>{escape(r["issue"])}</p><div class="list">'
            + "".join(cards)
            + "</div>"
        )
    guide = (
        (
            '<p>已有独立参照的分子可在<a href="trace.html">原子定位页</a>中对准原图。'
            "其余分子需逐个复核。</p>"
        )
        if can_trace
        else ""
    )
    return (
        """<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none';img-src 'self' file: data:;style-src 'unsafe-inline';base-uri 'none'">
<title>MolQuill · 识别待核对</title><style>
body{max-width:1100px;padding:0 5%;margin:4vh auto;color:#183743;background:#f6f8f5;font:16px/1.66 system-ui,sans-serif}
header,a,strong{color:#006e66;font-weight:700}h1,h2{line-height:1.28}
section{position:relative;background:white}img{display:block;width:100%;height:auto}
.box{border:2px solid #ae1847;position:absolute;box-sizing:border-box}.box i{padding:.1em .45em;background:#ae1847;color:white}
.list{display:grid;gap:14px;grid-template-columns:repeat(auto-fit,minmax(min(100%,265px),1fr))}
article{background:white;border-radius:12px;padding:16px;border:1px solid #ccdddc}article img{max-width:400px;margin:auto}code{overflow-wrap:anywhere}
footer{border-top:1px solid #c5d8d4;padding:18px 0;margin-top:24px}</style></head><body>
<header>MOLQUILL　 /　 REVIEW</header><h1>先核对这些结构</h1>
<p>识别结果不足以确认整张图，已暂停导出。玫红框标出需要复核的分子。下方是候选结构的示意图，方向可能与原图不同。同一张图在不同尺寸下重复识别，次数不能证明结构正确。</p>
<section><img src="reference.png" alt="原始图像及待核对区域">"""
        + "".join(boxes)
        + "</section>"
        + guide
        + "".join(sections)
        + "<footer>请缩小选框，核对邻近文字和楔线，或补充经独立核对的异构 SMILES。"
        '　<a href="recognition.json">识别报告</a>　<a href="blueprint.json">原标注</a></footer></body></html>'
    ).encode("utf-8")


def _trace_notes(records):
    rows = []
    for j, rec in enumerate(records or [], 1):
        notes = list(rec.get("trace", {}).get("notes", []))
        if rec.get("stereo_completion"):
            count = len(rec["stereo_completion"]["vertices"])
            notes.insert(0, f"根据另行给定的结构补了 {count} 个手性中心，请复核新增楔线。")
        if rec.get("landmark_measurements"):
            edits = sum("reviewed" in t for t in rec["landmark_measurements"])
            notes.insert(0, f"据标点估计键，另有 {edits} 处明确的键标注。")
        if notes:
            rows.append(f"<li>结构 {j} · " + escape(" ".join(notes)) + "</li>")
    return (
        "<details open><summary>图稿核对提示</summary><ul>" + "".join(rows) + "</ul></details>"
        if rows
        else ""
    )


def html(metrics, status, records=None, *, stereo=False):
    title = escape(status)
    return (
        """<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>MolQuill · 原图与重绘核对</title>
<style>body{max-width:990px;margin:4vh auto;color:#123144;background:#f7f9f8;font:16px/1.6 Arial,'Microsoft YaHei',sans-serif;padding:0 5vw}
header{border-bottom:1px solid #acc3c3;padding-bottom:14px;color:#007268;font-weight:700;letter-spacing:.08em}
h1{line-height:1.25}section{position:relative;background:white;line-height:0;border:1px solid #c8d8d6}
img{width:100%;height:auto}#after{position:absolute;inset:0;clip-path:inset(0 0 0 50%)}
#line{width:2px;position:absolute;left:50%;top:0;bottom:0;background:#117978}
input{width:100%;accent-color:#087b76}span{float:right}strong,a{color:#00746c}
footer{margin:22px 0;font-size:14px}summary{cursor:pointer;margin:1em 0;color:#06686b}
.pin{position:absolute;transform:translate(-50%,-50%);color:#b41042;border:2px solid #c52158;
width:32px;height:32px;border-radius:50%;text-shadow:1px 1px 2px white;background:#ffcada35;
text-align:center;line-height:30px;font-size:12px;box-shadow:0 0 0 1px #ffffffc0}
</style><header>MOLQUILL　 /　 FIGURE REVIEW</header>
<h1>原图与重绘核对</h1><p>"""
        + title
        + "</p>"
        + (
            '<p><a href="stereo.html"><strong>逐中心看原图和重绘局部 ↗</strong></a>　核查立体键、透视推断、双键和未指定构型</p>'
            if stereo
            else ""
        )
        + _flag_panel(records)
        + _trace_notes(records)
        + """
<strong>原图<span>重绘</span></strong>
<section><img src="original.png" alt="原图"><img id="after" src="redraw.png" alt="重绘"><i id="line"></i></section>
<input aria-label="左右拖动比较原图与重绘图" type="range" value="50" oninput="document.getElementById('after').style.clipPath='inset(0 0 0 '+this.value+'%)';document.getElementById('line').style.left=this.value+'%'">
<p>拖动滑块比较。两图仅按比例缩放和平移，未做局部拉伸。图中有效笔画区域长边统一为 1200 像素。</p>
<p><strong>笔画 F1　"""
        + f"{metrics['stroke_f1']:.3f}"
        + """</strong>　容差 """
        + str(metrics["tolerance_px"])
        + """ 像素　｜　严格笔画交并比 """
        + f"{metrics['exact_ink_iou']:.3f}"
        + """</p>
<p>这些数值只描述笔画重合程度。一个手性中心或一根双键即使画错，也可能得到很高的重合度。</p>
<details open><summary>重点差异 · 玫红为原图独有，青色为重绘独有，浅灰为邻近笔画</summary><img src="differences.png" alt="容差外的差异"></details>
<details><summary>精确叠加 · 深色为两图重合</summary><img src="overlay.png" alt="逐像素叠加"></details>
<footer><a href="comparison.json">下载差异坐标</a>　请逐一核对键级、立体化学、缩写、原子、电荷、箭头和条件文字。</footer></html>"""
    ).encode("utf-8")


def compare_files(src, drawing, out, page=1, box=(0, 0, 1, 1), dpi=360, tolerance=3):
    fresh(out)
    original = capture(src, page, box, dpi)
    new = capture(drawing, dpi=dpi)
    metrics, files = compare_images(original.image, new.image, tolerance=tolerance)
    metrics.update(source=original.info, drawing=new.info)
    save(
        out,
        {
            **files,
            "comparison.json": json_bytes(metrics),
            "review.html": html(metrics, "仅比对图像。未核对化学结构。"),
        },
    )
    return {
        "ok": True,
        "path": str(out.resolve()),
        "stroke_f1": metrics["stroke_f1"],
        "chemical_check": False,
    }
