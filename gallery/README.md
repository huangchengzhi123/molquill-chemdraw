# MolQuill gallery · 可编辑示例

Each PNG is a rendering of an SVG exported after saving and reopening the CDX in Windows ChemDraw 23.1.1.3. Follow a CDXML link and use **Download raw file** to edit the original drawing. Open the JSON or CSV to change the inputs.

每组示例提供原始输入、可编辑 CDXML 和预览。可复制输入文件，修改名称、结构、布局或配色，再生成独立的新版本。

Try the [offline atom placement exercise](practice.html) with [L-DOPA](levodopa.png). Download the HTML and open it locally. The [one-page introduction](overview.pdf) also contains two editable CDXML attachments.

下载[原子定位练习](practice.html)后双击打开，用两个定位点对齐左旋多巴的 14 个原子。可在练习页中另存[原图](levodopa.png)和定位文件。[一页介绍](overview.pdf)也内附两份可编辑的 CDXML。

| Figure · 图例 | Input | Editable | Preview |
| --- | --- | --- | --- |
| Matched series · 共同骨架与取代基 | [JSON](../examples/series.json) | [CDXML](series.cdxml) | [PNG](series.png) |
| Reaction rows · 两步反应与原子平衡 | [JSON](../examples/route.json) | [CDXML](route.cdxml) | [PNG](route.png) |
| Peptide ring · 头尾成酰胺环 | [JSON](../examples/peptide.json) | [CDXML](peptide.cdxml) | [PNG](peptide.png) |
| Stereochemistry · 手性与双键几何 | [JSON](../examples/stereo.json) | [CDXML](stereo.cdxml) | [PNG](stereo.png) |
| Bilingual labels · 中英文表格批量绘制 | [CSV](../examples/chinese.csv) | [CDXML](chinese.cdxml) | [PNG](chinese.png) |
| Monochrome reaction · 黑白平衡反应式 | [JSON](../examples/reaction.json) | [CDXML](reaction.cdxml) | [PNG](reaction.png) |
| Molecular atlas · 六个分子对照 | [JSON](../examples/atlas.json) | [CDXML](atlas.cdxml) | [PNG](atlas.png) |
| Ions and isotopes · 盐、两性离子与标记 | [JSON](../examples/ions.json) | [CDXML](ions.cdxml) | [PNG](ions.png) |
| Chemical notation · 水合物、上下标与电荷 | [JSON](../examples/formula.json) | [CDXML](formula.cdxml) | [PNG](formula.png) |

```sh
molquill draw --input examples/series.json --out drawings/series
molquill draw --input examples/chinese.csv --title 常见化合物 --columns 3 --show-formula --out drawings/bilingual
```

## Paper reconstruction · 从原图到可编辑结构

The two structures below were independently typeset in a demonstration PDF. The recipe includes the molecular identities and regions. The optical engine supplies coordinates. MolQuill preserves the supplied identity and verifies the native export.

[Reference PDF](reference.pdf) · [Recipe](recipe.json) · [CDXML](replica.cdxml) · [Overlay](overlay.png) · [Differences](differences.png) · [Metrics](comparison.json)

![Two native editable structures reconstructed from an original test PDF](redraw.png)

## Matched series · 芳香族氨基酸

![Three aligned amino acids with highlighted hydroxyl groups](series.png)

## Reaction rows · 反应图

![Two rows with the same benzoyl scaffold](route.png)

## Peptide · 环六肽

<img src="peptide.png" alt="Head-to-tail cyclic hexapeptide" width="470">

## Stereochemistry · 立体化学

![Enantiomers of lactic acid and E and Z difluoroethene](stereo.png)

## Chinese labels · 中英文图注

![Aspirin, caffeine and paracetamol](chinese.png)

## Equilibrium · 黑白反应式

![Esterification shown with an equilibrium arrow](reaction.png)

## Grid · 分子图集

![Six molecular structures and formulas](atlas.png)

## Ions · 离子与同位素

![Acetate salt, zwitterion and labelled acetic acid](ions.png)

## Formulas · 化学式排版

![Chemical symbols with subscripts and superscripts](formula.png)

[English](../README.md) · [简体中文](../README.zh-CN.md)
