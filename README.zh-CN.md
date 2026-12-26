![MolQuill · 让文献中的结构式重新可编辑](gallery/cover.svg)

# MolQuill · ChemDraw 化学绘图助手

[English](README.md) · [互动介绍页](https://huangchengzhi123.github.io/molquill-chemdraw/) · [一页介绍 PDF，内附 CDXML](gallery/overview.pdf) · [九组可编辑图例](gallery/README.md) · [Agent Skill](skills/molquill-chemdraw/SKILL.md) · [图稿参数](skills/molquill-chemdraw/references/figures.md) · [MIT 许可](LICENSE)

用中文描述要画的图，让 AI 调用本地绘图程序。**画完后可以在 ChemDraw 里选中并修改原子、化学键、箭头和文字。** 每次生成 CDXML、SVG、PNG 和检查报告。在已激活的 Windows ChemDraw 上，还可以自动保存原生 CDX，关闭后重新打开，核对结构和立体化学。

> 用 MolQuill 把 L-苯丙氨酸、L-酪氨酸和左旋多巴横排成一行。以 L-苯丙氨酸为共同骨架，把额外的羟基标成玫红色。标出分子式，检查三个手性中心。

![芳香族氨基酸的共同骨架与不同取代基](gallery/series.png)

[下载这张图的 CDXML](gallery/series.cdxml) · [修改输入](examples/series.json) · [更多示例](gallery/README.md)

## 第一次使用

**[MolQuill 0.4.0](https://github.com/huangchengzhi123/molquill-chemdraw/releases/tag/v0.4.0)** 可以按图号从 PDF 自动定位整条路线，读取矢量图或位图，逐个核对手性中心与双键。只做测试时，`scripts/trial.py` 会在核对后清除临时图稿。

[源码与安装程序](https://huangchengzhi123.github.io/molquill-chemdraw/downloads/molquill-chemdraw-0.4.0-source.zip) · [独立 Skill](https://huangchengzhi123.github.io/molquill-chemdraw/downloads/molquill-chemdraw-0.4.0.zip) · [Python wheel](https://huangchengzhi123.github.io/molquill-chemdraw/downloads/molquill_chemdraw-0.4.0-py3-none-any.whl) · [离线互动图册](https://huangchengzhi123.github.io/molquill-chemdraw/downloads/MolQuill-0.4.0-atlas.zip) · [校验值](https://huangchengzhi123.github.io/molquill-chemdraw/downloads/SHA256SUMS-0.4.0.txt)

### [逐图对照 67 篇论文里的 69 张图式](https://huangchengzhi123.github.io/molquill-chemdraw/#lab)

拖动分界线对比论文原图和 ChemDraw 重新打开 CDX 后导出的图。试试[含 28 个结构位置的发散路线](https://huangchengzhi123.github.io/molquill-chemdraw/?scheme=65&view=pair#lab)、[桥环萜类的 D 环收缩](https://huangchengzhi123.github.io/molquill-chemdraw/?scheme=66#lab)、[C9 差向异构体](https://huangchengzhi123.github.io/molquill-chemdraw/?scheme=68&view=pair&focus=1#lab)和[两种取代基的共轭二烯酸](https://huangchengzhi123.github.io/molquill-chemdraw/?scheme=69&variant=2#lab)。可以定位分子和立体中心、同步放大、叠色、查看笔画差异，或下载带署名的 CDX、CDXML 与 SDF。

| 修订后重跑 | 结果 |
|---|---:|
| 旧版需要辅助的 4 组，包含第 11 组整张路线 | 33/33 |
| 连接关系与键级 | 608/608 |
| 同时匹配立体化学及未指定状态 | 586/608 |
| 全部受检位置相符的图式 | 66/69 |

**22 个位置仍有分歧。** 查看[小夹角内的楔键](https://huangchengzhi123.github.io/molquill-chemdraw/?scheme=33&view=pair&focus=1#lab)、[桥头碳](https://huangchengzhi123.github.io/molquill-chemdraw/?scheme=45&view=pair&focus=1#lab)和[炔键旁的残缺楔键](https://huangchengzhi123.github.io/molquill-chemdraw/?scheme=48&view=pair&focus=1#lab)。图形相似度不代表结构准确率。箭头对应关系、试剂文字、通式和插图需另行确认。

这是开发用的选定样本。最近 3 张新图首次导出了 2 张，匹配 21/26 个位置。改进跨行取代基表识别后复测为 26/26。[初测、复测和逐篇证据](skills/molquill-chemdraw/references/paper.md#validation-on-published-schemes)列出了判定方法及文献本身的矛盾。

[论文图与改绘文件的许可和署名](https://huangchengzhi123.github.io/molquill-chemdraw/sources.html)逐项列出。带有 **BY-NC** 标记的图式仅限非商业使用。图册与代码分开发行，论文图和改绘文件不适用本仓库的 MIT 许可。

### 安装准备

需要 Python 3.11 或更新版本、pip 22.3 或更新版本，以及适用于当前平台的预编译依赖包。初次安装会下载依赖。正常绘图在本地完成，无需 API 密钥。

```sh
git clone https://github.com/huangchengzhi123/molquill-chemdraw.git
cd molquill-chemdraw
```

想先体验一下，可以下载完整仓库，在解压后的文件夹中双击 `index.html`。页面可以放大图稿、拖动比较重绘前后、下载 CDXML、复制中文指令。执行 `python tools/bundle_intro.py 介绍页.html` 可以把它打包成一个离线文件。

### 方式一 · 让 AI 直接画图

以 Codex 为例，运行一条安装命令。

```sh
python install.py --client codex --scope user
```

需要从文献截图和 PDF 识别结构时，在命令末尾加 `--paper`。已装好此版本的人可进入技能目录，执行 `python scripts/setup_env.py --paper`。下载依赖和校验识别引擎只需要在安装时进行。

安装程序会在技能目录里创建独立 Python 环境并自检。重新打开客户端或开启新会话后，输入下面这句话。

> 用 $molquill-chemdraw 画咖啡因，标出中英文名称和分子式，采用彩色风格。返回可编辑的 ChemDraw 文件和预览图，说明做过哪些检查。

其他客户端把 `codex` 换成表中对应的值即可。省略 `--scope user` 时安装到**运行命令所在的项目目录**。例如，在目标项目内执行 `python /代码所在目录/molquill-chemdraw/install.py --client claude`。

| 客户端与官方文档 | `--client` | 项目级目录 | 用户级目录 |
| --- | --- | --- | --- |
| [Codex](https://learn.chatgpt.com/docs/build-skills) | `codex` | `.agents/skills` | `~/.agents/skills` |
| [Claude Code](https://code.claude.com/docs/en/skills) | `claude` | `.claude/skills` | `~/.claude/skills` |
| [Gemini CLI](https://geminicli.com/docs/cli/skills/) | `gemini` | `.agents/skills` | `~/.agents/skills` |
| [GitHub Copilot](https://docs.github.com/en/copilot/concepts/customizations/agent-skills) | `copilot` | `.github/skills` | `~/.copilot/skills` |
| [Cursor](https://cursor.com/docs/context/skills) | `cursor` | `.cursor/skills` | `~/.cursor/skills` |

同一份 [Agent Skills](https://agentskills.io/specification) 技能适配这些目录。Codex 与 Gemini CLI 可共用一份。也可用 `--skills-dir 路径` 指定技能父目录，或用 `--without-env` 只复制技能。程序不会覆盖已有技能，也不会改写客户端配置。项目中请忽略本地 `.venv`。实际调用取决于客户端版本、执行权限和沙盒设置。

**用独立技能压缩包安装**时，把解压得到的 `molquill-chemdraw` 文件夹放入上表的技能目录，进入该文件夹后执行 `python scripts/setup_env.py`。需要 MCP 时加上 `--mcp`。详见[运行环境说明](skills/molquill-chemdraw/references/runtime.md)。

### 方式二 · 命令行直接出图

在仓库根目录和已激活的虚拟环境中运行。命令行与技能安装可以独立使用。

```sh
python -m pip install .
molquill doctor
molquill plan --input examples/series.json
molquill draw --input examples/series.json --out drawings/series
molquill check drawings/series
```

在 ChemDraw 中打开 `drawings/series/figure.cdxml`。手动调整后另存一份，新文件可用 `molquill audit edited.cdxml --against drawings/series/source.json` 比对。比对允许分子调换顺序，核对构型、盐型与重复次数。手改后的文字、箭头角色和排版仍需目视检查。

| 绘图模式 | 行为 |
| --- | --- |
| `auto`，命令行默认 | Windows 上检测到已注册且空闲的 ChemDraw 就调用它。不可用时输出通用文件并写明原因。原生回读不一致时停止交付。 |
| `native` | 需要已激活、支持 COM 的 Windows 桌面版 ChemDraw。导出 CDX 后重开检查结构、文字及箭头。单结构图还会检查 MOL。 |
| `portable`，MCP 默认 | 使用 RDKit 和本地 SVG 渲染器，无需启动桌面程序。输出可编辑 CDXML，预览外观可能与桌面版有差异。 |

每次指定一个新输出文件夹。`figure.svg` 适合缩放排版，`figure.png` 方便直接预览，`source.json` 用于复现输入，`report.json` 记录结构、电荷、立体化学、反应平衡、排版提醒与文件校验值。中文图注需要系统安装支持中文的字体。

## 用一张论文图试试

![独立 PDF 样张重绘出的水杨酸和阿司匹林](gallery/redraw.png)

[原始 PDF](gallery/reference.pdf) · [分子选框与标签](gallery/recipe.json) · [重绘 CDXML](gallery/replica.cdxml) · [逐像素叠印](gallery/overlay.png) · [差异图](gallery/differences.png)

在项目目录、独立 Python 环境中复现实例。

```sh
python -m pip install ".[paper]"
molquill setup-paper
molquill recover --input gallery/overview.pdf --out drawings/attachments
molquill scan --input gallery/reference.pdf --out drawings/scan
molquill replicate --input gallery/reference.pdf --map gallery/recipe.json --out drawings/trace
molquill check drawings/trace
```

这里有两份不同的 PDF。一页介绍 `overview.pdf` 内附两份可直接提取的 CDXML。独立样张 `reference.pdf` 只含绘图和文字，用于试验从零重绘。

**处理自己的论文时**，可以直接把下面的指令交给能运行此技能的 AI。

> 用 MolQuill 重绘我提供的论文第 3 页 Scheme 1。优先检查是否附带原始 CDX 或 CDXML。逐个框选分子，保留原方向、末端缩写、箭头、文字和编号。用我提供的异构 SMILES 核对，标出有分歧的手性中心和双键。交付可编辑文件、预览和原图对照页，列出需要人工核对的地方。

1. 用 `molquill recover --input paper.pdf --out recovered` 检查 PDF 附件。附带的原始 CDX 或 CDXML 可逐字节导出。先核对它对应的图号，再决定是否使用。
2. 没有原始结构文件时，执行 `molquill scan --input paper.pdf --page 3 --out sheet`。打开 `sheet/map.html`，拖出分子框，局部排除相邻图形，放置箭头和图注，导出 `recipe.json`。此文件会记录页码、裁剪范围和原文件指纹。
3. 执行 `molquill replicate --input paper.pdf --map recipe.json --out replica`。只有一个清楚结构的截图也可以直接传给 `replicate`，用 `--smiles`、`--inchi` 或 `--name` 提供独立参照。
4. 先看 `replica/recognition.json`，再打开 `replica/review.html`。若多个识别结果不一致且缺少参照，或全部与参照不符，程序会保留证据并暂停出图。只有部分候选与给定结构一致时会生成待复核图稿。请核对每根楔形键、双键几何、缩写、电荷和上下标。

**怎样理解相似度？** 在这份原创样张上，两个分子都通过了 ChemDraw 原生 CDX 回读。将墨迹长边统一为 1,200 像素后，允许 3 像素偏差的笔画 F1 为 **0.999**，严格墨迹交并比为 **0.788**。[实测记录](gallery/comparison.json)只适用于这张样图。图形再相似也可能画错一个手性中心，不能把分数当成化学准确率。详见[复刻工作流和参数说明](skills/molquill-chemdraw/references/paper.md)。

### 复杂路线与扫描图

先检查论文有没有附带可编辑的结构文件。直接读图时，在命令里指定图号，第一次识别不要给参考 SMILES 或人工标点。以下命令任选一条。

```sh
molquill replicate --input paper.pdf --scheme 3 --dpi 720 --out route
molquill replicate --input paper.pdf --figure 4 --dpi 720 --out fig4
molquill replicate --input scheme.png --auto --out route-image
```

打开结果目录中的 `review.html` 对照图式。用 `stereo.html` 逐个放大手性中心和双键，优先核对小夹角内的楔键、轮廓残缺的楔键、笼状结构、波浪键和印刷标注冲突。带 ± 的编号可能表示消旋体。导出 SDF 时，`MQ_STEREO_SCOPE` 提醒你核对这类记录。清点图例、金属试剂和插图是否完整。出现 `variant-2` 时分别检查两个取代基，勿重复计算共用结构。

SDF 的 `MQ_VARIANT` 记录图例中选用的取代基。`MQ_STEREO_REVIEW` 提醒你复查投影、波浪键、未指定手性或原文标注冲突。用 `check` 或 `crosscheck` 查看 `stereo_review`，可以从冲突记录定位到相应原子。两种化合物的分子式相同，也要分别核对连接和构型。

只测试、不留图稿时，从仓库根目录运行 `python -B skills/molquill-chemdraw/scripts/trial.py replicate --input paper.pdf --scheme 3`。试跑默认使用便携引擎，省略 `--out`。需要验证原生 CDX 时加 `--engine native`。加 `--verify-sdf` 可在内存中逐页核对 SDF。已有[独立参照](skills/molquill-chemdraw/references/paper.md#independent-evidence)时，主图加 `--against main.json`，第二张图例加 `--against-variant second.json`。查看 `coverage` 的已核对和未核对位置数，只做文件回读不算独立核对。

### 怎么判断复刻是否可靠

先看 `stereo.html` 的“同连接关系的对应位点”。遇到同一分子的平面图和透视图，可以从一个中心跳到另一张图的对应位置。若两处标示不同，先查原文是否在对比异构体。若一处是波浪键，只在另一处画了楔键，请各自保留。桥头 H 与甲基的差别会改变分子式，遇到 `junction-substituent` 提示时请对照原始研究。

| 文献中的例子 | 核对结果 | 建议操作 |
|---|---|---|
| [含溴缩醛，图式 3](https://www.beilstein-journals.org/bjoc/articles/21/197) | 5 与 5a 的 C–Br 读法和原有参照相反，共 2 处 | 对照小夹角楔键和半椅式，保留 5 中未定的缩醛中心 |
| [桥环合成，图式 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12323868.1/PMC12323868.1.pdf#page=5) | 17 个结构共享同一处桥头分歧 | 复查短桥两端和原作者命名，单张晶体投影不能确证绝对构型 |
| [炔基中间体，图式 3](https://www.beilstein-journals.org/bjoc/articles/13/124) | 9、15、16 各有一处残缺楔键，读图给出了原参照未指定的构型 | 结合补充材料核对，勿将新增的 3 个指认当作已确认 |
| [稠环产物，图式 8](https://www.beilstein-journals.org/bjoc/articles/10/15) | 67 和 68 只有 C9 反转，另 4 个中心相同 | 在对应位点之间切换，核对 H9 的实楔和虚楔 |
| [共轭二烯酸，图式 7](https://www.beilstein-journals.org/bjoc/articles/9/289) | 32 和 33 使用同一骨架和两行取代基说明 | 各看一次高亮的编号及取代基，按羰基端的顺序核对 Z、E |

分子式相同也可能是双键位置不同。[综述的 280](https://www.beilstein-journals.org/bjoc/articles/22/21) 画的是环外双键，[原研图式 1](https://escholarship.org/content/qt7ch3h9tr/qt7ch3h9tr.pdf#page=11) 中的 andrastin D 画的是环内双键。将两者的异构 SMILES 交给 `crosscheck` 后，`bond_order_check` 会列出两根键的变化。点击 `review` 链接可查看对应的原图和重绘图。若有多种等价映射，工具会保留歧义。临时测试只返回核对摘要，不生成永久链接。

### 手工指定裁剪区域

对于文字和化学键都已转成路径的 PDF，框住整幅图。把示例的页码与裁剪框换成实际值，坐标依次是左、上、右、下占整页的比例。

```sh
molquill replicate --input paper.pdf --vector --page 3 --box 0.10 0.12 0.91 0.43 --dpi 720 --out draft
molquill check draft
```

扫描图可以打开 `scan` 生成的 `landmarks.html`，依次标出可见原子和缩写的接键位置，导出地图后调用 `replicate --map landmarks.json`。程序根据像素推断键型。标点、人工改键和外部补充的构型都要单独说明。

请在 `review.html` 中检查羰基、手性、负号与跨行箭头。若识别到支持的重复单元，主图会显示完整结构。安装 ChemDraw 的 Windows 电脑还可运行 `molquill notation draft --out typeset` 生成括号版。跨软件处理优先用展开版。详见[文献工作流](skills/molquill-chemdraw/references/paper.md)。

用 `molquill exchange draft --out records` 导出展开结构并重新读取 SDF 核对构型。请勿从括号版转出 MOL，重复单元的坐标重叠可能反转双键构型。可按[证据格式](skills/molquill-chemdraw/references/paper.md#independent-evidence)记录文献分子式、质谱离子、InChIKey、独立异构 SMILES 或含全部氢的 XYZ 坐标，再用 `molquill crosscheck draft --against evidence.json` 逐项对照。程序会标出冲突，不改动图形。

### 多行反应式的箭头与文字

先在 `map.html` 框出各个分子并导出 `recipe.json`。再执行 `molquill annotate --input paper.pdf --map recipe.json --out labels`。打开新目录中的 `guide.png` 和 `map.html`，核对箭头、文字框和图号。程序能从可读取的 PDF 文字层提取题注。扫描件或已转为轮廓的文字会留空，可对照原图补全。勾选手动上下标后，可输入 `Ac_{2}O` 或 `k^{obs}`。这些是可编辑文字，化学计量核查只使用明确给出的分子。核实反应物和产物后再关联箭头。

### 原图太模糊，怎么保留分子的朝向？

已有可靠的结构时，可以绕过图像识别。下载[左旋多巴定位练习](gallery/practice.html)，双击打开，选中 0 号氮和 7 号氧，分别在原图上点出对应位置。点击“拟合剩余原子”，检查并修正其余位置，导出 `traced.json`。练习页内也能保存原图。

```sh
molquill trace --input gallery/levodopa.png --name levodopa --out drawings/points
molquill replicate --input gallery/levodopa.png --map traced.json --out drawings/placed
molquill check drawings/placed
```

第一条命令会新建 `trace.html`，处理自己的图片时换成相应的文件名、已核实的名称或异构 SMILES。两个以上的定位点可用于等比缩放、平移和旋转。姿势不同的分子可以逐原子定位。报告保留哪些位置来自手动指定，哪些来自拟合。原文件或原子顺序改变时会暂停，要求重新核对。定位图稿都会标为待复核。

## 可以画什么

![含共同苯甲酰骨架的两步反应图](gallery/route.png)

[编辑反应式](gallery/route.cdxml) · [查看两步反应的参数](examples/route.json)

```sh
molquill draw --name 阿司匹林 --label 阿司匹林 --show-formula --style journal --out drawings/aspirin
molquill draw --smiles "C[C@H](O)C(=O)O" --out drawings/lactic-acid
molquill draw --input examples/chinese.csv --title 常见化合物 --columns 3 --show-formula --out drawings/grid
molquill draw --sequence GFPAGL --cyclic --show-formula --out drawings/ring
molquill draw --reaction "CC(=O)O.CCO>>CCOC(C)=O.O" --arrow equilibrium --complete --out drawings/ester
molquill draw --formula "CuSO4·5H2O" --style lecture --out drawings/hydrate
```

- **同系列化合物与多步反应**。用 `align` 指定共同骨架的 SMILES，`highlight_changes` 标出骨架之外的原子和相关化学键。该标色不推断反应中心。`complete` 会检查所列组分的原子、氢、同位素和电荷是否守恒。箭头上的条件仅作文字注释。
- **结构来源**。接受 SMILES、InChI、已核对的名称、标准 L 型肽序列、MOL、SDF、CSV、TSV 和 JSON。导入 CDXML 或支持读取的 CDX 时，只提取可读取的分子重新排版，原来的标注和布局不保留。可用 `molquill schema` 查询完整输入规则。
- **三种样式**。`journal` 用黑白细线，`studio` 用彩色标注，`lecture` 加粗以方便投影。投稿前请对照目标期刊要求，在最终尺寸下目检。
- **中英文名称**。`molquill catalog` 列出 96 个化合物的本地名称。`molquill lookup 咖啡因` 离线查找。只有显式运行 `molquill lookup "compound name" --online` 才会把查询词发往 [PubChem](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest)。用返回的结构前应核对 CID、异构体和盐型，私有化合物请用本地输入。

## 方式三 · 接入支持本地 MCP 的 AI

在虚拟环境执行 `python -m pip install ".[mcp]"`，把 `molquill mcp --root /绝对路径/绘图输出 --engine portable` 设为客户端的本地 stdio 启动命令。若客户端无法访问虚拟环境，使用可执行文件的绝对路径。用技能安装器时加 `--mcp`，之后可在技能目录执行 `python scripts/setup_env.py --config /绝对路径/绘图输出` 生成 JSON 配置片段。Windows 路径可写成 `D:/ChemFigures`。

通过 [MCP Python SDK](https://github.com/modelcontextprotocol/python-sdk) 默认提供六个工具，分别用于自检、查名、预检、出图、复核、预览。它们叫 `molquill_status`、`lookup_compound`、`plan_figure`、`draw_figure`、`check_figure` 和 `preview_figure`。客户端只能回看本次连接新建的图。

若要处理文献，先安装 `python -m pip install ".[mcp,paper]"` 并执行 `molquill setup-paper`。启动本地服务时可选加 `--inbox 专用输入目录`，增加七个工具，分别为 `recover_reference`、`scan_reference`、`annotate_reference`、`trace_reference`、`preview_reference`、`replicate_figure` 和 `preview_differences`。只把同意该客户端读取的副本放进去。服务不开放 HTTP 端口，不提供联网查名。提取的题注默认保存在本地，只有指定 `include_text` 才随标注数据返回。预览图可能包含可读文字，AI 客户端可能在云端处理这些数据。

只能对话的 AI 可以使用[通用提示词](PROMPT.md)生成绘图 JSON，再用本地命令行绘制。没有本地工具权限的聊天窗口无法直接操作桌面软件。

## 验证范围

回读核对的是输入结构在导出后是否保真。实际样品身份、反应能否发生和收率都需要独立证据。仅给出 `C2H6O` 时按分子式排版，因为乙醇和二甲醚都符合这一分子式。肽序列默认游离端标准 L 型氨基酸，`--cyclic` 表示头尾成酰胺环。非标准残基、端基修饰或其他闭环方式请给出明确结构。未指定的立体化学保持未定。自动模式分析 PDF 路径或位图笔画。独立光学识别模式使用 [MolVec](https://github.com/ncats/molvec)，优先使用清晰、深色笔画的结构图。复杂配位、自由基机理、Markush 通式与增强立体化学分组超出本版验证范围。

只想试画时，在仓库根目录运行 `python -B skills/molquill-chemdraw/scripts/trial.py draw --name aspirin`。试跑会回读成图，输出 JSON 摘要并清理临时目录。批量测试请逐例运行。正式出图仍用 `draw.py` 和 `--out`。

开发者可运行 `python -m pip install ".[dev]"` 和 `python -B -m pytest -q`。每个用例结束后自动清理临时图稿。在 Windows 上保存工作并正常退出 ChemDraw 后，可在 PowerShell 设置 `$env:MOLQUILL_TEST_NATIVE="1"` 再跑原生测试。本版使用 Python 3.12 和 ChemDraw 23.1.1.3 做过原生导出回读，另有五种客户端的目录安装测试和真实 MCP stdio 通信测试。目录测试无法代表每个客户端都实际启动并调用过。

绘图使用 [RDKit](https://www.rdkit.org/)，本地名称表附 PubChem CID、分子式与 InChIKey。原创代码与文档采用 [MIT 许可](LICENSE)。MolQuill 是独立项目，安装包不含 ChemDraw 软件或授权。
