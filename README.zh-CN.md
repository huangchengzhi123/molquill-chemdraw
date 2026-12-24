# MolQuill · ChemDraw 化学绘图助手

[English](README.md) · [九组可编辑图例](gallery/README.md) · [下载发行包](https://github.com/huangchengzhi123/molquill-chemdraw/releases) · [图稿参数](skills/molquill-chemdraw/references/figures.md) · [MIT 许可](LICENSE)

用中文描述要画的图，让 AI 调用本地绘图程序。**画完后可以在 ChemDraw 里选中并修改原子、化学键、箭头和文字。** 每次生成 CDXML、SVG、PNG 和检查报告。在已激活的 Windows ChemDraw 上，还可以自动保存原生 CDX，关闭后重新打开，核对结构和立体化学。

> 用 MolQuill 把 L-苯丙氨酸、L-酪氨酸和左旋多巴横排成一行。以 L-苯丙氨酸为共同骨架，把额外的羟基标成玫红色。标出分子式，检查三个手性中心。

![芳香族氨基酸的共同骨架与不同取代基](gallery/series.png)

[下载这张图的 CDXML](gallery/series.cdxml) · [修改输入](examples/series.json) · [更多示例](gallery/README.md)

## 第一次使用

需要 Python 3.11 或更新版本、pip 22.3 或更新版本，以及适用于当前平台的预编译依赖包。初次安装会下载依赖。正常绘图在本地完成，无需 API 密钥。

```sh
git clone https://github.com/huangchengzhi123/molquill-chemdraw.git
cd molquill-chemdraw
```

### 方式一 · 让 AI 直接画图

以 Codex 为例，运行一条安装命令。

```sh
python install.py --client codex --scope user
```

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

通过 [MCP Python SDK](https://github.com/modelcontextprotocol/python-sdk) 提供六个工具，分别用于自检、查名、预检、出图、复核、预览。它们叫 `molquill_status`、`lookup_compound`、`plan_figure`、`draw_figure`、`check_figure` 和 `preview_figure`。客户端只能传入结构数据和新文件夹名，只能回看本次连接新建的图。服务不开放 HTTP 端口，不提供联网查名。预览工具会将图像返回给调用方，AI 客户端可能在云端处理提示词和工具结果。

只能对话的 AI 可以使用[通用提示词](PROMPT.md)生成绘图 JSON，再用本地命令行绘制。没有本地工具权限的聊天窗口无法直接操作桌面软件。

## 验证范围

回读核对的是输入结构在导出后是否保真。实际样品身份、反应能否发生和收率都需要独立证据。仅给出 `C2H6O` 时按分子式排版，因为乙醇和二甲醚都符合这一分子式。肽序列默认游离端标准 L 型氨基酸，`--cyclic` 表示头尾成酰胺环。非标准残基、端基修饰或其他闭环方式请给出明确结构。未指定的立体化学保持未定。当前版本不自动识别照片，不覆盖复杂配位、自由基机理、Markush 通式与增强立体化学分组。

开发者可运行 `python -m pip install ".[dev]"` 和 `python -m pytest -q`。在 Windows 上保存工作并正常退出 ChemDraw 后，可在 PowerShell 设置 `$env:MOLQUILL_TEST_NATIVE="1"` 再跑原生测试。本版使用 Python 3.12 和 ChemDraw 23.1.1.3 做过原生导出回读，另有五种客户端的目录安装测试和真实 MCP stdio 通信测试。目录测试无法代表每个客户端都实际启动并调用过。

绘图使用 [RDKit](https://www.rdkit.org/)，本地名称表附 PubChem CID、分子式与 InChIKey。原创代码与文档采用 [MIT 许可](LICENSE)。MolQuill 是独立项目，安装包不含 ChemDraw 软件或授权。
