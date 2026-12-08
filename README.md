<img src="assets/logo.svg" width="84" height="84" alt="MechWeave 标识">

# MechWeave

**面向大语言模型的有机反应机理推理、执行、验证与候选修正工具库**

把模型提出的机理变成可执行的电子流。

[English](README.en.md) · [安装](INSTALL.md) · [架构](docs/ARCHITECTURE.md) · [绘图](docs/rendering.md) · [工作流](docs/workflow.md) · [工具](docs/tools.md) · [安全](SECURITY.md) · [评测](docs/benchmark.md)

MechWeave 原名 OrgSyn-DS，是面向本科有机反应机理的研究工具库。宿主模型提出化学路线。MechWeave 将电子移动绑定到带原子映射的状态，逐步执行成组箭头，并返回计算出的中间体、形式电荷、阶段进度与化学诊断。当前主要适配 DeepSeek Harness。本地 Python 核心也可通过 CLI 与 MCP 调用。

## 为什么执行电子流

模型可能猜对产物，却漏掉离去箭头，把质子移到错误的原子，写出不一致的中间体，或跳过后处理。将电子流写成可执行操作，可以定位哪些箭头或步骤导致了错误。位点选择、竞争路径与工具能力之外的化学判断仍由宿主解释。

## 技术架构

```mermaid
flowchart LR
    Q["题面：底物、试剂、阶段、目标"] --> H["DeepSeek Harness：规划与生成"]
    H --> S["MechWeave Skill"]
    S --> A["MCP / CLI / Python API"]
    A --> I["结构化机理与稳定原子状态"]
    I --> E["成组电子流回放"]
    E --> V["化学约束与完成度"]
    E --> C["局部候选与有限搜索"]
    V --> H
    C --> H
    H --> T["文字机理与未解决问题"]
    T --> R{"用户要求绘图？"}
    V --> R
    R -->|按需| X["回放会话 → SVG 或可编辑 CDXML → 回读"]
```

| 模块 | 当前能力 |
| --- | --- |
| 机理 IR 和原子身份 | 用结构化阶段与箭头组表述机理。原子身份贯穿状态变化。 |
| 分子状态和执行器 | 根据真实步前状态执行成组箭头，计算中间体、键级与形式电荷。 |
| 验证与完成度 | 检查可用电子源、价态、电荷、质子转移、阶段库存、题给终点与指定作答范围。 |
| 局部候选和搜索 | 宿主按需调用已注册规则生成有限替代。候选经回放，在适用时按结构去重并依据程序证据排序。 |
| 模型接入 | Skill 指导 DeepSeek 规划、修正及解释。19 个本地工具共用 Python 核心。 |
| 绘图和导出 | 按需绘制分子、已回放的指定步骤或完整路径。正式 SVG 和原生 CDXML 使用验证通过的轨迹，CDXML 在交付前回读。 |

正式流程根据题意确定范围并建立映射状态。宿主提交整条结构化候选，依据回放诊断修订相关步骤，遇到规则覆盖的局部问题才按需请求替代，最终交付带明确电子流的文字机理。 [电子流执行与候选修订图](docs/ARCHITECTURE.md)

## 安装和使用

需要 Git、Python 3.13、Node.js 24.9 或以上和 DeepSeek API key。以下为 PowerShell 命令。 [Linux 与 macOS 安装方式](INSTALL.md)

```powershell
git clone https://github.com/Twilight-0419/mechweave.git
cd mechweave
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install '.[mcp]'
$env:DEEPSEEK_API_KEY = '<你的 DeepSeek API key>'
npx --yes @deepseek-ai/dsh@0.2.2-rc.5 --profile headless --patch ./configs/deepseek-harness.patch.yml '使用 orgsyn-deepseek 解释极性非质子溶剂中 CCCBr>C[S-]>CCCSC 的机理。硫醚是题给产物。请说明同时发生的电子移动及是否有中间体。'
```

**示例的作答内容。** 甲硫醇根的硫孤对电子进攻与溴相连的一级碳，C–Br 键电子同时移向溴。甲基正丙基硫醚和溴离子在同一个 SN2 步骤中形成，无离散的碳正离子中间体。

将引号中的任务替换成自然语言题面、反应 SMILES，或者两者一并给出。明确试剂加入顺序、后处理及产物是否题给。题目留空时，让宿主预测并标注产物假设。

```powershell
.\.venv\Scripts\orgsyn-ds.exe parse --smiles 'CCCBr>C[S-]>CCCSC'
.\.venv\Scripts\orgsyn-ds.exe schema replay-mechanism
```

第一条本地命令用于结构解析，第二条打印工具契约。完整解题由 Harness 调用。包、模块、命令、Skill、MCP 命名空间及状态目录沿用 OrgSyn-DS 标识，以兼容现有客户端。 [接口映射](docs/development.md)

## 按需绘图与 ChemDraw 导出

先交付文字机理。要图件时，在 Harness 题面后加上「请同时绘制完整 SVG 并导出可编辑 CDXML」，Skill 会复用同一轮回放的 `state.session_id`。也可以通过本地工具查看单步或重验一个 CDXML 文件的 `artifact_id`。工具返回路径、校验状态和哈希，便于从本地打开文件。

![原创伯醇取代示例。两步、四支弯箭头。](examples/figures/mechanism.svg)

[单分子 SVG](examples/figures/molecule.svg) · [单步 SVG](examples/figures/mechanism-step.svg) · [完整 SVG](examples/figures/mechanism.svg) · [可编辑 CDXML](examples/figures/mechanism.cdxml)

以下命令使用已经写好的原创机理离线重建示例，只需安装 Python 核心依赖。实际使用可通过 CLI、Python 或 MCP。 [参数、验证状态和能力边界](docs/rendering.md)

```powershell
.\.venv\Scripts\python.exe examples/render_demo.py
```

绘图覆盖现有回放轨迹中的双电子箭头、显式氢、形式电荷、同位素和常用立体键。标有 `DRAFT` 的 SVG 可用于查看仍待复核的轨迹。鱼钩箭头和复杂配位超出当前绘图验收范围。示例通过程序回读，已在 ChemDraw 22.2 中打开、单独移动弯箭头并另存。另存时 ChemDraw 可能写入附加的反应记录。 [桌面验收结果](docs/rendering.md#chemdraw-桌面验收)

## Security & Trust

[![CI](https://github.com/Twilight-0419/mechweave/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/Twilight-0419/mechweave/actions/workflows/ci.yml)

19 个 MCP 工具通过 `tools/list` 发布四项行为注解。MCP 只处理提交内容和受限本机目录内的内容 ID。会话、候选和图件按内容保存。工具不会调用外部模型，DeepSeek API Key 由 Harness 自行管理。离线测试检查输入范围、会话绑定、机理回放与导出文件。回放通过只说明所提交的步骤满足已实现的检查条件。 [安全政策](SECURITY.md) · [审计](docs/security-audit.md) · [工具行为](docs/tools.md#security-annotations)

[![M8ven Score](https://m8ven.ai/badge/mcp/twilight-0419/mechweave)](https://m8ven.ai/mcp/twilight-0419/mechweave?s=readme)

M8ven 徽章显示第三方公开扫描结果。页面所列提交和扫描日期决定该结果的适用范围。 [公开收录](https://m8ven.ai/mcp/twilight-0419/mechweave)

## 历史评测

60 道题，每种难度 20 道。原始配对实验使用 DeepSeek Flash 和低推理强度，后续实验只重新运行了 v1.1。下表为更名前记录。

| 配置 | 简单 | 中等 | 困难 | 整条机理正确 | 可评答卷 |
| --- | ---: | ---: | ---: | ---: | ---: |
| DeepSeek 基线 | 19/20 | 6/20 | 3/20 | 28/60 | 50/60 |
| OrgSyn-DS v1.0 | 18/20 | 12/20 | 4/20 | 34/60 | 44/60 |
| OrgSyn-DS v1.1 | 19/20 | 7/20 | 2/20 | 28/60 | 56/60 |

![历史 DeepSeek 评测的整题正确率、可评答卷、难度和耗时四项对照](assets/historical-benchmark.svg)

原始配对中，v1.0 的整题正确率增加 10 个百分点，双侧精确 McNemar 检验的 p 值约为 0.210。观察到的最大增幅来自中等题。后续 v1.1 比归档 v1.0 多 12 份可评答卷，整题正确数从 34 降至 28。答卷由 ChatGPT 匿名评分，主指标始终以 60 道为分母。两组均作答的子集、耗时、费用、证据限制和独立的 Codex 结果见评测文档。 [评测详情](docs/benchmark.md)

## 发布状态与边界

| 状态 | 范围 |
| --- | --- |
| GitHub 默认分支 | v1.0.2，含按需 SVG、可编辑 CDXML、MCP 安全注解和离线 CI。 |
| 历史版本和实验 | v1.0.0 标签对应文字发布。v1.1、E1a/E1b 保留各自的实验配置和成绩。已报告的 DeepSeek 评测没有完整通过的 CDXML 交付。 |
| 开发方向 | 改进中间体与箭头反馈、扩大程序可验证的化学范围并使用新留出题评估。 |
| 已归档或关闭 | RAG、SFT、LoRA、多专家路由和旧网页流程。 |

执行器聚焦闭壳层电子推动，自由基、配位、立体和构象覆盖随操作而变。结构回放结果只说明这组箭头实际产生了什么。整条路径是否符合条件及化学合理性仍依赖宿主判断。局部候选对全题正确率的独立贡献尚待证明，工具调用也会增加耗时和上下文。 [能力边界和路线图](docs/limitations.md)

## 代码与归属

- `src/orgsyn_ds/engine/` 包含机理 IR、执行器和单项化学检查。`state.py`、`candidates.py`、`search.py` 分别维护状态、局部规则和候选搜索。
- `.agents/skills/orgsyn-deepseek/` 与 `configs/` 定义宿主流程和启动配置。 [代码索引](docs/development.md)
- 项目参考结构化机理操作、电子再分布、原子对应及候选搜索等研究。Codex Organic Chem 是锁定版本的可选差分工具。 [研究与归属](docs/research.md)

第三方许可适用于各自组件。MechWeave 自有源码的项目级许可证尚未选定。 [第三方声明](THIRD_PARTY_NOTICES.md) · [版本记录](CHANGELOG.md)
