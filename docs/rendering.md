# 绘图、导出与回读

MechWeave 默认先提供文字机理。用户要求图件时，复用 `replay-mechanism` 返回的 `state.session_id`。CLI、Python 和 MCP 共用同一个本地实现，绘图只需要分子结构和保存的回放会话。

## 工具用法

| CLI 子命令 | 输入 | 返回 |
| --- | --- | --- |
| `render-molecule` | `smiles` 为 1–12 个 SMILES。可用 `show_atom_maps: true`；保留已有映射，并为未编号原子分配显示编号。 | 单个 SVG。它没有机理验证状态。 |
| `render` | `session_id`，可选 `step`（从 1 开始），`show_atom_maps` 和 `draft`。 | 正式或带 `UNVERIFIED DRAFT` 的 SVG。 |
| `export-cdxml` | `session_id`，可选 `step`。 | 原生 CDXML，包含分子、键、直箭头、弯箭头和可编辑文本，可按页排版。 |
| `validate-cdxml` | 导出返回的 `artifact_id`。 | 本机原导出文件的回读状态、页数、步数和弯箭头数。 |

`render` 和 `export-cdxml` 可设置 `differential: true`，让既有校验器调用可选的 Codex Organic Chem 差分检查。使用此选项时需要安装 `.[mcp,codex-chem]`。机理工具返回校验状态、覆盖步骤、路径、文件哈希和清单路径。绝对路径指向 MCP 或 CLI 运行机器上的文件。MCP 不接收任意输出路径，也不把完整图件源码发送给模型。

```powershell
'{"smiles":["[13CH3][C@@H](F)Cl"],"show_atom_maps":true}' | .\.venv\Scripts\orgsyn-ds.exe render-molecule
$session = '<replay-mechanism 返回的 state.session_id>'
@{session_id=$session; step=1} | ConvertTo-Json -Compress | .\.venv\Scripts\orgsyn-ds.exe render
$export = @{session_id=$session} | ConvertTo-Json -Compress | .\.venv\Scripts\orgsyn-ds.exe export-cdxml | ConvertFrom-Json
@{artifact_id=$export.result.artifact_id} | ConvertTo-Json -Compress | .\.venv\Scripts\orgsyn-ds.exe validate-cdxml
```

在 MCP 中，将上表输入包在 `payload` 对象内。原始名称为 `orgsyn_render_molecule`、`orgsyn_render_mechanism`、`orgsyn_export_cdxml` 和 `orgsyn_validate_cdxml`。Harness 会按项目配置加上 `mcp__orgsyn_ds__` 前缀。

## 验证与故障状态

正式导出要求整条会话通过现有四层验证。用 `step` 截取时，交付中列出实际涵盖的步骤。在指定停点的题型里，`VERIFIED` 以题目明确的作答范围为准。待复核、未完成或被拒绝的会话可显式请求 SVG 草稿，草稿带水印，交付状态始终为 `DRAFT`。绘图失败时仍可使用文字答案及已保存的中间体。

| 状态或错误 | 含义 |
| --- | --- |
| `mechanism_unverified` / `export_gate` | 尚无已回放步骤，或正式交付缺少完整化学证据。 |
| `mechanism_unsupported` / `unsupported_representation` | 现有执行器无法校验该反应，或当前绘制、写出能力无法表达相应对象。 |
| `render_step_unavailable` / `renderer_failed` | 步号不在已回放范围内，或布局和坐标生成失败。 |
| `invalid_cdxml` | XML 文档无效或不符合工具接受的原生对象结构。 |
| `cdxml_roundtrip_mismatch` | 文件可解析，实际对象与机理或布局不符。可用时附首个失败步号及字段。 |
| `artifact_integrity` / `render_artifact_not_found` | 图件内容或清单已改变，或运行目录缺少原导出。 |

清单的机理版本和轨迹 ID 是会话内容哈希，候选版本是该会话动作序列的哈希。清单还记录每步的阶段、前后状态哈希、原子和键引用、完整电子流，以及 CDXML 中原子、箭头、文字对象和坐标的对应关系。CDXML 用原生反应原子映射绑定原子，SVG 可额外显示原子编号。电子箭头在 CDXML 内是可编辑坐标对象，电子来源与去向的化学语义保存在清单中。

程序回读用原生 CDXML 对象与 RDKit 分子解析双重检查。它核对映射原子、显式氢、同位素、形式电荷、键级、立体图、每步的中间体和末步结构，还核对分子坐标与共享布局中弯箭头的起止、方向和数量。原件验收工具用于核对项目导出。编辑后的副本可当作新的 ChemDraw 结构输入用 `parse --cdxml` 读取。程序回读与 ChemDraw 桌面端原生验收分别记录。

## 设计、许可与边界

复用 OrgSyn 冻结包中的 RDKit 定向二维坐标和电子箭头布线。绘图按已映射骨架对齐步骤，将标签和键作为避让对象，在小范围内协调多支同步弯箭头。两种输出共享圆弧锚点。步骤在 SVG 中纵向排列，宽步骤折为上下两栏。CDXML 按行换页，单个超高步骤保留为一张连贯图。

已审查 Codex Organic Chem 的场景布局、画布、CDXML 对象与图件审计实现，并保留其固定版本 MIT 归属。它为共享场景与输出审计提供参考，当前图件由 OrgSyn 原生实现生成。已有可选 Python 差分校验独立运行。 [固定上游源码](https://github.com/LaoZhong-Mihari/codex-organic-chem/tree/2e525a70173c580be4213ba43ba70e92d110f051) · [第三方声明](../THIRD_PARTY_NOTICES.md)

当前交付以闭壳层双电子机理为范围。会显示参与电子流的孤对及回放记录中的显式氢。自由基鱼钩、复杂配位、增强立体组和 CDX 写出未验收。CDXML 导出要求 RDKit 带 ChemDraw 写出支持。极密集的箭头或原子编号仍可能需要图编排调整。

原创示例覆盖单分子、指定步骤及整条机理。完整伯醇取代图含两步、四支弯箭头，经过离线程序回读。 [示例及复现](../examples/README.md)

## ChemDraw 桌面验收

在 ChemDraw Professional 22.2.0.3300 中打开完整伯醇取代图。用选择工具单独选中第二步由溴离子发出的一支弯箭头，用方向键下移并另存为 CDXML。另存副本中该箭头首尾纵坐标均下移约 0.50 个 CDXML 坐标单位。原文件哈希保持一致。

另存后保留两支直箭头、四支弯箭头、两条带原子映射的原始反应步骤，以及原文件可解码的全部八个分子片段。另存副本共含四条原生 `step` 记录，其中两条是 ChemDraw 额外写入的记录。试剂文字 `PBr3` 也被封装为新的可解码片段。按原机理再次输入时应使用项目原导出，或核对编辑副本中的步骤和试剂结构。此验收适用于该示例与 ChemDraw 版本。
