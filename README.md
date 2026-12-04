# OrgSyn-DS v1.0

OrgSyn-DS 是一个本科有机化学机理助手。你在 DeepSeek Harness 中输入题面，DeepSeek 输出文字机理，说明每一步的电子来源、去向、同时发生的成键和断键、关键中间体，以及条件或选择性上的不确定处。OrgSyn 的本地工具独立重放已提交的成组电子流，供 DeepSeek 核对。

## 安装和解题

需要 Git、Python 3.13、Node.js 24.9 或以上，以及 DeepSeek API key。下面的命令从克隆仓库开始。所用 Harness 版本已固定。

```powershell
git clone https://github.com/Twilight-0419/orgsyn-ds.git
cd orgsyn-ds
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install '.[mcp]'
$env:DEEPSEEK_API_KEY = '<填入你的 DeepSeek API key>'
```

在仓库根目录运行下面的命令。请先替换密钥占位符。直接把引号里的文字换成你自己的题目也可以。

```powershell
npx --yes @deepseek-ai/dsh@0.2.2-rc.5 --profile headless --patch ./configs/deepseek-harness.patch.yml '使用 orgsyn-deepseek 解题。1-溴丙烷与甲硫醇根在极性非质子溶剂中反应，题给主产物为甲基正丙基硫醚。反应 SMILES 为 CCCBr>C[S-]>CCCSC。逐步说明电子来源、去向、成键与断键，并说明是否存在可分离的中间体。请用中文交付文字机理。'
```

这道自拟示例的预期作答形态为一组同步的电子移动。甲硫醇根的硫孤对电子从离去基团背面进攻连接溴的一级碳，C–Br 键电子同时移向溴。产物是甲基正丙基硫醚及溴离子。该协同步骤没有可分离的碳正离子中间体。本段是说明用答案。

## 本地工具

下列命令只做结构解析。文字解题由上面的 DeepSeek Harness 命令完成。

```powershell
.\.venv\Scripts\orgsyn-ds.exe parse --smiles 'CCCBr>C[S-]>CCCSC'
```

本地工具还支持稳定原子映射、阶段库存、机理回放、质子转移检查与有限局部候选。请在题面中写清试剂加入顺序、产物是否题给、以及要解释的立体或区域选择性。未知规则和超出闭壳层执行范围的过程可能需要化学复核。复杂迁移、自由基和部分配位过程的覆盖有限。 [安装与工具说明](INSTALL.md) · [Skill](.agents/skills/orgsyn-deepseek/SKILL.md)

这是 v1.0 文字机理发布。仓库中的许可证文件仅适用于对应第三方组件。 [第三方归属与许可](THIRD_PARTY_NOTICES.md) · [English](README.en.md)
