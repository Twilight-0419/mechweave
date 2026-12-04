# 安装与使用

## 环境

推荐 Python 3.13。DeepSeek Harness 0.2.2-rc.5 需要 Node.js 24.9 或以上。先克隆仓库，再从仓库根目录将 OrgSyn 安装到名为 `.venv` 的环境中。

| 平台 | 创建环境 | 安装本地工具 |
| --- | --- | --- |
| Windows | `py -3.13 -m venv .venv` | `.\.venv\Scripts\python.exe -m pip install '.[mcp]'` |
| Linux 或 macOS | `python3.13 -m venv .venv` | `./.venv/bin/python -m pip install '.[mcp]'` |

在当前会话配置 DeepSeek 密钥。PowerShell 使用 `$env:DEEPSEEK_API_KEY = '<你的密钥>'`，POSIX shell 使用 `export DEEPSEEK_API_KEY='<你的密钥>'`。

## 通过 Harness 解题

从仓库根目录运行下面的命令。项目的 Cordis 配置启动本地 MCP，Harness 会发现仓库中的 `orgsyn-deepseek` Skill。

```sh
npx --yes @deepseek-ai/dsh@0.2.2-rc.5 --profile headless --patch ./configs/deepseek-harness.patch.yml '使用 orgsyn-deepseek。解释反应 CCCBr>C[S-]>CCCSC 的机理，逐步说明电子流并标注不确定之处。'
```

stdin/stdout 的 MCP 工具名形如 `mcp__orgsyn_ds__orgsyn_replay_mechanism`。已有 Harness 环境可以按同样的配置启用 `orgsyn_ds`。项目直接使用官方 one-shot Harness。 [Harness CLI](https://github.com/deepseek-ai/deepseek-harness/tree/master/apps/cli/reference) · [MCP 配置](https://github.com/deepseek-ai/deepseek-harness/tree/master/packages/mcp/mcp-client) · [Skill 发现](https://github.com/deepseek-ai/deepseek-harness/tree/master/packages/skill/skill-filesystem)

## 单独调用本地工具

激活环境后可用 `orgsyn-ds parse --smiles 'CCCBr>C[S-]>CCCSC'`。也可使用 `orgsyn-ds parse --cdxml question.cdxml` 读取 ChemDraw CDXML 题面。二进制 CDX 读取取决于 RDKit 构建是否含 CDX 支持。`orgsyn-ds schema replay-mechanism` 打印 JSON 契约。Python 可使用 `from orgsyn_ds import ToolRuntime`。本地状态默认保存在用户主目录下的 `.orgsyn-ds`，可用 `ORGSYN_DS_SESSION_DIR` 指定目录。

可选差分检查安装 `.[mcp,codex-chem]`。它使用固定版本的 Codex Organic Chem，并需要 Python 3.12 或以上。 [工具参数](.agents/skills/orgsyn-deepseek/references/tools.md)
