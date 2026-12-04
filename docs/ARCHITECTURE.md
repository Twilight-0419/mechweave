# 文字机理工作流

```mermaid
flowchart LR
    Q[文字题面或反应 SMILES] --> H[DeepSeek Harness 与解题 Skill]
    H --> M[本地 MCP 解析与映射]
    M --> R[回放成组电子流及检查阶段]
    R --> H
    H --> T[文字机理与不确定处]
```

| 模块 | 职责 |
| --- | --- |
| `state.py` | 解析题面、分配稳定原子身份、保存阶段和库存 |
| `search.py`、`engine/operations.py` | 执行完整候选及有限候选比较 |
| `validation.py`、`engine/proton.py` | 检查表示、执行、化学、完成度及质子转移 |
| `candidates.py` | 根据真实前置状态提出有限局部候选 |
| `api.py`、`cli.py`、`mcp_server.py` | 共享本地工具核心，CLI 负责工具调用 |
| `.agents/skills/orgsyn-deepseek/` | 指导宿主规划、解释、判断复核边界 |

程序的回放结果包括逐步计算的中间体与已执行的电子移动。DeepSeek 结合这些证据与题设给出文字解释。化学合理性、条件和终点的保留意见在验证结果中给出。
