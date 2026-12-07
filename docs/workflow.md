# Released workflow

1. The host identifies whether the problem asks for an initial event, completion through a specified stage, or a full mechanism. It keeps question-supplied facts distinct from its own predictions.
2. `parse` extracts structures and condition evidence. `initialize-state` produces the mapped state and stage inventory. `classify` and `available-actions` are optional helpers.
3. The host proposes a route and submits one ordered candidate or Mechanism IR through `replay-mechanism`. Simultaneous electron moves belong to the same elementary step.
4. The core calculates states and returns diagnostics. Explicit user targets and internally hypothesized products are tracked independently.
5. The host can query `diagnose` and, if a registered local rule fits, explicitly request `propose-local-candidates`. The core constructs and executes any returned operations from the valid prior state. The host reviews the evidence, updates affected steps and replays the revised path.
6. The host checks the requested scope, stages and terminal structure, then delivers a written mechanism with actual intermediates, grouped electronic movements and unresolved matters. Replaying a graph supports specific claims about the arrows. Whole-path plausibility still requires chemical judgment.
7. If the user asks for a figure, use the exact saved replay session and an optional step number. Formatting is deterministic. Formal output requires the existing verification gate. An expressly requested, replayed draft is marked in SVG.
8. For CDXML, inspect the readback status and return the figure path and covered steps. Keep the written answer and identify the failure if a file cannot be delivered. [Drawing workflow and errors](rendering.md)

Natural-language reasoning and the final answer use DeepSeek Harness. Python, CLI and the MCP server expose the same local tools. Their inputs and results are structured. [Tool list](tools.md) · [Skill used by Harness](../.agents/skills/orgsyn-deepseek/SKILL.md)

The current version invokes local candidates at the host's discretion. Aggregate initialization, conditional automatic candidates, the public-answer checkpoint and budget safeguards are local v1.1 work. [Version mapping](development.md#versions-and-interfaces)
