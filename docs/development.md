# Source map and compatibility

```text
mechweave/
├── .agents/skills/orgsyn-deepseek/
├── assets/
├── configs/
├── docs/
├── licenses/
├── src/orgsyn_ds/
├── README.md
├── README.en.md
├── INSTALL.md
├── CHANGELOG.md
├── THIRD_PARTY_NOTICES.md
└── pyproject.toml
```

| Source | Role |
| --- | --- |
| [Mechanism IR](../src/orgsyn_ds/engine/mechanism_ir.py) | Stage and arrow contracts |
| [Executor](../src/orgsyn_ds/engine/mechanism.py), [operations](../src/orgsyn_ds/engine/operations.py) | Graph changes, grouped electron flow and replay evidence |
| [State](../src/orgsyn_ds/state.py), [condition IR](../src/orgsyn_ds/engine/condition_ir.py) | Stable molecular state and reagent stages |
| [Validation](../src/orgsyn_ds/validation.py), [proton audit](../src/orgsyn_ds/engine/proton.py) | Four validation layers and specific chemistry evidence |
| [Candidates](../src/orgsyn_ds/candidates.py), [search](../src/orgsyn_ds/search.py) | Registered local rules, replay, ranking and expansion |
| [API](../src/orgsyn_ds/api.py), [CLI](../src/orgsyn_ds/cli.py), [MCP](../src/orgsyn_ds/mcp_server.py) | Shared core and adapters |
| [Drawing](../src/orgsyn_ds/engine/mechanism_renderer.py), [export service](../src/orgsyn_ds/rendering.py) | Shared drawing geometry, native objects, provenance manifests and readback |
| [Host Skill](../.agents/skills/orgsyn-deepseek/SKILL.md), [Harness patch](../configs/deepseek-harness.patch.yml) | Running the released workflow |

## Versions and interfaces

| Surface | Current name |
| --- | --- |
| Project and repository | MechWeave · `Twilight-0419/mechweave` |
| Historical project and v1.0.0 release | OrgSyn-DS · tag `v1.0.0` at `bbd3dd3b38d398f19171837a77ae52678ed7c610` |
| Python distribution and import | `orgsyn-ds` · `orgsyn_ds` |
| CLI and server executable | `orgsyn-ds` · `orgsyn-ds-mcp` |
| Agent Skill and MCP namespace | `orgsyn-deepseek` · `orgsyn_ds` |
| State environment variable and default directory | `ORGSYN_DS_SESSION_DIR` · `~/.orgsyn-ds` |

The GitHub default branch adds on-demand rendering to the existing text mechanism code as v1.0.1. Existing integrations use the same tool names and state contracts. Frozen v1.0.0, local v1.1, and E1a/E1b records remain separate. [Artifact fingerprints and score provenance](benchmark.md)

The chemistry core extracts code developed in the original OrgSyn workspace. The provenance map names the source locations for those extracts. The external comparison checker is optional. [Engine provenance](ENGINE_PROVENANCE.json) · [Research references](research.md)
