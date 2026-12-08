<img src="assets/logo.svg" width="84" height="84" alt="MechWeave logo">

# MechWeave

**A Chemistry-Aware Mechanistic Reasoning Toolkit for LLM Agents**

From proposed mechanisms to executable electron flow.

[中文](README.md) · [Install](INSTALL.md) · [Architecture](docs/ARCHITECTURE.md) · [Workflow](docs/workflow.md) · [Tools](docs/tools.md) · [Benchmark](docs/benchmark.md)

MechWeave, formerly OrgSyn-DS, is a research toolkit for undergraduate organic reaction mechanisms. A host model proposes the chemistry. MechWeave binds the proposed electron movement to a mapped molecular state, executes each arrow group, and reports the resulting intermediates, formal charges, stage progress, and chemical findings. DeepSeek Harness is the current host integration. The local Python core also runs through CLI and MCP.

## Why execute electron flow?

A correct product can accompany a missing leaving-group arrow, a proton transferred to the wrong atom, an inconsistent intermediate, or a skipped workup. MechWeave makes those claims inspectable. The host still has to explain site selection, alternative pathways, and any chemistry that the execution model cannot adjudicate.

## Architecture

```mermaid
flowchart LR
    Q["Problem: substrate, reagents, stages, target"] --> H["DeepSeek Harness: plan and propose"]
    H --> S["MechWeave Skill"]
    S --> A["MCP / CLI / Python API"]
    A --> I["Mechanism IR and stable atom state"]
    I --> E["Grouped electron flow replay"]
    E --> V["Chemical constraints and completion"]
    E --> C["Local candidates and bounded search"]
    V --> H
    C --> H
    H --> T["Text mechanism and unresolved findings"]
```

| Component | Current capabilities |
| --- | --- |
| Mechanism IR and atom identities | Typed stages and electron-flow groups bind to stable atom identities across state transitions. |
| State and execution | The executor applies grouped arrows and computes intermediate graphs, bond orders and formal charges from the live state. |
| Validation and completion | Checks cover available sources, valence, charge, proton transfer, stage inventory and the question-supplied target or stopping point. |
| Local candidates and search | The host can request bounded local alternatives from registered rules. Candidates are replayed, deduplicated where applicable, and compared using program evidence. |
| Integration | The Skill guides DeepSeek planning, refinement and explanation. Fifteen local tools share the Python implementation and require no additional inference request. |

The release workflow starts with question scope, parsing and mapped state, followed by one full structured proposal. The host uses replay diagnostics to revise the affected steps, optionally requests candidates for a supported local problem, and submits a text mechanism with explicit electron movement. [Execution and candidate diagrams](docs/ARCHITECTURE.md)

## Quick start

Use Git, Python 3.13, Node.js 24.9 or later, and a DeepSeek API key. The example uses PowerShell. [Linux and macOS instructions](INSTALL.md)

```powershell
git clone https://github.com/Twilight-0419/mechweave.git
cd mechweave
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install '.[mcp]'
$env:DEEPSEEK_API_KEY = '<your DeepSeek API key>'
npx --yes @deepseek-ai/dsh@0.2.2-rc.5 --profile headless --patch ./configs/deepseek-harness.patch.yml 'Use orgsyn-deepseek. Explain the mechanism of CCCBr>C[S-]>CCCSC in a polar aprotic solvent. The sulfide is the supplied target. Include simultaneous electron movements and any intermediates.'
```

**Illustrative answer.** The methanethiolate sulfur lone pair attacks the primary carbon bound to bromine. In the same step, the C–Br bond pair goes to bromine. Methyl propyl sulfide and bromide form in one SN2 step, with no discrete carbocation intermediate.

Replace the quoted task with a natural-language problem, a reaction SMILES, or both. State the order of reagent additions and workup. When the product is given, say so explicitly. If it is unknown, ask the host to predict it and label that result as a hypothesis.

```powershell
.\.venv\Scripts\orgsyn-ds.exe parse --smiles 'CCCBr>C[S-]>CCCSC'
.\.venv\Scripts\orgsyn-ds.exe schema replay-mechanism
```

The first local command parses structures and the second prints the tool contract. Harness runs the full reasoning workflow. The package, module, CLI, Skill, MCP namespace and state paths retain their OrgSyn-DS names for compatibility. [Interface mapping](docs/development.md)

## On-demand SVG and ChemDraw export

The Skill finishes the written answer first. Ask Harness for a figure, an editable ChemDraw file, or both. The local toolkit uses the saved replay session to render a single step or the whole trajectory. Formal export requires `VERIFIED`. When explicitly requested, a replayed but unverified path can be shown as a clearly marked SVG draft.

![Original two-step organic mechanism demonstrating grouped arrows and stereo](examples/figures/mechanism.svg)

[Molecule SVG](examples/figures/molecule.svg) · [Single-step SVG](examples/figures/mechanism-step.svg) · [Full SVG](examples/figures/mechanism.svg) · [Editable CDXML](examples/figures/mechanism.cdxml)

Run `python examples/render_demo.py` from the installed checkout to reproduce the figures without an API key. The native CDXML contains editable molecular graphs, reaction arrows, curved arrows and text. The included example passed software readback. ChemDraw 22.2 opened it and saved a separately edited curved arrow. ChemDraw added reaction records during Save As. [Tool contracts](docs/tools.md) · [Rendering limits and verification](docs/rendering.md)

## Security & Trust

[![CI](https://github.com/Twilight-0419/mechweave/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/Twilight-0419/mechweave/actions/workflows/ci.yml)

All 19 MCP tools declare four behavioral hints in `tools/list`. The stdio server accepts inline data or content IDs from the operator's local directory. It makes no model requests. Offline tests cover state binding, input limits, replay and export. Passing replay establishes only the checks implemented by the toolkit. [Security policy](SECURITY.md) · [Audit](docs/security-audit.md) · [Tool behavior](docs/tools.md#security-annotations)

[![M8ven Score](https://m8ven.ai/badge/mcp/twilight-0419/mechweave)](https://m8ven.ai/mcp/twilight-0419/mechweave?s=readme)

This badge links to M8ven's third-party index. The scan date and commit on the listing define its scope.

## Historical evaluation

Sixty problems, with 20 at each difficulty. The original archived paired run used DeepSeek Flash with low reasoning. Only v1.1 was newly executed in the follow-up. The displayed scores are historical and precede the branding update.

| Configuration | Easy | Intermediate | Difficult | Fully correct | Evaluable |
| --- | ---: | ---: | ---: | ---: | ---: |
| DeepSeek baseline | 19/20 | 6/20 | 3/20 | 28/60 | 50/60 |
| OrgSyn-DS v1.0 | 18/20 | 12/20 | 4/20 | 34/60 | 44/60 |
| OrgSyn-DS v1.1 | 19/20 | 7/20 | 2/20 | 28/60 | 56/60 |

![Historical DeepSeek benchmark showing full accuracy, answer completion, correctness by difficulty, and processing time](assets/historical-benchmark.svg)

The original v1.0 pair showed a 10 percentage point increase in full correctness. The two-sided exact McNemar p-value was approximately 0.210. The biggest observed gain was on intermediate problems. In the follow-up, v1.1 had 12 more evaluable answers than archived v1.0, while full correctness fell from 34 to 28. ChatGPT graded anonymized answers in these experiments. All 60 problems remain in the primary denominator. See the benchmark notes for the answered-only subset, cost and time, evidence limits, and the separate Codex evaluation. [Benchmark details](docs/benchmark.md)

## Release status and limits

| Status | Scope |
| --- | --- |
| Current default branch | v1.0.2. Written mechanisms, on-demand drawing, MCP annotations and offline CI. |
| Historical | The `v1.0.0` tag is the text-only release. Local v1.1 and the diagnostic experiments remain separate. The historical DeepSeek benchmark produced zero fully accepted CDXML deliverables. |
| Under development | Stronger intermediate-level feedback, selective chemistry coverage, and prospective held-out evaluation. |
| Archived or disabled | RAG, SFT, LoRA, multi-agent expert routing and the legacy web workflow. |

Supported replay focuses on closed-shell electron-pushing. Radical, coordination, stereochemical and conformational coverage varies by operation. A structural match establishes a narrow result about the submitted arrows. Full mechanism plausibility still depends on chemical context and host judgment. The contribution from local alternatives remains unconfirmed, and tool use can add time and input context. [Limits and roadmap](docs/limitations.md)

## Source and attribution

- `src/orgsyn_ds/engine/` holds the IR, executor and individual chemical checks. `state.py`, `candidates.py` and `search.py` hold the state, local rules and search entry points.
- `.agents/skills/orgsyn-deepseek/` and `configs/` define the host workflow and executable configuration. [Source map](docs/development.md)
- The research references cover structured mechanism operations, electron redistribution, atom correspondence and search. Codex Organic Chem is an optional, pinned differential checker. [Research and attribution](docs/research.md)

Third-party terms apply to their named components. A project-level license for the original MechWeave code has yet to be selected. [Third-party notices](THIRD_PARTY_NOTICES.md) · [Release history](CHANGELOG.md)
