---
name: orgsyn-deepseek
description: Plan and independently check undergraduate organic mechanisms in DeepSeek Harness, including structures, stages, electron-pushing, proton transfer, and rearrangements.
---

# MechWeave

Use `mcp__orgsyn_ds__orgsyn_…` tools with a `payload` object, or `orgsyn-ds` with JSON stdin. DeepSeek supplies a chemically reasoned proposal. OrgSyn calculates what the arrows actually do.

1. Parse the submitted structures, classify when useful, and initialize the state. Keep given targets separate from predicted products. General or ambiguous classification still allows explicit replay.
2. Plan the whole mechanism from the question. Include the bonds that change, required paired arrows, reagent stages, and requested stopping point. Inspect all action IDs only when useful.
3. Submit one complete candidate with `replay-mechanism`. Omit hashes for future states and submit simultaneous arrows in a single step. Use the returned intermediates, validation and first error.
4. On a specific failure, inspect `diagnose` and use `propose-local-candidates` if a supported rule can help. The original submission stays intact. After a local replacement, replan and replay the affected suffix. Use up to two directed rounds and reserve Beam for plausible competing paths.
5. Check completion, stated target and selectivity. Repeat detailed proton or differential checks only if needed. Distinguish actual chemistry error, uncertain preference and unsupported operations.
6. Deliver a text mechanism with electron sources, destinations, grouped moves, key intermediates, charges, conditions and any requested selectivity. Explain surviving uncertainty or tool limitations.

Use only justified species and live IDs. Never invent a question target or use a target or reference answer to fill someone else's missing arrows. Keep reasonable alternative chemistry. The tool does not retrieve historical cases.

- [Workflow](references/workflow.md) · [Tool payloads](references/tools.md)
- [Operations](references/operations.md) · [Chemistry](references/chemistry.md) · [Candidate rules](references/candidate-generation.md)
- [Errors and repair](references/errors.md)
