# MechWeave architecture

The [overview diagram](../README.md#技术架构) shows the released host workflow. The same core is called by MCP, CLI and Python. The host decides which route to submit and explains chemical choices to the reader.

## Electron-flow execution

```mermaid
flowchart LR
    A["Starting molecules and stage inventory"] --> B["Stable atom and bond references"]
    C["Host submits grouped arrows"] --> D["Bind sources and destinations to the live state"]
    B --> D
    D --> E["Apply electron flow as one elementary step"]
    E --> F["Calculate the actual intermediate"]
    F --> G["Check valence, charge, proton transfer and scope"]
    G --> H["Return state and the first concrete diagnostic"]
```

Each execution lane has a stage and mapped molecular graph. A portable journal stores the reaction and actions. Replaying it must recover the state hash. Stable atom maps identify atoms even when RDKit indices change. Bond and lone-pair identifiers are scoped to the current state.

The IR records explicit anchors and grouped electron movement. The host can also submit supported operation macros. Macro expansion has defined semantics, and each operation is independently executed on the current state. A target supplied by the problem is checked after replay. A predicted target can be carried as a hypothesis.

The validation report presents representation, execution, chemistry and completion separately. Chemistry checks include phase availability, charge and valence evidence, proton transfers and supported family policies. Completion checks the required stopping point, pending stages and the specified target. A match can leave unresolved chemical questions.

## Candidate generation and refinement

```mermaid
flowchart LR
    A["Host submits whole candidate"] --> B["Independent replay"]
    B --> C{"Actionable local finding?"}
    C -->|Yes| D["Host optionally requests a registered rule"]
    D --> E["Generate alternatives from the valid parent state"]
    E --> F["Replay, filter, deduplicate and compare"]
    F --> G["Host chooses and revises downstream steps"]
    G --> A
    C -->|No| H["Inspect completion or reconsider the route"]
    H --> I["Deliver text and unresolved findings"]
```

The rules in [candidates.py](../src/orgsyn_ds/candidates.py) cover bounded cases such as paired proton transfer, primary substitution, supported carbonyl additions, terminal elimination and selected leaving-group or redistribution steps. Candidate identity is determined independently of the host response. [search.py](../src/orgsyn_ds/search.py) replays submitted paths, ranks them against validation and path evidence, and expands a supplied frontier. The host decides whether to adopt any local suggestion.

The v1.1 experiment adds conditional automatic triggering and an answer checkpoint that can retain a public draft under interruption. Those nodes are outside the v1.0.0 diagrams. [Version and interface mapping](development.md#versions-and-interfaces)

## Optional drawing after the written answer

```mermaid
flowchart LR
    A["Written answer and selected replay session"] --> B{"User requests a figure"}
    B -->|Yes| C["Restore journal and recalculate validation"]
    C -->|Verified| D["RDKit depiction and shared arrow geometry"]
    C -->|Explicit draft request| S["Watermarked SVG only"]
    D --> E["SVG preview"]
    D --> F["Editable CDXML objects"]
    F --> G["Mapped graph, stereo, arrows and text readback"]
    E --> H["Local artifact and replay manifest"]
    G --> H
    S --> H
```

The renderer consumes actual before/after states and stage captions. Its layout decisions never feed back into the chemical candidate. [Drawing module and verification](rendering.md)
