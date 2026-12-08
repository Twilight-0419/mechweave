# Published tools

The published MCP tools and CLI share payload models. Harness prefixes the raw names below with `mcp__orgsyn_ds__`. Each MCP call carries a `payload` object. The CLI accepts the inner object with `--input`. The Python entry is `orgsyn_ds.ToolRuntime.execute(action, payload)`.

| Category / CLI | Raw MCP tool | Required input | Main result and use |
| --- | --- | --- | --- |
| Input · `parse` | `orgsyn_parse_reaction` | One of `reaction`, `smiles`, `cdxml` or `cdx_base64` | Parsed reaction objects. Text-only questions are interpreted by the host before calling this tool. Binary CDX support depends on RDKit. |
| Input · `classify` | `orgsyn_identify_reaction` | `reaction` | Optional family and condition hints, which may be indeterminate. |
| Input · `initialize-state` | `orgsyn_initialize_state` | `reaction` or `journal` | Initial mapped state and session ID, or restoration of a compatible journal. |
| State · `state` | `orgsyn_get_state` | `session_id` | Current state and optionally the portable journal. Request detailed inventory only when useful. |
| State · `enter-stage` | `orgsyn_enter_stage` | `session_id` and `stage` | New session for an allowed stage transition and inventory. |
| State · `available-actions` | `orgsyn_get_available_actions` | `session_id` | Live atom and electron-source references. The source list alone does not establish chemical plausibility. |
| Execution · `replay-step` | `orgsyn_replay_step` | `session_id` and `action` with applicable state binding | One calculated elementary step or a focused failure. Use full replay for an entire mechanism. |
| Execution · `replay-mechanism` | `orgsyn_replay_mechanism` | `session_id` and one of `candidate` or `mechanism_ir` | Validation, calculated intermediates, submission ID and the last valid state on failure. |
| Validation · `validate` | `orgsyn_validate_mechanism` | `session_id` | Four-layer report for representation, execution, chemistry and completion. Optional differential comparison has its own coverage. |
| Validation · `audit-proton` | `orgsyn_audit_proton_transfer` | `session_id` | Per-step proton evidence, focused on supported mechanistic representations. |
| Validation · `diagnose` | `orgsyn_diagnose_failure` | `session_id` | Relevant state and first-error attribution. When provided, `submission_id` must match the parent session. |
| Validation · `check-completion` | `orgsyn_check_completion` | `session_id` | Pending stages, endpoint and target evidence. A supplied target and host hypothesis have separate roles. |
| Search · `rank` | `orgsyn_rank_candidates` | `session_id` and `candidates` | Ranked replay assessments for submitted paths. A ranking remains separate from chemical proof. |
| Search · `expand` | `orgsyn_expand_beam` | `frontier` with each `session_id` and `actions` | One bounded expansion layer and diagnostics. The host supplies the actions. |
| Search · `propose-local-candidates` | `orgsyn_propose_local_candidates` | `session_id` | Replayed alternatives for a registered local rule when applicable. The host selects, revises and replays the full path. |
| Drawing · `render-molecule` | `orgsyn_render_molecule` | `smiles` list | Local molecule SVG. Optional `show_atom_maps`. |
| Drawing · `render` | `orgsyn_render_mechanism` | `session_id` | Local mechanism SVG, optional `step`, `show_atom_maps`, marked `draft` or `differential`. |
| Export · `export-cdxml` | `orgsyn_export_cdxml` | `session_id` | Verified native CDXML with readback, optionally for one `step`. |
| Export · `validate-cdxml` | `orgsyn_validate_cdxml` | `artifact_id` | Recheck a local CDXML export against its replay and coordinate manifest. |

Use `orgsyn-ds schema <action>` for the complete JSON Schema. The [payload guide](../.agents/skills/orgsyn-deepseek/references/tools.md) lists optional fields and candidate and journal formats. [Registration](../src/orgsyn_ds/mcp_server.py) · [Schemas](../src/orgsyn_ds/schema.py)

Aggregate initialization, checkpoints and budgets, and automatic local alternatives belong to local experimental work. Drawing uses the current published replay pipeline on demand. [Rendering and error codes](rendering.md) · [Version mapping](development.md#versions-and-interfaces)

## Security annotations

The four explicit booleans are returned by the MCP server in `tools/list`. The table uses CLI aliases for the registered tools above.

| Tools | readOnlyHint | destructiveHint | idempotentHint | openWorldHint | Effect |
| --- | --- | --- | --- | --- | --- |
| `classify` | true | false | true | false | Checks submitted structures and conditions. |
| `state`, `available-actions`, `validate`, `audit-proton`, `diagnose`, `check-completion` | true | false | true | false | Reads and checks a local journal, plus a bound candidate report for `diagnose` when requested. |
| `validate-cdxml` | true | false | true | false | Reads a local export and its integrity-bound manifest. |
| `parse` | false | false | true | false | For ChemDraw content, creates and removes a private temporary file for the native parser. |
| `initialize-state`, `enter-stage`, `replay-step` | false | false | true | false | Saves a journal without replacing the parent or modifying a journal already present. |
| `replay-mechanism`, `rank`, `expand`, `propose-local-candidates` | false | false | true | false | Publishes content-addressed states or candidate records, depending on the tool. |
| `render-molecule`, `render`, `export-cdxml` | false | false | true | false | Publishes immutable drawing files and manifests. |

These hints describe the stdio server, which does not write per-call audit files. Request IDs and response timings can change without changing stored state. [MCP specification](https://modelcontextprotocol.io/specification/2025-11-25/server/tools) · [Security policy](../SECURITY.md)
