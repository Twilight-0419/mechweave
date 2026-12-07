# Render after the written answer

Call a drawing tool only when the user asks for a drawing or a molecule illustration. Use files returned by the local service. Send just the short tool payloads.

| Raw MCP tool | Example payload |
| --- | --- |
| `orgsyn_render_molecule` | `{"smiles":["CCO"],"show_atom_maps":true}` |
| `orgsyn_render_mechanism` | `{"session_id":"<replayed session>","step":2}` |
| `orgsyn_export_cdxml` | `{"session_id":"<replayed session>"}` |
| `orgsyn_validate_cdxml` | `{"artifact_id":"<CDXML export artifact>"}` |

The CLI equivalents are `render-molecule`, `render`, `export-cdxml` and `validate-cdxml`. Omit `step` to draw the full trajectory. An SVG preview of a replayed trajectory that has not passed formal validation requires an explicit user request and `draft: true`. Keep its `DRAFT` label when sharing it. A replay status, a software readback status and a ChemDraw desktop compatibility claim are separate facts. Unsupported or failed export leaves the written answer and its evidence available.
