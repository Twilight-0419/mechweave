# Tools and payloads

MCP callers pass `{"payload":{...}}` to the namespaced tool. CLI callers pass the inner object to `orgsyn-ds COMMAND --input -`. See `orgsyn-ds schema COMMAND` for the JSON Schema. Within a successful tool call, inspect the candidate's own `status`.

| CLI command | Payload |
|---|---|
| parse | One of `reaction`, `smiles`, `cdxml` or `cdx_base64`. |
| classify | `reaction`. |
| initialize-state | `reaction` or `journal`, optional `details`. |
| state | `session_id`, optional `details` or `journal`. |
| available-actions | `session_id`, optional `atom_ids` for a focused view. |
| enter-stage | `session_id` and actual `stage`. |
| replay-step | `session_id` and a state-bound `action`. |
| replay-mechanism | `session_id` and `candidate` or `mechanism_ir`. Optional `details`, `hypothesis`, `differential`. |
| validate | `session_id`, optional `details`, `hypothesis`, `differential`. |
| audit-proton | `session_id`. |
| check-completion | `session_id`, optional `hypothesis`. |
| diagnose | `session_id`, optional replay `submission_id` with the original parent. |
| propose-local-candidates | `session_id`, optional `attempted_action`, `repair_round`, `rule_ids`, `include_rules`. |
| expand | `frontier:[{session_id,actions}]` and optional `width`, `search_depth`. |
| rank | `session_id`, `candidates` and optional `details`. |

Candidate shape is `{"id":"route-a","actions":[...]}`. Get a portable journal with `state` and `journal:true`. Restore through `initialize-state`.
