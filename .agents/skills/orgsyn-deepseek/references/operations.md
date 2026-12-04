# Electronic operation contracts

An action has `stage` and either `operation` or `ir_step`. Each operation groups all simultaneous arrows. A source is `lone_pair` or `bond`, and the target is `atom` or `bond`. Use two-electron arrows and stable IDs. The executor computes changes. Optional expected changes are compared to that result.

```json
{"stage":1,"operation":{"kind":"nucleophilic_attack","stage":1,"arrows":[
  {"electrons":2,"source":{"kind":"lone_pair","atoms":[8]},"target":{"kind":"atom","atoms":[3]}},
  {"electrons":2,"source":{"kind":"bond","atoms":[3,4]},"target":{"kind":"atom","atoms":[4]}}
]}}
```

IDs are illustrative. Single-step input must also bind `pre_state_hash`. Batch replay computes omitted hashes and checks any supplied hashes. Macro examples include `proton(donor,H,acceptor)`, `proton_between(donor,acceptor)` and `displace(donor,center,leaving)`. Use explicit arrows if a macro cannot represent all simultaneous movements. An `ir_step` requires globally consecutive `step_id` and matching `stage_id`. For simple dative ligation and release use the `coordination` selector with donor-ownership arrows.
