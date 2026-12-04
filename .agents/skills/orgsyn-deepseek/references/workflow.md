# Whole mechanism first

Start with parse, classify, and initialize. Determine whether the question asks for the first event, the route through a stated stage, or a complete mechanism. In the parsed reaction object set `scope` to `initial_event` or `through_stage` with `stop_stage` when specified. Default is `full`. Separate the question's target and the host's `hypothesis`.

Plan activation, intermediates, workup and termination before submitting arrows. Use the actual phase inventory, stable map IDs and full simultaneous arrows. Submit one whole candidate. If it fails, use `last_valid.session_id` for a local revision or return to the original state to change routes. Assess chemical plausibility in the stated conditions after checking the graph and ranking.

Use deterministic local proposals only for relevant rules. After replacing a step, regenerate or replay the suffix, since atom and bond availability may differ. Use `rank` for whole alternatives and `expand` for a small frontier. Reuse the batch validation before requesting an optional different engine.
