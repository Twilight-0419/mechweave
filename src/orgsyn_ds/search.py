"""The bounded search expands only actions supplied by the host."""

from collections.abc import Callable
from typing import Iterable

from pydantic import ValidationError

from .engine.beam_math import Node, dedup, score_path

from .contracts import Action, Candidate, ToolIssue, diagnose
from .settings import Settings
from .state import Lane, available_actions, perform
from .validation import diagnose_candidate, validate


ORDER = {"VERIFIED": 0, "REVIEW_REQUIRED": 1, "INCOMPLETE": 2, "UNSUPPORTED": 3, "REJECTED": 4}


def replay_candidate(lane, candidate):
    for action in candidate.actions:
        lane = perform(lane, action)
    return lane


def scored(lane, report=None):
    report = report or validate(lane)
    notes = report["four_layers"]["chemistry"]["steps"]
    if not notes:
        return report["status"], {"value": 0.0, "steps": 0}
    records = [{**row, "chemistry": facts} for row, facts in zip(lane.records, notes, strict=True)]
    node = Node(lane.state, lane.actions, records, [], False)
    return report["status"], score_path(node, lane.state.ready, lane.reaction.products, lane.phases)


def rank_candidates(lane, candidates):
    if not 1 <= len(candidates) <= 24:
        raise ToolIssue("candidate_count", "Submit 1–24 candidates with unique IDs.")
    results, seen = [], set()
    for index, raw in enumerate(candidates, 1):
        identity, current, attempt = f"candidate-{index}", lane, None
        if isinstance(raw, dict) and isinstance(raw.get("id"), str) and raw["id"].strip():
            identity = raw["id"][:96]
        try:
            candidate = Candidate.model_validate(raw)
            identity = candidate.id
            if identity in seen:
                raise ToolIssue("duplicate_candidate", "Candidate IDs must be unique.")
            seen.add(identity)
            for action in candidate.actions:
                attempt = action.operation.model_dump(mode="json") if action.operation else action.ir_step.model_dump(mode="json")
                current = perform(current, action)
            assessment = validate(current)
            status, score = scored(current, assessment)
        except (ValueError, RuntimeError) as error:
            if isinstance(error, ValidationError) and isinstance(raw, dict):
                position = next((loc[1] for e in error.errors() if len(loc := e["loc"]) >= 2 and loc[0] == "actions"), 0)
                if isinstance(position, int) and isinstance(raw.get("actions"), list) and position < len(raw["actions"]):
                    entry = raw["actions"][position]
                    attempt = entry.get("operation") if isinstance(entry, dict) else None
            attribution = diagnose_candidate(current, error, attempt)
            diagnostic = attribution["error"]
            failed_layer = "representation" if diagnostic.get("code") in {
                "invalid_contract", "stale_state", "duplicate_candidate", "invalid_input"
            } else "execution"
            status = "UNSUPPORTED" if diagnostic.get("code") in {"executor_unsupported", "coordination_unsupported"} else "REJECTED"
            results.append({"id": identity, "status": status, "failed_layer": failed_layer,
                            "diagnostic": attribution, "last_valid_lane": current})
        else:
            results.append({"id": identity, "status": status, "score": score, "lane": current, "validation": assessment,
                            "ranking_basis": "hard status, deterministic evidence, then path length"})
    return sorted(results, key=lambda row: (ORDER[row["status"]], -row.get("score", {}).get("value", 0.0)))


def expand(frontier, *, width=3):
    if not 1 <= width <= 8 or not 1 <= len(frontier) <= 8:
        raise ToolIssue("beam_bounds", "Use 1–8 states and a width of 1–8.")
    if any(state.reaction != frontier[0][0].reaction for state, _ in frontier):
        raise ToolIssue("mixed_search_context", "All frontier states must originate from the same question.")
    accepted, rejected, attempted = [], [], 0
    for state, candidates in frontier:
        if not 1 <= len(candidates) <= 6:
            raise ToolIssue("beam_bounds", "Supply 1–6 next actions for each state.")
        for raw in candidates:
            attempted += 1
            try:
                successor = perform(state, Action.model_validate(raw), require_binding=True)
                status, values = scored(successor)
                if status in {"UNSUPPORTED", "REJECTED"}:
                    rejected.append({"status": status, "state_hash": successor.journal().state_hash})
                    continue
            except (ValueError, RuntimeError) as error:
                rejected.append(diagnose(error))
                continue
            accepted.append((successor, status, values))
    if not accepted:
        return [], {"attempted": attempted, "deduplicated": 0, "rejected": rejected}
    partitions = {}
    for lane, status, _ in accepted:
        notes = validate(lane)["four_layers"]["chemistry"]["steps"]
        records = [{**row, "chemistry": facts} for row, facts in zip(lane.records, notes, strict=True)]
        partitions.setdefault(status, []).append((Node(lane.state, lane.actions, records, [], False), lane))
    shortlisted, duplicates = [], 0
    for status in sorted(partitions, key=ORDER.get):
        pairs = partitions[status]
        first = pairs[0][1]
        nodes, count = dedup([node for node, _ in pairs], first.state.ready, first.reaction, first.phases, width)
        duplicates += count
        shortlisted.extend(next(candidate for node, candidate in pairs if node is kept) for kept in nodes)
    return shortlisted[:width], {"attempted": attempted, "deduplicated": duplicates, "rejected": rejected}


def beam_search(initial: Lane, propose: Callable[[dict], Iterable[dict]], *, width=None, depth=None, settings=Settings()):
    """Explicit callback owned by the host. It receives available sources at each current state."""
    width = settings.beam_width if width is None else width
    depth = settings.max_search_depth if depth is None else depth
    if not 1 <= width <= settings.beam_width or not 1 <= depth <= settings.max_search_depth:
        raise ToolIssue("beam_bounds", "Use a width and depth within the configured limits.")
    from itertools import islice

    active, finished, layers = [initial], [], []
    for _ in range(depth):
        packet = [(lane, list(islice(propose(available_actions(lane)), 6))) for lane in active]
        packet = [(lane, actions) for lane, actions in packet if actions]
        if not packet:
            break
        candidates, log = expand(packet, width=width)
        layers.append(log)
        active = []
        for option in candidates:
            (finished if validate(option)["status"] == "VERIFIED" else active).append(option)
        if not active:
            break
    return {"complete": sorted(finished, key=lambda lane: -scored(lane)[1]["value"])[:width],
            "frontier": active, "layers": layers}
