"""Deterministic scoring and deduplication from the frozen Beam experiment."""
from dataclasses import dataclass, field
from rdkit import Chem
from .novel_experts import ReactionState
from .chem_checks import target_progress

@dataclass
class Node:
    state: ReactionState
    steps: list = field(default_factory=list)
    records: list = field(default_factory=list)
    evidence: list[str] = field(default_factory=list)
    seed_path: bool = True


def score_path(node, ready, products, allowed):
    reached, _, target_fraction, _ = target_progress(products, node.state.executor.state)
    records = node.records
    known_sites = {n for site in ready.sites for n in site}
    touched = {n for record in records for n in record["participating_atoms"]}
    chemistry = sum(step["chemistry"]["status"] == "VALID" for step in records) / max(1, len(records))
    risk = sum(step["chemistry"]["status"] == "REVIEW_REQUIRED" for step in records)
    site = len(touched & known_sites) / max(1, len(touched & known_sites) + int(bool(known_sites - touched)))
    stage = len({s.stage for s in node.steps}) / len(allowed)
    chain = all(prev["post_state_hash"] == nxt["pre_state_hash"]
                for prev, nxt in zip(records, records[1:]) if prev["stage"] == nxt["stage"])
    verified_flow = sum(r["step_was_independently_replayed"] for r in records) / max(1, len(records))
    return {"mapping_confidence": float(bool(records) and chain),
            "mapping_basis": "observed_stable_map_continuity_not_a_calibrated_probability",
            "site_support": round(site, 4), "source_and_flow": verified_flow, "intermediate_checks": round(chemistry, 4),
            "target_match": target_fraction, "phase_coverage": stage, "risk_count": risk, "steps": len(records),
            "value": round(5 * reached + 2 * target_fraction + 2 * chemistry + site + stage - 4 * risk - 0.10 * len(records), 5)}


def dedup(nodes, ready, problem, allowed, width, reserve_seed=False):
    ranked = sorted(nodes, key=lambda n: -score_path(n, ready, problem.products, allowed)["value"])
    unique = {}
    pinned = {n for site in ready.sites for n in site}
    pinned.update(n for role, values in ready.areas.items() if role not in {"workup", "alkene_count"} for n in values)
    pinned.update(n for values in ready.withdrawn_atoms.values() for n in values)
    for node in ranked:
        canonical = Chem.Mol(node.state.executor.state)
        for atom in canonical.GetAtoms():
            if atom.GetAtomMapNum() not in pinned and not atom.GetIsotope():
                atom.SetAtomMapNum(0)
        key = (node.state.executor.stage, tuple(node.state.executor.inventory), Chem.MolToSmiles(canonical, isomericSmiles=True),
               tuple(sorted({step.stage for step in node.steps})),
               any(row["chemistry"]["status"] == "REVIEW_REQUIRED" for row in node.records))
        existing = unique.setdefault(key, node)
        if reserve_seed and node.seed_path and not existing.seed_path:
            unique[key] = node
    selected = list(unique.values())[:width]
    if reserve_seed and selected and not any(node.seed_path for node in selected):
        seed = next((node for node in unique.values() if node.seed_path), None)
        if seed:
            selected[-1] = seed
    return selected, len(nodes) - len(unique)
