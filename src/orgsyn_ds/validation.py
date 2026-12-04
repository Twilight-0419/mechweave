"""Four-layer evidence and local failure attribution for submitted candidates."""

from rdkit import Chem

from .engine.chemistry import parse_smiles
from .engine.codex_chem import differential_replay
from .engine.novel_experts import Change, Graph, mapped_sites, policy_labels
from .engine.novel_rules import PRIMARY_ALCOHOL, classify
from .engine.proton import audit_step
from .engine.chem_checks import assess_step, reverse_check, target_progress

from .contracts import VALIDATION_VERSION, diagnose


def proton_report(lane):
    return [{"step": row["step"], "stage": row["stage"],
             **audit_step(parse_smiles(row["before"]), row["arrows"], lane.reaction.condition_note, row["after"])}
            for row in lane.records]


def family_report(lane):
    ready = lane.state.ready
    if lane.reaction.scope != "full":
        return {"status": "review_required", "code": "scoped_family_check_requires_review",
                "family": ready.rule.key if ready.rule else None}
    if not ready.rule:
        return {"status": "review_required", "code": "no_applicable_independent_family_policy",
                "preparation_notice": lane.preparation_notice}
    changes = [(s["stage"], Change(Graph(parse_smiles(s["before"])), Graph(parse_smiles(s["after"]))))
               for s in lane.records]
    try:
        labels = policy_labels(ready, changes)
    except ValueError as issue:
        return {"status": "review_required", "code": f"{ready.rule.key}_policy_disagreement", "message": str(issue),
                "family": ready.rule.key}
    return {"status": "passed", "family": ready.rule.key, "step_labels": labels}


def unchanged_spectators(before, after, arrows):
    referenced = {number for arrow in arrows for end in ("source", "target") for number in arrow[end]["atoms"]}

    def alkali(mol):
        return {atom.GetAtomMapNum(): (atom.GetAtomicNum(), atom.GetIsotope()) for atom in mol.GetAtoms()
                if atom.GetAtomicNum() in {3, 11, 19} and atom.GetDegree() == 0 and atom.GetFormalCharge() == 1}

    old, new = alkali(before), alkali(after)
    return sorted(number for number, element in old.items() if new.get(number) == element and number not in referenced)


def step_chemistry(step, conditions):
    before, after = parse_smiles(step["before"]), parse_smiles(step["after"])
    spectators = unchanged_spectators(before, after, step["arrows"])
    if step.get("coordination"):
        return {"status": "REVIEW_REQUIRED", "coordination_pair_ownership": "passed",
                "before_formal_charge": Chem.GetFormalCharge(before), "after_formal_charge": Chem.GetFormalCharge(after),
                "finding": "Simple boron coordination ownership was checked. Chemical coordination preference needs host review."}
    if not spectators:
        return assess_step(step, conditions)

    def active_smiles(mol):
        return ".".join(Chem.MolToSmiles(fragment) for fragment in Chem.GetMolFrags(mol, asMols=True)
                        if not (fragment.GetNumAtoms() == 1 and fragment.GetAtomWithIdx(0).GetAtomMapNum() in spectators))

    result = assess_step({**step, "before": active_smiles(before), "after": active_smiles(after)}, conditions)
    return {**result, "unchanged_alkali_spectators": spectators}


def path_chemistry(lane):
    context = lane.reaction.condition_note
    per_step = [{"step": step["step"], "stage": step["stage"], **step_chemistry(step, context)}
                for step in lane.records]
    return {"steps": per_step, "family": family_report(lane)}


def terminal_proton_balance(mol):
    acid = Chem.MolFromSmarts("[CX3](=[OX1])-[O+]")
    base = Chem.MolFromSmarts("[CX3](=[OX1])[O-]")
    oxonium = [site for site in mol.GetSubstructMatches(acid)
               if mol.GetAtomWithIdx(site[-1]).GetTotalNumHs(includeNeighbors=True) == 2]
    conjugate = mol.GetSubstructMatches(base)
    if oxonium and conjugate:
        return {"code": "terminal_acid_base_closure", "where": [mol.GetAtomWithIdx(x[-1]).GetAtomMapNum()
                                                                for x in (*oxonium, *conjugate)],
                "message": "Check whether the transient carboxylic oxonium needs a final proton transfer to close the acid-base cycle."}
    return None


def completion(lane, *, hypothesis=()):
    products = lane.reaction.products or list(hypothesis)
    hypothesis_only = bool(hypothesis and not lane.reaction.products)
    matched, ids, fraction, missing = target_progress(products, lane.state.executor.state)
    pending = sorted(({i for i, added in enumerate(lane.state.ready.stages, 1) if added}
                      - {s["stage"] for s in lane.records}) |
                     {phase for phase in lane.phases if phase > lane.state.executor.stage})
    checks = {"target_source": "question" if lane.reaction.products else "host_hypothesis" if hypothesis else "unspecified",
              "target_matches": matched if products else None, "target_fraction": fraction if products else None,
              "mapped_target_atoms": ids, "missing_products": missing, "pending_reactive_stages": pending,
              "open_proton_balance": terminal_proton_balance(lane.state.executor.state)}
    if lane.reaction.scope != "full":
        stage = lane.reaction.stop_stage or min(lane.phases)
        steps = lane.records
        reached = bool(steps) and (len(steps) == 1 if lane.reaction.scope == "initial_event"
                                   else steps[-1]["stage"] == stage and lane.state.executor.stage == stage)
        overrun = len(steps) > 1 if lane.reaction.scope == "initial_event" else lane.state.executor.stage > stage
        checks.update(scope=lane.reaction.scope, stop_stage=stage, scope_overrun=overrun,
                      status="review_required" if reached and not overrun else "unfinished",
                      target_matches=None, target_fraction=None, mapped_target_atoms=[], missing_products=[],
                      pending_reactive_stages=[p for p in pending if p <= stage])
        if checks["pending_reactive_stages"]:
            checks["status"] = "unfinished"
        return checks
    if lane.records and products and matched:
        checks["reverse"] = reverse_check(lane.records[-1], products)
    checks["status"] = ("unfinished" if not lane.records or pending or products and not matched else
                        "review_required" if not products or hypothesis_only or checks["open_proton_balance"] else "complete")
    return checks


def pbr3_diagnostics(lane, submitted=None):
    ready = lane.state.ready
    route = ready.rule or classify(lane.reaction, lane.context)
    if not route or route.key != "alcohol_pbr3":
        return None
    areas = ready.areas
    initial = parse_smiles(".".join(s["mapped_smiles"] for s in ready.stages[0]))
    pb = mapped_sites(initial, "[P]([Br])([Br])[Br]")
    if not areas.get("phosphorus") and len(pb) != 1:
        return {"status": "site_ambiguous", "message": "A unique mapped PBr3 reagent is needed to label bromide provenance."}
    phosphorus, = areas.get("phosphorus") or {pb[0][0]}
    bromides = areas.get("bromine") or set(pb[0][1:])
    graph = Graph(lane.state.executor.state)
    released = sorted(b for b in bromides if graph.order(phosphorus, b) == 0 and graph.charge(b) == -1)
    result = {"phosphorus": phosphorus, "p_bound_bromines": sorted(b for b in bromides if graph.order(phosphorus, b)),
              "released_bromide_maps": released, "alcohol_sites": ready.sites or mapped_sites(initial, PRIMARY_ALCOHOL)}
    if submitted and isinstance(submitted.get("move"), dict):
        move = submitted["move"]
        args = move.get("atoms") or []
        if move.get("kind") == "bind" and len(args) == 2 and args[1] == phosphorus:
            result["feedback"] = "Check whether alcohol attack on P includes the necessary P–Br departure."
        elif move.get("kind") == "displace" and args and args[0] in bromides and args[0] not in released:
            result["feedback"] = "The proposed bromine remains attached to phosphorus. Use a bromide actually released by the earlier step."
    return result


def dieckmann_diagnostics(lane, submitted=None):
    ready = lane.state.ready
    route = ready.rule or classify(lane.reaction, lane.context)
    if not route or route.key != "dieckmann":
        return None
    workup = {stage["id"] for stage in lane.context["condition_ir"]["stages"]
              if any(event["kind"] == "workup" and event["status"] == "confirmed" for event in stage["events"])}
    result = {"stage": lane.state.executor.stage, "base_atoms": sorted(ready.areas.get("base", ())),
              "workup_stages": sorted(ready.areas.get("workup", workup)),
              "site_order": ["donor_alpha", "donor_carbonyl", "donor_oxygen", "acceptor_acyl",
                             "acceptor_oxygen", "leaving_alkoxy"], "sites": ready.sites,
              "sequence": ["alpha_deprotonation", "acyl_attack", "alkoxide_departure",
                           "beta_ketoester_enolate", "acidic_workup"]}
    move = (submitted or {}).get("move")
    if isinstance(move, dict) and move.get("kind") in {"acyl_addition", "acyl_collapse"} and len(move.get("atoms") or []) != 2:
        result["feedback"] = ("acyl_addition takes [donor, acyl_C]; acyl_collapse takes [acyl_C, leaving_O]. "
                              "If the graph cannot disambiguate the carbonyl oxygen, submit the explicit arrow group.")
    return result


def diagnose_candidate(lane, issue=None, submitted=None):
    return {"error": diagnose(issue) if issue else None, "candidate_action": submitted,
            "pbr3": pbr3_diagnostics(lane, submitted), "dieckmann": dieckmann_diagnostics(lane, submitted),
            "proton_transfer": proton_report(lane)[-1:] if lane.records else [],
            "state": lane.describe()}


def validate(lane, *, candidate_id="host", hypothesis=(), differential=False):
    chemistry = path_chemistry(lane)
    ending = completion(lane, hypothesis=hypothesis)
    conditions = lane.context["condition_ir"]
    unknown = [event["raw"] for stage in conditions["stages"] for event in stage["events"]
               if event["status"] != "confirmed"]
    findings = {step["status"] for step in chemistry["steps"]}
    conflicts = conditions.get("conflicts", [])
    early_phase = bool(ending["pending_reactive_stages"])
    reverse_conflict = ending.get("reverse", {}).get("status") == "reverse_mismatch"
    diff = None
    if differential and lane.records and "UNSUPPORTED" not in findings and "INVALID" not in findings:
        diff, _ = differential_replay({"steps": lane.records, "mechanism_ir": lane.ir(candidate_id).model_dump(mode="json")})
    diff_status = diff["status"] if diff else None
    if conflicts or "INVALID" in findings or reverse_conflict or diff_status == "conflict" or ending.get("scope_overrun"):
        status = "REJECTED"
    elif "UNSUPPORTED" in findings:
        status = "UNSUPPORTED"
    elif ending["status"] == "unfinished":
        status = "INCOMPLETE"
    elif (unknown or early_phase or "REVIEW_REQUIRED" in findings or ending["status"] != "complete"
          or chemistry["family"]["status"] != "passed" or diff_status in {"tool_error", "tool_unavailable", "unsupported"}):
        status = "REVIEW_REQUIRED"
    else:
        status = "VERIFIED"
    return {"version": VALIDATION_VERSION, "status": status, "four_layers": {
        "representation": {"status": "passed", "state_hash": lane.journal().state_hash},
        "execution": {"status": "passed" if lane.records else "not_started", "steps": len(lane.records)},
        "chemistry": chemistry, "completion": {**ending, "unresolved_conditions": unknown,
                                               "condition_conflicts": conflicts, "differential": diff}}}
