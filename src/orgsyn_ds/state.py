"""Deterministic reaction preparation and replayable host state."""

from dataclasses import dataclass
from base64 import b64decode
from binascii import Error as Base64Error
import re

from rdkit import Chem

from .engine.chemdraw import MAX_UPLOAD, read_chemdraw
from .engine.chemistry import canonical_side, detect_functional_groups, parse_smiles
from .engine.condition_ir import ConditionIR
from .engine.conditions import condition_context
from .engine.mechanism_ir import MechanismIR, StageIR, StepIR
from .engine.novel_experts import Graph, Inventory, Prepared, ReactionState, SUPPORT, prepare
from .engine.novel_rules import classify
from .engine.route_metadata import find_route
from .engine.operations import apply, graph_delta, snapshot
from .engine.route_metadata import PROFILE_AGENTS

from .contracts import Action, Reaction, SessionJournal, ToolIssue


def validate_question_structures(problem):
    for part in ((*problem.reactants, *problem.agents), problem.products):
        atoms = 0
        for value in part:
            atoms += parse_smiles(value).GetNumAtoms()
            if atoms > 240:
                raise ToolIssue("atom_limit", "A reaction side supports at most 240 input atoms.")


def parse_reaction(*, reaction=None, smiles=None, cdxml=None, cdx_base64=None, condition_note=""):
    if sum(item is not None for item in (reaction, smiles, cdxml, cdx_base64)) != 1:
        raise ToolIssue("input_source", "Provide one reaction object, SMILES, CDXML text or CDX in base64.")
    if reaction is not None:
        if condition_note:
            raise ToolIssue("input_source", "Put condition_note inside the reaction object.")
        questions = [Reaction.model_validate(reaction)]
    elif smiles is not None:
        sides = re.split(r"(?<!-)>(?!-)", smiles)
        if len(sides) == 3:
            reactants, agents, products = (item.split(".") if item.strip() else [] for item in sides)
        elif len(sides) != 1:
            raise ToolIssue("invalid_reaction_smiles", "Use reactants>agents>products for Reaction SMILES.")
        else:
            reactants, agents, products = smiles.split("."), [], []
        questions = [Reaction(reactants=reactants, agents=agents, products=products, condition_note=condition_note)]
    else:
        try:
            if cdx_base64 and len(cdx_base64) > 4 * ((MAX_UPLOAD + 2) // 3):
                raise ToolIssue("input_size", "CDX exceeds the ChemDraw parser input limit.")
            data = cdxml.encode("utf-8") if cdxml is not None else b64decode(cdx_base64, validate=True)
        except Base64Error as error:
            raise ToolIssue("invalid_cdx", "CDX must be valid base64.") from error
        rows = read_chemdraw(data, "cdxml" if cdxml is not None else "cdx")
        questions = [Reaction(reactants=r["reactants"], products=r["products"], agents=r["agents"],
                              condition_note=condition_note or r["conditions"],
                              condition_source="text" if condition_note else "chemdraw") for r in rows]
    for problem in questions:
        validate_question_structures(problem)
    return questions


def context_for(problem):
    return condition_context(problem.condition_note, problem.agents, edits=problem.condition_edits,
                             source=problem.condition_source)


def identify(problem):
    validate_question_structures(problem)
    context = context_for(problem)
    rule = classify(problem, context)
    route = find_route(problem, context)
    hints = ordinary_family_hints(problem, context)
    condition = context["condition_ir"]
    doubtful = any(event["status"] != "confirmed" for stage in condition["stages"] for event in stage["events"])
    closed_shell = all(not a.GetNumRadicalElectrons() for s in problem.reactants for a in parse_smiles(s).GetAtoms())
    status = ("UNSUPPORTED" if not closed_shell else "AMBIGUOUS" if doubtful else
              "SUPPORTED_FAMILY" if rule and rule.key in SUPPORT else
              "FAMILY_HINT" if rule or route or hints else "GENERAL_MECHANISM")
    return {"classification": status,
            "rule": {"id": rule.key, "family": rule.family, "title": rule.title, "citation": rule.citation,
                     "registered_endpoint_policy": rule.key in SUPPORT, "limitation": rule.limitation}
            if rule else None,
            "route": {"id": route.key, "family": route.family, "title": route.title} if route else None,
            "family_hypotheses": hints, "reactant_groups": [list(detect_functional_groups(s)) for s in problem.reactants],
            "condition_ir": context["condition_ir"]}


def ordinary_family_hints(problem, context):
    supplied = set(canonical_side(problem.agents).split("."))
    for stage in context["stages"]:
        supplied.update(canonical_side([c["smiles"]]) for c in stage["components"]
                        if c["smiles"] and c["status"] == "resolved")
    hydroxide, methoxide = PROFILE_AGENTS["sn2_hydroxide"], PROFILE_AGENTS["sn2_methoxide"]
    base = PROFILE_AGENTS["e2"] | hydroxide | methoxide
    groups = set().union(*(detect_functional_groups(s) for s in problem.reactants))
    hypotheses = []
    if supplied & (hydroxide | methoxide | PROFILE_AGENTS["e2"]):
        substrates = [parse_smiles(s) for s in problem.reactants]
        alkyl_halide = Chem.MolFromSmarts("[C;X4]-[Cl,Br,I]")
        beta_h = Chem.MolFromSmarts("[C;!H0]-[C;X4]-[Cl,Br,I]")
        if supplied & (hydroxide | methoxide) and any(m.HasSubstructMatch(alkyl_halide) for m in substrates):
            hypotheses.append({"family": "sn2", "evidence": ["alkyl_halide", "oxygen_nucleophile"]})
        if supplied & base and any(m.HasSubstructMatch(beta_h) for m in substrates):
            hypotheses.append({"family": "e2", "evidence": ["alkyl_halide_with_beta_h", "base"]})
    if "ester" in groups and supplied & hydroxide:
        hypotheses.append({"family": "acyl_substitution", "evidence": ["ester", "hydroxide"]})
    if {"aldehyde", "ketone"} & groups and "[BH4-]" in supplied:
        hypotheses.append({"family": "carbonyl_addition", "evidence": ["aldehyde_or_ketone", "borohydride"]})
    return hypotheses


def generic_inventory(problem, context):
    condition = ConditionIR.model_validate(context["condition_ir"])
    inventory = Inventory(max(1, len(condition.stages)))
    patterns = (("[!#1;!H0]",) if problem.explicit_hydrogens == "all" else
                ("[O,N,S;!H0]", "[C;H1,H2,H3][$([C]=O),$([C]=[C]),Cl,Br,I]",
                 "[C;!H0]-[C;X4]-[Cl,Br,I]", "[B-;!H0]"))
    ready = Prepared(None, inventory.stages)
    for value in problem.reactants:
        original = parse_smiles(value)
        mapped = inventory.add(value, "submitted_reactant", hydrogens=patterns)
        explicit = [a.GetAtomMapNum() for a in original.GetAtoms() if a.GetAtomMapNum()]
        if len(set(explicit)) != len(explicit):
            raise ToolIssue("ambiguous_input_mapping", "An input molecule repeats one of its positive atom maps.")
        inventory.stages[0][-1]["input_to_session_map"] = {
            a.GetAtomMapNum(): mapped.GetAtomWithIdx(a.GetIdx()).GetAtomMapNum()
            for a in original.GetAtoms() if a.GetAtomMapNum()
        }
    for stage in condition.stages:
        present = {canonical_side([s]) for s in problem.reactants} if stage.id == 1 else set()
        for species in condition.additions(stage.id):
            if "solvent" in species.roles and species.key not in {"water", "ethanol", "methanol", "acetic_acid"}:
                continue
            key = canonical_side([species.smiles])
            if key not in present:
                inventory.add(species.smiles, species.raw, stage.id, patterns)
                present.add(key)
        if not inventory.stages[stage.id - 1]:
            ready.operational_stages.add(stage.id)
    return ready


def prepare_inventory(problem, context):
    fallback = generic_inventory(problem, context)
    rule = classify(problem, context)
    if not rule or rule.key not in SUPPORT or not problem.products or problem.explicit_hydrogens == "all":
        return fallback, None
    try:
        ready = prepare(rule, problem, context)
    except ValueError as error:
        return fallback, {"code": "family_setup_unavailable", "message": str(error)}
    for phase in ready.stages:
        if any("介质中" in item["from_problem"] for item in phase) or sum(
                "成键当量" in item["from_problem"] for item in phase) > 1:
            return fallback, {"code": "implicit_inventory_not_admitted",
                              "message": "A family policy would add a species or equivalents beyond the submitted inventory."}
    return ready, None


@dataclass
class Lane:
    reaction: Reaction
    context: dict
    state: ReactionState
    records: list
    actions: list
    ir_steps: list
    preparation_notice: dict | None

    @property
    def phases(self):
        ready = self.state.ready
        return {i for i, species in enumerate(ready.stages, 1) if species} | ready.operational_stages

    def branch(self):
        return Lane(self.reaction, self.context, self.state.fork(), self.records[:], self.actions[:],
                    self.ir_steps[:], self.preparation_notice)

    def advance(self, stage):
        active = self.state.executor.stage
        if stage == active:
            return
        if active and not any(r["stage"] == active for r in self.records) and active not in self.state.ready.operational_stages:
            raise ToolIssue("phase_incomplete", "Complete this reactive stage before introducing the next inventory.", stage=active)
        self.state.enter(stage)

    def describe(self, *, details=False):
        state = snapshot(self.state)
        keys = ("state_hash", "stage", "mapped_smiles", "hydrogens", "charge")
        data = {key: state[key] for key in keys}
        data.update(steps=len(self.records), remaining_stages=sorted(s for s in self.phases if s > state["stage"]),
                    inventory_mode=self.state.ready.rule.key if self.state.ready.rule else "confirmed_generic",
                    preparation_notice=self.preparation_notice)
        if details:
            data["stage_inventory"] = self.state.ready.stages
            data["mapped_input_numbers_are_internal"] = True
        return data

    def journal(self):
        return SessionJournal(reaction=self.reaction, actions=self.actions, stage=self.state.executor.stage,
                              state_hash=snapshot(self.state)["state_hash"])

    def ir(self, candidate_id):
        active = {step.stage_id for step in self.ir_steps}
        phases = [StageIR(stage_id=i, added_species=".".join(s["mapped_smiles"] for s in self.state.ready.stages[i - 1]),
                          removed_maps=self.state.ready.withdrawn_atoms.get(i, ()),
                          steps=[step for step in self.ir_steps if step.stage_id == i])
                  for i in sorted(active)]
        return MechanismIR(candidate_id=candidate_id, origin="expert_open", stages=phases)


def start(problem):
    validate_question_structures(problem)
    context = context_for(problem)
    if len(context["stages"]) > 8 or problem.stop_stage is not None and problem.stop_stage > max(1, len(context["stages"])):
        raise ToolIssue("stage_limit", "The declared stop must be within the supported eight-stage question inventory.")
    ready, notice = prepare_inventory(problem, context)
    if sum(parse_smiles(row["mapped_smiles"]).GetNumAtoms() for phase in ready.stages for row in phase) > 720:
        raise ToolIssue("inventory_atom_limit", "The staged inventory exceeds 720 mapped atoms.")
    lane = Lane(problem, context, ReactionState(ready), [], [], [], notice)
    lane.advance(1)
    return lane


def available_actions(lane):
    state = snapshot(lane.state)
    dative = [[b.GetBeginAtom().GetAtomMapNum(), b.GetEndAtom().GetAtomMapNum()]
              for b in lane.state.executor.state.GetBonds() if b.GetBondType() == Chem.BondType.DATIVE]
    return {"state_hash": state["state_hash"], "stage": state["stage"], "atoms": state["atoms"],
            "bonds": state["active_bonds"], "sources": state["electron_sources"],
            "dative_bonds_donor_first": dative,
            "family_roles": {key: sorted(values) for key, values in lane.state.ready.areas.items()
                             if key not in {"workup", "alkene_count"}}, "sites": lane.state.ready.sites}


def perform(lane, action, *, require_binding=False):
    if len(lane.records) >= 24:
        raise ToolIssue("step_limit", "A host session supports up to 24 elementary steps.")
    result = lane.branch()
    result.advance(action.stage)
    executor = result.state.executor
    before = executor.state
    expected = action.pre_state_hash or (action.operation.pre_state_hash if action.operation else None)
    pre = snapshot(result.state)["state_hash"]
    if (require_binding and expected is None) or (expected is not None and expected != pre):
        raise ToolIssue("stale_state", "Bind this action to the current stage state hash.", stage=action.stage,
                        expected_state_hash=pre, step=len(executor.trace) + 1,
                        last_valid_state=Chem.MolToSmiles(before))
    if action.operation:
        old = Graph(before)
        operation = action.operation.model_copy(update={"pre_state_hash": pre})
        result.state, record = apply(result.state, operation)
        arrows = record["arrows"]
        aryl = result.state.ready.areas.get("aryl", set())
        kekule = any(old.edges.get(frozenset(anchor["atoms"])) == 1.5 and set(anchor["atoms"]) <= aryl
                     for arrow in arrows for anchor in (arrow["source"], arrow["target"]) if anchor["kind"] == "bond")
        ir_step = StepIR(step_id=record["step"], stage_id=action.stage, electron_flow=arrows, kekulize=kekule)
    else:
        ir_step = action.ir_step
        after = executor.apply(ir_step)
        edges, charges = graph_delta(before, after)
        record = {**executor.trace[-1], "kind": "ir_step", "pre_state_hash": pre,
                  "post_state_hash": snapshot(result.state)["state_hash"], "bond_changes": edges, "charge_changes": charges,
                  "coordination": ir_step.coordination,
                  "participating_atoms": sorted({n for arrow in ir_step.electron_flow
                                                for end in (arrow.source, arrow.target) for n in end.atoms}),
                  "source_checks": "passed", "step_was_independently_replayed": True}
    result.records.append(record)
    result.actions.append(action)
    result.ir_steps.append(ir_step)
    return result


def restore(journal):
    lane = start(journal.reaction)
    for action in journal.actions:
        lane = perform(lane, action)
    lane.advance(journal.stage)
    if snapshot(lane.state)["state_hash"] != journal.state_hash:
        raise ToolIssue("state_hash_mismatch", "The restored state does not match the saved state hash.")
    return lane
