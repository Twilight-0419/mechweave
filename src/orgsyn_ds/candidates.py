"""Bounded, deterministic local elementary operations over the actual parent state."""

from dataclasses import dataclass
from hashlib import sha256
from itertools import islice
import json
from typing import Callable

from rdkit import Chem

from .contracts import Action, ToolIssue, diagnose
from .engine.chemical_actions import ActionSpace
from .engine.chemistry import parse_smiles
from .engine.coordination import bond, lp
from .engine.novel_experts import Graph
from .engine.operations import Operation, snapshot
from .engine.chem_checks import alternate_proton_operations
from .settings import Settings
from .state import perform
from .validation import pbr3_diagnostics, step_chemistry


@dataclass(frozen=True)
class LocalRule:
    rule_id: str
    applicable_conditions: str
    applicable_stage: str
    required_species: tuple[str, ...]
    atom_roles: tuple[str, ...]
    electron_flow_pattern: str
    applicability_check: Callable
    exclusion_conditions: str
    provenance: str

    def describe(self):
        return {key: value.__name__ if callable(value) else value for key, value in vars(self).items()}


def proton_moves(lane, graph, sources, attempted):
    if attempted is not None:
        try:
            original = Action.model_validate(attempted)
            if original.stage != lane.state.executor.stage:
                raise ToolIssue("local_stage", "The attempted step does not belong to this parent.")
            result = perform(lane, original)
            step = result.records[-1]
            finding = step_chemistry(step, lane.reaction.condition_note)
            shell = Operation(kind="proton_transfer", stage=original.stage, arrows=step["arrows"])
            for alternative in alternate_proton_operations(shell, step, finding):
                yield "proton_transfer", [a.model_dump() for a in alternative.arrows], "audited_same_oxoanion_alternate"
        except (ValueError, RuntimeError):
            pass  # Independent proactive rules below still inspect the unmodified parent.
    acceptors = [n for n, a in graph.atoms.items() if n in sources and a.GetFormalCharge() == -1
                 and a.GetAtomicNum() in {7, 8, 16}]
    oxo_first = sorted(acceptors, key=lambda n: (not any(a.GetAtomicNum() in {15, 16}
                                                         for a in graph.atoms[n].GetNeighbors()), n))
    for donor, atom in graph.atoms.items():
        element = atom.GetAtomicNum()
        acid_oxygen = element == 8 and any(
            nbr.GetAtomicNum() in {6, 15, 16} and any(
                other.GetAtomicNum() == 8 and graph.order(nbr.GetAtomMapNum(), other.GetAtomMapNum()) == 2
                for other in nbr.GetNeighbors()) for nbr in atom.GetNeighbors())
        if element not in {7, 8, 16} or not (atom.GetFormalCharge() > 0 or acid_oxygen):
            continue
        for h in (x.GetAtomMapNum() for x in atom.GetNeighbors() if x.GetAtomicNum() == 1):
            for acceptor in oxo_first:
                if acceptor != donor and not graph.order(acceptor, donor):
                    yield "proton_transfer", [lp(acceptor, h), bond((donor, h), donor)], "mapped_acid_and_anionic_base"


def current_reagents(lane):
    return {atom.GetAtomMapNum() for stage in lane.state.ready.stages[:lane.state.executor.stage]
            for entry in stage if entry["from_problem"] not in {"submitted_reactant", "题面反应物"}
            for atom in parse_smiles(entry["mapped_smiles"]).GetAtoms()}


def substitutions(lane, graph, sources, attempted):
    reagents = current_reagents(lane)
    donors = [n for n in sorted(sources & reagents) if graph.atoms[n].GetFormalCharge() == -1
              and graph.atoms[n].GetAtomicNum() in {8, 16}]
    for carbon, atom in graph.atoms.items():
        if atom.GetAtomicNum() != 6 or atom.GetIsAromatic() or graph.hydrogens(carbon) < 2:
            continue
        if atom.IsInRing():
            continue
        for leaving in atom.GetNeighbors():
            number = leaving.GetAtomMapNum()
            if leaving.GetAtomicNum() not in {17, 35, 53} or graph.order(carbon, number) != 1:
                continue
            for donor in donors:
                if not graph.order(donor, carbon):
                    yield "nucleophilic_attack", [lp(donor, carbon), bond((carbon, number), number)], "primary_halide_and_anionic_nucleophile"


def carbonyl_additions(lane, graph, sources, attempted):
    reagents = current_reagents(lane)
    donors = [(n, n) for n in sorted(sources & reagents) if graph.atoms[n].GetAtomicNum() == 6
              and graph.atoms[n].GetFormalCharge() == -1
              and any(a.GetAtomicNum() == 7 and graph.order(n, a.GetAtomMapNum()) == 3
                      for a in graph.atoms[n].GetNeighbors())]
    hydridic = [(n, a.GetAtomMapNum()) for n in sorted(reagents & graph.atoms.keys())
                if graph.atoms[n].GetAtomicNum() == 5 and graph.atoms[n].GetFormalCharge() == -1
                for a in graph.atoms[n].GetNeighbors() if a.GetAtomicNum() == 1]
    for center, atom in graph.atoms.items():
        if atom.GetAtomicNum() != 6 or atom.GetIsAromatic():
            continue
        oxygen = [a.GetAtomMapNum() for a in atom.GetNeighbors() if a.GetAtomicNum() == 8 and
                  a.GetFormalCharge() == 0 and graph.order(center, a.GetAtomMapNum()) == 2]
        if len(oxygen) != 1 or any(a.GetAtomicNum() not in {1, 6} and
                                   a.GetAtomMapNum() != oxygen[0] for a in atom.GetNeighbors()):
            continue
        ox, = oxygen
        for donor, _ in donors:
            if not graph.order(donor, center):
                yield "addition", [lp(donor, center), bond((center, ox), ox)], "cyanide_and_neutral_carbonyl"
        for boron, h in hydridic:
            yield "addition", [bond((boron, h), (h, center)), bond((center, ox), ox)], "borohydride_and_neutral_carbonyl"


def eliminations(lane, graph, sources, attempted):
    reagents = current_reagents(lane)
    for base in sorted(sources & reagents):
        atom = graph.atoms[base]
        if atom.GetAtomicNum() != 8 or atom.GetFormalCharge() != -1 or atom.GetDegree() != 1:
            continue
        attached, = atom.GetNeighbors()
        if attached.GetAtomicNum() != 6 or attached.GetDegree() != 4:
            continue
        if any(a.GetAtomicNum() != 6 for a in attached.GetNeighbors() if a.GetIdx() != atom.GetIdx()):
            continue
        for alpha, a in graph.atoms.items():
            if a.GetAtomicNum() != 6 or a.IsInRing() or a.GetIsAromatic():
                continue
            leaving = [n.GetAtomMapNum() for n in a.GetNeighbors() if n.GetAtomicNum() in {17, 35, 53}
                       and graph.order(alpha, n.GetAtomMapNum()) == 1]
            if len(leaving) != 1:
                continue
            lg, = leaving
            for neighbor in a.GetNeighbors():
                beta = neighbor.GetAtomMapNum()
                if neighbor.GetAtomicNum() != 6 or neighbor.IsInRing() or graph.hydrogens(beta) != 3 or graph.order(alpha, beta) != 1:
                    continue
                for hydrogen in (h.GetAtomMapNum() for h in neighbor.GetNeighbors() if h.GetAtomicNum() == 1):
                    yield "elimination", [lp(base, hydrogen), bond((beta, hydrogen), (beta, alpha)),
                                          bond((alpha, lg), lg)], "bulky_alkoxide_terminal_e2"


def pbr3(lane, graph, sources, attempted):
    evidence = pbr3_diagnostics(lane)
    if not evidence or "phosphorus" not in evidence:
        return
    phosphorus = evidence["phosphorus"]
    for carbon, oxygen in evidence["alcohol_sites"]:
        if not all(n in graph.atoms for n in (carbon, oxygen, phosphorus)) or not graph.order(carbon, oxygen):
            continue
        if graph.order(oxygen, phosphorus) == 1 and graph.charge(oxygen) == 1:
            for bromide in evidence["released_bromide_maps"]:
                if bromide in sources:
                    yield "nucleophilic_attack", [lp(bromide, carbon), bond((carbon, oxygen), oxygen)], "actual_released_bromide"
        elif oxygen in sources and not graph.order(oxygen, phosphorus):
            for bromide in evidence["p_bound_bromines"]:
                yield "nucleophilic_attack", [lp(oxygen, phosphorus), bond((phosphorus, bromide), bromide)], "alcohol_activation_and_P_Br_departure"


def acyl_redistribution(lane, graph, sources, attempted):
    ready = lane.state.ready
    if not ready.rule or ready.rule.key != "dieckmann" or lane.state.executor.stage in ready.areas.get("workup", ()):
        return
    for donor, _, _, acceptor, oxygen, leaving in ready.sites:
        if all(a in graph.atoms for a in (donor, acceptor, oxygen, leaving)) and oxygen in sources and (
                graph.charge(oxygen) == -1 and graph.order(acceptor, oxygen) == graph.order(acceptor, leaving) ==
                graph.order(donor, acceptor) == 1 and graph.atoms[leaving].GetAtomicNum() == 8):
            yield "redistribution", [lp(oxygen, acceptor), bond((acceptor, leaving), leaving)], "registered_tetrahedral_acyl_collapse"


REGISTRY = (
    LocalRule("paired-proton", "Mapped acid and available anionic base; audited same-oxoanion alternative",
              "current", ("acid", "base"), ("donor", "H", "acceptor"), "LP→H; donor–H→donor", proton_moves,
              "No mapped H or source; unsupported nonlocal assumptions", "Experiment 03 proton audit and local ablation"),
    LocalRule("pbr3-substitution", "Registered PBr3 and primary alcohol roles", "activation or substitution",
              ("PBr3", "primary alcohol"), ("P", "Br", "C", "O"), "O→P and P–Br breaks, or free Br→C and C–O breaks",
              pbr3, "Retained P-bound bromine is not free", "OrgSyn pbr3_events policy"),
    LocalRule("primary-sn2", "Primary alkyl halide with active O/S anion", "current",
              ("alkyl halide", "O/S anion"), ("Nu", "C", "LG"), "LP→C; C–LG→LG",
              substitutions, "Aryl/tertiary and ring or stereo inference out of scope", "OrgSyn bounded substitution arrow contract"),
    LocalRule("carbonyl-addition", "Aldehyde/ketone with active cyanide or borohydride", "current",
              ("carbonyl", "cyanide or borohydride"), ("Nu or B–H", "C", "O"), "Nu→C; C=O→O",
              carbonyl_additions, "No acyl carbonyl, hidden H or unspecified workup", "OrgSyn addition and hydride macros"),
    LocalRule("terminal-e2", "Bulky alkoxide and acyclic accessible terminal beta-H", "current",
              ("bulky alkoxide", "alkyl halide"), ("base", "H", "beta", "alpha", "LG"), "LP→H; C–H→C=C; C–LG→LG",
              eliminations, "No ring, internal E/Z, or ungrounded conformer", "OrgSyn E2 teaching rule, terminal channel only"),
    LocalRule("dieckmann-acyl-collapse", "Registered Dieckmann tetrahedral intermediate", "before acid workup",
              ("acyl intermediate",), ("O", "acyl C", "alkoxy O"), "LP→acyl C; C–O→O",
              acyl_redistribution, "No unsupported general acyl collapse", "OrgSyn dieckmann_events policy"),
)


def arrow_key(arrows, remap=None):
    def mapped(n):
        return remap.get(n, n) if remap else n
    return tuple(sorted(tuple((arrow[point]["kind"], tuple(sorted(mapped(n) for n in arrow[point]["atoms"])))
                              for point in ("source", "target")) for arrow in arrows))


def symmetries(lane):
    parent = lane.state.executor.state
    bare = Chem.Mol(parent)
    ids = [a.GetAtomMapNum() for a in parent.GetAtoms()]
    provenance = {}
    for i, phase in enumerate(lane.state.ready.stages, 1):
        for entry in phase:
            piece = Chem.MolFromSmiles(entry["mapped_smiles"], sanitize=False)
            if piece:
                provenance.update({a.GetAtomMapNum(): (i, entry["from_problem"]) for a in piece.GetAtoms()})
    for atom in bare.GetAtoms():
        atom.SetAtomMapNum(0)
    for mapping in bare.GetSubstructMatches(bare, useChirality=True, uniquify=False, maxMatches=48):
        remap = dict(zip(ids, (ids[i] for i in mapping), strict=True))
        if all(provenance.get(old) == provenance.get(new) for old, new in remap.items()):
            yield remap


def proposal_identity(after, arrows, isomorphisms):
    keys = [(arrow_key(arrows), after)]
    for remap in isomorphisms:
        graph = parse_smiles(after)
        for atom in graph.GetAtoms():
            n = atom.GetAtomMapNum()
            atom.SetAtomMapNum(remap.get(n, n))
        keys.append((arrow_key(arrows, remap), Chem.MolToSmiles(graph, isomericSmiles=True)))
    return min(keys)


def propose_local_candidates(lane, *, settings=Settings(), attempted_action=None, repair_round=0, rule_ids=None):
    if type(repair_round) is not int or not 0 <= repair_round <= settings.max_repair_rounds:
        raise ToolIssue("repair_limit", "The requested counter exceeds the configured repair rounds.")
    selected = [rule for rule in REGISTRY if rule_ids is None or rule.rule_id in rule_ids]
    if rule_ids is not None and (not isinstance(rule_ids, list) or not selected or len(selected) != len(set(rule_ids))):
        raise ToolIssue("unknown_local_rule", "Use IDs from the local rule registry.")
    parent = snapshot(lane.state)
    mol = lane.state.executor.state
    graph = Graph(mol)
    stock = ActionSpace(mol, parent["stage"])
    sources = {maps[0] for kind, maps, _ in stock.sources.values() if kind == "lone_pair"}
    isomorphisms = list(symmetries(lane))
    accepted, rejections, seen = [], [], set()
    for rule in selected:
        used = 0
        for kind, arrows, evidence in islice(rule.applicability_check(lane, graph, sources, attempted_action),
                                            max(4, 3 * settings.max_candidates_per_rule)):
            operation = Operation(kind=kind, stage=parent["stage"], pre_state_hash=parent["state_hash"], arrows=arrows)
            action = Action(stage=parent["stage"], operation=operation)
            try:
                successor = perform(lane, action, require_binding=True)
                step = successor.records[-1]
                audit = step_chemistry(step, lane.reaction.condition_note)
            except (ValueError, RuntimeError) as issue:
                rejections.append({"rule": rule.rule_id, "code": diagnose(issue)["code"]})
                continue
            if audit["status"] not in {"VALID", "REVIEW_REQUIRED"}:
                rejections.append({"rule": rule.rule_id, "code": audit["status"]})
                continue
            key = proposal_identity(step["after"], arrows, isomorphisms)
            if key in seen:
                continue
            seen.add(key)
            accepted.append({"candidate_id": sha256(json.dumps([parent["state_hash"], key], sort_keys=True).encode()).hexdigest()[:20],
                             "parent_state_hash": parent["state_hash"], "generation_rule": rule.rule_id,
                             "participating_atoms": step["participating_atoms"], "participating_bonds": step["participating_bonds"],
                             "electron_flow": step["arrows"], "operation": operation.model_dump(mode="json", exclude_none=True),
                             "action": action.model_dump(mode="json", exclude_none=True),
                             "applicability_evidence": evidence, "uncertainty": "local plausibility only",
                             "validation_status": audit["status"], "product_state": successor.describe(), "lane": successor})
            used += 1
            if used >= settings.max_candidates_per_rule:
                break
    accepted.sort(key=lambda row: row["validation_status"] != "VALID")
    return accepted[:settings.max_candidates], rejections[:8]
