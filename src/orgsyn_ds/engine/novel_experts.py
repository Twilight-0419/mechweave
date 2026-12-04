"""Independently generate and check mechanisms for substrates without a registered answer."""


from collections import Counter


from copy import copy


from dataclasses import dataclass, field


import json


from typing import Annotated, Literal


from pydantic import BaseModel, ConfigDict, Field, ValidationError, model_validator


from rdkit import Chem


from .chemical_actions import ActionIssue, ActionSpace, BoundActionGroup


from .chemistry import canonical_side, parse_smiles


from .condition_ir import ConditionIR


from .coordination import bond, lp


from .mechanism import MechanismExecutor, ReplayIssue, atom_indices, execute_ir


from .mechanism_ir import MechanismIR, ModelArrow, StageIR, StepIR


from .route_metadata import SolveIssue


from .novel_rules import CARBOXYLIC_ACID, DI_ESTER, ESTER_ALPHA, KETONE, PRIMARY_ALCOHOL, NovelRule, contains, query


ACYL_SIDE = "[CX3](=[OX1])[OX2][#6]"


ENOLIZABLE_KETONE = "[C;H1,H2,H3][CX3](=[OX1])[#6]"


MALONATE = "[CH2]([CX3](=[OX1])[OX2][#6])[CX3](=[OX1])[OX2][#6]"


ISOBUTENE = "[CH2]=[C]([CH3])[CH3]"


SUPPORT = {"alpha_br", "dieckmann", "snar", "tert_butyl", "alcohol_pbr3"}


class Movement(BaseModel):
    model_config = ConfigDict(extra="forbid")
    kind: Literal["proton", "proton_between", "pi_proton", "pi_take_h", "addition", "collapse", "bind",
                  "enolize", "enolize_at", "enol_electrophile", "aryl_addition", "aryl_restore",
                  "acyl_addition", "acyl_collapse", "displace"]
    atoms: Annotated[list[Annotated[int, Field(gt=0, strict=True)]], Field(min_length=2, max_length=6)]


class NovelStep(BaseModel):
    model_config = ConfigDict(extra="forbid")
    stage: Annotated[int, Field(gt=0, strict=True)]
    arrows: Annotated[list[ModelArrow], Field(max_length=6)] = Field(default_factory=list)
    move: Movement | None = None
    bound: BoundActionGroup | None = None

    @model_validator(mode="after")
    def one_representation(self):
        if sum((bool(self.arrows), bool(self.move), bool(self.bound))) != 1:
            raise ValueError("Provide exactly one raw arrow group, local movement, or bound action group.")
        if self.move and len(self.move.atoms) != len(TOOLS[self.move.kind]):
            raise ValueError("Wrong number of atoms for the chosen movement.")
        return self

    def expand(self, graph):
        if not self.move:
            return [arrow.model_dump() for arrow in self.arrows]
        kind, atoms = self.move.kind, self.move.atoms
        if kind == "proton_between":
            donor, acceptor = atoms
            kind, atoms = "proton", [donor, mapped_hydrogen(graph, donor), acceptor]
        elif kind == "pi_take_h":
            first, other, donor = atoms
            kind, atoms = "pi_proton", [first, other, donor, mapped_hydrogen(graph, donor)]
        elif kind == "enolize_at":
            base, alpha, carbon, oxygen = atoms
            kind, atoms = "enolize", [base, mapped_hydrogen(graph, alpha), alpha, carbon, oxygen]
        elif kind == "aryl_addition":
            donor, center = atoms
            kind, atoms = "addition", [donor, center, aromatic_pi_partner(graph, center)]
        elif kind == "aryl_restore":
            center, leaving = atoms
            anion = [n for n in graph.atoms if graph.order(center, n) == 1 and graph.charge(n) == -1
                     and graph.atoms[n].GetAtomicNum() == 6]
            if len(anion) != 1:
                raise ValueError("无法唯一定位 σ 络合物中与芳环中心直接相邻的带负碳原子。")
            kind, atoms = "collapse", [anion[0], center, leaving]
        elif kind == "acyl_addition":
            donor, center = atoms
            kind, atoms = "addition", [donor, center, acyl_oxygen(graph, center, 2)]
        elif kind == "acyl_collapse":
            center, leaving = atoms
            kind, atoms = "collapse", [acyl_oxygen(graph, center, 1, exclude=leaving), center, leaving]
        elif kind == "displace":
            kind = "collapse"
        return list(BUILD_MOVEMENT[kind](*atoms))


TOOLS = {
    "proton": ["原本连H的供体", "实际转移的显式氢H", "接受H的碱"],
    "proton_between": ["原本连H的供体", "接受H的碱"],
    "pi_proton": ["与H成键的π端点", "另一π端点", "酸的供H原子", "实际转移的显式H"],
    "pi_take_h": ["与H成键的π端点", "另一π端点", "酸的供H原子"],
    "addition": ["孤对进攻者", "被进攻的π端点", "同一条π键的另一端并接收电子"],
    "collapse": ["给出孤对的原子", "形成π键的中心", "从中心离去并接收原键电子的原子"],
    "displace": ["孤对亲核进攻者", "当前连接离去原子的中心", "离去并接收原键电子的原子"],
    "bind": ["孤对进攻者", "电亲中心"],
    "enolize": ["接受H的碱", "实际转移的显式H", "原来连接H的α碳", "羰基碳", "羰基氧"],
    "enolize_at": ["接受H的碱", "原来连接H的α碳", "羰基碳", "羰基氧"],
    "enol_electrophile": ["烯醇氧", "原羰基碳", "烯醇α碳", "被进攻的电亲原子", "电亲原子所连的离去原子"],
    "aryl_addition": ["孤对进攻者", "带离去基团的芳环碳；程序核对相邻 π 键"],
    "aryl_restore": ["需要恢复芳香性的芳环中心碳", "该碳连接的离去原子；程序核对相邻碳负离子"],
    "acyl_addition": ["孤对进攻者", "被进攻的酰基碳；程序核对同一羰基的氧"],
    "acyl_collapse": ["四面体中间体的酰基碳", "连接在该碳上的离去原子；程序核对重建羰基的氧"],
}


BUILD_MOVEMENT = {
    "proton": lambda donor, h, base: (lp(base, h), bond((donor, h), donor)),
    "pi_proton": lambda first, other, acid, h: (bond((first, other), (first, h)), bond((acid, h), acid)),
    "addition": lambda nu, center, pi: (lp(nu, center), bond((center, pi), pi)),
    "collapse": lambda nu, center, leave: (lp(nu, center), bond((center, leave), leave)),
    "bind": lambda nu, acceptor: (lp(nu, acceptor),),
    "enolize": lambda base, h, alpha, carbon, oxygen: (
        lp(base, h), bond((alpha, h), (alpha, carbon)), bond((carbon, oxygen), oxygen)),
    "enol_electrophile": lambda oxygen, carbon, alpha, electrophile, leave: (
        lp(oxygen, carbon), bond((carbon, alpha), (alpha, electrophile)), bond((electrophile, leave), leave)),
}


class NovelCandidate(BaseModel):
    model_config = ConfigDict(extra="forbid")
    family: str
    products: Annotated[list[str], Field(max_length=8)]
    evidence_ids: Annotated[list[str], Field(max_length=4)]
    steps: Annotated[list[NovelStep], Field(max_length=18)]
    missing_information: Annotated[list[str], Field(max_length=4)]


@dataclass
class Prepared:
    rule: NovelRule
    stages: list[list[dict]]
    areas: dict[str, set[int]] = field(default_factory=dict)
    sites: list[tuple[int, ...]] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    operational_stages: set[int] = field(default_factory=set)
    withdrawn_atoms: dict[int, tuple[int, ...]] = field(default_factory=dict)


class CandidateIssue(ValueError):
    def __init__(self, check, message, trace, before=None, *, step=None, stage=None, code=None, references=()):
        super().__init__(message)
        self.check = check
        self.checks = dict(trace)
        self.checks[check] = "failed"
        self.before = before
        self.step = step
        self.stage = stage
        self.code = code or {"conditions": "missing_input", "product": "target_mismatch",
                             "family": "unreasonable_path"}.get(check, check)
        self.references = references
        self.partial_trace = []

    def diagnostic(self):
        return {"code": self.code, "check": self.check, "message": str(self), "stage": self.stage,
                "step": self.step, "last_valid_state": self.before, "atom_refs": self.references}


class Inventory:
    def __init__(self, count):
        self.stages = [[] for _ in range(count)]
        self.next_map = 1

    def add(self, structure, name, stage=1, hydrogens=()):
        mol = parse_smiles(structure)
        indices = sorted({match[0] for pattern in hydrogens for match in mol.GetSubstructMatches(query(pattern))})
        if indices:
            mol = Chem.AddHs(mol, onlyOnAtoms=indices)
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(self.next_map)
            self.next_map += 1
        self.stages[stage - 1].append({"from_problem": name, "mapped_smiles": Chem.MolToSmiles(mol)})
        return mol


def mapped_sites(mol, pattern):
    return [tuple(mol.GetAtomWithIdx(i).GetAtomMapNum() for i in match)
            for match in mol.GetSubstructMatches(query(pattern), uniquify=True)]


def numbers(mol, pattern):
    return {site[0] for site in mapped_sites(mol, pattern)}


def unique_input(structures, pattern):
    matches = [s for s in structures if contains([s], pattern)]
    if len(matches) != 1:
        raise SolveIssue("conditions_unrecognized", "reactants", "请确认参与这一路径的底物或有机试剂。")
    return matches[0]


def phase(context, key):
    return next((i for i, stage in enumerate(context["stages"], 1)
                 if any(item["key"] == key for item in stage["components"])), None)


def ordered_phases(context, early, late):
    first, second = phase(context, early), phase(context, late)
    if first is None or second is None or first == second:
        raise SolveIssue("conditions_unrecognized", "condition-note", "请确认活化和后处理各自的试剂阶段。")
    if first > second:
        raise SolveIssue("stage_order_conflict", "condition-note", "识别出的活化和后处理顺序与该反应族冲突。")
    return first, second


def prepare(rule, problem, context):
    inventory = Inventory(max(1, len(context["stages"])))
    ready = Prepared(rule, inventory.stages)
    if rule.key == "mercury_alkene":
        ordered_phases(context, "mercuric_acetate", "borohydride")
    if rule.key == "dieckmann":
        base_stage, acid_stage = ordered_phases(context, "sodium_hydride", "acidic_workup")
    if rule.key in SUPPORT:
        if not problem.products:
            raise SolveIssue("conditions_unrecognized", "products", "请给出题中目标产物以独立核对新机理的终点。")
        if not contains(problem.products, rule.target):
            raise SolveIssue("target_mismatch", "products", "题给产物缺少该条件所支持的反应族特征结构。")
        verify_medium(rule, context)
    if rule.key == "alcohol_pbr3":
        if len(problem.reactants) != 1 or len(context["stages"]) != 1:
            raise SolveIssue("mechanism_unavailable", None, "当前校验覆盖单阶段的单一伯醇取代。")
        alcohol = inventory.add(problem.reactants[0], "题给伯醇", hydrogens=("[OH]",))
        reagent = inventory.add("BrP(Br)Br", "题给三溴化磷")
        ready.sites = mapped_sites(alcohol, PRIMARY_ALCOHOL)
        ready.areas = {"phosphorus": numbers(reagent, "[P]"), "bromine": numbers(reagent, "[Br]")}
        ready.notes = ["只允许同一阶段题给的 PBr3 供溴。C–O 为伯碳键，只有先活化醇氧的路径可以接受。",
                       "displace 可把给孤对的原子、被进攻中心和实际离去原子作为一组成对箭头。检查溴来源及 C–O 的目标终点。"]
    elif rule.key == "alpha_br":
        if len(problem.reactants) != 1:
            raise SolveIssue("mechanism_unavailable", "reactants", "当前需要单一可烯醇化的羰基底物。")
        main = inventory.add(problem.reactants[0], "羰基底物", hydrogens=(ENOLIZABLE_KETONE,))
        halogen = inventory.add("BrBr", "题给溴")
        acid_stage = phase(context, "acetic_acid")
        acid = inventory.add("CC(=O)O", "题给乙酸", acid_stage, ("[OH]",))
        conjugate = inventory.add("CC(=O)[O-]", "介质中乙酸的共轭碱等效体", acid_stage, ("[O-]",))
        ready.sites = mapped_sites(main, ENOLIZABLE_KETONE)
        ready.areas = {"halogen": numbers(halogen, "[Br]"), "acid": numbers(acid, "[OH]"),
                       "shuttle": numbers(conjugate, "[O-]")}
        ready.notes = ["acid 是初始带H的乙酸氧；shuttle 是另一分子初始没有H的乙酸根氧。不要把它们混淆。",
                       "羰基氧先接受酸的质子，生成的是中性烯醇。溴只能由 Br–Br 提供，与α碳成键应和释放溴离子、恢复羰基共轭。",
                       "用 enolize_at 画烯醇生成，用 enol_electrophile 表示中性烯醇捕获 X–X。检查原羰基氧最后无氢。"]
    elif rule.key == "dieckmann":
        if len(problem.reactants) != 1:
            raise SolveIssue("mechanism_unavailable", "reactants", "当前仅放行单一二酯的分子内闭环。")
        main = inventory.add(problem.reactants[0], "题给二酯", hydrogens=(ESTER_ALPHA,))
        base = inventory.add("[H-]", "NaH 的活性质子受体，省略 Na⁺", base_stage)
        acid = inventory.add("[OH3+]", "酸性后处理", acid_stage, ("[O+]",))
        mapping = atom_indices(main)
        unmapped = Chem.Mol(main)
        for atom in unmapped.GetAtoms():
            atom.SetAtomMapNum(0)
        ranks = Chem.CanonicalRankAtoms(unmapped, breakTies=False, includeAtomMaps=False)
        symmetry = set()
        for alpha, first, oxygen, ester_o, _ in mapped_sites(main, ESTER_ALPHA):
            for second, second_o, leaving, _ in mapped_sites(main, ACYL_SIDE):
                length = len(Chem.GetShortestPath(main, mapping[alpha], mapping[second]))
                site = (alpha, first, oxygen, second, second_o, leaving)
                signature = tuple(ranks[mapping[atom]] for atom in site)
                if first != second and length in {5, 6} and signature not in symmetry:
                    ready.sites.append(site)
                    symmetry.add(signature)
        ready.areas = {"base": numbers(base, "[H-]"), "acid": numbers(acid, "[O+]"), "workup": {acid_stage}}
        ready.notes = ["以单行 scoped_reaction_sites 指定闭环配对，不能混用不同配对。用题给氢化物接受供体α-H，直接使用碳负离子共振式。",
                       "用 acyl_addition 进攻另一端酯羰基；用 acyl_collapse 释放受体烷氧基。刚释放的烷氧基可去除供体α位剩余的H。",
                       "跟踪收到 α-H 的每个受体。酸水合氢离子的显式 H 用于第二阶段。"]
    elif rule.key == "snar":
        structures = [*problem.reactants, *problem.agents]
        aryl = inventory.add(unique_input(structures, "[c]F"), "题给芳基氟")
        donor = inventory.add(unique_input(structures, MALONATE), "题给丙二酸酯", hydrogens=(MALONATE,))
        base = inventory.add("[H-]", "NaH 的活性质子受体，省略 Na⁺", phase(context, "sodium_hydride"))
        indices = atom_indices(aryl)
        authorized_rings = []
        for center, fluorine in mapped_sites(aryl, "[c]F"):
            for nitro_site, *_ in mapped_sites(aryl, "[c][N+](=O)[O-]"):
                distance = len(Chem.GetShortestPath(aryl, indices[center], indices[nitro_site])) - 1
                for ring in aryl.GetRingInfo().AtomRings():
                    if distance in {1, 3} and len(ring) == 6 and {indices[center], indices[nitro_site]} <= set(ring):
                        authorized_rings.append((center, fluorine, {aryl.GetAtomWithIdx(i).GetAtomMapNum() for i in ring}))
        nitro_atoms = {num for entry in mapped_sites(aryl, "[c][N+](=O)[O-]") for num in entry[1:]}
        for center, fluorine, ring in authorized_rings:
            for carbon, c1, o1, _, _, c2, o2, _, _ in mapped_sites(donor, MALONATE):
                ready.sites.append((center, fluorine, carbon, c1, o1, c2, o2))
                ready.areas.setdefault("ring", set()).update(ring)
        ready.areas["base"] = numbers(base, "[H-]")
        ready.areas["aryl"] = ready.areas.get("ring", set()) | nitro_atoms
        ready.notes = ["丙二酸酯 α-H 可用 proton_between 移给氢化物并留 α 碳负离子。",
                       "优先用 aryl_addition 进攻连 F 的芳环碳，初次成键保留 C–F。",
                       "只有在 σ 络合物中才能用 aryl_restore 让 C–F 的电子随 F 离去；保留其它部分的结构。"]
    elif rule.key == "tert_butyl":
        substrate = unique_input(problem.reactants, CARBOXYLIC_ACID)
        alkene = unique_input([*problem.reactants, *problem.agents], ISOBUTENE)
        main = inventory.add(substrate, "题给羧酸", hydrogens=("[OH]",))
        acid_sites = mapped_sites(main, CARBOXYLIC_ACID)
        count = sum(len(parse_smiles(item).GetSubstructMatches(query("C(=O)OC(C)(C)C"))) for item in problem.products)
        before_count = len(parse_smiles(substrate).GetSubstructMatches(query("C(=O)OC(C)(C)C")))
        count -= before_count
        if not 1 <= count <= min(len(acid_sites), 3):
            raise SolveIssue("target_mismatch", "products", "题给产物与可保护的羧基数目不符。")
        acid = inventory.add("O=S(=O)(O)O", "题面硫酸催化剂", phase(context, "sulfuric_acid"), ("[OH]",))
        for equivalent in range(count):
            molecule = inventory.add(alkene, f"题给烯烃的第 {equivalent + 1} 个成键当量")
            for terminal, center, *_ in mapped_sites(molecule, ISOBUTENE):
                ready.sites.extend((ox, terminal, center) for _, _, ox in acid_sites)
        ready.areas = {"acid": numbers(acid, "[OH]"), "alkene_count": {count}}
        ready.notes = ["烯烃参与当量由题给产物的新增叔丁酯数核对；不代表实验化学计量。",
                       "pi_take_h 将硫酸的H加到烯烃末端碳，正电留在较取代的碳。羧酸羟基氧用 bind 捕获该碳。",
                       "催化剂脱去新酯氧的 H，因此酸中的活性质子编号可能改变。每个羧基最多形成一个叔丁酯。"]
    else:
        advisory_inventory(inventory, problem, context)
        ready.operational_stages = {index for index, stage in enumerate(context["stages"], 1)
                                    if stage.get("input_placeholder") or any(
            operation.lower().startswith(("heat", "reflux")) or operation == "Δ" for operation in stage["operations"])}
    if rule.key in SUPPORT and not ready.sites:
        target_message = "当前验证规则无法定位适用位点。" if rule.key != "snar" else "芳氟缺少邻位或对位硝基活化，或没有可定位的丙二酸酯位点。"
        raise SolveIssue("family_not_applicable", "reactants", target_message)
    return ready


def verify_medium(rule, context):
    if rule.key == "alcohol_pbr3":
        first = phase(context, "phosphorus_tribromide")
        forbidden = {"water", "sodium_hydroxide", "potassium_hydroxide"}
    elif rule.key in {"dieckmann", "snar"}:
        first = phase(context, "sodium_hydride")
        forbidden = {"water", "ethanol", "methanol", "acidic_workup", "aqueous_hcl", "acetic_acid", "sulfuric_acid"}
    else:
        first = phase(context, "acetic_acid" if rule.key == "alpha_br" else "sulfuric_acid")
        forbidden = {"sodium_hydride", "sodium_hydroxide", "potassium_hydroxide", "sodium_metal"}
    if first and forbidden & {c["key"] for c in context["stages"][first - 1]["components"]}:
        raise SolveIssue("condition_conflict", "condition-note", "题面在同一阶段同时列出会淬灭活性物种的条件。")


def advisory_inventory(inventory, problem, context):
    seen = set()
    mapped_h = ("[O,N,S;!H0]", "[C;H1,H2,H3][$([C]=O),$([C]=[C]),Cl,Br,I]")
    for item in problem.reactants:
        canonical = canonical_side([item])
        if canonical not in seen:
            inventory.add(item, "题面反应物", hydrogens=mapped_h)
            seen.add(canonical)
    ir = ConditionIR.model_validate(context["condition_ir"])
    for stage in ir.stages:
        introduced = seen if stage.id == 1 else set()
        for component in ir.additions(stage.id):
            if "solvent" in component.roles and component.key not in {"water", "ethanol", "chloroform"}:
                continue
            canonical = canonical_side([component.smiles])
            if canonical not in introduced:
                inventory.add(component.smiles, component.raw, stage.id, mapped_h)
                introduced.add(canonical)


def edge(a, b):
    return frozenset((a, b))


class Graph:
    def __init__(self, molecule):
        self.molecule = molecule
        self.atoms = {a.GetAtomMapNum(): a for a in molecule.GetAtoms()}
        self.edges = {edge(b.GetBeginAtom().GetAtomMapNum(), b.GetEndAtom().GetAtomMapNum()): b.GetBondTypeAsDouble()
                      for b in molecule.GetBonds()}
        self.heavy = {bond for bond in self.edges if all(self.atoms[i].GetAtomicNum() != 1 for i in bond)}

    def order(self, a, b):
        return self.edges.get(edge(a, b), 0)

    def charge(self, atom):
        return self.atoms[atom].GetFormalCharge()

    def hydrogens(self, atom):
        return self.atoms[atom].GetTotalNumHs(includeNeighbors=True)

    def hydrogen_bonds(self):
        return {h: bond - {h} for bond in self.edges.keys() - self.heavy for h in bond if self.atoms[h].GetAtomicNum() == 1}


def inventory_graph(smiles):
    graph = Graph(parse_smiles(smiles))
    return {"atoms": [{"map": number, "element": atom.GetSymbol(), "charge": atom.GetFormalCharge(),
                       "h_without_map": atom.GetTotalNumHs(), "numbered_h": [n.GetAtomMapNum() for n in atom.GetNeighbors()
                                                                         if n.GetAtomicNum() == 1]}
                      for number, atom in sorted(graph.atoms.items())],
            "bonds": [[*sorted(pair), order] for pair, order in sorted(graph.edges.items(), key=lambda item: sorted(item[0]))]}


def replay_code(message):
    text = message.lower()
    for code, cues in (
        ("repeated_state", ("already visited",)), ("phase_error", ("absent in this stage", "stage or its")),
        ("invalid_source", ("no available lone pair", "arrow source", "too few electron", "没有显式编号")),
        ("invalid_target", ("must end on", "shared atom", "containing its donor", "bond edit")),
        ("valence_error", ("valence", "kekuliz")), ("stereo_constraint", ("stereo",)),
        ("executor_unsupported", ("unsupported", "two-electron", "闭壳层")),
    ):
        if any(cue in text for cue in cues):
            return code
    return "replay_failure"


class ReactionState:
    """Branchable experimental view of the exact native executor state."""

    version = "orgsyn-reaction-state-v1"

    def __init__(self, ready):
        self.ready = ready
        self.executor = MechanismExecutor(deduplicate=True)

    def fork(self):
        other = copy(self)
        other.executor = copy(self.executor)
        other.executor.trace = list(self.executor.trace)
        other.executor.visited = set(self.executor.visited)
        return other

    def enter(self, stage):
        allowed = {index for index, items in enumerate(self.ready.stages, 1) if items} | self.ready.operational_stages
        future = [index for index in sorted(allowed) if index > self.executor.stage]
        if not future or stage != future[0]:
            raise CandidateIssue("conditions", "只能进入题面允许的下一阶段。", {}, self.smiles,
                                 stage=stage, code="phase_error")
        self.executor.enter(stage, ".".join(item["mapped_smiles"] for item in self.ready.stages[stage - 1]),
                            self.ready.withdrawn_atoms.get(stage, ()))

    @property
    def smiles(self):
        return Chem.MolToSmiles(self.executor.state) if self.executor.state is not None else None

    def snapshot(self):
        stage = self.executor.stage
        return {"version": self.version, "stage": stage, "mapped_state": self.smiles, **inventory_graph(self.smiles),
                "introduced": self.ready.stages[stage - 1],
                "withdrawn_atom_maps": self.ready.withdrawn_atoms.get(stage, ()),
                "future_stages": [index for index in range(stage + 1, len(self.ready.stages) + 1)]}

    def action_space(self):
        return ActionSpace(self.executor.state, self.executor.stage, self.executor.inventory)


def execute_step(executor, proposal, ready, *, require_bound_state=False):
    before = Chem.MolToSmiles(executor.state)
    number = len(executor.trace) + 1
    graph = Graph(executor.state)
    try:
        if proposal.bound:
            space = ActionSpace(executor.state, executor.stage, executor.inventory)
            arrows = [item.model_dump() for item in space.compile(proposal.bound, require_state=require_bound_state)]
        else:
            arrows = proposal.expand(graph)
        bond_endpoints = (frozenset(part["atoms"]) for arrow in arrows for part in (arrow["source"], arrow["target"])
                          if part["kind"] == "bond")
        kekule = any(graph.edges.get(pair) == 1.5 and pair <= ready.areas.get("aryl", set()) for pair in bond_endpoints)
        step = StepIR(step_id=number, stage_id=proposal.stage, electron_flow=arrows, kekulize=kekule)
        return step, Change(graph, Graph(executor.apply(step)))
    except ValueError as error:
        message = error.cause if isinstance(error, ReplayIssue) else str(error)
        code = error.code if isinstance(error, ActionIssue) else replay_code(message)
        check = ("conservation" if "mapped atoms, hydrogen" in message else "stereo" if code == "stereo_constraint"
                 else "valence" if code == "valence_error" else "replay")
        refs = proposal.move.atoms if proposal.move else sorted({number for arrow in proposal.arrows
                            for anchor in (arrow.source, arrow.target) for number in anchor.atoms})
        raise CandidateIssue(check, f"第 {number} 步无法回放。{message}", {}, before, step=number,
                             stage=proposal.stage, code=code, references=refs) from error


def mapped_hydrogen(graph, donor):
    atom = graph.atoms.get(donor)
    if atom is None:
        raise ValueError(f"原子 {donor} 未在当前阶段加入。")
    hydrogens = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 1]
    if not hydrogens:
        raise ValueError(f"供体 {donor} 当前没有显式编号的 H。")
    if len({h.GetIsotope() for h in hydrogens}) > 1:
        raise ValueError("供体连接了不同氢同位素，必须给出所转移氢的明确编号。")
    return min(h.GetAtomMapNum() for h in hydrogens)


def aromatic_pi_partner(graph, center):
    atom = graph.atoms.get(center)
    if atom is None or not atom.GetIsAromatic():
        raise ValueError("芳香加成工具须指定当前阶段的芳环碳。")
    form = Chem.Mol(graph.molecule)
    Chem.Kekulize(form, clearAromaticFlags=True)
    index = atom.GetIdx()
    partners = [n.GetAtomMapNum() for n in form.GetAtomWithIdx(index).GetNeighbors()
                if graph.order(center, n.GetAtomMapNum()) == 1.5
                and form.GetBondBetweenAtoms(index, n.GetIdx()).GetBondType() == Chem.BondType.DOUBLE]
    if len(partners) != 1:
        raise ValueError("无法定位反应碳相邻的芳香 π 键。")
    return partners[0]


def acyl_oxygen(graph, center, order, exclude=None):
    options = [n for n, atom in graph.atoms.items() if n != exclude and atom.GetAtomicNum() == 8 and
               graph.order(center, n) == order and (order == 2 or graph.charge(n) == -1)]
    if len(options) != 1:
        raise ValueError("无法定位唯一的羰基氧或四面体中间体的氧负离子。")
    return options[0]


class Change:
    def __init__(self, previous, current):
        self.before, self.after = previous, current
        self.new = current.heavy - previous.heavy
        self.lost = previous.heavy - current.heavy
        self.order_edits = {bond for bond in current.heavy & previous.heavy if previous.edges[bond] != current.edges[bond]}
        old_h, new_h = previous.hydrogen_bonds(), current.hydrogen_bonds()
        self.transfers = [(h, next(iter(donor)), next(iter(new_h[h]))) for h, donor in old_h.items()
                          if h in new_h and donor != new_h[h]]
        self.h_edits = {h for h in old_h.keys() | new_h.keys() if old_h.get(h) != new_h.get(h)}

    def proton(self, donors, acceptors):
        if len(self.transfers) != 1:
            return False
        h, donor, acceptor = self.transfers[0]
        return self.h_edits <= {h, acceptor} and donor in donors and acceptor in acceptors

    def only(self, added=(), lost=(), conjugated=(), *, proton=False):
        return (self.new == set(added) and self.lost == set(lost) and self.order_edits <= set(conjugated)
                and (proton or not self.h_edits))


def alpha_br_events(changes, site, areas):
    alpha, carbon, oxygen, _ = site
    conjugated = {edge(alpha, carbon), edge(carbon, oxygen)}
    bromine = sorted(areas["halogen"])
    acid = areas["acid"] | areas["shuttle"]
    progress = "start"
    for _, move in changes:
        prior, result = move.before, move.after
        if (progress == "start" and move.only(proton=True) and move.proton(acid, {oxygen})
                and result.charge(oxygen) == 1):
            progress = "activated"
            yield "质子化羰基", "乙酸向羰基氧转移质子。"
        elif (progress == "activated" and move.only(conjugated=conjugated, proton=True)
              and move.proton({alpha}, acid) and result.order(alpha, carbon) == 2
              and result.order(carbon, oxygen) == 1 and result.hydrogens(oxygen) == 1):
            progress = "enol"
            yield "形成烯醇", "酸的共轭碱移走 α-H，羰基转为烯醇。"
        elif (progress == "enol" and result.order(carbon, oxygen) == 2 and result.order(alpha, carbon) == 1
              and any(move.only({edge(alpha, atom)}, {edge(*bromine)}, conjugated) for atom in bromine)):
            progress = "brominated"
            yield "烯醇 α 位溴化", "烯醇在 α 位成 C–Br 键，溴离去并重建羰基。"
        elif (progress == "brominated" and move.only(proton=True) and move.proton({oxygen}, acid | set(bromine))
              and result.charge(oxygen) == 0 and prior.hydrogens(oxygen) == 1):
            progress = "done"
            yield "去质子化", "去除羰基氧上的质子，得到中性 α-溴代酮。"
        else:
            raise ValueError("酸催化 α-溴化须经过烯醇、α 位溴捕获和羰基复原，且其它键应保留。")
    if progress != "done":
        raise ValueError("缺少已校验的烯醇溴化或去质子化。")


def dieckmann_events(changes, site, areas):
    alpha, ester, ester_o, carbon, carbon_o, leaving = site
    conjugated = {edge(alpha, ester), edge(ester, ester_o), edge(carbon, carbon_o), edge(alpha, carbon)}
    progress = "start"
    for stage, move in changes:
        result = move.after
        wet = stage in areas["workup"]
        if not wet and move.only(conjugated=conjugated) and progress in {"enolate", "product_enolate"} and move.order_edits:
            yield "烯醇盐的共振表示", "负电在相邻羰基和 α 碳间离域。"
        elif (not wet and progress == "start" and move.only(conjugated=conjugated, proton=True)
              and move.proton({alpha}, areas["base"])):
            progress = "enolate"
            yield "酯 α 位去质子化", "氢化物移去 α-H，形成可用于闭环的烯醇盐。"
        elif (not wet and progress == "enolate" and move.only({edge(alpha, carbon)}, conjugated=conjugated)
              and result.order(carbon, carbon_o) == 1 and result.charge(carbon_o) == -1):
            progress = "addition"
            yield "分子内亲核进攻", "同一二酯的烯醇盐进攻另一酯羰基，形成环状四面体中间体。"
        elif (not wet and progress == "addition" and move.only(lost={edge(carbon, leaving)}, conjugated=conjugated)
              and result.order(carbon, carbon_o) == 2 and result.charge(leaving) == -1):
            progress = "closed"
            yield "塌陷并释放烷氧基", "羰基重建，生成环状 β-酮酯。"
        elif (not wet and progress == "closed" and move.only(conjugated=conjugated, proton=True)
              and move.proton({alpha}, {leaving})):
            progress = "product_enolate"
            yield "β-酮酯去质子化", "离去的烷氧基移去两个羰基之间的 α-H。"
        elif (wet and progress == "product_enolate" and move.only(conjugated=conjugated, proton=True)
              and move.proton(areas["acid"], {alpha}) and result.order(carbon, carbon_o) == 2
              and result.order(ester, ester_o) == 2):
            progress = "done"
            yield "酸性后处理", "酸性水相使 β-酮酯烯醇盐质子化。"
        else:
            raise ValueError("该分子内 Claisen 路径须按干燥闭环、离去、β-酮酯烯醇盐和酸性后处理执行。")
    if progress != "done":
        raise ValueError("分子内 Claisen 缺少已验证的闭环或后处理。")


def snar_events(changes, site, areas):
    center, fluorine, carbon, c1, o1, c2, o2 = site
    enolate = {edge(carbon, c1), edge(carbon, c2), edge(c1, o1), edge(c2, o2)}
    progress = "start"
    for _, move in changes:
        prior, result = move.before, move.after
        aryl = {bond for bond in move.order_edits if bond <= areas["aryl"]}
        if progress == "start" and move.only(conjugated=enolate, proton=True) and move.proton({carbon}, areas["base"]):
            progress = "enolate"
            yield "形成丙二酸酯烯醇盐", "氢化物移去两个酯基之间的质子。"
        elif (progress in {"enolate", "adduct"} and move.order_edits and
              move.only(conjugated=enolate if progress == "enolate" else aryl)):
            yield "阴离子的共振表示", "负电在羰基或硝基活化体系中离域。"
        elif (progress == "enolate" and move.only({edge(center, carbon)}, conjugated=enolate | aryl)
              and prior.atoms[center].GetIsAromatic() and not result.atoms[center].GetIsAromatic()
              and result.order(center, fluorine) == 1 and any(result.charge(n) < 0 for n in areas["aryl"])):
            progress = "adduct"
            yield "亲核加成形成 σ 络合物", "丙二酸酯 α 碳进攻连氟的芳环碳，氟在这一阶段仍与芳环相连。"
        elif (progress == "adduct" and move.only(lost={edge(center, fluorine)}, conjugated=aryl)
              and result.atoms[center].GetIsAromatic() and result.charge(fluorine) == -1):
            progress = "done"
            yield "消除并恢复芳香性", "σ 络合物重新芳构化，同时释放氟离子。"
        else:
            raise ValueError("该活化芳氟路径须经过 α 碳的亲核加成、保留 C–F 的 σ 络合物及随后芳构化。")
    if progress != "done":
        raise ValueError("缺少已验证的加成–消除过程。")


def tert_butyl_events(changes, ready):
    acid = ready.areas["acid"]
    active, captured, done = set(), set(), set()
    for _, move in changes:
        result = move.after
        protonated = next((center for _, end, center in ready.sites if center not in active | done and
                           move.only(conjugated={edge(end, center)}, proton=True) and move.proton(acid, {end})
                           and result.charge(center) == 1 and result.order(end, center) == 1), None)
        attack = next(((ox, center) for ox, _, center in ready.sites if center in active and
                       move.only({edge(ox, center)}) and result.charge(ox) == 1 and result.charge(center) == 0), None)
        neutralized = next(((ox, center) for ox, center in sorted(captured) if move.only(proton=True) and
                            move.proton({ox}, acid) and result.charge(ox) == 0), None)
        if protonated is not None:
            active.add(protonated)
            yield "活化烯烃", "硫酸质子化烯烃，生成叔碳正离子的教材表示。"
        elif attack:
            ox, center = attack
            active.remove(center)
            captured.add(attack)
            yield "羧酸氧成键", "羧酸羟基氧捕获叔碳中心。"
        elif neutralized:
            captured.remove(neutralized)
            done.add(neutralized[1])
            yield "生成叔丁酯", "去质子化生成中性酯并再生酸。"
        else:
            raise ValueError("叔丁酯化只能在题给的羧酸羟基和活化烯烃之间成键，并应再生催化剂。")
    if active or captured or len(done) not in ready.areas["alkene_count"]:
        raise ValueError("未逐一核对新增叔丁酯和催化剂的再生。")


def pbr3_events(changes, site, areas):
    carbon, oxygen = site
    phosphorus, = areas["phosphorus"]
    bromine = None
    done = False
    for _, change in changes:
        result = change.after
        if bromine is None and result.charge(oxygen) == 1:
            bromine = next((atom for atom in sorted(areas["bromine"])
                           if change.only({edge(oxygen, phosphorus)}, {edge(phosphorus, atom)})
                           and result.charge(atom) == -1), None)
            if bromine is not None:
                yield "醇氧进攻磷", "醇氧通过孤对进攻磷，同时释放一个溴离子。"
                continue
        if bromine is not None and not done and result.charge(oxygen) == 0 and result.charge(bromine) == 0 and (
                change.only({edge(carbon, bromine)}, {edge(carbon, oxygen)})):
            done = True
            yield "溴离子在伯碳取代", "溴离子进攻原本连接醇氧的伯碳，原 C–O 键断裂。"
            continue
        raise ValueError("该路径要求先由醇氧活化 PBr₃，再由实际释放的溴离子取代同一个伯醇位点。")
    if not done:
        raise ValueError("活化之后尚未发生经校验的伯碳取代。")


def policy_labels(ready, changes):
    if ready.rule.key == "tert_butyl":
        return list(tert_butyl_events(changes, ready))
    gate = {"dieckmann": dieckmann_events, "alpha_br": alpha_br_events, "snar": snar_events,
            "alcohol_pbr3": pbr3_events}[ready.rule.key]
    for site in ready.sites:
        try:
            return list(gate(changes, site, ready.areas))
        except ValueError as error:
            last = error
    raise last


def execute_candidate(candidate, ready, problem, evidence, *, origin="expert_open"):
    checks = dict.fromkeys(("conditions", "replay", "conservation", "valence", "stereo", "product", "family"), "pending")
    executor = MechanismExecutor(deduplicate=True)

    def fail(key, message, before=None, *, step=None, stage=None, code=None):
        error = CandidateIssue(key, message, checks, before, step=step, stage=stage, code=code)
        error.partial_trace = executor.trace
        raise error

    if set(candidate.evidence_ids) - {hit["id"] for hit in evidence} or candidate.family != ready.rule.key:
        fail("family", "候选的反应族或证据 ID 越过本次路由范围。")
    if not candidate.steps or candidate.missing_information:
        fail("conditions", "专家指出缺项或未提交弯箭头候选。")
    stages = [step.stage for step in candidate.steps]
    used = set(stages)
    required_stages = {index for index, species in enumerate(ready.stages, 1) if species}
    if stages != sorted(stages) or not required_stages <= used <= required_stages | ready.operational_stages:
        fail("conditions", "候选缺少或颠倒了提供活性物种的试剂阶段。", code="phase_error")
    checks["conditions"] = "staged"
    if not problem.products or not candidate.products:
        fail("product", "缺少可独立核对的题给产物或专家结论。")
    try:
        target = canonical_side(problem.products)
        if canonical_side(candidate.products) != target:
            fail("product", "专家提交的结论与题给产物不一致。")
    except CandidateIssue:
        raise
    except ValueError:
        fail("product", "候选产物包含无法读取的结构。")
    changes, compiled = [], {}
    for proposal in candidate.steps:
        if proposal.stage != executor.stage:
            active_species = ".".join(item["mapped_smiles"] for item in ready.stages[proposal.stage - 1])
            removed = ready.withdrawn_atoms.get(proposal.stage, ())
            try:
                executor.enter(proposal.stage, active_species, removed)
            except ValueError as error:
                fail("conditions", str(error), code="phase_error", stage=proposal.stage)
            compiled[proposal.stage] = {"added_species": active_species, "removed_maps": removed, "steps": []}
        try:
            step, change = execute_step(executor, proposal, ready)
        except CandidateIssue as error:
            error.checks = {**checks, **error.checks}
            error.partial_trace = executor.trace
            raise
        compiled[proposal.stage]["steps"].append(step)
        changes.append((proposal.stage, change))
    checks.update(replay="passed", conservation="passed", valence="passed", stereo="passed")
    endpoint = canonical_side([Chem.MolToSmiles(executor.state)])
    if Counter(target.split(".")) - Counter(endpoint.split(".")):
        fail("product", "独立回放的终点不含题给产物，或题给立体构型不符。", Chem.MolToSmiles(executor.state))
    checks["product"] = "target_matched"
    if ready.rule.key not in SUPPORT:
        fail("family", ready.rule.limitation or "缺少适用于这一反应族的独立合理性校验。", code="executor_unsupported")
    try:
        labels = policy_labels(ready, changes)
    except ValueError as error:
        fail("family", str(error))
    annotated = iter(labels)
    stages = []
    for stage_id, stage in compiled.items():
        steps = []
        for step in stage["steps"]:
            title, explanation = next(annotated)
            steps.append(step.model_copy(update={"title": title, "explanation": explanation}))
        stages.append(StageIR(stage_id=stage_id, added_species=stage["added_species"],
                              removed_maps=stage["removed_maps"], steps=steps))
    identifier = "expert" if origin == "expert_open" else "rule"
    ir = MechanismIR(candidate_id=f"{identifier}-{ready.rule.key}", origin=origin, stages=stages,
                     evidence_ids=candidate.evidence_ids, assumptions=ready.notes,
                     missing_information=candidate.missing_information)
    checks["family"] = "passed"
    return {**execute_ir(ir), "checks": checks}
