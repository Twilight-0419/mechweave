"""State-bound elementary operation contracts for the research solver."""

from collections import Counter
from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator
from rdkit import Chem

from .chemical_actions import ActionSpace, BoundActionGroup
from .mechanism import atom_indices
from .mechanism_ir import ModelArrow, PositiveID
from .novel_experts import Movement, NovelStep, execute_step


OperationKind = Literal["concerted", "lone_pair", "pi_flow", "sigma_break", "sigma_form",
                        "nucleophilic_attack", "electrophilic_attack", "proton_transfer", "leaving_group",
                        "redistribution", "migration", "elimination", "addition"]


class OperationIssue(ValueError):
    def __init__(self, code, message, references=()):
        super().__init__(message)
        self.code, self.references = code, list(references)


class BondExpectation(BaseModel):
    model_config = ConfigDict(extra="forbid")
    atoms: tuple[PositiveID, PositiveID]
    order: Literal[0, 1, 1.5, 2, 3]


class ChargeExpectation(BaseModel):
    model_config = ConfigDict(extra="forbid")
    atom: PositiveID
    charge: Annotated[int, Field(strict=True, ge=-4, le=4)]


class Operation(BaseModel):
    model_config = ConfigDict(extra="forbid")
    kind: OperationKind
    stage: PositiveID
    pre_state_hash: Annotated[str, Field(pattern=r"^[a-f0-9]{64}$")] | None = None
    move: Movement | None = None
    arrows: Annotated[list[ModelArrow], Field(max_length=6)] = Field(default_factory=list)
    bound: BoundActionGroup | None = None
    expect_bonds: Annotated[list[BondExpectation], Field(max_length=8)] = Field(default_factory=list)
    expect_charges: Annotated[list[ChargeExpectation], Field(max_length=8)] = Field(default_factory=list)

    @model_validator(mode="after")
    def contract(self):
        self.as_novel_step()
        if any(len(set(bond.atoms)) != 2 for bond in self.expect_bonds):
            raise ValueError("A bond expectation requires distinct mapped endpoints.")
        if self.bound and self.bound.state_id and self.pre_state_hash and self.bound.state_id != self.pre_state_hash:
            raise ValueError("The nested action state hash conflicts with the operation.")
        return self

    def as_novel_step(self):
        return NovelStep(stage=self.stage, move=self.move, arrows=self.arrows, bound=self.bound)

    @classmethod
    def from_step(cls, step, snapshot):
        return cls(kind="concerted", stage=step.stage, pre_state_hash=snapshot["state_hash"],
                   move=step.move, arrows=step.arrows, bound=step.bound)


def mapped_atoms(mol):
    return {number: mol.GetAtomWithIdx(index) for number, index in atom_indices(mol).items()}


def graph_signature(mol):
    atoms = mapped_atoms(mol)
    identity = {num: (atom.GetAtomicNum(), atom.GetIsotope()) for num, atom in atoms.items()}
    hydrogens = sum(atom.GetTotalNumHs() + (atom.GetAtomicNum() == 1) for atom in atoms.values())
    charge = sum(atom.GetFormalCharge() for atom in atoms.values())
    bonds = {tuple(sorted((b.GetBeginAtom().GetAtomMapNum(), b.GetEndAtom().GetAtomMapNum()))): b.GetBondTypeAsDouble()
             for b in mol.GetBonds()}
    return identity, hydrogens, charge, bonds


def snapshot(state):
    executor = state.executor
    packet = ActionSpace(executor.state, executor.stage, executor.inventory).packet()
    _, h, q, bonds = graph_signature(executor.state)
    return {"state_hash": packet["state_id"], "stage": executor.stage,
            "mapped_smiles": Chem.MolToSmiles(executor.state, isomericSmiles=True),
            "atoms": packet["atom_targets"], "active_bonds": [[*key, value] for key, value in sorted(bonds.items())],
            "electron_sources": packet["electron_sources"], "available_species_events": list(executor.inventory),
            "hydrogens": h, "charge": q, "withdrawn_maps": state.ready.withdrawn_atoms.get(executor.stage, ())}


def graph_delta(previous, current):
    first, last = mapped_atoms(previous), mapped_atoms(current)
    old, h_before, q_before, a = graph_signature(previous)
    new, h_after, q_after, b = graph_signature(current)
    if old != new or h_before != h_after or q_before != q_after:
        raise ValueError("Step violates map/element/isotope, total hydrogen or charge conservation.")
    edges = [{"atoms": list(pair), "before": a.get(pair, 0), "after": b.get(pair, 0)}
             for pair in sorted(a.keys() | b.keys()) if a.get(pair, 0) != b.get(pair, 0)]
    charges = [{"atom": n, "before": first[n].GetFormalCharge(), "after": last[n].GetFormalCharge()}
               for n in sorted(first) if first[n].GetFormalCharge() != last[n].GetFormalCharge()]
    return edges, charges


def validate_kind(operation, mol, edges, arrows):
    changes = Counter("up" if row["after"] > row["before"] else "down" for row in edges)
    if operation.kind in {"sigma_form", "nucleophilic_attack", "electrophilic_attack", "addition"} and not changes["up"]:
        raise ValueError("The nominated operation must form or strengthen a bond.")
    if operation.kind in {"sigma_break", "leaving_group"} and not changes["down"]:
        raise ValueError("The nominated operation must break or weaken a bond.")
    if operation.kind in {"migration", "elimination"} and not (changes["up"] and changes["down"]):
        raise ValueError("This operation requires both bond formation and bond loss.")
    if operation.kind == "lone_pair" and not any(a["source"]["kind"] == "lone_pair" for a in arrows):
        raise ValueError("The operation has no lone-pair electron source.")
    if operation.kind == "pi_flow" and not any(a["source"]["kind"] == "bond" and
            graph_signature(mol)[3].get(tuple(sorted(a["source"]["atoms"])), 0) > 1 for a in arrows):
        raise ValueError("The operation has no pi-electron source.")
    if operation.kind == "proton_transfer":
        atoms = mapped_atoms(mol)
        lost = {n for row in edges if row["before"] > row["after"] for n in row["atoms"] if atoms[n].GetAtomicNum() == 1}
        formed = {n for row in edges if row["after"] > row["before"] for n in row["atoms"] if atoms[n].GetAtomicNum() == 1}
        if not lost & formed:
            raise OperationIssue("proton_transfer_no_mapped_h_movement",
                                 "The nominated proton operation did not move a mapped H between partners.", lost | formed)


def check_proton_macro(operation, mol):
    move = operation.move
    if not move or move.kind != "proton":
        return
    donor, h, acceptor = move.atoms
    atoms = mapped_atoms(mol)
    if h not in atoms or atoms[h].GetAtomicNum() != 1:
        raise OperationIssue("explicit_hydrogen_required", "proton order is [H donor, mapped H, H acceptor]. "
                             "Select the mapped H second or use proton_between with two heavy atoms.", move.atoms)
    if donor not in atoms or mol.GetBondBetweenAtoms(atoms[donor].GetIdx(), atoms[h].GetIdx()) is None:
        raise OperationIssue("donor_h_bond_absent", "The mapped hydrogen is not attached to this donor in the live state.",
                             [donor, h])
    if acceptor not in atoms:
        raise OperationIssue("inactive_proton_acceptor", "The proton acceptor is absent in the live state.", [acceptor])


def apply(state, operation):
    before = snapshot(state)
    if (before["state_hash"], before["stage"]) != (operation.pre_state_hash, operation.stage):
        raise OperationIssue("stale_state", "Operation refers to a stale state hash or another phase.")
    successor = state.fork()
    old_graph = state.executor.state
    check_proton_macro(operation, old_graph)
    compiled, _ = execute_step(successor.executor, operation.as_novel_step(), successor.ready)
    new_graph = successor.executor.state
    arrows = [item.model_dump() for item in compiled.electron_flow]
    edges, charges = graph_delta(old_graph, new_graph)
    validate_kind(operation, old_graph, edges, arrows)
    actual = mapped_atoms(new_graph)
    actual_bonds = graph_signature(new_graph)[3]
    if any(expect.atom not in actual or actual[expect.atom].GetFormalCharge() != expect.charge
           for expect in operation.expect_charges):
        raise ValueError("The predicted formal charges disagree with independent replay.")
    if any(not set(expect.atoms) <= actual.keys() or actual_bonds.get(tuple(sorted(expect.atoms)), 0) != expect.order
           for expect in operation.expect_bonds):
        raise ValueError("The predicted bond edits disagree with independent replay.")
    record = {**successor.executor.trace[-1], "kind": operation.kind, "pre_state_hash": before["state_hash"],
              "post_state_hash": snapshot(successor)["state_hash"], "bond_changes": edges, "charge_changes": charges,
              "participating_atoms": sorted({n for a in arrows for endpoint in ("source", "target") for n in a[endpoint]["atoms"]}),
              "participating_bonds": sorted({tuple(sorted(a[ep]["atoms"])) for a in arrows for ep in ("source", "target")
                                             if a[ep]["kind"] == "bond"}), "source_checks": "passed",
              "step_was_independently_replayed": True}
    return successor, record
