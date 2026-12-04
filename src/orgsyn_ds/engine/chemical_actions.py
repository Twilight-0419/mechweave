"""Bind proposed chemical actions to a single mapped, replayable state."""

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from .mechanism import BOND_TYPES, atom_indices, available_lone_pairs, mechanism_state_key
from .mechanism_ir import ModelArrow


class ActionIssue(ValueError):
    def __init__(self, code, message):
        super().__init__(message)
        self.code = code


BOUNDARY_CAPABILITIES = {
    "single_electron": "Closed-shell replay cannot execute single-electron arrows or radical states.",
    "excited_state": "This operation requires an excited-state model.",
    "unregistered_coordination": "This particular coordination operation has no native rule.",
    "unregistered_stereochemistry": "This stereochemical operation has no native transfer rule.",
}

ACTION_HINTS = ("Use existing A_#, LP_#, B_low_high IDs. A bound action group uses the key actions. "
                "lone_pair_attack takes a lone-pair source; bond_cleavage returns a bond pair to its endpoint; "
                "pi_bond_attack/bond_migration send a bond pair to a target_bond sharing one atom; "
                "proton_transfer takes donor_atom, hydrogen_atom, acceptor_atom. "
                "For non-proton actions give source and either target_atom or target_bond.")


def require_operation_capability(operation):
    if operation in BOUNDARY_CAPABILITIES:
        raise ActionIssue("executor_unsupported", BOUNDARY_CAPABILITIES[operation])


class ProtonTransfer(BaseModel):
    model_config = ConfigDict(extra="forbid")
    operation: Literal["proton_transfer"]
    donor_atom: str
    hydrogen_atom: str
    acceptor_atom: str


class ElectronMove(BaseModel):
    model_config = ConfigDict(extra="forbid")
    operation: Literal["lone_pair_attack", "bond_cleavage", "pi_bond_attack", "bond_migration"]
    source: str
    target_atom: str | None = None
    target_bond: tuple[str, str] | None = None
    electrons: Literal[2] = 2

    @model_validator(mode="after")
    def one_target(self):
        if (self.target_atom is None) == (self.target_bond is None):
            raise ValueError("give exactly one target atom or bond")
        return self


Action = Annotated[ProtonTransfer | ElectronMove, Field(discriminator="operation")]


class BoundActionGroup(BaseModel):
    model_config = ConfigDict(extra="forbid")
    state_id: str | None = None
    operation: Literal["concerted_group"] = "concerted_group"
    actions: Annotated[list[Action], Field(min_length=1, max_length=6)]


class ActionSpace:
    version = "orgsyn-actions-v1"

    def __init__(self, molecule, stage, inventory=()):
        mapping = atom_indices(molecule)
        self.state_id = mechanism_state_key(molecule, stage, inventory)
        self.stage = stage
        self.atoms = {f"A_{number}": (number, molecule.GetAtomWithIdx(index)) for number, index in mapping.items()}
        self.sources = {}
        for number, atom in self.atoms.values():
            if pairs := available_lone_pairs(atom):
                self.sources[f"LP_{number}"] = ("lone_pair", (number,), pairs)
        for bond in molecule.GetBonds():
            if bond.GetBondType() not in BOND_TYPES.values():
                continue
            pair = tuple(sorted((bond.GetBeginAtom().GetAtomMapNum(), bond.GetEndAtom().GetAtomMapNum())))
            self.sources[f"B_{pair[0]}_{pair[1]}"] = ("bond", pair, int(bond.GetBondTypeAsDouble()))

    def packet(self):
        return {"version": self.version, "state_id": self.state_id, "stage_id": self.stage,
                "electron_sources": [{"id": identifier, "kind": kind, "atom_maps": maps,
                                      "available_pairs" if kind == "lone_pair" else "bond_order": size}
                                     for identifier, (kind, maps, size) in sorted(self.sources.items())],
                "atom_targets": [{"id": identifier, "atom_map": number, "element": atom.GetSymbol(),
                                  "isotope": atom.GetIsotope(), "charge": atom.GetFormalCharge(),
                                  "unmapped_h": atom.GetTotalNumHs()}
                                 for identifier, (number, atom) in sorted(self.atoms.items())]}

    def atom_number(self, identifier, code="invalid_target"):
        if identifier not in self.atoms:
            raise ActionIssue(code, f"Atom reference {identifier!r} is absent from the current state.")
        return self.atoms[identifier][0]

    def compile(self, group: BoundActionGroup, *, require_state=True):
        if (require_state or group.state_id is not None) and group.state_id != self.state_id:
            raise ActionIssue("stale_state", "The action group is bound to a different or missing state ID.")
        arrows = []
        used = {}
        for action in group.actions:
            if isinstance(action, ProtonTransfer):
                donor = self.atom_number(action.donor_atom, "invalid_source")
                hydrogen = self.atom_number(action.hydrogen_atom, "invalid_source")
                acceptor = self.atom_number(action.acceptor_atom)
                if self.atoms[action.hydrogen_atom][1].GetAtomicNum() != 1 or len({donor, hydrogen, acceptor}) != 3:
                    raise ActionIssue("invalid_source", "Proton transfer requires distinct atoms and an explicitly mapped H.")
                hyd_bond = "B_{}_{}".format(*sorted((donor, hydrogen)))
                movements = (ElectronMove(operation="lone_pair_attack", source=f"LP_{acceptor}", target_atom=action.hydrogen_atom),
                             ElectronMove(operation="bond_cleavage", source=hyd_bond, target_atom=action.donor_atom))
            else:
                movements = (action,)
            for move in movements:
                used[move.source] = used.get(move.source, 0) + 1
                arrows.append(self.compile_move(move, used[move.source]))
        return arrows

    def compile_move(self, move, used):
        if move.source not in self.sources:
            raise ActionIssue("invalid_source", f"Electron source {move.source!r} is absent from this state.")
        kind, maps, capacity = self.sources[move.source]
        expected = "lone_pair" if move.operation == "lone_pair_attack" else "bond"
        if kind != expected or used > capacity or (move.operation == "pi_bond_attack" and capacity < 2):
            raise ActionIssue("invalid_source", f"Electron source {move.source!r} cannot supply this operation.")
        target_kind = "atom" if move.target_atom else "bond"
        targets = ((self.atom_number(move.target_atom),) if move.target_atom else
                   tuple(self.atom_number(atom) for atom in move.target_bond))
        if len(set(targets)) != len(targets):
            raise ActionIssue("invalid_target", "A target bond requires distinct atoms.")
        shared = len(set(maps) & set(targets))
        if move.operation == "bond_cleavage" and (target_kind != "atom" or shared != 1):
            raise ActionIssue("invalid_target", "Heterolysis must return the pair to an endpoint of the source bond.")
        if move.operation in {"pi_bond_attack", "bond_migration"} and (target_kind != "bond" or shared != 1):
            raise ActionIssue("invalid_target", "A bond-origin move must specify a destination bond sharing one atom.")
        if kind == "lone_pair" and shared != (target_kind == "bond"):
            raise ActionIssue("invalid_target", "A lone pair must form a bond containing its donor and another atom.")
        return ModelArrow.model_validate({"electrons": 2, "source": {"kind": kind, "atoms": maps},
                                         "target": {"kind": target_kind, "atoms": targets}})
