from collections import Counter
from hashlib import sha256
import json

from rdkit import Chem

from .chemistry import canonical_side, parse_smiles, state_signature
from .mechanism_ir import MechanismIR, StepIR, case_to_ir


BOND_TYPES = {
    1: Chem.BondType.SINGLE,
    2: Chem.BondType.DOUBLE,
    3: Chem.BondType.TRIPLE,
}


class EndpointMismatch(ValueError):
    def __init__(self, actual, expected):
        self.actual = actual
        super().__init__(f"Endpoint mismatch: calculated {actual!r}, expected {expected!r}.")


class ReplayIssue(ValueError):
    def __init__(self, stage, step, before, cause):
        self.stage = stage
        self.step = step
        self.before = before
        self.cause = str(cause)
        super().__init__(f"stage {stage}, step {step}: {cause}")


def atom_indices(mol: Chem.Mol) -> dict[int, int]:
    mapping = {atom.GetAtomMapNum(): atom.GetIdx() for atom in mol.GetAtoms()}
    if 0 in mapping or len(mapping) != mol.GetNumAtoms():
        raise ValueError("All mechanism atoms must have unique positive map numbers.")
    if any(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms()):
        raise ValueError("The starter corpus supports closed-shell mechanisms.")
    return mapping


def add_stage(initial: Chem.Mol | None, species: str) -> Chem.Mol:
    added = parse_smiles(species)
    state = added if initial is None else Chem.CombineMols(initial, added)
    atom_indices(state)
    return state


def transition_stage(initial: Chem.Mol | None, species: str, removed_maps=()) -> Chem.Mol:
    if removed_maps:
        if initial is None or len(removed_maps) != len(set(removed_maps)):
            raise ValueError("Stage removal requires distinct mapped atoms from the preceding state.")
        removed = set(removed_maps)
        mapping = atom_indices(initial)
        if not removed <= mapping.keys():
            raise ValueError("Stage removal refers to a species not available in the preceding state.")
        for fragment in Chem.GetMolFrags(initial):
            maps = {initial.GetAtomWithIdx(index).GetAtomMapNum() for index in fragment}
            if maps & removed and not maps <= removed:
                raise ValueError("Stage removal may only withdraw complete molecular fragments.")
        modified = Chem.RWMol(initial)
        for index in sorted((mapping[atom] for atom in removed), reverse=True):
            modified.RemoveAtom(index)
        initial = modified.GetMol()
    result = add_stage(initial, species) if species else initial
    if result is None or not result.GetNumAtoms():
        raise ValueError("A reaction stage needs an available starting molecular state.")
    return result


def arrow_endpoint(endpoint: dict, allowed: set[str], mapping: dict[int, int]) -> tuple[str, tuple[int, ...]]:
    kind, atoms = endpoint["kind"], endpoint["atoms"]
    if kind not in allowed:
        raise ValueError(f"Unsupported arrow endpoint: {kind}")
    if len(atoms) != (2 if kind == "bond" else 1) or len(atoms) != len(set(atoms)):
        raise ValueError("Arrow endpoint has the wrong number of atoms.")
    if any(number not in mapping for number in atoms):
        raise ValueError(f"Arrow refers to atoms absent in this stage: {atoms}")
    return kind, tuple(atoms)


def available_lone_pairs(atom):
    outer = Chem.GetPeriodicTable().GetNOuterElecs(atom.GetAtomicNum())
    return max(0, (outer - atom.GetFormalCharge() - atom.GetTotalValence()) // 2)


def mechanism_state_key(molecule, stage, inventory=()):
    mapped_stereo_graph = Chem.MolToSmiles(molecule, isomericSmiles=True)
    payload = json.dumps([stage, mapped_stereo_graph, sorted(inventory)], separators=(",", ":"))
    return sha256(payload.encode()).hexdigest()


def protect_specified_stereo(state: Chem.Mol, mapping: dict[int, int], bond_changes: Counter, allowed_bond=None, allowed_atom=None) -> None:
    edited_bonds = {frozenset(mapping[atom] for atom in pair) for pair, delta in bond_changes.items() if delta}
    changed = set().union(*edited_bonds)
    if any(
        index != allowed_atom and state.GetAtomWithIdx(index).GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
        for index in changed
    ):
        raise ValueError("Changing a specified stereocenter requires a dedicated stereo rule.")
    for bond in state.GetBonds():
        if bond.GetStereo() in {Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY}:
            continue
        if frozenset((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())) == allowed_bond:
            continue
        begin, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        # Editing a different bond of an attached substituent does not erase the alkene geometry.
        if {begin, end} & changed:
            raise ValueError("Changing specified alkene stereochemistry requires a dedicated stereo rule.")


def apply_diels_stereo(previous, product, mapping, rule):
    first, second = rule["dienophile"]
    a, b = mapping[first], mapping[second]
    alkene = previous.GetBondBetweenAtoms(a, b)
    if alkene is None or alkene.GetBondType() != Chem.BondType.DOUBLE:
        raise ValueError("Diels–Alder stereo rule requires the original dienophile double bond.")
    stereo = alkene.GetStereo()
    if stereo not in {Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS}:
        raise ValueError("Specify the dienophile's E/Z geometry for this stereochemical answer.")
    cis = stereo in {Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS}
    branched = rule["ring_neighbors"]
    for position, atom_map in enumerate((first, second)):
        atom = product.GetAtomWithIdx(mapping[atom_map])
        neighbors = [neighbor.GetAtomMapNum() for neighbor in atom.GetNeighbors()]
        prev, following = branched[position]
        outside = set(neighbors) - {prev, following}
        if len(neighbors) != 3 or len(outside) != 1 or atom.GetTotalNumHs() != 1:
            raise ValueError("Diels–Alder stereo transfer supports dienophile centers with one external side group and one H.")
        order = [neighbors.index(prev), neighbors.index(following), neighbors.index(outside.pop())]
        odd = sum(left > right for i, left in enumerate(order) for right in order[i + 1:]) % 2
        clockwise = bool(odd) ^ (position == 1 and not cis)
        atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW if clockwise else Chem.ChiralType.CHI_TETRAHEDRAL_CCW)


def invert_sn2(previous, product, mapping, rule):
    center, leaving, entering = rule
    start = previous.GetAtomWithIdx(mapping[center])
    end = product.GetAtomWithIdx(mapping[center])
    prior = [nbr.GetAtomMapNum() for nbr in start.GetNeighbors()]
    actual = [nbr.GetAtomMapNum() for nbr in end.GetNeighbors()]
    predicted = [entering if number == leaving else number for number in prior]
    if (start.GetChiralTag() not in {Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW}
            or leaving not in prior or entering in prior or set(actual) != set(predicted)):
        raise ValueError("SN2 inversion requires replacing the specified leaving group at a tetrahedral center.")
    ordering = [actual.index(number) for number in predicted]
    odd = sum(left > right for i, left in enumerate(ordering) for right in ordering[i + 1:]) % 2
    end.SetChiralTag(start.GetChiralTag())
    if not odd:
        end.InvertChirality()


def set_alkene_geometry(before, after, mapping, rule, *, cis=False):
    left, right, left_group, right_group = (mapping[number] for number in rule)
    original = before.GetBondBetweenAtoms(left, right)
    alkene = after.GetBondBetweenAtoms(left, right)
    hydrogen_counts = tuple(after.GetAtomWithIdx(index).GetTotalNumHs(includeNeighbors=True) for index in (left, right))
    if (len({left, right, left_group, right_group}) != 4
            or original is None or original.GetBondType() != Chem.BondType.SINGLE
            or alkene is None or alkene.GetBondType() != Chem.BondType.DOUBLE
            or hydrogen_counts != ((0, 1) if cis else (1, 1))
            or after.GetBondBetweenAtoms(left, left_group) is None
            or after.GetBondBetweenAtoms(right, right_group) is None):
        raise ValueError("The new double bond does not satisfy the registered substitution pattern.")
    related = (left_group, right_group) if alkene.GetBeginAtomIdx() == left else (right_group, left_group)
    alkene.SetStereoAtoms(*related)
    alkene.SetStereo(Chem.BondStereo.STEREOCIS if cis else Chem.BondStereo.STEREOTRANS)
    Chem.SetDoubleBondNeighborDirections(after)


def validate_oxime_fragmentation(state, mapping, changes, rule):
    carbon, nitrogen, alkoxy_carbon, oxygen = rule
    bond = state.GetBondBetweenAtoms(mapping[carbon], mapping[nitrogen])
    kinds = tuple(state.GetAtomWithIdx(mapping[atom]).GetAtomicNum() for atom in rule)
    if kinds != (6, 7, 6, 8) or bond is None or bond.GetBondType() != Chem.BondType.DOUBLE:
        raise ValueError("Expected the mapped C=N bond of an O-activated α-alkoxy oxime.")
    controls = (alkoxy_carbon, oxygen) if bond.GetBeginAtomIdx() == mapping[carbon] else (oxygen, alkoxy_carbon)
    indices = tuple(mapping[atom] for atom in controls)
    ends = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    stereo = bond.GetStereo()
    cis = {Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS}
    trans = {Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS}
    if (stereo not in cis | trans or any(state.GetBondBetweenAtoms(end, group) is None
                                          for end, group in zip(ends, indices, strict=True))):
        raise ValueError("The oxime geometry is outside the verified α-alkoxy fragmentation pathway.")
    # RDKit may store the opposite carbon substituent as its reference, notably after atom mapping.
    replacements = sum(actual != wanted for actual, wanted in zip(bond.GetStereoAtoms(), indices, strict=True))
    if (stereo in cis) == bool(replacements % 2):
        raise ValueError("The oxime geometry is outside the verified α-alkoxy fragmentation pathway.")
    required = ((carbon, nitrogen, 1), (carbon, alkoxy_carbon, -1), (nitrogen, oxygen, -1))
    if any(changes[tuple(sorted((a, b)))] != delta for a, b, delta in required):
        raise ValueError("Oxime fragmentation must break C–C and N–O while forming C≡N.")
    return frozenset((mapping[carbon], mapping[nitrogen]))


def replay_step(state: Chem.Mol, arrows: list[dict], *, kekulize=False, diels_stereo=None, sn2_stereo=None,
                e_alkene=None, z_alkene=None, oxime_fragmentation=None) -> Chem.Mol:
    mapping = atom_indices(state)
    if kekulize:
        state = Chem.Mol(state)
        Chem.Kekulize(state, clearAromaticFlags=True)
    bonds = Counter()
    charges = Counter()
    used_sources = Counter()
    if not arrows:
        raise ValueError("Each elementary step must contain at least one arrow.")

    for arrow in arrows:
        if arrow["electrons"] != 2:
            raise ValueError("The starter corpus requires two-electron arrows.")
        source, start = arrow_endpoint(arrow["source"], {"lone_pair", "bond"}, mapping)
        target, end = arrow_endpoint(arrow["target"], {"atom", "bond"}, mapping)
        source_key = (source, tuple(sorted(start)))
        used_sources[source_key] += 1

        if source == "lone_pair":
            donor = state.GetAtomWithIdx(mapping[start[0]])
            if used_sources[source_key] > available_lone_pairs(donor):
                raise ValueError(f"Atom {start[0]} has no available lone pair.")
            destination = (start[0], end[0]) if target == "atom" else end
            if start[0] not in destination or len(set(destination)) != 2:
                raise ValueError("A lone-pair arrow must form or raise a bond containing its donor.")
            acceptor = next(atom for atom in destination if atom != start[0])
            bonds[tuple(sorted(destination))] += 1
            charges[start[0]] += 1
            charges[acceptor] -= 1
            continue

        origin = tuple(sorted(start))
        bond = state.GetBondBetweenAtoms(*(mapping[atom] for atom in origin))
        if bond is None or bond.GetBondType() not in BOND_TYPES.values():
            raise ValueError(f"Arrow source {origin} is not a supported bond.")
        if used_sources[source_key] > bond.GetBondTypeAsDouble():
            raise ValueError(f"Bond {origin} has too few electron pairs.")

        bonds[origin] -= 1
        if target == "atom":
            if end[0] not in start:
                raise ValueError("A bond-to-atom arrow must end on an atom of that bond.")
            charges[end[0]] -= 1
            charges[next(atom for atom in start if atom != end[0])] += 1
        else:
            if len(set(start) & set(end)) != 1:
                raise ValueError("A bond-to-bond arrow requires exactly one shared atom.")
            bonds[tuple(sorted(end))] += 1
            charges[next(iter(set(start) - set(end)))] += 1
            charges[next(iter(set(end) - set(start)))] -= 1

    allowed_bond = frozenset(mapping[atom] for atom in diels_stereo["dienophile"]) if diels_stereo else None
    if oxime_fragmentation:
        allowed_bond = validate_oxime_fragmentation(state, mapping, bonds, oxime_fragmentation)
    allowed_atom = mapping[sn2_stereo[0]] if sn2_stereo else None
    protect_specified_stereo(state, mapping, bonds, allowed_bond, allowed_atom)
    edited = Chem.RWMol(state)
    for (first, second), delta in bonds.items():
        indices = mapping[first], mapping[second]
        old_bond = state.GetBondBetweenAtoms(*indices)
        if old_bond and old_bond.GetBondType() not in BOND_TYPES.values():
            raise ValueError(f"Unsupported bond edit: {(first, second)}")
        order = (int(old_bond.GetBondTypeAsDouble()) if old_bond else 0) + delta
        if order == 0 and old_bond:
            edited.RemoveBond(*indices)
        elif order in BOND_TYPES:
            if old_bond:
                edited.GetBondBetweenAtoms(*indices).SetBondType(BOND_TYPES[order])
            else:
                edited.AddBond(*indices, BOND_TYPES[order])
        elif order != 0:
            raise ValueError(f"Unsupported bond order {order} for atoms {(first, second)}.")

    for number, delta in charges.items():
        atom = edited.GetAtomWithIdx(mapping[number])
        atom.SetFormalCharge(atom.GetFormalCharge() + delta)

    result = edited.GetMol()
    Chem.SanitizeMol(result)
    if diels_stereo:
        apply_diels_stereo(state, result, mapping, diels_stereo)
    if sn2_stereo:
        invert_sn2(state, result, mapping, sn2_stereo)
    if e_alkene:
        set_alkene_geometry(state, result, mapping, e_alkene)
    if z_alkene:
        set_alkene_geometry(state, result, mapping, z_alkene, cis=True)
    Chem.AssignStereochemistry(result, cleanIt=True, force=True)
    atom_indices(result)
    if sum(charges.values()) != 0 or state_signature(state) != state_signature(result):
        raise ValueError("The step changed the mapped atoms, hydrogen count, or total charge.")
    return result


class MechanismExecutor:
    def __init__(self, *, deduplicate=False):
        self.state = None
        self.stage = 0
        self.trace = []
        self.deduplicate = deduplicate
        self.visited = set()
        self.inventory = ()

    def enter(self, stage_id, species, removed_maps=()):
        if stage_id <= self.stage or (self.state is None and not species):
            raise ValueError("Stages must advance and the first stage must supply its starting species.")
        self.state = transition_stage(self.state, species, removed_maps)
        self.stage = stage_id
        additions = atom_indices(parse_smiles(species)) if species else {}
        self.inventory = tuple(f"{stage_id}:add:{number}" for number in sorted(additions)) + tuple(
            f"{stage_id}:remove:{number}" for number in sorted(removed_maps)) + self.inventory

    def apply(self, step: StepIR):
        before = Chem.MolToSmiles(self.state)
        arrows = [item.model_dump() for item in step.electron_flow]
        initial_key = mechanism_state_key(self.state, self.stage, self.inventory)
        try:
            if step.stage_id != self.stage or step.step_id != len(self.trace) + 1:
                raise ValueError("A step does not match the current stage or its sequence number.")
            if step.coordination:
                from .coordination import replay_dative

                result = replay_dative(self.state, step.coordination, arrows)
            else:
                result = replay_step(self.state, arrows, kekulize=step.kekulize, diels_stereo=step.diels_stereo,
                                     sn2_stereo=step.sn2_stereo, e_alkene=step.e_alkene, z_alkene=step.z_alkene,
                                     oxime_fragmentation=step.oxime_fragmentation)
            after = Chem.MolToSmiles(result)
            if self.deduplicate:
                final_key = mechanism_state_key(result, self.stage, self.inventory)
                if final_key == initial_key or final_key in self.visited:
                    raise ValueError("A step returned to a state already visited in this stage.")
        except ValueError as error:
            raise ReplayIssue(self.stage, step.step_id, before, error) from error
        self.state = result
        if self.deduplicate:
            self.visited.add(initial_key)
        self.trace.append({"stage": self.stage, "step": step.step_id, "before": before, "after": after,
                           "arrows": arrows, "explanation": step.explanation,
                           **({"title": step.title} if step.title else {})})
        return result


def execute_ir(ir: MechanismIR) -> dict:
    executor = MechanismExecutor(deduplicate=ir.origin == "expert_open")
    for stage in ir.stages:
        executor.enter(stage.stage_id, stage.added_species, stage.removed_maps)
        for step in stage.steps:
            executor.apply(step)
    return {"steps": executor.trace, "endpoint": canonical_side([Chem.MolToSmiles(executor.state)]),
            "mechanism_ir": ir.model_dump(mode="json", exclude_none=True)}


def replay_case(case: dict, *, origin="template") -> dict:
    result = execute_ir(case_to_ir(case, origin=origin))
    actual = result["endpoint"]
    expected = canonical_side(case["endpoint"])
    if actual != expected:
        raise EndpointMismatch(actual, expected)
    sides = Counter(actual.split("."))
    target_side = canonical_side(case["products"])
    if not target_side or Counter(target_side.split(".")) - sides:
        raise ValueError("The case target products must occur in the calculated endpoint.")
    return result
