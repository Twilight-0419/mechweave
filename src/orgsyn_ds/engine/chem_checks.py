"""Independent chemical evidence, termination and limited reverse consistency."""


from collections import Counter


from copy import deepcopy


from rdkit import Chem


from .chemistry import canonical_side, parse_smiles


from .novel_experts import NovelCandidate, execute_candidate


from .operations import Operation, graph_signature, mapped_atoms


from .proton import audit_step


def electronics(smiles):
    mol = parse_smiles(smiles)
    counts = Counter()
    pt = Chem.GetPeriodicTable()
    expected_elements = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53}
    concerns, exceptions = [], []
    for atom in mol.GetAtoms():
        atomic = atom.GetAtomicNum()
        if atomic not in expected_elements or atom.GetNumRadicalElectrons():
            return {"status": "UNSUPPORTED", "map": atom.GetAtomMapNum(), "cause": "element_or_open_shell"}
        outer = pt.GetNOuterElecs(atomic)
        charge = atom.GetFormalCharge()
        counts["valence_electrons"] += outer - charge + atom.GetTotalNumHs()
        octet = outer - charge + atom.GetTotalValence()
        if atomic in {5, 14, 15, 16} or (atomic == 6 and charge == 1 and octet == 6):
            exceptions.append(atom.GetAtomMapNum())
        elif atomic in {6, 7, 8, 9} and not 6 <= octet <= 8:
            concerns.append(atom.GetAtomMapNum())
    return {"status": "REVIEW_REQUIRED" if concerns else "VALID", **counts,
            "octet_exceptions": exceptions, "octet_review": concerns}


def assess_step(record, condition):
    pre, post = electronics(record["before"]), electronics(record["after"])
    transfer = audit_step(parse_smiles(record["before"]), record["arrows"], condition, record["after"])
    states = {pre["status"], post["status"], transfer["status"]}
    electron_total_match = pre.get("valence_electrons") == post.get("valence_electrons")
    if "UNSUPPORTED" in states:
        status = "UNSUPPORTED"
    elif "INVALID" in states or not electron_total_match:
        status = "INVALID"
    elif "REVIEW_REQUIRED" in states:
        status = "REVIEW_REQUIRED"
    else:
        status = "VALID"
    return {"status": status, "proton_transfer": transfer, "before_electrons": pre, "after_electrons": post,
            "electron_total_match": electron_total_match, "source_direction": record["source_checks"],
            "identity_hydrogen_charge_and_bond_replay": "passed"}


def alternate_proton_operations(operation, record, assessment):
    for event in assessment["proton_transfer"]["transfer_events"]:
        if event.get("reason") != "competing_anionic_oxygen_on_same_oxoanion" or event.get("electron_route") != "direct":
            continue
        old, h = event["acceptor"], event["hydrogen"]
        for new in event["available_alternative_sites"]:
            arrows = deepcopy(record["arrows"])
            selected = [a for a in arrows if a["source"] == {"kind": "lone_pair", "atoms": [old]}
                        and (a["target"] == {"kind": "atom", "atoms": [h]}
                             or a["target"]["kind"] == "bond" and set(a["target"]["atoms"]) == {old, h})]
            if len(selected) != 1:
                continue
            arrow, = selected
            arrow["source"]["atoms"] = [new]
            if arrow["target"]["kind"] == "bond":
                arrow["target"]["atoms"] = [new, h]
            yield Operation(kind="proton_transfer", stage=operation.stage,
                            pre_state_hash=operation.pre_state_hash, arrows=arrows)


def product_fragments(products, mol):
    actual = Chem.GetMolFrags(mol, asMols=True)
    expected = Counter(canonical_side(products).split(".")) if products else Counter()
    matches, available = [], Counter(expected)
    for fragment in actual:
        species = canonical_side([Chem.MolToSmiles(fragment, isomericSmiles=True)])
        if available[species]:
            matches.append(fragment)
            available[species] -= 1
    return matches, available


def target_progress(products, mol):
    matches, missing = product_fragments(products, mol)
    whole = len(matches) if not any(missing.values()) else 0
    active = {a.GetAtomMapNum() for fragment in matches for a in fragment.GetAtoms()}
    fraction = len(matches) / max(1, len(matches) + sum(missing.values()))
    return (bool(whole), sorted(active), fraction, sorted(missing.elements()))


def precursor_constraints(final_state, target_maps):
    """Coarse hypotheses grounded in mapped target sites, never presumed exact."""
    atoms = mapped_atoms(final_state)
    states = []
    for number in target_maps:
        atom = atoms[number]
        if atom.GetAtomicNum() in {7, 8, 16}:
            states.append({"type": "protonation_state", "center": number, "charge": atom.GetFormalCharge(),
                           "previous_charges": [atom.GetFormalCharge() - 1, atom.GetFormalCharge() + 1],
                           "bound_h": [n.GetAtomMapNum() for n in atom.GetNeighbors() if n.GetAtomicNum() == 1]})
        for bond in atom.GetBonds():
            partner = bond.GetOtherAtom(atom)
            edge = sorted([number, partner.GetAtomMapNum()])
            if edge[0] != number or partner.GetAtomMapNum() not in target_maps:
                continue
            polar = {atom.GetAtomicNum(), partner.GetAtomicNum()}
            order = bond.GetBondTypeAsDouble()
            if 6 in polar and polar.intersection({7, 8, 9, 16, 17, 35, 53}) and order == 1:
                states.append({"type": "polar_bond_formation", "edge": edge, "previous_orders": [0, 2]})
            elif order == 2:
                states.append({"type": "pi_or_carbonyl_change", "edge": edge, "previous_orders": [1, 3]})
    return states


def explicit_hydrogens(atom):
    return {n.GetAtomMapNum() for n in atom.GetNeighbors() if n.GetAtomicNum() == 1}


def compatible_hypotheses(hypotheses, pre_edges, pre_atoms, post_atoms):
    matched = []
    for hypothesis in hypotheses:
        if "edge" in hypothesis:
            fits = pre_edges.get(tuple(hypothesis["edge"]), 0) in hypothesis["previous_orders"]
        else:
            center = hypothesis["center"]
            fits = (pre_atoms[center].GetFormalCharge() in hypothesis["previous_charges"]
                    and explicit_hydrogens(pre_atoms[center]) != explicit_hydrogens(post_atoms[center]))
        if fits:
            matched.append(hypothesis)
    return matched


def reverse_check(record, products):
    before, after = parse_smiles(record["before"]), parse_smiles(record["after"])
    reached, active, fraction, remaining = target_progress(products, after)
    if not reached:
        return {"status": "target_not_reached", "fraction": fraction, "missing_products": remaining}
    pre_identity, pre_h, pre_charge, pre_edges = graph_signature(before)
    post_identity, post_h, post_charge, post_edges = graph_signature(after)
    restored, charges = dict(post_edges), {n: a.GetFormalCharge() for n, a in mapped_atoms(after).items()}
    for edit in record["bond_changes"]:
        key = tuple(edit["atoms"])
        if restored.get(key, 0) != edit["after"]:
            return {"status": "reverse_mismatch", "bond": edit["atoms"]}
        if edit["before"]:
            restored[key] = edit["before"]
        else:
            restored.pop(key, None)
    for edit in record["charge_changes"]:
        if charges.get(edit["atom"]) != edit["after"]:
            return {"status": "reverse_mismatch", "atom": edit["atom"]}
        charges[edit["atom"]] = edit["before"]
    if ((pre_identity, pre_h, pre_charge, pre_edges) != (post_identity, post_h, post_charge, restored)
            or charges != {n: a.GetFormalCharge() for n, a in mapped_atoms(before).items()}):
        return {"status": "reverse_mismatch", "cause": "restored_graph_differs"}
    active_set = set(active)
    touched = {n for b in record["bond_changes"] for n in b["atoms"]} | {a["atom"] for a in record["charge_changes"]}
    hypotheses = precursor_constraints(after, active_set)
    compatible = compatible_hypotheses(hypotheses, pre_edges, mapped_atoms(before), mapped_atoms(after))
    return {"status": "compatible_predecessor" if touched & active_set else "matched_terminal_followup",
            "mapped_target_atoms": active, "reverse_hypotheses": hypotheses, "matched_local_hypotheses": compatible,
            "inverse_delta_verified": True, "target_identity": "isomeric_fragments"}
