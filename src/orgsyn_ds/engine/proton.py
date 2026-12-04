"""Shared evidence-graded proton-transfer audit."""

from rdkit import Chem

from .chemistry import parse_smiles
from .mechanism import atom_indices, available_lone_pairs, replay_step
def mapped_signature(smiles):
    return Chem.MolToSmiles(parse_smiles(smiles), isomericSmiles=True)


def transfer_pairs(arrows, graph):
    """Recognize donation from a lone pair to an explicit H, with or without its release arrow."""
    for arrow in arrows:
        begin, end = arrow["source"], arrow["target"]
        if begin["kind"] != "lone_pair" or len(begin["atoms"]) != 1:
            continue
        acceptor, = begin["atoms"]
        destinations = set(end["atoms"]) - {acceptor}
        if len(destinations) != 1:
            continue
        hydrogen, = destinations
        # An ordinary lone-pair attack and pi-bond shift can have the same arrow shape.
        if hydrogen in graph and graph[hydrogen].GetAtomicNum() != 1:
            continue
        releases = []
        for other in arrows:
            source, target = other["source"], other["target"]
            if source["kind"] == "bond" and hydrogen in source["atoms"] and len(source["atoms"]) == 2:
                donor, = set(source["atoms"]) - {hydrogen}
                direct = target["kind"] == "atom" and target["atoms"] == [donor]
                coupled = (target["kind"] == "bond" and len(set(target["atoms"])) == 2
                           and donor in target["atoms"] and hydrogen not in target["atoms"])
                if direct or coupled:
                    releases.append((donor, other, "direct" if direct else "coupled_bond_change"))
        if releases or (hydrogen in graph and graph[hydrogen].GetAtomicNum() == 1):
            yield acceptor, hydrogen, arrow, releases


def active_graph(molecule):
    return {key: molecule.GetAtomWithIdx(index) for key, index in atom_indices(molecule).items()}


def plausible_site(graph, donor, acceptor, conditions):
    """Narrow review flags. A present lone pair establishes executability only."""
    donor_atom, base = graph[donor], graph[acceptor]
    if base.GetAtomicNum() == 8 and base.GetFormalCharge() == 0:
        for center in base.GetNeighbors():
            if center.GetAtomicNum() not in {15, 16}:
                continue
            alternatives = [atom.GetAtomMapNum() for atom in center.GetNeighbors()
                            if atom.GetAtomicNum() == 8 and atom.GetFormalCharge() < 0 and available_lone_pairs(atom)]
            if alternatives:
                return {"reason": "competing_anionic_oxygen_on_same_oxoanion",
                        "available_alternative_sites": sorted(alternatives)}
    aqueous = any(term in conditions.lower() for term in ("aqueous", "water", "水相", "水溶液"))
    donor_is_water = (donor_atom.GetAtomicNum() == 8 and donor_atom.GetFormalCharge() == 0
                      and all(neighbor.GetAtomicNum() == 1 for neighbor in donor_atom.GetNeighbors())
                      and donor_atom.GetTotalNumHs(includeNeighbors=True) == 2)
    if aqueous and donor_is_water and base.GetAtomicNum() in {17, 35, 53} and base.GetFormalCharge() == -1:
        return {"reason": "aqueous_water_to_weak_halide_base"}
    return None


def audit_step(molecule, arrows, conditions, expected_after=None):
    graph = active_graph(molecule)
    rows = []
    for acceptor, hydrogen, uptake, releases in transfer_pairs(arrows, graph):
        row = {"acceptor": acceptor, "hydrogen": hydrogen}
        rows.append(row)
        if acceptor not in graph:
            row.update(status="INVALID", reason="acceptor_absent_in_current_phase")
            continue
        if hydrogen not in graph or graph[hydrogen].GetAtomicNum() != 1:
            row.update(status="INVALID", reason="explicit_hydrogen_absent_or_not_hydrogen")
            continue
        if len(releases) != 1 or uptake["electrons"] != 2 or releases[0][1]["electrons"] != 2:
            row.update(status="INVALID", reason="requires_paired_two_electron_uptake_and_release")
            continue
        donor, _, mode = releases[0]
        row.update(donor=donor, electron_route=mode)
        if donor not in graph or molecule.GetBondBetweenAtoms(graph[donor].GetIdx(), graph[hydrogen].GetIdx()) is None:
            row.update(status="INVALID", reason="donor_h_bond_absent_in_current_phase")
            continue
        if not available_lone_pairs(graph[acceptor]):
            row.update(status="INVALID", reason="no_acceptor_lone_pair")
            continue
        if risk := plausible_site(graph, donor, acceptor, conditions):
            row.update(status="REVIEW_REQUIRED", **risk)
        else:
            row["status"] = "VALID"
    if not rows:
        return {"status": "NOT_APPLICABLE", "transfer_events": []}
    if not any(row["status"] == "INVALID" for row in rows):
        try:
            after = replay_step(molecule, arrows)
            if expected_after is not None and Chem.MolToSmiles(after) != mapped_signature(expected_after):
                raise ValueError("Independent replay disagrees with the supplied step-after state.")
            post = active_graph(after)
            for row in rows:
                h, donor, acceptor = (post[row[key]].GetIdx() for key in ("hydrogen", "donor", "acceptor"))
                if after.GetBondBetweenAtoms(h, donor) is not None or after.GetBondBetweenAtoms(h, acceptor) is None:
                    raise ValueError("The mapped hydrogen did not move from the declared donor to the acceptor.")
        except ValueError as error:
            return {"status": "INVALID", "reason": "native_replay_or_conservation_failure", "detail": str(error),
                    "transfer_events": rows}
    status = next(label for label in ("INVALID", "REVIEW_REQUIRED", "VALID") if any(row["status"] == label for row in rows))
    return {"status": status, "transfer_events": rows}
