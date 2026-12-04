"""Pinned Codex Organic Chem differential replay."""

import os
from copy import deepcopy

from rdkit import Chem

from .chemistry import canonical_side, parse_smiles
from .mechanism import transition_stage

VERSION = "1.2.0"
COMMIT = "2e525a70173c580be4213ba43ba70e92d110f051"


class OutsideScope(ValueError):
    pass


def semantic_engine():
    if os.getenv("ORGSYN_CODEX_CHEM", "1") == "0":
        raise ImportError("Codex Organic Chem is disabled.")
    from codex_organic_chem import __version__
    from codex_organic_chem.mechanism_semantics import validate_semantics

    if __version__ != VERSION:
        raise ImportError(f"Expected Codex Organic Chem {VERSION}, found {__version__}.")
    return validate_semantics


def available_version():
    try:
        semantic_engine()
    except (ImportError, OSError):
        return None
    return {"version": VERSION, "commit": COMMIT}


def molecular_state(mol):
    atoms = {}
    for atom in mol.GetAtoms():
        atoms[atom.GetAtomMapNum()] = {
            "symbol": atom.GetSymbol(), "isotope": atom.GetIsotope(), "charge": atom.GetFormalCharge(),
            "hydrogens": atom.GetTotalNumHs(), "radicals": atom.GetNumRadicalElectrons(),
        }
    bonds = {tuple(sorted((bond.GetBeginAtom().GetAtomMapNum(), bond.GetEndAtom().GetAtomMapNum()))):
             bond.GetBondTypeAsDouble() for bond in mol.GetBonds()}
    return atoms, bonds


def electron_moves(arrows):
    result = []
    for arrow in arrows:
        source, target = arrow["source"], arrow["target"]
        src, dst = source["atoms"], target["atoms"]
        item = {"kind": "electron_pair", "electron_count": arrow["electrons"]}
        if source["kind"] == "lone_pair":
            item["from_lone_pair_atom_map"] = src[0]
        else:
            item["from_bond"] = src
        if target["kind"] == "bond":
            item["to_bond"] = dst
        elif source["kind"] == "lone_pair":
            item["to_bond"] = [src[0], dst[0]]
        elif dst[0] in src:
            item["to_atom_map"] = dst[0]
        else:
            raise OutsideScope("键到原子的箭头未明确指定成键端点。")
        result.append(item)
    return result


def graph_edits(before, after):
    left_atoms, left_bonds = molecular_state(before)
    right_atoms, right_bonds = molecular_state(after)
    edits = []
    for pair in sorted(left_bonds.keys() | right_bonds.keys()):
        old, new = left_bonds.get(pair, 0), right_bonds.get(pair, 0)
        if old == new:
            continue
        if 1.5 in (old, new):
            raise OutsideScope("当前适配器尚未对齐变化的芳香键与上游局域化规则。")
        edits.append({"type": "form_bond" if not old else "break_bond" if not new else "change_bond",
                      "atom_maps": list(pair), "from": old, "to": new})
    for mapping in sorted(left_atoms.keys() & right_atoms.keys()):
        for key, kind in (("charge", "formal_charge"), ("radicals", "radical")):
            old, new = left_atoms[mapping][key], right_atoms[mapping][key]
            if old != new:
                edits.append({"type": kind, "atom_map": mapping, "from": old, "to": new})
    if not edits:
        raise OutsideScope("该步骤没有 MechanismSpec 2.1 可表达的键级或电荷改变。")
    return edits


def make_panel(step, ir_step, stage):
    if ir_step.get("coordination"):
        raise OutsideScope("双工具对有机金属配位步骤的表示尚未对齐。")
    before, after = parse_smiles(step["before"]), parse_smiles(step["after"])
    starts, ends = step["before"].split("."), step["after"].split(".")
    return {
        "title": step.get("title") or f"第 {step['step']} 步",
        "step_id": step["step"], "stage_id": step["stage"],
        "added_species": stage["added_species"], "explanation": step["explanation"],
        "molecules": [{"smiles": smiles, "side": side} for side, fragments in
                      (("reactant", starts), ("product", ends)) for smiles in fragments],
        "starting_state": {"molecule_indices": list(range(1, len(starts) + 1)), "reaction_smiles": step["before"]},
        "expected_state": {"molecule_indices": list(range(len(starts) + 1, len(starts) + len(ends) + 1)),
                           "reaction_smiles": step["after"]},
        "reaction_arrow_after": len(starts), "arrows": electron_moves(step["arrows"]),
        "graph_edits": graph_edits(before, after),
    }


def make_spec(ir, panels):
    return {"spec_version": "2.1", "title": "反应机理", "panels": panels,
            "evidence_ids": ir.get("evidence_ids", []), "assumptions": ir.get("assumptions", [])}


def predicted_state(before, changes):
    atoms, bonds = molecular_state(parse_smiles(before))
    for change in changes.get("bonds", []):
        pair = tuple(change["atom_maps"])
        if change["to"]:
            bonds[pair] = change["to"]
        else:
            bonds.pop(pair, None)
    for key in ("charge", "radicals"):
        for change in changes.get(key, []):
            atoms[change["atom_map"]][key] = change["to"]
    return {"atoms": atoms, "bonds": [{"atom_maps": pair, "order": order} for pair, order in sorted(bonds.items())]}


def differential_replay(event):
    try:
        validate = semantic_engine()
    except (ImportError, OSError) as error:
        return {"status": "tool_unavailable", "reason": str(error), "steps": []}, []

    ir = event["mechanism_ir"]
    native = {step["step"]: step for step in event["steps"]}
    rows, specs = [], []
    previous = None
    for stage in ir["stages"]:
        batch = []
        stage_steps = stage["steps"]
        first = native[stage_steps[0]["step_id"]]
        species = stage["added_species"]
        expected_start = Chem.MolToSmiles(transition_stage(previous, species, stage.get("removed_maps", ())))
        if expected_start != first["before"]:
            rows.append({"stage": stage["stage_id"], "step": first["step"], "status": "conflict",
                         "reason": "阶段起点与上一阶段终点加上题给试剂不一致。",
                         "native_before": first["before"], "expected_start": expected_start})
        for ir_step in stage_steps:
            step = native[ir_step["step_id"]]
            previous = parse_smiles(step["after"])
            row = {"stage": step["stage"], "step": step["step"], "native_before": step["before"],
                   "native_after": step["after"]}
            rows.append(row)
            try:
                batch.append((row, make_panel(step, ir_step, stage)))
            except OutsideScope as error:
                row.update(status="unsupported", reason=str(error))
                _run_batch(validate, ir, batch, specs)
                batch = []
        _run_batch(validate, ir, batch, specs)

    statuses = {row["status"] for row in rows}
    status = next((value for value in ("conflict", "tool_error", "unsupported") if value in statuses), "valid")
    issue = next((row for row in rows if row["status"] != "valid"), None)
    first_issue = ({key: issue[key] for key in ("stage", "step", "reason", "status")} if issue else None)
    return {"status": status, "version": VERSION, "commit": COMMIT, "verification_scope": "electron_flow_graph",
            "steps": rows, "first_issue": first_issue}, specs


def _run_batch(validate, ir, batch, specs):
    if not batch:
        return
    spec = make_spec(ir, [panel for _, panel in batch])
    specs.append(spec)
    try:
        result = validate(deepcopy(spec))
        for (row, _), check in zip(batch, result["steps"], strict=True):
            row["upstream"] = check
            if "arrow_predicted_changes" in check:
                row["upstream_after"] = predicted_state(row["native_before"], check["arrow_predicted_changes"])
            status = {"valid": "valid", "unsupported": "unsupported"}.get(check["status"], "conflict")
            row["status"] = status
            if status != "valid":
                row["reason"] = "; ".join(check["errors"] + check["unsupported"]) or check["status"]
    except Exception as error:
        for row, _ in batch:
            row.update(status="tool_error", reason=f"Codex Organic Chem: {type(error).__name__}")
