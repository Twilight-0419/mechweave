"""Build public drawings from one hand-authored candidate, entirely offline."""

import argparse
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

from rdkit import Chem

from orgsyn_ds.api import ToolRuntime
from orgsyn_ds.engine.chemistry import parse_smiles


QUESTION = {
    "reactants": ["OC[13CH2][C@H](F)/C=C/c1ccccc1"],
    "condition_note": "PBr3",
    "products": ["BrC[13CH2][C@H](F)/C=C/c1ccccc1"],
}


def call(runtime, tool, **payload):
    response = runtime.execute(tool, payload)
    if not response["ok"]:
        raise RuntimeError(f"{tool}: {response['error']}")
    return response["result"]


def move(source, a, target, b):
    return {"electrons": 2, "source": {"kind": source, "atoms": a}, "target": {"kind": target, "atoms": b}}


def action(number, caption, arrows):
    return {"stage": 1, "ir_step": {"stage_id": 1, "step_id": number, "title": caption, "electron_flow": arrows}}


def prepare(runtime):
    start = call(runtime, "initialize-state", reaction=QUESTION)
    mol = parse_smiles(start["mapped_smiles"])
    alcohol = Chem.MolFromSmarts("[OH][CH2]")
    oxygen, carbon = [mol.GetAtomWithIdx(i).GetAtomMapNum() for i in mol.GetSubstructMatch(alcohol)]
    phosphorus = next(a for a in mol.GetAtoms() if a.GetAtomicNum() == 15)
    p = phosphorus.GetAtomMapNum()
    bromine = min(a.GetAtomMapNum() for a in phosphorus.GetNeighbors() if a.GetAtomicNum() == 35)
    actions = [
        action(1, "Alcohol attacks phosphorus", [
            move("lone_pair", [oxygen], "bond", [oxygen, p]),
            move("bond", [p, bromine], "atom", [bromine]),
        ]),
        action(2, "Bromide displaces the activated oxygen group", [
            move("lone_pair", [bromine], "bond", [bromine, carbon]),
            move("bond", [carbon, oxygen], "atom", [oxygen]),
        ]),
    ]
    return start["session_id"], actions


def replay(runtime, initial, actions):
    result = call(runtime, "replay-mechanism", session_id=initial,
                  candidate={"id": "public-primary-alcohol-demo", "actions": actions})
    return result["state"]["session_id"], result


def build(directory):
    directory.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as work:
        runtime = ToolRuntime(work)
        initial, actions = prepare(runtime)
        trajectory, candidate = replay(runtime, initial, actions)
        if candidate["status"] != "VERIFIED":
            raise RuntimeError(f"Example failed the chemistry gate: {candidate.get('validation')}")
        samples = {
            "molecule.svg": call(runtime, "render-molecule", smiles=["[13CH3][C@@H](F)Cl"], show_atom_maps=True),
            "mechanism-step.svg": call(runtime, "render", session_id=trajectory, step=1, show_atom_maps=True),
            "mechanism.svg": call(runtime, "render", session_id=trajectory),
            "mechanism.cdxml": call(runtime, "export-cdxml", session_id=trajectory),
        }
        cdxml = call(runtime, "validate-cdxml", artifact_id=samples["mechanism.cdxml"]["artifact_id"])
        for name, sample in samples.items():
            copyfile(sample["path"], directory / name)
        return cdxml["readback"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("outputs/rendering-examples"))
    args = parser.parse_args()
    print(build(args.out))


if __name__ == "__main__":
    main()
