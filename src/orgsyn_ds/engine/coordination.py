"""Shared electron-arrow constructors."""

from rdkit import Chem

from .chemistry import state_signature
from .mechanism import atom_indices, available_lone_pairs
def lp(donor, acceptor):
    return {"electrons": 2, "source": {"kind": "lone_pair", "atoms": [donor]},
            "target": {"kind": "atom", "atoms": [acceptor]}}


def bond(source, target):
    return {"electrons": 2, "source": {"kind": "bond", "atoms": list(source)},
            "target": {"kind": "bond" if isinstance(target, tuple) else "atom",
                       "atoms": list(target) if isinstance(target, tuple) else [target]}}


def replay_dative(state, phase, arrows):
    if phase not in {"dative_ligation", "dative_release"}:
        raise ValueError("Unsupported coordination transition. Only simple donor-to-acceptor dative ligation/release is represented.")
    if len(arrows) != 1:
        raise ValueError("Simple dative ligation/release requires exactly one electron pair arrow.")
    arrow, = arrows
    src, dst = arrow["source"], arrow["target"]
    if phase == "dative_ligation" and src["kind"] == "lone_pair" and dst["kind"] == "atom":
        donor, = src["atoms"]
        acceptor, = dst["atoms"]
    elif phase == "dative_release" and src["kind"] == "bond" and dst["kind"] == "atom":
        donor, = dst["atoms"]
        if donor not in src["atoms"] or len(set(src["atoms"])) != 2:
            raise ValueError("Dative release must return the pair to the actual donor.")
        acceptor, = set(src["atoms"]) - {donor}
    else:
        raise ValueError("Use a donor lone pair or return a dative bond pair to its donor.")
    indices = atom_indices(state)
    if donor not in indices or acceptor not in indices or donor == acceptor:
        raise ValueError("The donor and acceptor must be distinct active mapped atoms.")
    di, ai = indices[donor], indices[acceptor]
    edited = Chem.RWMol(state)
    previous = state.GetBondBetweenAtoms(di, ai)
    if phase == "dative_ligation":
        target = state.GetAtomWithIdx(ai)
        if previous or not available_lone_pairs(state.GetAtomWithIdx(di)):
            raise ValueError("The donor lacks an available lone pair or the site is already bound.")
        if target.GetAtomicNum() != 5 or target.GetFormalCharge() != 0 or target.GetDegree() != 3:
            raise ValueError("Unsupported coordination acceptor. Only neutral three-coordinate boron is covered.")
        edited.AddBond(di, ai, Chem.BondType.DATIVE)
    else:
        if previous is None or previous.GetBondType() != Chem.BondType.DATIVE or previous.GetBeginAtomIdx() != di:
            raise ValueError("Dative release must return the pair to the annotated electronic donor.")
        edited.RemoveBond(di, ai)
    result = edited.GetMol()
    Chem.SanitizeMol(result)
    if state_signature(state) != state_signature(result):
        raise ValueError("A dative edit cannot change hydrogen, atom or formal charge inventory.")
    return result
