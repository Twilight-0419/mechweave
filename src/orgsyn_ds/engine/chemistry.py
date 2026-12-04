from collections import Counter


from rdkit import Chem


from rdkit.Chem import rdChemReactions




PARSER = Chem.SmilesParserParams()


PARSER.removeHs = False


PARSER.parseName = False


PARSER.allowCXSMILES = False


REMOVE_HS = Chem.RemoveHsParameters()


REMOVE_HS.showWarnings = False


GROUPS = {
    name: Chem.MolFromSmarts(pattern)
    for name, pattern in {
        "alcohol": "[CX4][OX2H]",
        "aldehyde": "[$([CX3H1](=[OX1])[#6]),$([CX3H2]=[OX1])]",
        "ketone": "[#6][CX3](=[OX1])[#6]",
        "carbonyl": "[CX3]=[OX1]",
        "carboxylic_acid": "[CX3](=[OX1])[OX2H]",
        "carboxylate": "[CX3](=[OX1])[O-]",
        "ester": "[CX3](=[OX1])[OX2][#6]",
        "alkene": "[C]=[C]",
        "alkyne": "[C]#[C]",
        "alkyl_halide": "[CX4][F,Cl,Br,I]",
        "aromatic_ring": "a1aaaaa1",
    }.items()
}


NET_TEMPLATES = {
    "alkene_hydrogenation": "[CX3:1]=[CX3:2]>>[C:1]-[C:2]",
    "primary_alcohol_to_aldehyde": "[CX4H2:1]([#6:3])[OX2H:2]>>[CH:1]([#6:3])=[O:2]",
    "secondary_alcohol_to_ketone": "[CX4H1:1]([#6:3])([#6:4])[OX2H:2]>>[C:1]([#6:3])([#6:4])=[O:2]",
    "carbonyl_to_alcohol": "[CX3:1]=[OX1:2]>>[C:1]-[OH:2]",
}


def parse_smiles(smiles: str) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles.strip(), PARSER)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(f"Invalid SMILES: {smiles!r}")
    return mol


def canonical_mol(mol: Chem.Mol) -> str:
    normalized = Chem.Mol(mol)
    for atom in normalized.GetAtoms():
        atom.SetAtomMapNum(0)
    normalized = Chem.RemoveHs(normalized, REMOVE_HS)
    return Chem.MolToSmiles(normalized, isomericSmiles=True)


def canonical_side(smiles: list[str] | tuple[str, ...]) -> str:
    return ".".join(sorted(
        part
        for item in smiles
        for part in canonical_mol(parse_smiles(item)).split(".")
    ))


def reaction_parts(reaction: str) -> tuple[list[str], list[str], list[str]]:
    parts = reaction.split(">")
    if len(parts) != 3 or not parts[0].strip():
        raise ValueError("Expected Reaction SMILES in reactants>agents>products format.")
    reactants, agents, products = (
        [smiles.strip() for smiles in part.split(".")] if part.strip() else []
        for part in parts
    )
    return reactants, agents, products


def detect_functional_groups(smiles: str) -> dict[str, list[tuple[int, ...]]]:
    mol = parse_smiles(smiles)
    matches = {name: mol.GetSubstructMatches(pattern) for name, pattern in GROUPS.items()}
    return {name: list(indices) for name, indices in matches.items() if indices}


def apply_template(template_id: str, reactants: list[str]) -> list[str]:
    """Execute a named net graph edit. Results do not imply a valid mechanism."""
    reaction = rdChemReactions.ReactionFromSmarts(NET_TEMPLATES[template_id])
    if len(reactants) != reaction.GetNumReactantTemplates():
        raise ValueError(f"Template {template_id!r} expects {reaction.GetNumReactantTemplates()} reactants.")
    products = set()
    for result in reaction.RunReactants(tuple(map(parse_smiles, reactants)), maxProducts=64):
        try:
            for mol in result:
                Chem.SanitizeMol(mol)
        except ValueError:
            continue
        products.add(".".join(sorted(canonical_mol(mol) for mol in result)))
    return sorted(products)


def state_signature(mol: Chem.Mol) -> tuple:
    atoms = Counter(
        (atom.GetAtomMapNum(), atom.GetAtomicNum(), atom.GetIsotope()) for atom in mol.GetAtoms()
    )
    hydrogen_count = sum(
        atom.GetTotalNumHs() + (atom.GetAtomicNum() == 1) for atom in mol.GetAtoms()
    )
    return atoms, hydrogen_count, Chem.GetFormalCharge(mol)
