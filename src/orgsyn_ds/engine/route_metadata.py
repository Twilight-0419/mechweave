"""Condition and structure cues without legacy route builders or example answers."""
from dataclasses import dataclass
import re
from typing import Callable
from rdkit import Chem
from .chemistry import parse_smiles

ESTER = '[CX3](=[OX1])[OX2][#6]'
ACID = '[CX3](=[OX1])[OX2H]'
ALDEHYDE = '[CH1](=[OX1])[#6]'
ARYL_ALDEHYDE = '[CH1](=[OX1])[c]'
METHYL_KETONE = '[CH3][CX3](=[OX1])[c]'
MALONATE = '[CH2]([CX3](=[OX1])[OX2])[CX3](=[OX1])[OX2]'
ALPHA_METHOXY_OXIME = '[CH3][OX2][CH;R][CX3;R]=[NX2][OH]'
N_ACETYLGLYCINE = '[CH3][CX3](=[OX1])[NH][CH2][CX3](=[OX1])[OH]'

PROFILE_AGENTS = {'sn2_hydroxide': {'[OH-]'}, 'sn2_methoxide': {'C[O-]'}, 'e2': {'CC(C)(C)[O-]'}, 'carbonyl': {'[BH4-]', '[Na+]', '[OH3+]'}, 'acyl': {'[OH-]'}}

class SolveIssue(ValueError):
    def __init__(self, code, field, message, evidence=()):
        super().__init__(message)
        self.event = {"type": "error", "code": code, "field": field, "message": message, "evidence": list(evidence)}


def matches(value, pattern):
    return parse_smiles(value).HasSubstructMatch(Chem.MolFromSmarts(pattern))


@dataclass(frozen=True)
class Route:
    key: str
    family: str
    title: str
    reagents: tuple[str, ...]
    substrates: tuple[str, ...]
    builder: Callable | None = None
    ordered: tuple[tuple[str, ...], ...] = ()
    product: str | None = None
    limitation: str = ""
ROUTES = (Route('AMIDE-FORMYLATION', 'carbonyl_addition', '格氏试剂与 DMF 的甲酰化', ('dmf',), ('[c][Mg]Br',), None, (('dmf',), ('aqueous_hcl', 'aqueous_sulfuric')), ARYL_ALDEHYDE), Route('STEGLICH', 'acyl_substitution', 'DCC/DMAP 促进的 Steglich 酯化', ('dcc', 'dmap', 'tbutanol'), (ACID,), None, product=ESTER), Route('ALDOXIME-NITRILE', 'carbonyl_addition', '芳香醛成肟及乙酸酐促脱水', ('hydroxylamine', 'anhydride'), (ARYL_ALDEHYDE,), None, (('hydroxylamine',), ('anhydride',)), '[c]C#N'), Route('CROSSED-ALDOL', 'carbonyl_addition', '芳香醛与芳基甲基酮的交叉羟醛缩合', ('sodium_hydroxide',), (ARYL_ALDEHYDE, METHYL_KETONE), None, product='[CX3](=[OX1])[CH]=[CH][c]'), Route('KNOEVENAGEL', 'carbonyl_addition', '哌啶催化的 Knoevenagel 缩合', ('piperidine',), (ARYL_ALDEHYDE, MALONATE), None, product='[CX3](=[OX1])[C]=[CH][c]'), Route('FISCHER', 'acyl_substitution', 'Fischer 酸催化乙酯化', ('sulfuric_acid', 'ethanol'), (ACID,), None, product=ESTER), Route('SAPONIFICATION', 'acyl_substitution', '酯皂化与题给后处理', ('sodium_hydroxide',), (ESTER,), None, product='[CX3](=[OX1])[O;H1,-]'), Route('ACID-CHLORIDE', 'acyl_substitution', '亚硫酰氯将羧酸转为酰氯', ('thionyl_chloride',), (ACID,), None, product='C(=O)Cl'), Route('ESTER-GRIGNARD', 'carbonyl_addition', '格氏试剂对酯的连续两次加成', ('phenyl_grignard',), (ESTER,), None, (('phenyl_grignard',), ('aqueous_ammonium',)), product='[CX4]([OH])([c])[c]'), Route('NITRILE-GRIGNARD', 'carbonyl_addition', '格氏试剂加成腈与后续水解', ('phenyl_grignard',), ('[C]#N',), None, (('phenyl_grignard',), ('aqueous_sulfuric', 'aqueous_hcl')), product='[#6]C(=O)[c]'), Route('CYCLIC-KETAL', 'carbonyl_addition', '二醇与酮的环状缩酮化', ('tsoh',), ('[CX3](=O)([#6])[#6]', 'OCCO'), None, product='[CX4]1OCCO1'), Route('ORTHOFORMATE-ACETAL', 'carbonyl_addition', '原甲酸酯辅助醛的缩醛化', ('tsoh', 'orthoformate', 'methanol'), (ARYL_ALDEHYDE,), None, product='[CH]([OX2][CH3])([OX2][CH3])[c]'), Route('KETAL-BROMINATION', 'carbonyl_addition', '酸催化的酮等效体 α-溴化', ('bromine', 'hbr'), ('[CX4](O)O',), None, product='[CX4](O)(O)[CX4]Br'), Route('STRECKER', 'carbonyl_addition', 'Strecker 加成及氨基腈水解', ('cyanide', 'ammonium_chloride'), (ALDEHYDE,), None, (('cyanide',), ('aqueous_hcl', 'aqueous_sulfuric')), product='[N+][CX4]C(=O)O'), Route('VILSMEIER', 'aromatic', 'Vilsmeier–Haack 甲酰化', ('dmf', 'pocl3'), ('[c]N(C)C',), None, (('pocl3',), ('water',)), product=ARYL_ALDEHYDE), Route('MANNICH', 'carbonyl_addition', 'Mannich 碳–碳成键', ('formaldehyde_polymer', 'dimethylamine'), (METHYL_KETONE,), None, product='C(=O)CC[NX3]'), Route('OXIME-FRAGMENTATION', 'elimination', 'α-甲氧基环酮肟的 Beckmann 裂解', ('pcl5',), (ALPHA_METHOXY_OXIME,), None, (('pcl5',), ('water',)), '[NX1]#[CX2]'), Route('VINYLOGOUS-GRIGNARD', 'carbonyl_addition', '烯醇醚型烯酮的格氏反应及水解', ('methyl_grignard',), ('OC=CC=O',), None, (('methyl_grignard',), ('aqueous_sulfuric', 'aqueous_hcl')), product='C=CC=O'), Route('WOLFF-KISHNER', 'reduction', 'Wolff–Kishner 羰基脱氧', ('hydrazine', 'potassium_carbonate'), ('[#6]C(=O)[#6]',), None), Route('ERLENMEYER', 'carbonyl_addition', 'Erlenmeyer–Plöchl 缩合与噁唑酮水解', ('acetate', 'anhydride'), (ARYL_ALDEHYDE, N_ACETYLGLYCINE), None, (('anhydride',), ('water',)), '[c][CH]=[C]([N])C(=O)O'))

def component_keys(context):
    return {item["key"] for stage in context["stages"] for item in stage["components"] if item["key"]}


def substrate_agrees(reactants, patterns):
    if len(reactants) != len(patterns):
        return False
    return all(matches(value, pattern) for value, pattern in zip(reactants, patterns)) or (
        len(reactants) == 2 and all(matches(value, pattern) for value, pattern in zip(reversed(reactants), patterns)))


def find_route(problem, context):
    keys = component_keys(context)
    return next((route for route in ROUTES if set(route.reagents) <= keys
                 and substrate_agrees(problem.reactants, route.substrates)), None)


def check_order(route, context):
    keys_by_stage = [{item["key"] for item in stage["components"]} for stage in context["stages"]]
    ordered_groups = route.ordered
    if route.key == "SAPONIFICATION" and component_keys(context) & {"aqueous_hcl", "aqueous_sulfuric", "acidic_workup"}:
        ordered_groups = (("sodium_hydroxide",), ("aqueous_hcl", "aqueous_sulfuric", "acidic_workup"))
    positions = [next((i for i, keys in enumerate(keys_by_stage) if keys.intersection(alternatives)), None)
                 for alternatives in ordered_groups]
    if any(position is None for position in positions):
        return "conditions_unrecognized", "题注中尚未确认该反应所需的第二阶段或后处理。"
    if len(positions) > 1 and len(set(positions)) < len(positions):
        return "conditions_unrecognized", "已识别各阶段试剂，请确认它们的加入顺序。"
    if positions != sorted(positions):
        return "stage_order_conflict", "识别出的活化与后处理顺序与该反应族冲突，请核对题注中的次序。"
    if route.key == "ERLENMEYER" and "acetate" not in keys_by_stage[positions[0]]:
        return "stage_order_conflict", "乙酸钠用于前段缩合，请核对它与乙酸酐的加入阶段。"
    if route.key == "ESTER-GRIGNARD":
        equivalents = [float(match.group(1)) for stage in context["stages"] for token in stage["operations"]
                       if (match := re.fullmatch(r"(\d+(?:\.\d+)?)\s*eqs?", token, re.I))]
        if equivalents and min(equivalents) < 2:
            return "condition_conflict", "题给格氏试剂少于两当量，与该叔醇路径冲突。"
    return None
