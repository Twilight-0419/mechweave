"""Route unfamiliar substrates using structural and condition evidence, not question identity."""

from dataclasses import dataclass
from functools import lru_cache

from rdkit import Chem

from .chemistry import parse_smiles
from .route_metadata import component_keys


@dataclass(frozen=True)
class NovelRule:
    key: str
    title: str
    expert: str
    family: str
    keys: frozenset[str]
    substrate: str
    target: str
    limitation: str = ""
    citation: str = ""


def rule(key, title, expert, family, keys, substrate, target, limitation="", citation=""):
    return NovelRule(key, title, expert, family, frozenset(keys.split()), substrate, target, limitation, citation)


KETONE = "[C;X3](=[O;X1])([#6])[#6]"
ALKENE = "[C;!a]=[C;!a]"
ESTER_ALPHA = "[C;H1,H2,H3][CX3](=[OX1])[OX2][#6]"
DI_ESTER = "[CX3](=[OX1])[OX2][#6]"
BETA_DICARBONYL = "[CX3](=[OX1])[CH2][CX3](=[OX1])"
ARYL_FLUORIDE = "[c]F"
CARBOXYLIC_ACID = "[CX3](=[OX1])[OH]"
PRIMARY_ALCOHOL = "[CX4H2;!R][OX2H]"
NOVEL_RULES = (
    rule("alcohol_pbr3", "三溴化磷促伯醇取代", "substitution", "sn2", "phosphorus_tribromide",
         PRIMARY_ALCOHOL, "[CX4H2]Br"),
    rule("jones", "铬酸酯介导的醇氧化", "oxidation", "oxidation", "chromium_trioxide sulfuric_acid",
         "[CX4][OH]", "[CX3]=O", "需要独立校验活性铬酸物种、铬酸酯及还原的铬去向。"),
    rule("swern", "DMSO 活化及碱促醇氧化", "oxidation", "oxidation", "oxalyl_chloride triethylamine",
         "[CX4][OH]", "[CX3]=O", "需校验活化中间体的组成、跨阶段传递，以及硫叶立德的消除。"),
    rule("periodate_cleavage", "高碘酸盐氧化裂解邻二醇", "oxidation", "oxidation", "periodate",
         "[OH][CX4][CX4][OH]", "[CX3]=O", "暂缺高碘酸酯构型和协同裂解的联合校验。"),
    rule("mitsunobu", "Mitsunobu 构型反转取代", "substitution", "sn2", "dead triphenylphosphine",
         "[CX4][OH]", DI_ESTER, "暂缺膦与偶氮试剂的活化原语，以及后续取代的立体约束。"),
    rule("pinacol", "酸促邻二醇重排", "carbonyl", "carbonyl_addition", "sulfuric_acid",
         "[OH][CX4][CX4][OH]", KETONE, "暂缺迁移基团选择和环扩大校验。"),
    rule("acid_alcohol", "酸促醇脱水与可能的骨架重排", "elimination", "elimination", "sulfuric_acid",
         "[CX4][OH]", ALKENE, "暂缺桥环骨架的迁移选择及消除校验。"),
    rule("dienone_phenol", "酸促二烯酮–酚重排", "aromatic", "aromatic", "sulfuric_acid",
         "[C]=[C][CX3](=O)[C]=[C]", "[c][OH]", "需核查迁移基团、芳构化和全部环上立体变化。"),
    rule("ritter", "Ritter 型腈捕获与环化", "substitution", "substitution", "sulfuric_acid benzonitrile",
         "[CX4][OH]", "[N]=[C][O]", "暂缺碳正离子、腈鎓的捕获与关环约束。"),
    rule("radical_deoxygenation", "锡氢体系的自由基取代或脱氧", "reduction", "reduction", "tributyltin_hydride",
         "[#6]", "[#6]", "当前闭壳层执行器不能校验自由基引发、传播或链终止。"),
    rule("gabriel", "Gabriel 取代与肼解释放胺", "substitution", "substitution", "phthalimide hydrazine",
         "[CX4][Cl,Br,I]", "[NX3H2][CX4]", "暂缺肼解并释放伯胺的多步骤酰基取代门槛。"),
    rule("cope_elimination", "叔胺氧化物的热消除", "elimination", "elimination", "formaldehyde formic_acid peroxide",
         "[NX3][CX4]", ALKENE, "暂缺胺甲基化、氧化和同面热消除的跨阶段校验。"),
    rule("baeyer_villiger", "过氧酸促 Baeyer–Villiger 氧化", "oxidation", "oxidation", "mcpba",
         KETONE, DI_ESTER, "暂缺迁移选择、过氧键断裂及同步迁移的联合校验。"),
    rule("beckmann", "酸促 Beckmann 重排", "carbonyl", "acyl_substitution", "sulfuric_acid",
         "[CX3]=[NX2][OH]", "[CX3](=O)[NX3]", "暂缺给定肟几何下的反位迁移和内酰胺形成规则。"),
    rule("dakin", "碱性过氧化物促 Dakin 氧化", "oxidation", "oxidation", "peroxide sodium_hydroxide",
         "[OH][c][c][CH1]=O", "[OH][c][c][OH]", "暂缺芳基迁移、过氧键裂解及水解的联合校验。"),
    rule("hofmann", "次氯酸盐促酰胺 Hofmann 重排", "oxidation", "oxidation", "hypochlorite sodium_hydroxide",
         "[CX3](=O)[NX3H2]", "[#6][NX3H2]", "需核验 N-氯化、迁移形成异氰酸酯及后续水解脱羧。"),
    rule("curtius", "酰基叠氮的热 Curtius 重排", "carbonyl", "acyl_substitution",
         "ethyl_chloroformate triethylamine sodium_azide", CARBOXYLIC_ACID, "N=C=O",
         "暂缺混合酸酐阶段和酰基叠氮放氮迁移的联合校验。"),
    rule("photochemical_wolff", "光促 α-重氮羰基重排", "carbonyl", "carbonyl_addition", "light",
         "[CX3](=O)[CX3]=[N+]=[N-]", CARBOXYLIC_ACID, "暂缺光化学激发、放氮和烯酮捕获的验证语义。"),
    rule("favorskii", "烷氧基促 α-卤代羰基 Favorskii 重排", "carbonyl", "acyl_substitution", "sodium_methoxide",
         "[CX3](=O)[CX4][Cl,Br,I]", DI_ESTER, "暂缺 α 位选择、环丙酮路径及环缩合的联合校验。"),
    rule("mercury_alkene", "烯烃汞化–脱汞水合", "addition", "addition", "mercuric_acetate borohydride water",
         ALKENE, "[CX4][OH]", "需校验桥式汞鎓及脱汞电子过程。NaBH₄ 属于第二阶段脱汞。"),
    rule("mercury_alkyne", "汞催化炔烃水合", "addition", "addition", "mercuric_triflate water",
         "[C]#[C]", KETONE, "暂缺炔烃汞配位与脱汞的表示及核验。"),
    rule("birch_alkylation", "溶剂化电子还原、烷基化与水解", "reduction", "reduction", "sodium_metal liquid_ammonia alkyl_bromide",
         "[a]", KETONE, "首版执行器以成对电子为单位，暂缺溶剂化电子、自由基和酸性水解的联合校验。"),
    rule("birch", "Birch 还原", "reduction", "reduction", "sodium_metal liquid_ammonia",
         "[a]", ALKENE, "暂缺单电子转移及自由基阴离子回放。"),
    rule("snar", "活化芳氟的碳亲核芳香取代", "aromatic", "aromatic", "sodium_hydride",
         ARYL_FLUORIDE, "[c][C;X4][CX3](=O)", citation="https://pmc.ncbi.nlm.nih.gov/articles/PMC6105541/"),
    rule("dieckmann", "分子内 Claisen 缩合", "carbonyl", "acyl_substitution", "sodium_hydride acidic_workup",
         DI_ESTER, "[CX3;R](=[OX1])[C;R][CX3](=[OX1])[OX2]",
         citation="https://openstax.org/books/organic-chemistry/pages/23-9-intramolecular-claisen-condensations-the-dieckmann-cyclization"),
    rule("alpha_br", "酸催化酮的 α-溴化", "carbonyl", "carbonyl_addition", "bromine acetic_acid",
         KETONE, "[CX3](=[OX1])[C;X4]Br"),
    rule("tert_butyl", "烯烃与羧酸的叔丁酯化", "protection", "acyl_substitution", "sulfuric_acid",
         CARBOXYLIC_ACID, "C(=O)OC(C)(C)C", citation="https://doi.org/10.15227/orgsyn.034.0026"),
    rule("enamine_acyl", "烯胺酰化与水解", "carbonyl", "carbonyl_addition", "pyrrolidine anhydride water",
         KETONE, "[CX3](=O)[C][CX3]=O", "需检查烯胺成键、酰化位点和最终亚胺水解的联合门槛。"),
    rule("malonate", "丙二酸酯烷基化和水解脱羧", "carbonyl", "acyl_substitution",
         "alkyl_bromide potassium_hydroxide", BETA_DICARBONYL, CARBOXYLIC_ACID,
         "暂缺水解后脱羧的协同电子转移和后处理校验。"),
    rule("hvz", "羧酸 α-卤代（Hell–Volhard–Zelinsky）", "carbonyl", "acyl_substitution", "pcl3 bromine water",
         CARBOXYLIC_ACID, "[CX3](=O)([OH])[C]Br", "需校验酰卤形成、烯醇溴化与后续水解。"),
    rule("haloform", "甲基酮的碘仿裂解", "oxidation", "oxidation", "iodine sodium_hydroxide",
         "[CH3][CX3](=O)[#6]", CARBOXYLIC_ACID, "暂缺多次卤代与分阶段酰基裂解的联合校验。"),
    rule("haloalkoxy", "烯醇衍生物的溴化与醇捕获", "addition", "addition", "bromine ethanol",
         "[C]=[C]O", "[C]Br", "暂缺溴鎓捕获、缩醛化和可能的立体选择性校验。"),
    rule("hydroboration", "烯烃硼氢化–氧化", "addition", "addition", "borane peroxide sodium_hydroxide",
         ALKENE, "[CX4][OH]", "暂缺协同硼氢化的立体转移与过氧化物迁移校验。"),
    rule("ozonolysis", "烯烃臭氧解与还原后处理", "oxidation", "oxidation", "ozone dimethyl_sulfide",
         ALKENE, "[CH1](=[OX1])", "暂缺臭氧环加成、羰基氧化物和二甲硫醚还原的独立校验。"),
    rule("pictet", "Pictet–Spengler 环化", "aromatic", "aromatic", "trifluoroacetic_acid",
         "[c][CH2][CH2][NH2]", "[c][C;R][N;R]", "需校验缩合与环化位点，并说明新立体中心是否限定。"),
    rule("bischler", "Bischler–Napieralski 环化", "aromatic", "aromatic", "pocl3",
         "[c][CH2][CH2][NH][CX3]=O", "[C;R]=[N;R]", "暂缺磷活化、腈鎓形成及环化位点的校验。"),
    rule("reimer", "酚的 Reimer–Tiemann 甲酰化", "aromatic", "aromatic", "sodium_hydroxide chloroform",
         "[c][OH]", "[c][CH1]=O", "暂缺卡宾化学和并列区域异构体的独立校验。"),
    rule("friedel", "Lewis 酸促傅–克成键与环化", "aromatic", "aromatic", "ethylene alcl3",
         "[c][C][CX3](=O)Cl", "[CX3;R](=O)", "暂缺铝配位、乙烯参与及后续关环的联合校验。"),
    rule("diazo", "芳胺重氮化与偶氮偶联", "aromatic", "aromatic", "nitrite hcl dimethylaniline",
         "[c][NH2]", "[c]N=N[c]", "暂缺重氮化、偶联区域及 N=N 几何的联合校验。"),
)


@lru_cache(maxsize=128)
def query(pattern):
    return Chem.MolFromSmarts(pattern)


def contains(structures, pattern):
    return any(parse_smiles(s).HasSubstructMatch(query(pattern)) for s in structures)


def classify(problem, context):
    keys = component_keys(context)
    if "aqueous_sulfuric" in keys:
        keys = {*keys, "sulfuric_acid"}
    for match in NOVEL_RULES:
        if not match.keys <= keys or not contains(problem.reactants, match.substrate):
            continue
        if match.key == "dieckmann" and not any(len(parse_smiles(s).GetSubstructMatches(query(DI_ESTER))) >= 2
                                                for s in problem.reactants):
            continue
        if match.key == "pictet" and not contains([*problem.reactants, *problem.agents], "[c][CH1]=O"):
            continue
        if match.key == "tert_butyl" and not contains([*problem.reactants, *problem.agents], "[CH2]=[C]([CH3])[CH3]"):
            continue
        if match.key in {"pinacol", "acid_alcohol", "ritter", "hofmann", "dakin", "photochemical_wolff", "dienone_phenol"} and (
                problem.products and not contains(problem.products, match.target)):
            continue
        return match
    return None
