import re
from dataclasses import dataclass
from functools import lru_cache
from typing import Literal
from unicodedata import normalize

from .condition_ir import build_condition_ir


ReagentRole = Literal["borohydride", "acidic_workup"]
CARBONYL_ORDER = (("borohydride",), ("acidic_workup",))

REAGENTS = {
    "borohydride": r"\bNa\s*BH\s*4\b|sodium borohydride|硼氢化钠",
    "acidic_workup": (
        r"aqueous acid|acidic (?:aqueous )?work[ -]?up|acid (?:work[ -]?up|quench)|"
        r"\bH\s*3\s*O\s*\+|酸性(?:水相|(?:后)?处理|淬灭)|酸化|稀盐酸"
    ),
}
NUMBERED_STAGE = re.compile(r"(?<!\w)[1-8]\s*[.)、:](?!\d)")
ORDER_SEPARATOR = re.compile(r"随后|之后|然后|再(?:加入?|使用|用|进行)?|后(?:加入?|使用|用)|"
                             r"后(?=[\s,、]*(?:Na|硼|酸|稀|水|H))|"
                             r"\b(?:then|followed by)\b|→|->", re.IGNORECASE)
SAME_STAGE = re.compile(r"同时|一起加|一同加|\b(?:together|simultaneously|concurrently)\b", re.IGNORECASE)


def reagent_roles(text: str) -> list[ReagentRole]:
    return [role for role, pattern in REAGENTS.items() if re.search(pattern, text, re.IGNORECASE)]


def read_reagent_stages(caption: str) -> list[list[ReagentRole]]:
    """Extract explicitly ordered stages for the supported borohydride exercise."""
    text = normalize("NFKC", caption)
    roles = reagent_roles(text)
    if len(roles) != 2:
        return []
    if SAME_STAGE.search(text):
        return [roles]

    markers = list(NUMBERED_STAGE.finditer(text))
    if len(markers) == 2 and markers[0][0].lstrip().startswith("1") and markers[1][0].lstrip().startswith("2"):
        first, second = markers
        segments = (text[first.end():second.start()], text[second.end():])
    else:
        segments = ORDER_SEPARATOR.split(text, maxsplit=1)
    stages = [reagent_roles(segment) for segment in segments]
    if len(stages) == 2 and all(len(stage) == 1 for stage in stages) and stages[0] != stages[1]:
        return stages
    return []


@dataclass(frozen=True)
class Reagent:
    key: str
    role: str
    smiles: str | None
    pattern: str


CATALOG = (
    Reagent("phosphorus_tribromide", "reagent", "BrP(Br)Br", r"PBr3|phosphorus tribromide|三溴化磷"),
    Reagent("chromium_trioxide", "oxidant", "O=[Cr](=O)=O", r"CrO3|chromium trioxide"),
    Reagent("oxalyl_chloride", "reagent", "O=C(Cl)C(=O)Cl", r"\(\s*COCl\s*\)\s*2|oxalyl chloride"),
    Reagent("triethylamine", "base", "CCN(CC)CC", r"Et3N|NEt3|triethylamine"),
    Reagent("periodate", "oxidant", "[Na+].[O-]I(=O)(=O)=O", r"NaIO4|sodium periodate"),
    Reagent("bicarbonate", "base", "[Na+].O=C(O)[O-]", r"(?:aq\.?\s+)?NaHCO3|sodium bicarbonate"),
    Reagent("dead", "reagent", "CCOC(=O)N=NC(=O)OCC", r"EtO2CN\s*=\s*NCO2Et|DEAD|diethyl azodicarboxylate"),
    Reagent("triphenylphosphine", "reagent", "P(c1ccccc1)(c1ccccc1)c1ccccc1", r"Ph3P|PPh3|triphenylphosphine"),
    Reagent("ethyl_chloroformate", "reagent", "CCOC(=O)Cl", r"ClCO2Et|EtOCOCl|ethyl chloroformate"),
    Reagent("sodium_azide", "reagent", "[Na+].[N-]=[N+]=[N-]", r"NaN3|sodium azide"),
    Reagent("sodium_methoxide", "base", "[Na+].C[O-]", r"NaOMe|MeONa|sodium methoxide"),
    Reagent("hypochlorite", "oxidant", "[Na+].[O-]Cl", r"NaOCl|NaClO|sodium hypochlorite"),
    Reagent("benzonitrile", "reagent", "N#Cc1ccccc1", r"PhCN|benzonitrile"),
    Reagent("carbon_disulfide", "reagent", "S=C=S", r"CS2|carbon disulfide"),
    Reagent("methyl_iodide", "reagent", "CI", r"MeI|iodomethane"),
    Reagent("tributyltin_hydride", "radical_reagent", None, r"(?:n[- ]?)?Bu3SnH|tributyltin hydride"),
    Reagent("aibn", "radical_initiator", "CC(C)(C#N)N=NC(C)(C)C#N", r"AIBN"),
    Reagent("phthalimide", "reagent", "O=C1NC(=O)c2ccccc21", r"phthalimide|邻苯二甲酰亚胺"),
    Reagent("formaldehyde", "reagent", "C=O", r"HCHO|formaldehyde"),
    Reagent("formic_acid", "acid", "O=CO", r"HCO2H|HCOOH|formic acid"),
    Reagent("mcpba", "oxidant", "O=C(OO)c1cccc(Cl)c1", r"m\s*[-–]?\s*CPBA|meta-chloroperbenzoic acid"),
    Reagent("light", "energy", None, r"h\s*[νυv]|UV(?: light)?|irradiation|光照"),
    Reagent("mercuric_acetate", "reagent", None, r"Hg\s*\(OAc\)2"),
    Reagent("mercuric_triflate", "catalyst", None, r"Hg\s*\(OTf\)2"),
    Reagent("borane", "reagent", "B", r"BH3(?:\s*[·-]\s*THF)?"),
    Reagent("peroxide", "reagent", "OO", r"(?:aq\s*\.?\s*)?H2O2"),
    Reagent("sodium_hydride", "base", "[Na+].[H-]", r"NaH|氢化钠"),
    Reagent("sodium_metal", "reagent", "[Na]", r"Na|金属钠"),
    Reagent("liquid_ammonia", "solvent", "N", r"(?:liq\.?\s*NH3|液氨)"),
    Reagent("sodium_butoxide", "base", "CCCC[O-].[Na+]", r"(?:n[ -]?)?BuONa"),
    Reagent("potassium_hydroxide", "base", "[K+].[OH-]", r"(?:aq\s*\.?\s*)?KOH"),
    Reagent("acetic_acid", "acid", "CC(=O)O", r"AcOH|HOAc|acetic acid"),
    Reagent("trifluoroacetic_acid", "acid", "O=C(O)C(F)(F)F", r"CF3CO2H|TFA"),
    Reagent("pyrrolidine", "reagent", "N1CCCC1", r"pyrrolidine|吡咯烷"),
    Reagent("pyridine", "base", "n1ccccc1", r"pyridine|吡啶"),
    Reagent("ozone", "reagent", "[O-][O+]=O", r"O3|臭氧"),
    Reagent("dimethyl_sulfide", "reagent", "CSC", r"Me2S|DMS"),
    Reagent("iodine", "reagent", "II", r"I2|碘"),
    Reagent("pcl3", "reagent", "P(Cl)(Cl)Cl", r"PCl3"),
    Reagent("alcl3", "catalyst", None, r"AlCl3"),
    Reagent("ethylene", "reagent", "C=C", r"H2C\s*=\s*CH2|ethylene|乙烯"),
    Reagent("nitrite", "reagent", "[Na+].O=N[O-]", r"NaNO2"),
    Reagent("dimethylaniline", "reagent", "CN(C)c1ccccc1", r"PhNMe2"),
    Reagent("alkyl_bromide", "reagent", None, r"\d+-bromo[a-z]+|C\d+H\d+Br"),
    Reagent("aldehyde_caption", "reagent", None, r"\d+-[a-z]+benzaldehyde"),
    Reagent("magnesium_sulfate", "reagent", None, r"MgSO4"),
    Reagent("hydroxylamine", "reagent", "[NH3+]O.[Cl-]", r"NH2OH\s*[-·]\s*HCl"),
    Reagent("sodium_hydroxide", "base", "[Na+].[OH-]", r"(?:aq\s*\.?\s*)?NaOH|氢氧化钠"),
    Reagent("phenyl_grignard", "reagent", "Br[Mg]c1ccccc1", r"PhMgBr"),
    Reagent("methyl_grignard", "reagent", "C[Mg]Br", r"MeMgBr"),
    Reagent("aqueous_hcl", "workup", "[OH3+].[Cl-]", r"aq\s*\.?\s*HCl|稀盐酸"),
    Reagent("aqueous_sulfuric", "acid", "O=S(=O)(O)O", r"aq\s*\.?\s*H2SO4|aqueous sulfuric acid"),
    Reagent("aqueous_ammonium", "workup", "[NH4+].[Cl-]", r"aq\s*\.?\s*NH4Cl"),
    Reagent("sulfuric_acid", "acid", "O=S(=O)(O)O", r"H2SO4"),
    Reagent("ammonium_chloride", "reagent", "[NH4+].[Cl-]", r"NH4Cl"),
    Reagent("hcl", "acid", "Cl", r"HCl"),
    Reagent("hbr", "acid", "Br", r"HBr"),
    Reagent("thionyl_chloride", "reagent", "O=S(Cl)Cl", r"SOCl2"),
    Reagent("dmf", "reagent", "CN(C)C=O", r"DMF"),
    Reagent("dcc", "reagent", "C(=NC1CCCCC1)=NC1CCCCC1", r"DCC"),
    Reagent("dmap", "catalyst", "CN(C)c1ccncc1", r"DMAP"),
    Reagent("tbutanol", "reagent", "CC(C)(C)O", r"(?:t|tert)[ -]?BuOH|叔丁醇"),
    Reagent("tsoh", "catalyst", "Cc1ccc(S(=O)(=O)O)cc1", r"TsOH"),
    Reagent("orthoformate", "reagent", "COC(OC)OC", r"HC\(OMe\)3"),
    Reagent("bromine", "reagent", "BrBr", r"Br2"),
    Reagent("cyanide", "reagent", "[Na+].[C-]#N", r"NaCN"),
    Reagent("pocl3", "reagent", "O=P(Cl)(Cl)Cl", r"POCl3"),
    Reagent("formaldehyde_polymer", "reagent", None, r"\(HCHO\)n"),
    Reagent("dimethylamine", "reagent", "CNC", r"Me2NH"),
    Reagent("anhydride", "reagent", "CC(=O)OC(C)=O", r"Ac2O"),
    Reagent("pcl5", "reagent", "ClP(Cl)(Cl)(Cl)Cl", r"PCl5"),
    Reagent("hydrazine", "reagent", "NN", r"H2NNH2|N2H4"),
    Reagent("potassium_carbonate", "base", "[K+].[K+].[O-]C([O-])=O", r"K2CO3"),
    Reagent("piperidine", "catalyst", "N1CCCCC1", r"piperidine|哌啶"),
    Reagent("acetate", "base", "[Na+].CC(=O)[O-]", r"NaOAc"),
    Reagent("borohydride", "reagent", "[Na+].[BH4-]", REAGENTS["borohydride"]),
    Reagent("acidic_workup", "workup", None, REAGENTS["acidic_workup"]),
    Reagent("ether", "solvent", "CCOCC", r"Et2O"),
    Reagent("water", "solvent", "O", r"H2O|water"),
    Reagent("ethanol", "solvent", "CCO", r"EtOH"),
    Reagent("methanol", "solvent", "CO", r"MeOH"),
    Reagent("dichloromethane", "solvent", "ClCCl", r"CH2Cl2"),
    Reagent("chloroform", "solvent", "ClC(Cl)Cl", r"CHCl3"),
    Reagent("dichloroethane", "solvent", "ClCCCl", r"ClCH2CH2Cl|DCE"),
    Reagent("dmso", "solvent", "CS(C)=O", r"DMSO"),
    Reagent("thf", "solvent", "O1CCCC1", r"THF"),
    Reagent("dioxane", "solvent", "O1CCOCC1", r"dioxane"),
    Reagent("acetonitrile", "solvent", "CC#N", r"MeCN"),
    Reagent("toluene", "solvent", "Cc1ccccc1", r"toluene"),
    Reagent("butanol", "solvent", "CCCCO", r"n[ -]?BuOH"),
    Reagent("benzene", "solvent", "c1ccccc1", r"benzene"),
    Reagent("acetone", "solvent", "CC(C)=O", r"acetone"),
    Reagent("triethylene_glycol", "solvent", "OCCOCCOCCO", r"triethylene glycol"),
)
KNOWN = re.compile("|".join(rf"(?P<{r.key}>(?<![\w])(?:{r.pattern})(?![\w]))" for r in CATALOG), re.I)
BY_KEY = {entry.key: entry for entry in CATALOG}
OPERATION = re.compile(r"\b(?:reflux|rt|cat|heat|anti-periplanar|SN[12]|E2)\b|Δ|"
                       r"(?:[-−]?\d+\s+to\s+)?[-−]?\d+\s*°\s*C|\bto\s+rt\b|"
                       r"\d+(?:\.\d+)?\s*(?:eqs?\b|(?:mol\s*)?%)|\b(?:conc|dil)\b\.?|"
                       r"\b(?:under|in)\s+(?:Ar|N2|O2|argon|nitrogen|air)\b|惰性气氛|氩气|氮气|升温|回流|"
                       r"\b(?:remove|extract|filter off)\b[^,;·\n]*|(?:移除|萃取|滤去)[^,，;；·\n]*", re.I)
STAGE_PREFIX = re.compile(r"^\s*(?:先(?:加入?|使用|用)?\s*|\bfirst\b\s*[:,]?\s*)", re.I)


@lru_cache(maxsize=1)
def registered_structures():
    from .chemistry import canonical_side
    return [(canonical_side([entry.smiles]), entry) for entry in CATALOG if entry.smiles]


def explicit_breaks(text):
    separators = list(ORDER_SEPARATOR.finditer(text))
    edges = [0, *(marker.end() for marker in separators)]
    return [marker for index, marker in enumerate(separators)
            if KNOWN.search(text, edges[index], marker.start())
            and KNOWN.search(text, marker.end(), separators[index + 1].start() if index + 1 < len(separators) else len(text))]


def phase_boundaries(text):
    """Split only where syntax and a reagent-specific phase cue agree."""
    keys = {m.lastgroup for m in KNOWN.finditer(text)}
    boundaries = []
    for marker in re.finditer(r"(?:;\s*)?(?:·|\n)\s*(?=[\w])", text):
        following = KNOWN.match(text, marker.end())
        if not following:
            continue
        key = following.lastgroup
        if ((key == "borohydride" and "mercuric_acetate" in keys)
                or (key == "dimethyl_sulfide" and "ozone" in keys)
                or (key == "sodium_hydroxide" and "iodine" in keys)
                or (key == "dimethylaniline" and "nitrite" in keys)
                or (key == "acidic_workup" and keys & {"sodium_hydride", "iodine"})
                or (key in {"aqueous_hcl", "aqueous_sulfuric", "aqueous_ammonium"})
                or (key == "water" and keys & {"pocl3", "pcl5", "pcl3", "pyrrolidine"})):
            boundaries.append(marker.end())
    return boundaries


def normalization_offsets(caption):
    pieces = [normalize("NFKC", char) for char in caption]
    offsets = [index for index, piece in enumerate(pieces) for _ in piece]
    return "".join(pieces), [*offsets, len(caption)]


def condition_context(caption, agents=(), *, edits=None, source="text"):
    """Keep transcript and interpretations separate from submitted structures."""
    from .chemistry import canonical_side

    def make_stage(line):
        return {"text": line, "components": [], "operations": [], "unresolved": []}

    if edits is not None:
        chunks = edits
        origin = "edited"
        ordered = len(edits) > 1
        placement = "explicit" if ordered else "single_stage"
    else:
        text, offsets = normalization_offsets(caption)
        markers = list(NUMBERED_STAGE.finditer(text))
        separators = [] if SAME_STAGE.search(text) else explicit_breaks(text)
        inferred = [] if SAME_STAGE.search(text) else phase_boundaries(text)
        if markers and markers[0].start() < 4:
            cuts = sorted({0, *(offsets[m.start()] for m in markers), *(offsets[i] for i in inferred), len(caption)})
            chunks = [caption[left:right].strip(" ·;\n") for left, right in zip(cuts, cuts[1:])]
        elif separators:
            starts = [0, *(offsets[marker.end()] for marker in separators)]
            ends = [*(offsets[marker.start()] for marker in separators), len(caption)]
            chunks = [caption[left:right].strip(" ·,，;；\n") for left, right in zip(starts, ends)]
        elif inferred:
            cuts = [0, *(offsets[index] for index in inferred), len(caption)]
            chunks = [caption[left:right].strip(" ·;\n") for left, right in zip(cuts, cuts[1:])]
        else:
            chunks = [caption]
        origin = source
        ordered = len(chunks) > 1
        placement = "explicit" if ordered and (markers or separators) else "inferred" if ordered else "single_stage"
    stages = []
    for chunk in chunks:
        text, offsets = normalization_offsets(chunk)
        stage = make_stage(chunk)
        for match in KNOWN.finditer(text):
            entry = BY_KEY[match.lastgroup]
            role = entry.role
            if entry.key == "aqueous_sulfuric" and stages and not any(
                    other.lastgroup != entry.key and BY_KEY[other.lastgroup].role != "solvent"
                    for other in KNOWN.finditer(text)):
                role = "workup"
            stage["components"].append({"key": entry.key, "role": role, "smiles": entry.smiles,
                                        "label": chunk[offsets[match.start()]:offsets[match.end()]], "sources": [origin],
                                        "span": [offsets[match.start()], offsets[match.end()]], "status": "resolved"})
        stage["operations"] = OPERATION.findall(text)
        stage["operation_events"] = [{"text": chunk[offsets[m.start()]:offsets[m.end()]],
                                     "span": [offsets[m.start()], offsets[m.end()]]} for m in OPERATION.finditer(text)]
        rest = KNOWN.sub(" ", OPERATION.sub(" ", STAGE_PREFIX.sub(" ", NUMBERED_STAGE.sub(" ", text))))
        stage["unresolved"] = [s.strip(" .·,;:-()") for s in re.split(r"[·,;\n]+", rest)
                               if re.search(r"[\w\u4e00-\u9fff]", s)]
        if chunk:
            stages.append(stage)
    if not stages and agents:
        stages.append(make_stage(""))
    for index, stage in enumerate(stages[:-1]):
        label = re.search(r"(?:→|->)\s*([A-Z])\b\s*$", stage["text"])
        if label and re.match(rf"\s*(?:[1-8][.)、:]\s*)?{label[1]}\b", stages[index + 1]["text"]):
            stage["output_placeholder"] = label[1]
            stages[index + 1]["input_placeholder"] = label[1]
            for linked in (stage, stages[index + 1]):
                linked["unresolved"] = [item for item in linked["unresolved"] if item.strip("→ >-") != label[1]]
    if agents:
        for agent in agents:
            normalized = canonical_side([agent])
            listed = [c for stage in stages for c in stage["components"]
                      if c["smiles"] and canonical_side([c["smiles"]]) == normalized]
            if listed:
                for component in listed:
                    if "structure" not in component["sources"]:
                        component["sources"].append("structure")
                continue
            entry = next((r for value, r in registered_structures() if value == normalized and r.role != "solvent"), None)
            stages[0]["components"].append({"key": entry.key if entry else None,
                "role": entry.role if entry else "unassigned", "smiles": agent,
                "label": agent, "sources": ["structure"], "status": "resolved" if entry else "ambiguous"})
    status = "resolved" if any(stage["components"] for stage in stages) else "unknown"
    context = {"original": caption, "source": origin, "ordered": ordered, "status": status, "stages": stages}
    context["condition_ir"] = build_condition_ir(context, placement).model_dump(mode="json", exclude_none=True)
    return context
