from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

from defusedxml.ElementTree import fromstring as safe_xml
from defusedxml.common import DefusedXmlException
from rdkit import Chem
from rdkit.Chem import rdChemReactions, rdmolfiles

from .chemistry import canonical_mol
from .conditions import condition_context, read_reagent_stages


MAX_UPLOAD = 2 * 1024 * 1024
MAX_MOLECULE_ATOMS = 120
MAX_STEPS = 24


def check_xml_budget(root):
    seen_ids = set()
    pending = [(root, 0)]
    count = 0
    while pending:
        element, depth = pending.pop()
        count += 1
        if count > 8000 or depth > 32 or len(element.attrib) > 64:
            raise ValueError("CDXML exceeds the local document complexity limit.")
        if identifier := element.get("id"):
            if identifier in seen_ids:
                raise ValueError("CDXML object identifiers must be unique.")
            seen_ids.add(identifier)
        pending.extend((child, depth + 1) for child in element)


def safe_tag(tag):
    return tag.rsplit("}", 1)[-1]


def read_step_metadata(root):
    by_id = {item.get("id"): item for item in root.iter() if item.get("id")}
    metadata = {}
    for step in root.iter("step"):
        if step.get("id") is None:
            continue
        ids = " ".join(step.get(field, "") for field in (
            "ReactionStepObjectsAboveArrow", "ReactionStepObjectsBelowArrow",
        )).split()
        strings, fragments = [], []
        for identifier in ids:
            item = by_id.get(identifier)
            if item is None:
                continue
            if item.tag in {"t", "group"}:
                strings.append("".join(item.itertext()).strip())
            if item.tag == "fragment":
                fragments.append(identifier)
            elif item.tag == "group":
                fragments.extend(child.get("id") for child in item.iter("fragment") if child.get("id"))
        metadata[step.get("id")] = (" · ".join(dict.fromkeys(filter(None, strings)))[:500], fragments)
    return metadata


def explicit_mechanism_steps(root):
    """Locate intentional mapped steps, as distinct from schemes ChemDraw infers from electron arrows."""
    curved = {element.get("id") for element in root.iter("arrow") if element.get("AngularSize")}
    if not curved:
        return []
    graphics = {graphic.get("id") for graphic in root.iter("graphic") if graphic.get("SupersededBy") in curved}
    return [step for step in root.iter("step") if step.get("ReactionStepAtomMap")
            and step.get("ReactionStepReactants") and step.get("ReactionStepProducts")
            and set(step.get("ReactionStepArrows", "").split()) - (curved | graphics)]


def mechanism_problems(steps, fragments, metadata):
    def structures(step, attribute):
        ids = step.get(attribute, "").split()
        if any(identifier not in fragments for identifier in ids):
            raise ValueError("机理文件的反应步骤引用了无法读取的分子片段。")
        return checked_smiles([fragments[identifier] for identifier in ids])

    for step in steps:
        note, agent_ids = metadata.get(step.get("id"), ("", []))
        agents = checked_smiles([fragments[key] for key in agent_ids if key in fragments])
        yield {"reactants": structures(step, "ReactionStepReactants"),
               "products": structures(step, "ReactionStepProducts"), "agents": agents,
               "conditions": note, "condition_details": condition_context(note, agents, source="chemdraw"),
               "condition_source": "chemdraw", "reagent_stages": read_reagent_stages(note), "roles_confirmed": True}


def read_chemdraw(data: bytes, file_format: str) -> list[dict]:
    if file_format not in {"cdxml", "cdx"}:
        raise ValueError("请选择扩展名为 .cdx 或 .cdxml 的 ChemDraw 文件。")
    if not data or len(data) > MAX_UPLOAD:
        raise ValueError("请选择小于 2 MB 的非空 ChemDraw 文件。")

    metadata = {}
    explicit_steps = []
    if file_format == "cdxml":
        try:
            # Native ChemDraw emits a legacy DOCTYPE. Never resolve it and
            # strip it entirely before handing normalized XML to RDKit.
            root = safe_xml(data, forbid_entities=True, forbid_external=True)
        except (ET.ParseError, DefusedXmlException, ValueError) as error:
            raise ValueError("CDXML 格式异常，请在 ChemDraw 里重新保存后再上传。") from error
        if safe_tag(root.tag) != "CDXML":
            raise ValueError("该文件不是 ChemDraw CDXML。")
        check_xml_budget(root)
        for item in root.iter():
            item.tag = safe_tag(item.tag)
        metadata = read_step_metadata(root)
        explicit_steps = explicit_mechanism_steps(root)
        if len(explicit_steps) > MAX_STEPS or sum(1 for _ in root.iter("step")) > MAX_STEPS:
            raise ValueError("The ChemDraw document contains too many reaction steps.")
        data = ET.tostring(root, encoding="utf-8", xml_declaration=True)
    elif not data.startswith(b"VjCD0100"):
        raise ValueError("文件头与 ChemDraw CDX 不符。")
    elif not rdmolfiles.HasChemDrawCDXSupport():
        raise ValueError("当前服务未启用二进制 CDX 读取。请在 ChemDraw 中另存为 CDXML。")

    with TemporaryDirectory(prefix="orgsyn-import-") as directory:
        filename = Path(directory) / f"input.{file_format}"
        filename.write_bytes(data)
        try:
            if explicit_steps:
                fragments = {mol.GetProp("CDX_FRAG_ID"): mol
                             for mol in Chem.MolsFromCDXMLFile(str(filename), True, False)
                             if mol.HasProp("CDX_FRAG_ID")}
                return list(mechanism_problems(explicit_steps, fragments, metadata))
            reactions = rdChemReactions.ReactionsFromCDXMLFile(str(filename), True, False)
            if len(reactions) > MAX_STEPS:
                raise ValueError("The ChemDraw document contains too many reactions.")
            fragments = {}
            if any(ids for _, ids in metadata.values()):
                fragments = {
                    mol.GetProp("CDX_FRAG_ID"): mol
                    for mol in Chem.MolsFromCDXMLFile(str(filename), True, False)
                    if mol.HasProp("CDX_FRAG_ID")
                }
            if not reactions:
                molecules = Chem.MolsFromCDXMLFile(str(filename))
                if not molecules:
                    raise ValueError("文件中没有可识别的分子结构。")
                return [{
                    "reactants": checked_smiles(molecules), "agents": [], "products": [],
                    "conditions": "", "reagent_stages": [], "roles_confirmed": False,
                }]
        except RuntimeError as error:
            raise ValueError("读取 ChemDraw 文件失败。请尝试另存为 CDXML。") from error
    problems = []
    for reaction in reactions:
        reactants = reaction.GetReactants()
        if not reactants:
            continue
        step_ids = sorted({
            molecule.GetProp("CDX_STEP_ID")
            for molecule in (*reactants, *reaction.GetProducts())
            if molecule.HasProp("CDX_STEP_ID")
        })
        notes_value, agent_ids = next((metadata[x] for x in step_ids if x in metadata), ("", []))
        agents = list(reaction.GetAgents())
        occupied_ids = {
            mol.GetProp("CDX_FRAG_ID")
            for mol in (*reactants, *agents, *reaction.GetProducts())
            if mol.HasProp("CDX_FRAG_ID")
        }
        agents.extend(fragments[x] for x in dict.fromkeys(agent_ids) if x in fragments and x not in occupied_ids)
        agent_smiles = checked_smiles(agents)
        problems.append({
            "reactants": checked_smiles(reactants),
            "agents": agent_smiles,
            "products": checked_smiles(reaction.GetProducts()),
            "conditions": notes_value,
            "condition_details": condition_context(notes_value, agent_smiles, source="chemdraw"),
            "condition_source": "chemdraw",
            "reagent_stages": read_reagent_stages(notes_value),
            "roles_confirmed": True,
        })
    if not problems:
        raise ValueError("未找到带反应物的反应条目。")
    return problems


def checked_smiles(molecules):
    if sum(mol.GetNumAtoms() for mol in molecules) > MAX_MOLECULE_ATOMS:
        raise ValueError("单个反应的原子数超出读取上限。")
    return [canonical_mol(mol) for mol in molecules]
