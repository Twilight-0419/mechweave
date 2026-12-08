"""Export immutable replay sessions, then audit native CDXML before delivery."""

from hashlib import sha256
import json
from math import isfinite
import re

from defusedxml.common import DefusedXmlException
from defusedxml.ElementTree import fromstring
from rdkit import Chem
from xml.etree.ElementTree import ParseError

from .contracts import ToolIssue
from .engine.chemdraw import MAX_UPLOAD
from .engine.chemistry import parse_smiles
from .engine.mechanism_ir import IR_VERSION
from .engine.mechanism_renderer import ARROW_GEOMETRY, render_mechanism, render_molecules
from .validation import validate


RENDERER_VERSION = "mechweave-render-v1"
CDXML_BONDS = {Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE, Chem.BondType.AROMATIC}


def digest(data):
    return sha256(data).hexdigest()


def parse_document(data, root_tag):
    if len(data) > MAX_UPLOAD:
        raise ToolIssue("export_size", "The generated file exceeds the 2 MiB readback limit.")
    try:
        root = fromstring(data, forbid_dtd=True)
    except (ParseError, DefusedXmlException) as error:
        raise ToolIssue("invalid_cdxml" if root_tag == "CDXML" else "renderer_failed",
                        "The document could not be parsed safely.") from error
    if root.tag != root_tag:
        raise ToolIssue("invalid_cdxml" if root_tag == "CDXML" else "renderer_failed",
                        f"The expected {root_tag} root is absent.")
    if root_tag.endswith("}svg"):
        for item in root.iter():
            if item.tag.rsplit("}", 1)[-1] not in {
                "svg", "g", "rect", "path", "text", "line", "polygon", "circle", "ellipse", "polyline", "title", "desc",
            }:
                raise ToolIssue("renderer_failed", "The SVG contains an unsupported element.")
            for name, value in item.attrib.items():
                if name.rsplit("}", 1)[-1].casefold().startswith(("on", "href")) or "url(" in value.casefold():
                    raise ToolIssue("renderer_failed", "The SVG contains an active or linked reference.")
    return root


def mismatch(step, field):
    return ToolIssue("cdxml_roundtrip_mismatch", "The CDXML objects differ from the bound replay or layout.",
                     step=step, field=field)


def check_side(step, field, reaction_step, by_id, parsed, mapping, smiles):
    fragments = reaction_step.get(field, "").split()
    if len(set(fragments)) != len(fragments) or not all(
        key in by_id and by_id[key].tag == "fragment" and key in parsed for key in fragments
    ):
        raise mismatch(step, field)
    reverse_map = {key: int(number) for number, key in mapping.items()}
    observed = []
    seen = set()
    for key in fragments:
        native = by_id[key]
        mol = parsed[key]
        nodes = native.findall("n")
        if len(nodes) != mol.GetNumAtoms():
            raise mismatch(step, "native_atom_count")
        local_nodes = set()
        for atom, node in zip(mol.GetAtoms(), nodes, strict=True):
            node_id = node.get("id")
            if node_id not in reverse_map or node_id in seen:
                raise mismatch(step, "native_atom_map")
            seen.add(node_id)
            local_nodes.add(node_id)
            raw = (node.get("Element", "6"), node.get("Charge", "0"), node.get("Isotope", "0"))
            decoded = (str(atom.GetAtomicNum()), str(atom.GetFormalCharge()), str(atom.GetIsotope()))
            if raw != decoded:
                raise mismatch(step, "native_element_charge_isotope")
            atom.SetAtomMapNum(reverse_map[node_id])
        bonds = native.findall("b")
        edges = [frozenset((bond.get("B"), bond.get("E"))) for bond in bonds]
        if len(edges) != mol.GetNumBonds() or len(set(edges)) != len(edges) or any(
            len(edge) != 2 or not edge <= local_nodes for edge in edges
        ):
            raise mismatch(step, "native_bonds")
        observed.append(Chem.MolToSmiles(mol, isomericSmiles=True))
    expected = Chem.MolToSmiles(parse_smiles(smiles), isomericSmiles=True)
    if seen != reverse_map.keys() or ".".join(sorted(observed)) != ".".join(sorted(expected.split("."))):
        raise mismatch(step, "mapped_graph_bond_order_charge_hydrogen_or_stereo")


def audit_cdxml(data, steps, atlas):
    root = parse_document(data, "CDXML")
    pages = root.findall("page")
    identified = [item for item in root.iter() if item.get("id")]
    by_id = {item.get("id"): item for item in identified}
    if not pages or len(identified) != len(by_id) or root.findall(".//embeddedobject"):
        raise ToolIssue("invalid_cdxml", "Expected native CDXML pages with unique object IDs.")
    native_steps = [item for page in pages for item in page.findall("scheme/step")]
    if len(native_steps) != len(steps) or len(atlas) != len(steps):
        raise mismatch(None, "step_count")
    try:
        molecules = Chem.MolsFromCDXML(data.decode("utf-8"), sanitize=True, removeHs=False)
        parsed = {str(mol.GetIntProp("CDX_FRAG_ID")): mol for mol in molecules}
    except (ValueError, KeyError, RuntimeError) as error:
        raise mismatch(None, "rdkit_fragment_readback") from error
    if len(parsed) != len(root.findall(".//fragment")):
        raise mismatch(None, "fragment_count")
    arc_count = 0
    for row, layout, native in zip(steps, atlas, native_steps, strict=True):
        number = row["step"]
        straight, *arcs = layout["arrows"]
        if native.get("id") != layout["step_id"] or native.get("ReactionStepArrows") != straight["id"]:
            raise mismatch(number, "reaction_arrow")
        left, right = layout["before_atoms"], layout["after_atoms"]
        pairs = " ".join(f"{left[n]} {right[n]}" for n in sorted(left.keys() & right.keys(), key=int))
        if native.get("ReactionStepAtomMap") != pairs:
            raise mismatch(number, "native_step_atom_map")
        check_side(number, "ReactionStepReactants", native, by_id, parsed, left, row["before"])
        check_side(number, "ReactionStepProducts", native, by_id, parsed, right, row["after"])
        if any(by_id[key].get("p") != position for key, position in layout["positions"].items()):
            raise mismatch(number, "mapped_atom_position_changed_relative_to_arrows")
        for key, label in layout["text"].items():
            if key not in by_id or by_id[key].tag != "t" or "".join(by_id[key].itertext()) != label:
                raise mismatch(number, "step_text")
        if len(arcs) != len(row["arrows"]):
            raise mismatch(number, "electron_arrow_count")
        for expected in layout["arrows"]:
            arrow = by_id.get(expected["id"])
            if arrow is None or arrow.tag != "arrow" or any(arrow.get(k) != expected[k] for k in ARROW_GEOMETRY):
                raise mismatch(number, "electron_arrow_geometry_or_endpoints")
            try:
                tail, head = (tuple(map(float, arrow.get(field).split())) for field in ("Tail3D", "Head3D"))
            except (AttributeError, ValueError) as error:
                raise mismatch(number, "arrow_coordinates") from error
            if len(tail) != 3 or len(head) != 3 or tail == head or not all(map(isfinite, (*tail, *head))):
                raise mismatch(number, "arrow_coordinates")
        arc_count += len(arcs)
    if len(root.findall(".//arrow")) != len(steps) + arc_count:
        raise mismatch(None, "unbound_native_arrow")
    return {"status": "PASSED", "pages": len(pages), "steps": len(steps), "electron_arrows": arc_count,
            "final_product_in_last_step": True}


def supported_steps(lane, steps, *, native):
    if native and not Chem.HasChemDrawCDXSupport():
        raise ToolIssue("unsupported_representation", "This RDKit build cannot write native CDXML.")
    for row in steps:
        if row.get("coordination") or any(arrow["electrons"] != 2 for arrow in row["arrows"]):
            raise ToolIssue("unsupported_representation", "Coordination and non-paired arrows are outside this renderer.",
                            step=row["step"])
        for field in ("before", "after"):
            mol = parse_smiles(row[field])
            if any(atom.GetNumRadicalElectrons() for atom in mol.GetAtoms()) or any(
                bond.GetBondType() not in CDXML_BONDS for bond in mol.GetBonds()
            ):
                raise ToolIssue("unsupported_representation", "The state uses radicals or unsupported bonds.",
                                step=row["step"], field=field)
    if not lane.records:  # protect direct callers as well as the runtime
        raise ToolIssue("mechanism_unverified", "Replay at least one chemical step before drawing.")


class RenderStore:
    """Local artifacts addressed by content. Trajectories come only from the runtime journal."""

    def __init__(self, store, load_session):
        self.store = store
        self.load_session = load_session

    def save(self, data, format, metadata):
        file_id = digest(data)
        artifact = {"renderer_version": RENDERER_VERSION, "format": format, "sha256": file_id, **metadata}
        manifest = json.dumps(artifact, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode("utf-8")
        artifact_id = digest(manifest)
        name, manifest_name = f"{file_id}.{format}", f"{artifact_id}.json"
        self.store.write("exports", name, data)
        self.store.write("exports", manifest_name, manifest)
        path = self.store.path("exports", name)
        manifest_path = self.store.path("exports", manifest_name)
        return {"artifact_id": artifact_id, "path": str(path), "manifest_path": str(manifest_path),
                **{k: v for k, v in artifact.items() if k not in {"atlas", "replayed_steps"}}}

    def molecule(self, smiles, *, show_atom_maps=False):
        try:
            data = render_molecules(smiles, show_atom_maps).encode("utf-8")
        except (ValueError, RuntimeError) as error:
            raise ToolIssue("renderer_failed", str(error)) from error
        parse_document(data, "{http://www.w3.org/2000/svg}svg")
        return self.save(data, "svg", {"kind": "molecule", "validation_status": "NOT_A_MECHANISM"})

    def mechanism(self, session_id, *, step=None, format="svg", draft=False, show_atom_maps=False,
                  differential=False):
        lane = self.load_session(session_id)
        if not lane.records:
            raise ToolIssue("mechanism_unverified", "Replay at least one chemical step before drawing.")
        if step is not None and not 1 <= step <= len(lane.records):
            raise ToolIssue("render_step_unavailable", "Choose a step from the replayed range.", steps=len(lane.records))
        if format not in {"svg", "cdxml"}:
            raise ToolIssue("render_format", "Choose svg or cdxml.")
        if draft and format == "cdxml":
            raise ToolIssue("export_gate", "Unverified drafts are delivered only as visibly marked SVG.")
        status = validate(lane, differential=differential)["status"]
        if status == "UNSUPPORTED":
            raise ToolIssue("mechanism_unsupported", "The validated trajectory exceeded the execution scope.",
                            validation_status=status)
        if status != "VERIFIED" and not draft:
            code = "export_gate" if format == "cdxml" else "mechanism_unverified"
            raise ToolIssue(code, "Formal delivery requires a VERIFIED replay.", validation_status=status)
        if format == "cdxml" and show_atom_maps:
            raise ToolIssue("render_format", "Visible map labels are an SVG option. CDXML retains native reaction mappings.")
        steps = lane.records if step is None else [lane.records[step - 1]]
        supported_steps(lane, steps, native=format == "cdxml")
        try:
            cdxml, svg, atlas = render_mechanism(steps, lane.context, show_atom_maps=show_atom_maps,
                                                draft=draft, native=format == "cdxml")
        except (KeyError, ValueError, RuntimeError, ParseError) as error:
            raise ToolIssue("renderer_failed", str(error)) from error
        data = (cdxml if format == "cdxml" else svg).encode("utf-8")
        if format == "cdxml":
            readback = audit_cdxml(data, steps, atlas)
        else:
            root = parse_document(data, "{http://www.w3.org/2000/svg}svg")
            counts = {"reaction": 0, "electron": 0}
            for node in root.iter():
                if node.get("data-arrow") in counts:
                    counts[node.get("data-arrow")] += 1
            if counts != {"reaction": len(steps), "electron": sum(len(s["arrows"]) for s in steps)}:
                raise ToolIssue("renderer_failed", "The SVG did not retain the replayed steps and electron arrows.")
            readback = {"status": "PASSED", "steps": counts["reaction"], "electron_arrows": counts["electron"]}
        trace = [{key: row[key] for key in ("step", "stage", "pre_state_hash", "post_state_hash", "arrows",
                                           "before", "after")} for row in steps]
        actions = [action.model_dump(mode="json") for action in lane.actions]
        candidate_version_id = digest(json.dumps(actions, sort_keys=True, separators=(",", ":")).encode("utf-8"))
        return self.save(data, format, {
            "kind": "mechanism", "mechanism_ir_version": IR_VERSION, "trajectory_id": session_id,
            "mechanism_version_id": session_id, "candidate_version_id": candidate_version_id,
            "validation_status": status,
            "delivery_status": "DRAFT" if draft else "VERIFIED", "differential_requested": differential,
            "covered_steps": [row["step"] for row in steps], "readback": readback,
            "replayed_steps": trace, "atlas": atlas if format == "cdxml" else [],
        })

    def validate_cdxml(self, artifact_id):
        if not isinstance(artifact_id, str) or not re.fullmatch(r"[a-f0-9]{64}", artifact_id):
            raise ToolIssue("invalid_artifact_id", "Use an artifact ID returned by export-cdxml.")
        try:
            data = self.store.read("exports", f"{artifact_id}.json")
        except FileNotFoundError as error:
            raise ToolIssue("render_artifact_not_found", "No local manifest exists with that artifact ID.") from error
        if digest(data) != artifact_id:
            raise ToolIssue("artifact_integrity", "The export manifest changed after it was written.")
        artifact = json.loads(data)
        if artifact["format"] != "cdxml":
            raise ToolIssue("invalid_cdxml_artifact", "The artifact is not a CDXML export.")
        name = f"{artifact['sha256']}.cdxml"
        file = self.store.path("exports", name)
        try:
            data = self.store.read("exports", name, limit=MAX_UPLOAD)
        except FileNotFoundError as error:
            raise ToolIssue("render_artifact_not_found", "The manifest exists but its CDXML file is missing.") from error
        readback = audit_cdxml(data, artifact["replayed_steps"], artifact["atlas"])
        if digest(data) != artifact["sha256"]:
            raise ToolIssue("artifact_integrity", "The native objects still match, but file bytes were changed.")
        return {"artifact_id": artifact_id, "path": str(file), "sha256": artifact["sha256"],
                "trajectory_id": artifact["trajectory_id"], "covered_steps": artifact["covered_steps"],
                "validation_status": artifact["validation_status"], "readback": readback}
