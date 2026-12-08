"""The same JSON payload schemas drive CLI validation and typed MCP signatures."""

from typing import Annotated, Any, Literal

from pydantic import BaseModel, ConfigDict, Field, WithJsonSchema, model_validator

from .contracts import Action, Candidate, Digest, Reaction, SessionJournal, Smiles, ToolIssue
from .engine.chemdraw import MAX_UPLOAD
from .engine.mechanism_ir import MechanismIR


def bound_payload(value):
    """Bound decoded JSON before nested schema validation or input logging."""
    remaining = 3 * 1024 * 1024
    pending = [(value, 0)]
    nodes = 0
    while pending:
        item, depth = pending.pop()
        nodes += 1
        if depth > 32 or nodes > 25000:
            raise ToolIssue("payload_limit", "The tool payload is too nested or contains too many fields.")
        if isinstance(item, str):
            remaining -= len(item)
            if remaining < 0 or any(0xD800 <= ord(char) <= 0xDFFF for char in item):
                raise ToolIssue("payload_limit", "The tool payload exceeds the text limit or contains invalid Unicode.")
        elif isinstance(item, (dict, list, tuple)):
            if len(item) > 25000 - nodes:
                raise ToolIssue("payload_limit", "The tool payload contains too many fields.")
            values = [*item, *item.values()] if isinstance(item, dict) else item
            pending.extend((child, depth + 1) for child in values)


class Payload(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)

    @model_validator(mode="before")
    @classmethod
    def limit_decoded_json(cls, value):
        bound_payload(value)
        return value


def inline_contract(model):
    schema = model.model_json_schema()
    definitions = schema.pop("$defs", {})

    def expand(node):
        if isinstance(node, list):
            return [expand(item) for item in node]
        if isinstance(node, dict):
            if "$ref" in node:
                return expand(definitions[node["$ref"].rsplit("/", 1)[-1]])
            return {key: expand(value) for key, value in node.items()}
        return node

    return expand(schema)


# Inspect the original JSON during replay while publishing its full shape to the host.
ActionInput = Annotated[dict[str, Any], WithJsonSchema(inline_contract(Action))]
CandidateInput = Annotated[dict[str, Any], WithJsonSchema(inline_contract(Candidate))]


class Parse(Payload):
    reaction: Reaction | None = None
    smiles: Annotated[str, Field(max_length=12000)] | None = None
    cdxml: Annotated[str, Field(max_length=MAX_UPLOAD)] | None = None
    cdx_base64: Annotated[str, Field(max_length=4 * ((MAX_UPLOAD + 2) // 3))] | None = None
    condition_note: Annotated[str, Field(max_length=1500)] = ""


class Question(Payload):
    reaction: Reaction


class Session(Payload):
    session_id: Digest


class Init(Payload):
    reaction: Reaction | None = None
    journal: SessionJournal | None = None
    details: bool = False


class State(Session):
    details: bool = False
    journal: bool = False


class Stage(Session):
    stage: Annotated[int, Field(ge=1, le=8)]


class Available(Session):
    atom_ids: Annotated[list[int], Field(max_length=120)] = Field(default_factory=list)


class ReplayStep(Session):
    action: ActionInput = Field(description="Action with stage, live state hash, and operation or ir_step.")


class Completion(Session):
    hypothesis: Annotated[list[Smiles], Field(max_length=12)] | None = None


class Validate(Completion):
    differential: bool = False
    details: bool = False


class Replay(Validate):
    candidate: CandidateInput | None = Field(default=None, description="Raw candidate with id and ordered actions. Future hashes can be omitted.")
    mechanism_ir: MechanismIR | None = None


class Rank(Session):
    candidates: Annotated[list[CandidateInput], Field(min_length=1, max_length=24)]
    details: bool = False


class Frontier(Session):
    actions: Annotated[list[ActionInput], Field(min_length=1, max_length=6)]


class Expand(Payload):
    frontier: Annotated[list[Frontier], Field(min_length=1, max_length=8)]
    width: Annotated[int, Field(ge=1, le=8)] | None = None
    search_depth: Annotated[int, Field(ge=1, le=12)] = 1


class Propose(Session):
    attempted_action: dict[str, Any] | None = None
    repair_round: Annotated[int, Field(ge=0, le=4)] = 0
    rule_ids: Annotated[list[Annotated[str, Field(max_length=96)]], Field(min_length=1, max_length=6)] | None = None
    include_rules: bool = False


class Diagnose(Session):
    submission_id: Digest | None = None


class RenderMolecule(Payload):
    smiles: Annotated[list[Annotated[str, Field(min_length=1, max_length=1800)]], Field(min_length=1, max_length=12)]
    show_atom_maps: bool = False


class ExportMechanism(Session):
    step: Annotated[int, Field(ge=1, le=24)] | None = None
    differential: bool = False


class RenderMechanism(ExportMechanism):
    draft: bool = False
    show_atom_maps: bool = False


class ValidateCDXML(Payload):
    artifact_id: Digest


SCHEMAS = {
    "parse": Parse, "classify": Question, "initialize-state": Init, "state": State,
    "enter-stage": Stage, "available-actions": Available, "replay-step": ReplayStep,
    "replay-mechanism": Replay, "validate": Validate, "audit-proton": Session, "rank": Rank,
    "expand": Expand, "diagnose": Diagnose, "check-completion": Completion,
    "propose-local-candidates": Propose, "render-molecule": RenderMolecule,
    "render": RenderMechanism, "export-cdxml": ExportMechanism, "validate-cdxml": ValidateCDXML,
}
