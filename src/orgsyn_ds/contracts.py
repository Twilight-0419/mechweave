"""The host-facing contracts contain structures, actions and stages, with no model configuration."""

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, StringConstraints, model_validator

from .engine.mechanism_ir import StepIR
from .engine.operations import Operation

VERSION = "orgsyn-ds-1.0.0"
VALIDATION_VERSION = "orgsyn-ds-validation-v1"
STATE_VERSION = "orgsyn-host-state-v1"
Smiles = Annotated[str, StringConstraints(strip_whitespace=True, min_length=1, max_length=1600)]
Digest = Annotated[str, Field(pattern=r"^[a-f0-9]{64}$")]


class Reaction(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)
    reactants: Annotated[list[Smiles], Field(min_length=1, max_length=12)]
    agents: Annotated[list[Smiles], Field(max_length=12)] = Field(default_factory=list)
    products: Annotated[list[Smiles], Field(max_length=12)] = Field(default_factory=list)
    condition_note: Annotated[str, Field(max_length=1500)] = ""
    condition_edits: Annotated[list[Smiles], Field(min_length=1, max_length=8)] | None = None
    condition_source: Literal["text", "chemdraw"] = "text"
    explicit_hydrogens: Literal["reactive", "all"] = "reactive"
    scope: Literal["full", "initial_event", "through_stage"] = "full"
    stop_stage: Annotated[int, Field(ge=1, le=8, strict=True)] | None = None

    @model_validator(mode="after")
    def check_scope(self):
        if (self.scope == "through_stage") != (self.stop_stage is not None):
            raise ValueError("An explicit stop_stage is required only for through_stage.")
        return self


class Action(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)
    stage: Annotated[int, Field(ge=1, le=8, strict=True)]
    pre_state_hash: Digest | None = None
    operation: Operation | None = None
    ir_step: StepIR | None = None

    @model_validator(mode="after")
    def matching_action(self):
        if (self.operation is None) == (self.ir_step is None):
            raise ValueError("Provide exactly one operation or ir_step.")
        if self.operation and (self.operation.stage != self.stage or
                               (self.pre_state_hash and self.operation.pre_state_hash and
                                self.pre_state_hash != self.operation.pre_state_hash)):
            raise ValueError("Conflicting operation stage or state hash.")
        if self.ir_step and self.ir_step.stage_id != self.stage:
            raise ValueError("The IR step belongs to a different stage.")
        return self


class Candidate(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)
    id: Annotated[str, Field(min_length=1, max_length=96)]
    actions: Annotated[list[Action], Field(min_length=1, max_length=24)]


class SessionJournal(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)
    version: Literal["orgsyn-host-state-v1"] = STATE_VERSION
    reaction: Reaction
    actions: Annotated[list[Action], Field(max_length=24)] = Field(default_factory=list)
    stage: Annotated[int, Field(ge=1, le=8, strict=True)]
    state_hash: Digest


class ToolIssue(ValueError):
    def __init__(self, code, message, **where):
        super().__init__(message)
        self.code = code
        self.where = where


def diagnose(error):
    from pydantic import ValidationError
    from .engine.mechanism import ReplayIssue
    from .engine.novel_experts import replay_code

    if isinstance(error, ValidationError):
        fields = error.errors(include_input=False, include_context=False, include_url=False)
        return {"code": "invalid_contract", "message": "The input does not match the tool schema.",
                "fields": fields[:8]}
    specific = getattr(error, "diagnostic", None)
    if specific:
        return specific()
    if isinstance(error, ReplayIssue):
        return {"code": replay_code(error.cause), "message": error.cause, "stage": error.stage,
                "step": error.step, "last_valid_state": error.before}
    if event := getattr(error, "event", None):
        return {key: event[key] for key in ("code", "field", "message") if key in event}
    return {"code": getattr(error, "code", "invalid_input"), "message": str(error),
            **getattr(error, "where", {}),
            **({"atom_refs": error.references} if getattr(error, "references", None) else {})}
