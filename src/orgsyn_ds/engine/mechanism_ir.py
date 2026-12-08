"""Versioned interchange between authored or proposed electron flow and independent execution."""

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator


IR_VERSION = "orgsyn-mechanism-v1"
PositiveID = Annotated[int, Field(gt=0, strict=True)]


class ArrowEnd(BaseModel):
    kind: Literal["lone_pair", "bond", "atom"]
    atoms: Annotated[list[PositiveID], Field(min_length=1, max_length=2)]


class ModelArrow(BaseModel):
    electrons: Literal[2]
    source: ArrowEnd
    target: ArrowEnd


class StepIR(BaseModel):
    model_config = ConfigDict(extra="forbid")
    step_id: PositiveID
    stage_id: PositiveID
    electron_flow: Annotated[tuple[ModelArrow, ...], Field(min_length=1, max_length=12)]
    title: Annotated[str, Field(max_length=300)] = ""
    explanation: Annotated[str, Field(max_length=5000)] = ""
    kekulize: bool = False
    diels_stereo: dict | None = None
    sn2_stereo: tuple[int, int, int] | None = None
    e_alkene: tuple[int, int, int, int] | None = None
    z_alkene: tuple[int, int, int, int] | None = None
    oxime_fragmentation: tuple[int, int, int, int] | None = None
    coordination: str | None = None


class StageIR(BaseModel):
    stage_id: Annotated[PositiveID, Field(le=8)]
    added_species: Annotated[str, Field(max_length=12000)] = ""
    removed_maps: Annotated[tuple[PositiveID, ...], Field(max_length=512)] = ()
    steps: Annotated[tuple[StepIR, ...], Field(min_length=1, max_length=24)]


class MechanismIR(BaseModel):
    version: Literal["orgsyn-mechanism-v1"] = IR_VERSION
    candidate_id: Annotated[str, Field(min_length=1, max_length=96)]
    origin: Literal["template", "expert_template", "expert_open"]
    stages: Annotated[tuple[StageIR, ...], Field(min_length=1, max_length=8)]
    evidence_ids: tuple[str, ...] = ()
    assumptions: tuple[str, ...] = ()
    missing_information: tuple[str, ...] = ()

    @model_validator(mode="after")
    def ordered(self):
        stages = [stage.stage_id for stage in self.stages]
        steps = [step.step_id for stage in self.stages for step in stage.steps]
        if len(steps) > 24 or stages != sorted(set(stages)) or steps != list(range(1, len(steps) + 1)):
            raise ValueError("IR needs ordered stages and consecutive step IDs.")
        if any(step.stage_id != stage.stage_id for stage in self.stages for step in stage.steps):
            raise ValueError("An IR step cannot refer to a different stage inventory.")
        return self


def case_to_ir(case, *, origin="template"):
    stages = []
    ordinal = 0
    extensions = {"kekulize", "coordination", "diels_stereo", "sn2_stereo", "e_alkene", "z_alkene", "oxime_fragmentation"}
    for stage_id, stage in enumerate(case["stages"], 1):
        steps = []
        for entry in stage["steps"]:
            ordinal += 1
            steps.append(StepIR(step_id=ordinal, stage_id=stage_id, electron_flow=entry["arrows"],
                                title=entry.get("title", ""), explanation=entry["explanation"],
                                **{key: entry[key] for key in extensions & entry.keys()}))
        stages.append(StageIR(stage_id=stage_id, added_species=stage["add_smiles"], steps=steps))
    return MechanismIR(candidate_id=case.get("id", "reference"), origin=origin, stages=stages,
                       evidence_ids=tuple(case.get("evidence_ids", ())), assumptions=tuple(case.get("assumptions", ())))
