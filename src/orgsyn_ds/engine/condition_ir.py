"""Versioned conditions, with chemical roles independent of availability."""

import re
from typing import Literal
from unicodedata import normalize

from pydantic import BaseModel, Field


CONDITION_VERSION = "orgsyn-condition-v1"


class ConditionEvidence(BaseModel):
    source: str
    region: Literal["stage_text", "agent_structure"]
    text: str
    span: tuple[int, int] | None = None


class ConditionEvent(BaseModel):
    raw: str
    key: str | None = None
    roles: list[str] = Field(default_factory=list)
    kind: Literal["add", "workup", "remove", "light", "heat", "atmosphere", "operation", "unknown"]
    stage: int
    placement: Literal["explicit", "inferred", "single_stage", "unknown"]
    status: Literal["confirmed", "ambiguous", "unresolved"]
    available_from: int | None = None
    available_until: int | None = None
    smiles: str | None = None
    evidence: list[ConditionEvidence]


class ConditionStage(BaseModel):
    id: int
    text: str
    events: list[ConditionEvent]
    input_placeholder: str | None = None
    output_placeholder: str | None = None


class ConditionIR(BaseModel):
    version: Literal["orgsyn-condition-v1"] = CONDITION_VERSION
    original: str
    source: str
    stages: list[ConditionStage]
    conflicts: list[str] = Field(default_factory=list)

    def additions(self, stage: int):
        return [item for block in self.stages if block.id == stage for item in block.events
                if item.kind in {"add", "workup"} and item.status == "confirmed"
                and item.available_from == stage and item.smiles]


ROLE_EXPANSIONS = {
    "sodium_methoxide": ("base", "nucleophile"), "phosphorus_tribromide": ("reagent", "halogenating_reagent"),
    "aqueous_sulfuric": ("acid", "aqueous_medium"), "borohydride": ("reagent", "reductant"),
    "hypochlorite": ("oxidant", "reagent"),
}


def operation_event(raw):
    raw = normalize("NFKC", raw)
    if re.search(r"\b(?:argon|nitrogen|air|Ar|N2|O2)\b|惰性气氛|氩气|氮气", raw, re.I):
        return "atmosphere"
    if re.search(r"\b(?:remove|extract|filter off)\b|移除|萃取|滤去", raw, re.I):
        return "remove"
    if re.search(r"°|Δ|\b(?:heat|reflux|rt)\b|升温|回流", raw, re.I):
        return "heat"
    return "operation"


def build_condition_ir(context, placement):
    stages = []
    for index, stage in enumerate(context["stages"], 1):
        events = []
        for item in stage["components"]:
            kind = "light" if item["key"] == "light" else "workup" if item["role"] == "workup" else "add"
            roles = list(ROLE_EXPANSIONS.get(item["key"], (item["role"],)))
            key = "sulfuric_acid" if item["key"] == "aqueous_sulfuric" else item["key"]
            unknown_stage = len(context["stages"]) > 1 and item["sources"] == ["structure"]
            confirmed = not unknown_stage and (item["status"] == "resolved" or item["sources"] == ["structure"])
            evidence = [ConditionEvidence(source=source, text=item["label"],
                        region="agent_structure" if source == "structure" else "stage_text",
                        span=None if source == "structure" else item.get("span")) for source in item["sources"]]
            events.append(ConditionEvent(raw=item["label"], key=key, roles=roles, kind=kind, stage=index,
                          placement="unknown" if unknown_stage else placement, status="confirmed" if confirmed else "ambiguous",
                          available_from=index if confirmed and kind in {"add", "workup"} and item["smiles"] else None,
                          smiles=item["smiles"], evidence=evidence))
        for item in stage.get("operation_events", []):
            raw, span = item["text"], item["span"]
            kind = operation_event(raw)
            key = {"heat": "temperature", "atmosphere": "atmosphere", "remove": "removal"}.get(kind, "operation")
            events.append(ConditionEvent(raw=raw, key=key, kind=kind, stage=index, placement=placement,
                         status="ambiguous" if kind == "remove" else "confirmed",
                         evidence=[ConditionEvidence(source=context["source"], region="stage_text", text=raw, span=span)]))
        for raw in stage["unresolved"]:
            start = stage["text"].find(raw)
            span = (start, start + len(raw)) if start >= 0 else (0, len(stage["text"]))
            events.append(ConditionEvent(raw=raw, kind="unknown", stage=index, placement=placement, status="unresolved",
                          evidence=[ConditionEvidence(source=context["source"], region="stage_text",
                                                      text=stage["text"], span=span)]))
        stages.append(ConditionStage(id=index, text=stage["text"], events=events,
                                     input_placeholder=stage.get("input_placeholder"),
                                     output_placeholder=stage.get("output_placeholder")))
    return ConditionIR(original=context["original"], source=context["source"], stages=stages)
