"""Conservative engineering limits, not experimentally tuned."""

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field


class Settings(BaseModel):
    model_config = ConfigDict(extra="forbid", frozen=True)
    rag_enabled: Literal[False] = False
    max_candidates: Annotated[int, Field(ge=1, le=12, strict=True)] = 5
    max_candidates_per_rule: Annotated[int, Field(ge=1, le=6, strict=True)] = 3
    beam_width: Annotated[int, Field(ge=1, le=8, strict=True)] = 3
    max_search_depth: Annotated[int, Field(ge=1, le=12, strict=True)] = 4
    max_repair_rounds: Annotated[int, Field(ge=0, le=4, strict=True)] = 2
