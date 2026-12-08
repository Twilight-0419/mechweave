"""Local MCP stdio adapter. All arguments are JSON and all execution is local."""

from typing import Any

from .api import ToolRuntime
from .cli import TOOLS
from .schema import SCHEMAS


# (read only, destructive, idempotent, open world), scoped to MCP stdio.
# Parsing uses a temporary ChemDraw input file. The remaining writes publish
# immutable local records. Pure reads do not emit per-call audit files.
TOOL_BEHAVIOR = {
    "parse": (False, False, True, False),
    "classify": (True, False, True, False),
    "initialize-state": (False, False, True, False),
    "state": (True, False, True, False),
    "enter-stage": (False, False, True, False),
    "available-actions": (True, False, True, False),
    "replay-step": (False, False, True, False),
    "replay-mechanism": (False, False, True, False),
    "validate": (True, False, True, False),
    "audit-proton": (True, False, True, False),
    "rank": (False, False, True, False),
    "expand": (False, False, True, False),
    "propose-local-candidates": (False, False, True, False),
    "diagnose": (True, False, True, False),
    "check-completion": (True, False, True, False),
    "render-molecule": (False, False, True, False),
    "render": (False, False, True, False),
    "export-cdxml": (False, False, True, False),
    "validate-cdxml": (True, False, True, False),
}


def create_server(runtime=None):
    from mcp.server.fastmcp import FastMCP
    from mcp.types import ToolAnnotations

    service = runtime or ToolRuntime()
    server = FastMCP("OrgSyn-DS", instructions=(
        "Plan the whole organic mechanism and submit it once with replay-mechanism. "
        "The engine binds omitted future state hashes. Inspect local sources or alternatives on an evidenced failure. "
        "The tools use no RAG or model calls. A successful replay is not a determination of chemical plausibility. "
        "Finish the written answer first. When the user requests a figure, reuse the replay session ID. "
        "Formal SVG and CDXML require VERIFIED. An explicitly requested draft SVG is marked unverified."
    ))

    def register(command, name, description):
        def run(payload: dict[str, Any]) -> dict[str, Any]:
            data = payload if isinstance(payload, dict) else payload.model_dump(mode="json", exclude_none=True, exclude_unset=True)
            return service.execute(command, data, channel="mcp")
        run.__annotations__["payload"] = SCHEMAS[command]
        read_only, destructive, idempotent, open_world = TOOL_BEHAVIOR[command]
        server.tool(name=name, description=description, annotations=ToolAnnotations(
            readOnlyHint=read_only, destructiveHint=destructive, idempotentHint=idempotent, openWorldHint=open_world,
        ))(run)

    for command, (name, description) in TOOLS.items():
        register(command, name, description)
    return server


def main():
    from rdkit import rdBase

    rdBase.DisableLog("rdApp.*")
    try:
        server = create_server()
    except ModuleNotFoundError as error:
        if error.name != "mcp":
            raise
        raise SystemExit("Install the orgsyn-ds[mcp] extra to use this adapter.") from error
    server.run(transport="stdio")


if __name__ == "__main__":
    main()
