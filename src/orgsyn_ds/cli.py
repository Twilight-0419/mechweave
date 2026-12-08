"""Structured local command line for the same tools exposed by MCP."""

import argparse
from base64 import b64encode
import json
from pathlib import Path
import stat
import sys

from .engine.chemdraw import MAX_UPLOAD

from .api import ToolRuntime
from .contracts import ToolIssue, VERSION, diagnose
from .schema import SCHEMAS


TOOLS = {
    "parse": ("orgsyn_parse_reaction", "Parse one reaction object, SMILES, CDXML text or CDX base64."),
    "classify": ("orgsyn_identify_reaction", "Identify family and reagent stages from a reaction object."),
    "initialize-state": ("orgsyn_initialize_state", "Initialize with a reaction object or restore an exported journal."),
    "state": ("orgsyn_get_state", "Read session_id, optional details or journal for a portable state."),
    "enter-stage": ("orgsyn_enter_stage", "Advance a saved session_id to the next allowed integer stage."),
    "available-actions": ("orgsyn_get_available_actions", "Read current atom and electronic sources using session_id."),
    "replay-step": ("orgsyn_replay_step", "Apply action to session_id. Action needs stage and a state-bound operation or StepIR."),
    "replay-mechanism": ("orgsyn_replay_mechanism", "Replay a candidate with id and actions using session_id."),
    "validate": ("orgsyn_validate_mechanism", "Check four layers using session_id, optional differential and hypothesis."),
    "audit-proton": ("orgsyn_audit_proton_transfer", "Audit explicit H transfer including current sources using session_id."),
    "rank": ("orgsyn_rank_candidates", "Compare replay-checked candidates with id and actions from a session_id."),
    "expand": ("orgsyn_expand_beam", "Expand one Beam layer. Payload: frontier [{session_id, actions}], optional width."),
    "propose-local-candidates": ("orgsyn_propose_local_candidates", "Generate and replay a few scoped local alternatives from the actual state."),
    "diagnose": ("orgsyn_diagnose_failure", "Inspect available family diagnostics using session_id; replay errors also carry attribution."),
    "check-completion": ("orgsyn_check_completion", "Check stage, terminal state, targets and local reverse consistency using session_id."),
    "render-molecule": ("orgsyn_render_molecule", "Draw one or more SMILES as a local SVG. Optional visible atom maps."),
    "render": ("orgsyn_render_mechanism", "Draw a saved replay as SVG. Optional step, visible atom maps, or marked draft."),
    "export-cdxml": ("orgsyn_export_cdxml", "Export editable CDXML from a VERIFIED replay, optionally for one step."),
    "validate-cdxml": ("orgsyn_validate_cdxml", "Recheck a stored CDXML export against its replay using artifact_id."),
}


def read_input(filename, limit):
    if filename == "-":
        data = sys.stdin.buffer.read(limit + 1)
    else:
        path = Path(filename).expanduser().resolve()
        if {part.casefold() for part in path.parts} & {"private", "reference_answers", "benchmark_reference_review"}:
            raise ToolIssue("restricted_input_source", "Supply only the question or a candidate you authored.")
        if not stat.S_ISREG(path.stat().st_mode):
            raise ToolIssue("restricted_input_source", "The CLI input must be a regular file.")
        with path.open("rb") as reader:
            data = reader.read(limit + 1)
    if len(data) > limit:
        raise ToolIssue("input_size", "The input file exceeds the command limit.")
    return data


def main():
    parser = argparse.ArgumentParser(prog="orgsyn-ds", description=__doc__)
    parser.add_argument("--version", action="version", version=VERSION)
    commands = parser.add_subparsers(dest="command", required=True)
    schema = commands.add_parser("schema", help="Show the published JSON input schema for one tool.")
    schema.add_argument("tool", choices=TOOLS)
    for name, (_, help_text) in TOOLS.items():
        cmd = commands.add_parser(name, help=help_text)
        source = cmd.add_mutually_exclusive_group()
        source.add_argument("--input", metavar="JSON", help="Read JSON from a file or from '-' for stdin.")
        if name == "parse":
            source.add_argument("--smiles")
            source.add_argument("--cdxml", metavar="FILE")
            source.add_argument("--cdx", metavar="FILE")
            cmd.add_argument("--condition-note", default="")
    args = parser.parse_args()
    if args.command == "schema":
        print(json.dumps(SCHEMAS[args.tool].model_json_schema(), ensure_ascii=True))
        return 0
    try:
        if args.command == "parse" and (args.smiles is not None or args.cdxml or args.cdx):
            payload = {"condition_note": args.condition_note}
            if args.smiles is not None:
                payload["smiles"] = args.smiles
            elif args.cdxml:
                payload["cdxml"] = read_input(args.cdxml, MAX_UPLOAD).decode("utf-8-sig")
            else:
                payload["cdx_base64"] = b64encode(read_input(args.cdx, MAX_UPLOAD)).decode("ascii")
        else:
            payload = json.loads(read_input(args.input or "-", 3 * 1024 * 1024).decode("utf-8-sig"))
        if not isinstance(payload, dict):
            raise ToolIssue("invalid_contract", "The tool payload must be a JSON object.")
        envelope = ToolRuntime().execute(args.command, payload, channel="cli")
    except (ValueError, OSError) as error:
        envelope = {"ok": False, "error": diagnose(error), "tool_version": VERSION}
    print(json.dumps(envelope, ensure_ascii=True))
    return 0 if envelope["ok"] else 2


if __name__ == "__main__":
    sys.exit(main())
