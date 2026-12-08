"""A model-free Python service shared by CLI and MCP."""

from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import re
from uuid import uuid4

from .engine.codex_chem import COMMIT
from .engine.chemistry import parse_smiles
from .engine.mechanism_ir import MechanismIR
from rdkit import Chem, rdBase

from .contracts import Action, Reaction, SessionJournal, ToolIssue, VALIDATION_VERSION, VERSION, diagnose
from .candidates import REGISTRY, propose_local_candidates
from .rendering import RenderStore
from .search import expand, rank_candidates
from .schema import SCHEMAS, bound_payload
from .settings import Settings
from .storage import LocalStore
from .state import available_actions, identify, parse_reaction, restore, start
from .validation import completion, diagnose_candidate, proton_report, validate


def encode(obj):
    return json.dumps(obj, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def endpoint_hypothesis(value):
    if value is None:
        return ()
    if not isinstance(value, (list, tuple)) or len(value) > 12 or any(
            not isinstance(s, str) or not s.strip() or len(s) > 1600 for s in value):
        raise ToolIssue("invalid_hypothesis", "Supply predicted products as 0–12 SMILES.")
    return value


class ToolRuntime:
    """The work directory is operator configuration, never a tool argument."""

    def __init__(self, directory=None, *, full_audit=None, settings=None):
        self.store = LocalStore(directory or os.environ.get("ORGSYN_DS_SESSION_DIR") or Path.home() / ".orgsyn-ds")
        self.directory = self.store.root
        self.full_audit = (os.environ.get("ORGSYN_DS_LOG_PAYLOADS") == "1" if full_audit is None else full_audit)
        config = os.environ.get("ORGSYN_DS_CONFIG")
        if settings is None and config:
            with Path(config).open("rb") as source:
                data = source.read(16385)
            if len(data) > 16384:
                raise ToolIssue("config_size", "The operator settings file exceeds 16 KiB.")
            settings = Settings.model_validate_json(data)
        self.settings = settings or Settings()

    def save(self, lane, *, details=False):
        data = encode(lane.journal().model_dump(mode="json")).encode()
        identity = sha256(data).hexdigest()
        self.store.write("sessions", f"{identity}.json", data)
        return {"session_id": identity, **lane.describe(details=details)}

    def load(self, session_id):
        if not isinstance(session_id, str) or re.fullmatch(r"[a-f0-9]{64}", session_id) is None:
            raise ToolIssue("invalid_session_id", "Use the session ID returned by a state tool.")
        try:
            data = self.store.read("sessions", f"{session_id}.json")
        except FileNotFoundError as error:
            raise ToolIssue("session_not_found", "The session is not in this runtime's state directory.") from error
        if sha256(data).hexdigest() != session_id:
            raise ToolIssue("session_integrity", "The journal does not match its content ID.")
        return restore(SessionJournal.model_validate_json(data))

    def get_state(self, session_id, *, details=False, journal=False):
        lane = self.load(session_id)
        return {"session_id": session_id, **lane.describe(details=details),
                **({"journal": lane.journal().model_dump(mode="json")} if journal else {})}

    def initialize(self, *, reaction=None, journal=None, details=False):
        if (reaction is None) == (journal is None):
            raise ToolIssue("state_source", "Provide either a parsed reaction or an exported state journal.")
        lane = restore(SessionJournal.model_validate(journal)) if journal is not None else start(Reaction.model_validate(reaction))
        return {**self.save(lane, details=details), "limits": self.settings.model_dump()}

    def enter_stage(self, session_id, stage):
        if type(stage) is not int:
            raise ToolIssue("invalid_stage", "Use an integer stage number.")
        lane = self.load(session_id)
        lane.advance(stage)
        return self.save(lane)

    def replay_step(self, session_id, action):
        from .state import perform

        lane = self.load(session_id)
        try:
            successor = perform(lane, Action.model_validate(action), require_binding=True)
        except (ValueError, RuntimeError) as error:
            attempt = action.get("operation") if isinstance(action, dict) else None
            attribution = diagnose_candidate(lane, error, attempt if isinstance(attempt, dict) else None)
            diagnostic = attribution.pop("error")
            raise ToolIssue(diagnostic.pop("code"), diagnostic.pop("message"), **diagnostic,
                            attribution=attribution) from error
        return {**self.save(successor), "step": successor.records[-1]}

    def submission(self, session, body, result=None):
        entry = {"source": "host_submission", "parent_session_id": session, "candidate": body}
        if result is not None:
            entry["result"] = result
        data = encode(entry).encode()
        identity = sha256(data).hexdigest()
        self.store.write("candidates", f"{identity}.json", data)
        return identity

    def present_candidate(self, row, *, details=False):
        if lane := row.pop("lane", None):
            row["state"] = self.save(lane)
        if last := row.pop("last_valid_lane", None):
            row["last_valid"] = self.save(last)
        if not details and "validation" in row:
            row["validation"] = compact_validation(row["validation"])
        return row

    def rank(self, session_id, candidates, *, details=False):
        ranked = rank_candidates(self.load(session_id), candidates)
        return {"candidates": [self.present_candidate(row, details=details) for row in ranked],
                "submission_ids": [self.submission(session_id, raw) for raw in candidates]}

    def replay_mechanism(self, session_id, candidate=None, *, mechanism_ir=None, details=False,
                         hypothesis=None, differential=False):
        if (candidate is None) == (mechanism_ir is None):
            raise ToolIssue("candidate_source", "Provide one action candidate or a Mechanism IR.")
        original = {"mechanism_ir": mechanism_ir} if mechanism_ir is not None else candidate
        lane = self.load(session_id)
        if mechanism_ir is not None:
            ir = MechanismIR.model_validate(mechanism_ir)
            ready = lane.state.ready

            def mapped_side(smiles):
                return Chem.MolToSmiles(parse_smiles(smiles)) if smiles else ""

            for phase in ir.stages:
                position = phase.stage_id
                if position not in lane.phases:
                    raise ToolIssue("phase_inventory_mismatch", f"Stage {position} is absent from the question.")
                planned = ".".join(row["mapped_smiles"] for row in ready.stages[position - 1])
                if (mapped_side(phase.added_species) != mapped_side(planned)
                        or sorted(phase.removed_maps) != sorted(ready.withdrawn_atoms.get(position, ()))):
                    raise ToolIssue("phase_inventory_mismatch", "The IR additions or withdrawals differ from the session.",
                                    stage=position)
            candidate = {"id": ir.candidate_id, "actions": [{"stage": step.stage_id, "ir_step": step.model_dump(mode="json")}
                                                           for stage in ir.stages for step in stage.steps]}
        result, = rank_candidates(lane, [candidate])
        if lane := result.get("lane"):
            if hypothesis is not None or differential:
                result["validation"] = validate(lane, hypothesis=endpoint_hypothesis(hypothesis), differential=differential)
                result["status"] = result["validation"]["status"]
            result["intermediates"] = [{"step": s["step"], "stage": s["stage"], "after": s["after"],
                                        "post_state_hash": s["post_state_hash"]} for s in lane.records]
            if details:
                result.update(steps=lane.records, mechanism_ir=lane.ir(result["id"]).model_dump(mode="json"))
        self.present_candidate(result, details=details)
        result["submission_id"] = self.submission(session_id, original, result)
        return result

    def expand(self, frontier, width=None, search_depth=1):
        if not 1 <= search_depth <= self.settings.max_search_depth:
            raise ToolIssue("search_depth_limit", "This expansion exceeds the configured search depth.")
        width = width if width is not None else self.settings.beam_width
        if not 1 <= width <= self.settings.beam_width:
            raise ToolIssue("beam_width_limit", "Use a width within the configured Beam limit.")
        inputs = [(self.load(row["session_id"]), row["actions"]) for row in frontier]
        kept, audit = expand(inputs, width=width)
        return {"frontier": [self.save(lane) for lane in kept], "search": {**audit, "depth": search_depth}}

    def propose(self, session_id, *, attempted_action=None, repair_round=0, rule_ids=None, include_rules=False):
        proposals, rejected = propose_local_candidates(self.load(session_id), settings=self.settings,
                                                       attempted_action=attempted_action, repair_round=repair_round,
                                                       rule_ids=rule_ids)
        for proposal in proposals:
            proposal["source"] = "deterministic_local_rule"
            proposal["successor"] = self.save(proposal.pop("lane"))
            data = encode(proposal).encode()
            self.store.write("generated", f"{sha256(data).hexdigest()}.json", data)
        return {"candidates": proposals, "rejected": rejected, "limits": self.settings.model_dump(),
                **({"rules": [r.describe() for r in REGISTRY]} if include_rules else {})}

    def execute(self, tool, payload, *, channel="python"):
        call_id = uuid4().hex
        request = None
        try:
            if tool in SCHEMAS:
                validated = SCHEMAS[tool].model_validate(payload)
                if channel != "mcp":
                    request = encode(payload)
                payload = validated.model_dump(mode="json", exclude_none=True, exclude_unset=True)
            else:
                bound_payload(payload)
            result = self._route(tool, payload)
            envelope = {"ok": True, "result": result}
        except OSError:
            envelope = {"ok": False, "error": {"code": "storage_unavailable", "message": "Local operation failed."}}
        except (ValueError, RuntimeError, TypeError, KeyError) as error:
            envelope = {"ok": False, "error": diagnose(error)}
        if channel == "mcp":
            return {**envelope, "call_id": call_id, "tool_version": VERSION}
        response = encode(envelope)
        metadata = {"call_id": call_id, "tool": tool, "tool_version": VERSION, "host_channel": channel,
                    "at_utc": datetime.now(timezone.utc).isoformat(), "rag_enabled": self.settings.rag_enabled,
                    "run_config": self.settings.model_dump(),
                    "validation_version": VALIDATION_VERSION, "differential_commit": COMMIT,
                    "rdkit_version": rdBase.rdkitVersion, "internal_model_calls": 0, "ok": envelope["ok"],
                    "input_sha256": sha256(request.encode()).hexdigest() if request is not None else None,
                    "output_sha256": sha256(response.encode()).hexdigest()}
        if self.full_audit and request is not None:
            metadata.update(input=payload, output=envelope)
        if not envelope["ok"]:
            metadata["failure_code"] = envelope["error"]["code"]
        try:
            self.store.write("audit", f"{call_id}.json", encode(metadata).encode())
        except (OSError, ToolIssue):
            return {"ok": False, "call_id": call_id, "error": {"code": "audit_write_failed",
                                                               "message": "Could not save the local audit record."}}
        return {**envelope, "call_id": call_id, "tool_version": VERSION}

    def _route(self, tool, payload):
        if tool in {"render-molecule", "render", "export-cdxml", "validate-cdxml"}:
            exports = RenderStore(self.store, self.load)
            if tool == "render-molecule":
                return exports.molecule(**payload)
            if tool == "validate-cdxml":
                return exports.validate_cdxml(**payload)
            return exports.mechanism(**payload, format="cdxml" if tool == "export-cdxml" else "svg")
        if tool == "parse":
            problems = parse_reaction(**payload)
            return {"reactions": [{"reaction": x.model_dump(mode="json"), **identify(x)} for x in problems]}
        if tool == "classify":
            return identify(Reaction.model_validate(payload["reaction"]))
        if tool == "retrieve":
            raise ToolIssue("rag_disabled", "Research retrieval is outside OrgSyn-DS.")
        handlers = {"initialize-state": self.initialize, "state": self.get_state, "enter-stage": self.enter_stage,
                    "replay-step": self.replay_step, "replay-mechanism": self.replay_mechanism,
                    "rank": self.rank, "expand": self.expand, "propose-local-candidates": self.propose}
        if tool in handlers:
            return handlers[tool](**payload)
        if tool not in {"available-actions", "audit-proton", "diagnose", "check-completion", "validate"}:
            raise ToolIssue("unknown_tool", f"Unknown OrgSyn tool: {tool}")
        lane = self.load(payload["session_id"])
        if tool == "available-actions":
            actions = available_actions(lane)
            actions["scope"] = "Structurally available endpoints, conditional on the full chemical step."
            if payload.get("atom_ids"):
                atoms = set(payload["atom_ids"])
                actions["atoms"] = [a for a in actions["atoms"] if a["atom_map"] in atoms]
                actions["bonds"] = [b for b in actions["bonds"] if atoms.intersection(b[:2])]
                actions["sources"] = [s for s in actions["sources"] if atoms.intersection(s["atom_maps"])]
            return actions
        if tool == "audit-proton":
            return {"steps": proton_report(lane)}
        if tool == "diagnose":
            if identity := payload.get("submission_id"):
                if not re.fullmatch(r"[a-f0-9]{64}", identity):
                    raise ToolIssue("invalid_submission_id", "Use the submitted ID returned by replay-mechanism.")
                try:
                    raw = self.store.read("candidates", f"{identity}.json")
                except FileNotFoundError as error:
                    raise ToolIssue("submission_not_found", "The submission is not in this runtime.") from error
                if sha256(raw).hexdigest() != identity:
                    raise ToolIssue("submission_integrity", "The submission does not match its content ID.")
                data = json.loads(raw)
                if data["parent_session_id"] != payload["session_id"]:
                    raise ToolIssue("submission_state_mismatch", "Use the original parent session for this submission.")
                result = data.get("result", {})
                return {k: result[k] for k in ("status", "failed_layer", "diagnostic", "last_valid", "validation") if k in result}
            return diagnose_candidate(lane)
        hypothesis = endpoint_hypothesis(payload.get("hypothesis"))
        if tool == "check-completion":
            return completion(lane, hypothesis=hypothesis)
        report = validate(lane, hypothesis=hypothesis, differential=bool(payload.get("differential")))
        return report if payload.get("details") else compact_validation(report)


def compact_validation(report):
    layers = report["four_layers"]
    chemistry = layers["chemistry"]
    steps = [{k: row[k] for k in ("step", "stage", "status")} for row in chemistry["steps"]]
    findings = [row for row in chemistry["steps"] if row["status"] != "VALID"][:2]
    end = layers["completion"].copy()
    if end.get("differential"):
        end["differential"] = {k: end["differential"].get(k) for k in ("status", "first_issue", "reason")}
    if end.get("reverse"):
        end["reverse"] = {k: end["reverse"].get(k) for k in ("status", "target_identity", "inverse_delta_verified")}
    return {**report, "four_layers": {**layers, "chemistry": {"steps": steps, "findings": findings, "family": chemistry["family"]},
                                     "completion": end}}
