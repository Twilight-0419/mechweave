"""Model-free tests adapted from host contract checks, using original fixtures."""

from copy import deepcopy
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from orgsyn_ds.api import ToolRuntime
from orgsyn_ds.engine.chemistry import parse_smiles
from orgsyn_ds.rendering import parse_document
from orgsyn_ds.contracts import ToolIssue

from examples.render_demo import prepare, replay


class RuntimeContracts(TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory()))
        self.runtime = ToolRuntime(self.root / "first", full_audit=True)

    def call(self, name, **payload):
        result = self.runtime.execute(name, payload, channel="mcp")
        self.assertTrue(result["ok"], result)
        return result["result"]

    def error(self, name, code, **payload):
        result = self.runtime.execute(name, payload, channel="mcp")
        self.assertFalse(result["ok"], result)
        self.assertEqual(result["error"]["code"], code)

    def test_read_only_mcp_queries_and_local_audit_opt_in(self):
        result = self.call("classify", reaction={"reactants": ["CCO"]})
        self.assertEqual(result["classification"], "GENERAL_MECHANISM")
        self.assertFalse(self.runtime.directory.exists())
        started = self.call("initialize-state", reaction={"reactants": ["CCO"]})
        files = set(self.runtime.directory.rglob("*"))
        for name in ("state", "available-actions", "audit-proton", "check-completion", "validate", "diagnose"):
            self.call(name, session_id=started["session_id"])
        self.assertEqual(files, set(self.runtime.directory.rglob("*")))
        local = self.runtime.execute("state", {"session_id": started["session_id"]})
        log = self.runtime.directory / "audit" / (local["call_id"] + ".json")
        self.assertIn("input", json.loads(log.read_bytes()))

    def test_parse_maps_replay_and_checkpoint(self):
        parsed = self.call("parse", smiles="[13CH3]CCCl>[OH-]>")
        self.assertEqual(parsed["reactions"][0]["reaction"]["products"], [])
        initial, actions = prepare(self.runtime)
        first = self.call("state", session_id=initial)
        available = self.call("available-actions", session_id=initial)
        moves = actions[0]["ir_step"]["electron_flow"]
        origin_bond = set(moves[1]["source"]["atoms"])
        self.assertTrue(any(set(row[:2]) == origin_bond for row in available["bonds"]))
        one = self.call("replay-step", session_id=initial, action={**actions[0], "pre_state_hash": first["state_hash"]})
        self.assertEqual(one["step"]["pre_state_hash"], first["state_hash"])
        self.assertEqual(one["step"]["post_state_hash"], one["state_hash"])
        before = parse_smiles(first["mapped_smiles"])
        after = parse_smiles(one["mapped_smiles"])
        self.assertEqual({a.GetAtomMapNum() for a in before.GetAtoms()}, {a.GetAtomMapNum() for a in after.GetAtoms()})
        self.assertEqual(sorted(a.GetFormalCharge() for a in after.GetAtoms() if a.GetFormalCharge()), [-1, 1])
        journal = self.call("state", session_id=one["session_id"], journal=True)["journal"]
        self.assertEqual(self.call("initialize-state", journal=journal)["session_id"], one["session_id"])
        self.error("initialize-state", "state_hash_mismatch", journal={**journal, "state_hash": "a" * 64})
        self.assertEqual(self.call("state", session_id=initial)["steps"], 0)

    def test_wrong_source_and_valence_never_change_parent(self):
        initial, actions = prepare(self.runtime)
        first = self.call("state", session_id=initial)
        absent = deepcopy(actions[0])
        absent["ir_step"]["electron_flow"][0]["source"]["atoms"] = [999]
        intermediate = self.call("replay-step", session_id=initial, action={
            **actions[0], "pre_state_hash": first["state_hash"],
        })
        missing_departure = deepcopy(actions[1])
        missing_departure["ir_step"]["electron_flow"].pop()
        for state, action in (({**first, "session_id": initial}, absent), (intermediate, missing_departure)):
            entry = self.runtime.execute("replay-step", {
                "session_id": state["session_id"], "action": {**action, "pre_state_hash": state["state_hash"]},
            }, channel="mcp")
            self.assertFalse(entry["ok"], entry)
            self.assertNotEqual(entry["error"]["code"], "invalid_contract")
        self.error("replay-step", "stale_state", session_id=initial,
                   action={**actions[0], "pre_state_hash": "a" * 64})
        self.assertEqual(self.call("state", session_id=initial)["state_hash"], first["state_hash"])

    def test_phase_inventory_keeps_future_atoms_unavailable(self):
        initial = self.call("initialize-state", reaction={
            "reactants": ["CC=O"], "condition_note": "1) MeOH; 2) NaOH",
        }, details=True)
        self.assertEqual(initial["remaining_stages"], [2])
        upcoming = parse_smiles(initial["stage_inventory"][1][0]["mapped_smiles"]).GetAtomWithIdx(0).GetAtomMapNum()
        active = {a.GetAtomMapNum() for a in parse_smiles(initial["mapped_smiles"]).GetAtoms()}
        self.assertNotIn(upcoming, active)
        self.error("enter-stage", "phase_incomplete", session_id=initial["session_id"], stage=2)

    def test_candidate_versions_and_runtime_isolation(self):
        initial, actions = prepare(self.runtime)
        complete, compact = replay(self.runtime, initial, actions)
        payload = {"session_id": initial, "candidate": {"id": "public-primary-alcohol-demo", "actions": actions}}
        self.assertEqual(self.call("replay-mechanism", **payload)["submission_id"], compact["submission_id"])
        detailed = self.call("replay-mechanism", details=True, **payload)
        self.assertNotEqual(compact["submission_id"], detailed["submission_id"])
        self.assertEqual(self.call("diagnose", session_id=initial, submission_id=compact["submission_id"])["status"],
                         "VERIFIED")
        self.error("diagnose", "submission_state_mismatch", session_id=complete, submission_id=compact["submission_id"])
        other = ToolRuntime(self.root / "second")
        self.assertEqual(other.execute("state", {"session_id": complete}, channel="mcp")["error"]["code"],
                         "session_not_found")
        entry = self.runtime.store.path("candidates", compact["submission_id"] + ".json")
        entry.write_text("{}", encoding="utf-8")
        self.error("diagnose", "submission_integrity", session_id=initial, submission_id=compact["submission_id"])

    def test_storage_rejects_untrusted_paths_links_and_collisions(self):
        self.error("state", "invalid_contract", session_id="../outside")
        marker = self.root / "outside"
        marker.write_bytes(b"unchanged")
        identity = "a" * 64
        sessions = self.runtime.directory / "sessions"
        sessions.mkdir(parents=True)
        os.link(marker, sessions / (identity + ".json"))
        self.error("state", "unsafe_storage_path", session_id=identity)
        self.assertEqual(marker.read_bytes(), b"unchanged")
        path = self.runtime.store.path("sessions", "b" * 64 + ".json")
        path.write_bytes(b"existing")
        with self.assertRaisesRegex(ToolIssue, "different contents"):
            self.runtime.store.write("sessions", path.name, b"replacement")
        self.assertEqual(path.read_bytes(), b"existing")

    def test_linked_export_directory_is_rejected(self):
        external = self.root / "external"
        external.mkdir()
        self.runtime.directory.mkdir()
        try:
            (self.runtime.directory / "exports").symlink_to(external, target_is_directory=True)
        except OSError:
            self.skipTest("This account cannot create directory symbolic links.")
        self.error("render-molecule", "unsafe_storage_path", smiles=["CCO"])
        self.assertEqual(list(external.iterdir()), [])

    def test_input_limits_and_active_svg_rejection(self):
        self.error("parse", "invalid_contract", smiles="C" * 13000)
        self.error("classify", "atom_limit", reaction={"reactants": ["C" * 241]})
        self.error("parse", "invalid_contract", cdxml="x" * (2 * 1024 * 1024 + 1))
        self.error("parse", "invalid_input", cdxml="<CDXML>" + "<group>" * 50 + "</group>" * 50 + "</CDXML>")
        self.error("parse", "invalid_input", cdxml="<!DOCTYPE CDXML [<!ENTITY sample 'local'>]><CDXML>&sample;</CDXML>")
        with self.assertRaisesRegex(ToolIssue, "unsupported element"):
            parse_document(b'<svg xmlns="http://www.w3.org/2000/svg"><script/></svg>',
                           "{http://www.w3.org/2000/svg}svg")
