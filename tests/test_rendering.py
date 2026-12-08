"""Offline rendering checks with original, hand-authored structure fixtures."""

import asyncio
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree as ET

from orgsyn_ds.api import ToolRuntime
from orgsyn_ds.engine.chemistry import canonical_side, parse_smiles
from orgsyn_ds.engine.mechanism_renderer import render_mechanism
from orgsyn_ds.rendering import audit_cdxml

from examples.render_demo import QUESTION, action, call, move, prepare, replay


class RenderTest(unittest.TestCase):
    def setUp(self):
        work = self.enterContext(TemporaryDirectory())
        self.runtime = ToolRuntime(work)
        self.initial, self.actions = prepare(self.runtime)
        self.trajectory, result = replay(self.runtime, self.initial, self.actions)
        self.assertEqual(result["status"], "VERIFIED")

    def svg(self, **options):
        return call(self.runtime, "render", session_id=self.trajectory, **options)

    def native(self):
        package = call(self.runtime, "export-cdxml", session_id=self.trajectory)
        self.assertEqual(package["validation_status"], "VERIFIED")
        return package, Path(package["path"])

    def test_molecule_step_and_whole_svg_are_local_and_deterministic(self):
        result = call(self.runtime, "render-molecule", smiles=["[13CH3][C@@H](F)Cl", "[K+]"], show_atom_maps=True)
        svg = ET.parse(result["path"]).getroot()
        self.assertTrue(svg.tag.endswith("svg"))
        self.assertIn("+", "".join(svg.itertext()))
        one = self.svg(step=2, show_atom_maps=True)
        full = self.svg()
        self.assertEqual(one["covered_steps"], [2])
        self.assertEqual(one["readback"]["electron_arrows"], 2)
        self.assertEqual(full["readback"]["electron_arrows"], 4)
        self.assertEqual(full["artifact_id"], self.svg()["artifact_id"])
        self.assertFalse({"content", "replayed_steps", "atlas"} & full.keys())

    def test_native_readback_and_legacy_cdxml_input(self):
        package, path = self.native()
        root = ET.parse(path).getroot()
        self.assertEqual(len(root.findall(".//step")), 2)
        self.assertEqual(len(root.findall(".//arrow[@AngularSize]")), 4)
        self.assertTrue(any("Wedge" in b.get("Display", "") for b in root.iter("b")))
        self.assertTrue(root.findall(".//n[@Charge='-1']"))
        self.assertTrue(root.findall(".//n[@Isotope='13']"))
        self.assertTrue(all(step.get("ReactionStepAtomMap") for step in root.iter("step")))
        self.assertEqual(call(self.runtime, "validate-cdxml", artifact_id=package["artifact_id"])["readback"],
                         package["readback"])
        parsed = call(self.runtime, "parse", cdxml=path.read_text(encoding="utf-8"))["reactions"]
        self.assertEqual(len(parsed), 2)
        self.assertIn(canonical_side(QUESTION["products"]),
                      [canonical_side([s]) for s in parsed[-1]["reaction"]["products"]])

    def test_readback_rejects_corrupt_xml_moved_arrows_bonds_and_labels(self):
        package, path = self.native()
        intact = path.read_bytes()

        def edit(tag, mutate):
            root = ET.fromstring(intact)
            mutate(root.find(tag))
            path.write_bytes(ET.tostring(root))
            return self.runtime.execute("validate-cdxml", {"artifact_id": package["artifact_id"]})["error"]

        self.assertEqual(edit(".//arrow[@AngularSize]", lambda a: a.set("Head3D", "12 12 0"))["field"],
                         "electron_arrow_geometry_or_endpoints")
        self.assertEqual(edit(".//b", lambda a: a.set("Order", "3"))["code"], "cdxml_roundtrip_mismatch")
        self.assertEqual(edit(".//n[@Charge='-1']", lambda a: a.set("Charge", "0"))["code"],
                         "cdxml_roundtrip_mismatch")
        self.assertEqual(edit(".//t/s", lambda a: setattr(a, "text", "Changed caption"))["field"], "step_text")
        path.write_bytes(b"<CDXML><page")
        error = self.runtime.execute("validate-cdxml", {"artifact_id": package["artifact_id"]})["error"]
        self.assertEqual(error["code"], "invalid_cdxml")

    def test_partial_replay_has_marked_draft_only(self):
        partial, result = replay(self.runtime, self.initial, self.actions[:1])
        self.assertNotEqual(result["status"], "VERIFIED")
        rejected = self.runtime.execute("export-cdxml", {"session_id": partial})
        self.assertEqual(rejected["error"]["code"], "export_gate")
        rejected = self.runtime.execute("render", {"session_id": partial})
        self.assertEqual(rejected["error"]["code"], "mechanism_unverified")
        draft = call(self.runtime, "render", session_id=partial, draft=True)
        self.assertEqual(draft["delivery_status"], "DRAFT")
        self.assertIn("UNVERIFIED DRAFT", Path(draft["path"]).read_text(encoding="utf-8"))
        self.assertEqual(self.runtime.execute("render", {"session_id": self.trajectory, "step": 4})["error"]["code"],
                         "render_step_unavailable")

    def test_multi_page_layout_retains_bound_steps_and_electron_arrows(self):
        lane = self.runtime.load(self.trajectory)
        # Repeat the panel solely to stress layout and page coordinate resets.
        rows = [{**lane.records[i % 2], "step": i + 1} for i in range(18)]
        cdxml, svg, atlas = render_mechanism(rows, lane.context)
        report = audit_cdxml(cdxml.encode(), rows, atlas)
        self.assertGreater(report["pages"], 1)
        self.assertEqual(report["electron_arrows"], 36)
        self.assertIn('data-step="18"', svg)

    def test_paired_proton_transfer_keeps_the_explicit_hydrogen_id(self):
        initial = call(self.runtime, "initialize-state", reaction={
            "reactants": ["[2H]OC(=O)C", "[OH-]"], "products": ["[2H]O", "CC(=O)[O-]"],
        })
        mol = parse_smiles(initial["mapped_smiles"])
        proton = next(a for a in mol.GetAtoms() if a.GetIsotope() == 2)
        donor, = proton.GetNeighbors()
        acceptor = next(a for a in mol.GetAtoms() if a.GetFormalCharge() == -1)
        constants = (atom.GetAtomMapNum() for atom in (proton, donor, acceptor))
        h, from_o, to_o = constants
        path, _ = replay(self.runtime, initial["session_id"], [
            action(1, "Acid to base transfer", [move("lone_pair", [to_o], "bond", [to_o, h]),
                                               move("bond", [from_o, h], "atom", [from_o])]),
        ])
        lane = self.runtime.load(path)
        cdxml, _, atlas = render_mechanism(lane.records, lane.context)
        readback = audit_cdxml(cdxml.encode(), lane.records, atlas)
        self.assertEqual(readback["electron_arrows"], 2)
        self.assertEqual(len(ET.fromstring(cdxml).findall(".//n[@Element='1'][@Isotope='2']")), 2)
        self.assertIn(h, atlas[0]["before_atoms"].keys() & atlas[0]["after_atoms"].keys())

    def test_stdio_registration_and_call(self):
        try:
            from mcp import ClientSession, StdioServerParameters
            from mcp.client.stdio import stdio_client
        except ModuleNotFoundError:
            self.skipTest("Install the mcp extra to check stdio registration.")

        async def smoke():
            server = StdioServerParameters(command=sys.executable, args=["-m", "orgsyn_ds.mcp_server"],
                                           env={**os.environ, "ORGSYN_DS_SESSION_DIR": str(self.runtime.directory)})
            async with stdio_client(server) as (read, write), ClientSession(read, write) as client:
                await client.initialize()
                declared = {entry.name: entry for entry in (await client.list_tools()).tools}
                tools = set(declared)
                self.assertEqual(len(tools), 19)
                self.assertTrue({"orgsyn_render_molecule", "orgsyn_render_mechanism", "orgsyn_export_cdxml",
                                 "orgsyn_validate_cdxml", "orgsyn_replay_mechanism"} <= tools)
                read_only = {
                    "orgsyn_identify_reaction", "orgsyn_get_state", "orgsyn_get_available_actions",
                    "orgsyn_validate_mechanism", "orgsyn_audit_proton_transfer", "orgsyn_diagnose_failure",
                    "orgsyn_check_completion", "orgsyn_validate_cdxml",
                }
                for name, entry in declared.items():
                    with self.subTest(tool=name):
                        expected = {"readOnlyHint": name in read_only, "destructiveHint": False,
                                    "idempotentHint": True, "openWorldHint": False}
                        self.assertEqual(entry.annotations.model_dump(exclude_none=True), expected)
                        self.assertEqual(entry.inputSchema["required"], ["payload"])
                bad = await client.call_tool("orgsyn_validate_cdxml", {"payload": {"path": "../out.cdxml"}})
                self.assertTrue(bad.isError)
                reply = await client.call_tool("orgsyn_export_cdxml", {"payload": {"session_id": self.trajectory}})
                self.assertFalse(reply.isError)
                self.assertTrue(reply.structuredContent["ok"])
                artifact = reply.structuredContent["result"]["artifact_id"]
                checked = await client.call_tool("orgsyn_validate_cdxml", {"payload": {"artifact_id": artifact}})
                self.assertEqual(checked.structuredContent["result"]["readback"]["status"], "PASSED")

        asyncio.run(asyncio.wait_for(smoke(), timeout=25))


if __name__ == "__main__":
    unittest.main()
