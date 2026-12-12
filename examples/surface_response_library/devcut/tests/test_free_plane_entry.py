# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""A MODEL REFUSED FREE-PLANE AT THE CUT IS STORED NOT-BUILT: the cut leaves frame.json (its frame O, M and its words) and
the build its record; the entry writer writes a NOT-BUILT MESH-GATE entry whose chain is the cut's words, and the tree's
reference copy of the tool of record reads it (READ), as any NOT-BUILT entry of a version-2 plan row."""
import importlib.util
import os
import shutil
import tempfile
import unittest

from devcut import build, cut, device, entry, localdev, recipe
from devcut.tests import synth_bridge, synth_entry as se

_spec = importlib.util.spec_from_file_location("schema2_reference", os.path.join(
    os.path.dirname(__file__), "..", "..", "sections2d", "tests", "fixtures", "schema2_reference.py"))
REF = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(REF)
BOX = dict(frame_M=[[1.0, 0.0], [0.0, 1.0]], frame_O=[0.0, 0.0], K_box=[0.0, 10.0, 0.0, 10.0])   # the plan's K record box


class FreePlaneEntry(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def tool(self, store, name):
        """the tool's read of the stored build (READ or REFUSED <check>) against an index of its own stamps."""
        e = REF.load_json(os.path.join(store, name, "entry.json"))
        st = e["stamps"]
        idx = REF.new_index(st["interface_layers"], st["substrate_permittivity"], st["profile"], mode_count=recipe.MODE_COUNT)
        idx.update(MatchingRadius=st["R_um"], MatchingTolerance=st["t_R"], MetalLaw=st["metal_law"], CrackForm=st["crack_form"],
                   RuleVersion=st["rule_version"], Test=False, LimitForm={"form": "NONE", "exponents": None})
        try:
            REF.read_build(store, REF.index_row(store, name), idx, "3D", field="electrostatic", facts=[])
        except REF.Refused as r:
            return "REFUSED " + r.name
        return "READ"

    def test_a_free_plane_model_is_written_not_built_mesh_gate_and_read(self):
        dev = device.read_device(*synth_bridge.make(H=10.0, L=20.0))   # the cut and the build of a claim on the bridge's top
        d = os.path.join(self.tmp, "cut")
        rec = cut.cut_problem(localdev.Device(dev), dict(synth_bridge.strip_problem(dev, 2.5, 1.9), z0=10.0), d, "cut")
        b = build.build_model(d, 1.9, "PLAIN", list(recipe.PROFILE_OF_RECORD))
        self.assertEqual(sorted(rec), ["M", "O", "R_um", "frame", "problem", "refused"])
        mdir, prob, _ = se.write_model(self.tmp, built=False)   # a page problem's model folder, made as the cut leaves it
        for x in ("drive", "lib"):
            shutil.rmtree(os.path.join(mdir, x), ignore_errors=True)
        os.remove(os.path.join(mdir, "kinds.json"))
        shutil.copy(os.path.join(d, "frame.json"), os.path.join(mdir, "frame.json"))
        b0 = entry.load(os.path.join(mdir, "build.json"))
        b0.update({k: b[k] for k in ("cause", "built", "meshes", "number", "levels", "depth")}, sizes=[], base={})
        se.dump(os.path.join(mdir, "build.json"), b0)
        se.dump(prob, dict(se.page_problem(), K_grow=0.25))
        se.bind(mdir, prob)
        P, store = entry.read_problem(prob), os.path.join(self.tmp, "store")
        target = os.path.join(store, "3d", P["key"], recipe.RECIPE_VERSION_V2, entry.profile_stamp(P["profile"]), "NONE",
                              "b0001")
        plan = dict(se.PLAN, problem=dict(se.PLAN_PROBLEM, K_grow=0.25, **BOX), limit_form="NONE", legs=[])
        word, name, sha = entry.write_entry(prob, plan, [], os.path.join(mdir, "drive", "basis.npz"), target)
        e = entry.load(os.path.join(store, name, "entry.json"))
        self.assertEqual((word, sha, e["state"], e["not_built"]["cause"]), ("NOT-BUILT", "-", "NOT-BUILT", "MESH-GATE"))
        self.assertEqual(e["not_built"]["chain"], [rec["refused"]])
        self.assertEqual((e["frame"]["O"], e["frame"]["M"]), (rec["O"], rec["M"]))
        self.assertEqual(self.tool(store, name), "READ")


if __name__ == "__main__":
    unittest.main()
