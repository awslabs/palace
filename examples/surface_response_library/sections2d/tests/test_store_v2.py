# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""sections2d FOR VERSION 2 (the page of record draft 7e: F8's cell arrays of a section, the cell stamp, K_cause ONE-COUNT;
P10BC-R96; CONTRACT-B2): a straight section built on the planted Palace (fake_palace.py writes the cut-cell files when the
leg carries the key) is a version-2 entry the tool of record reads (READ) and finds D-READ; a curved one in the same library
is one too since P10BC-R104 (its leg solved in (r, z), its cell arrays stored per um of the own edge, MINORS-OWED 57); a
version-1 library is as before."""
import importlib.util
import json
import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

from devcut import cellread
from devcut import recipe as DR
from devcut.entry import RULE_VERSION
from sections2d import build as B
from sections2d import store as ST
from sections2d.tests.test_build import FAKE, LEVELS, chip
from sections2d.tests.test_mesh2d import needs_gmsh
from sections2d.tests.test_store import REC

_spec = importlib.util.spec_from_file_location(
    "schema2_reference", os.path.join(os.path.dirname(__file__), "fixtures", "schema2_reference.py"))
REF = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(REF)
LIBRARY2 = ST.Library("THEORY", LEVELS, RULE_VERSION, entry_version=2)
REC2 = dict(REC, K=160, K_cause="UNDECIDED")   # the station's record at the one count (the product's cause today)


def built(root, name, smp, entry_version):
    palace = B.Palace("planted", (sys.executable, "-B", FAKE), None, 1, 60.0)
    B.build(smp, os.path.join(root, name), B.Recipe(levels_um=LEVELS, entry_version=entry_version), palace)
    return os.path.join(root, name)


def index(store, rows):
    """the stand-in index writer of a version-2 library: the tool's new_index with ModeCount (I3) and the first stamps."""
    with open(os.path.join(store, rows[0]["name"], "entry.json")) as f:
        e = json.load(f)
    st = e["stamps"]
    idx = REF.new_index(st["interface_layers"], st["substrate_permittivity"], st["profile"], mode_count=DR.MODE_COUNT)
    idx.update(Test=False, MatchingRadius=st["R_um"], MatchingTolerance=st["t_R"], RuleVersion=st["rule_version"])
    idx["LimitForm"] = {k: e["limit"][k] for k in ("form", "exponents")}
    idx["Sections"] = sorted(rows, key=lambda r: (r["rank"], r["name"]))
    REF.write_index(store, idx)
    return "INDEX WRITTEN"


@needs_gmsh
class StoreVersion2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="sections2d-v2-")
        cls.straight = built(cls.tmp, "straight", chip(), 2)
        cls.curved = built(cls.tmp, "curved", chip(kappa=0.05), 2)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_a_straight_section_is_a_version_2_entry_the_tool_reads_d_read(self):
        store = os.path.join(self.tmp, "store-straight")
        line, row = ST.write_build(store, self.straight, LIBRARY2, rank=0, station=REC2)
        self.assertTrue(line.startswith("ENTRY STORED sections/") and "/%s/" % ST.RECIPE_VERSION_V2 in line, line)
        d = os.path.join(store, row["name"])
        with open(os.path.join(d, "entry.json")) as f:
            e = json.load(f)
        self.assertEqual((e["entry_version"], e["K"], e["K_cause"], e["smp"]["K"], e["smp"]["K_cause"]),
                         (2, DR.MODE_COUNT, "ONE-COUNT", DR.MODE_COUNT, "ONE-COUNT"))
        self.assertEqual(e["cell"], dict(cellread.STAMP_WORDS, R_um=e["stamps"]["R_um"], quadrature=B.QUADRATURE_2D,
                                         routine_version="planted-fake", gate="PASS"))
        with np.load(os.path.join(d, "entry.npz")) as z:
            A = {k: z[k] for k in z.files}
        self.assertEqual((A["D_s0"].shape, A["DX_s0"].shape, A["VM_s0"].shape, A["MR_s0"].shape), ((161, 161), (2, 161), (2,), (2,)))
        self.assertAlmostEqual(A["VC_s0"][0] / A["VR_s0"][0], 1.0 + 5e-4, places=9)      # the planted leg's area, the reference
        self.assertAlmostEqual(float(np.linalg.norm(A["VM_s0"] - A["MR_s0"])), 0.01, places=9)
        self.assertEqual(ST.publish_batch(store, [row], index), "INDEX WRITTEN")
        self.assertEqual(set(REF.read_library(store, developer=False)[1].values()), {"READ"})
        self.assertEqual({v[0] for v in REF.cell_states(store, developer=False).values()}, {"D-READ"})
        with open(os.path.join(self.straight, "build-record.json")) as f:
            c = json.load(f)["cell"]
        self.assertEqual(([L["stored"] for L in c["levels"]], len(c["key"]["Sites"]), c["key"]["OwnedSlots"]),
                         ([False, True], 4, [0]))                                       # both levels keyed (all)
        self.assertEqual(c["section_condition"], {"owner": "the device side (part B)", "basis": "the plan's reach K6",
                                                  "reach_R": 2.414})                    # P10BC-R109 (MINORS-OWED 71)
        cfg = json.load(open(os.path.join(self.straight, B.leg_tag("thick", LEVELS[0]) + ".json")))
        self.assertEqual(cfg["Solver"]["Electrostatic"]["CellMatrix"]["Radius"], e["stamps"]["R_um"])
        p5 = json.load(open(os.path.join(self.straight, B.leg_tag("thick", LEVELS[-1], B.ORDER + 1) + ".json")))
        self.assertNotIn("CellMatrix", p5["Solver"]["Electrostatic"])                     # the extra orders: no key

    def test_a_non_finite_cell_array_or_a_wrong_f8_member_set_is_named_by_the_writer(self):   # P10BC-R109 (MINORS-OWED 70)
        store = os.path.join(self.tmp, "store-nan")
        _, row = ST.write_build(store, self.straight, LIBRARY2, rank=0, station=REC2)
        d = os.path.join(store, row["name"])
        with open(os.path.join(d, "entry.json")) as f:
            e = json.load(f)
        with np.load(os.path.join(d, "entry.npz")) as z:
            A = {k: z[k].copy() for k in z.files}
        S0 = lambda A: [{a: A["%s_s0" % a] for a in cellread.SUB_SLOT_ARRAYS}]   # noqa: E731
        self.assertIsNone(ST.check_arrays(A, e))
        self.assertEqual(cellread.cell_state(e["cell"], S0(A), A["EC"], A["C"], e["stamps"]["R_um"])[0], "D-READ")
        x, A["DX_s0"][0, 3] = A["DX_s0"][0, 3], np.nan                                # a NaN in DX: NaN > bar is False
        self.assertEqual(ST.check_arrays(A, e), "NONFINITE")
        self.assertEqual(cellread.cell_state(e["cell"], S0(A), A["EC"], A["C"], e["stamps"]["R_um"])[0],
                         "D-REFUSED IDENTITY")
        A["DX_s0"][0, 3] = x
        self.assertEqual(ST.check_arrays(dict(A, D_s1=A["D_s0"]), e), "MEMBER-EXTRA")
        self.assertEqual(ST.check_arrays({k: v for k, v in A.items() if k != "MR_s0"}, e), "MEMBER-MISSING")

    def test_a_build_lacking_a_cell_array_is_refused_member_missing_through_the_writer(self):   # P10BC-R117 MINOR-4
        work, store = os.path.join(self.tmp, "no-vr"), os.path.join(self.tmp, "store-no-vr")
        shutil.copytree(self.straight, work)
        with np.load(os.path.join(work, "build.npz")) as z:
            arr = {k: z[k] for k in z.files if k != "cell-VR"}
        np.savez(os.path.join(work, "build.npz"), **arr)
        line, row = ST.write_build(store, work, LIBRARY2, rank=0, station=REC2)
        self.assertEqual((line.split()[:2], line.endswith("(MEMBER-MISSING)"), row), (["ENTRY", "REFUSED-INPUT"], True, None))
        self.assertEqual([f for _, _, fs in os.walk(store) for f in fs if f.startswith("entry.")], [])   # nothing stored

    def test_a_curved_section_is_a_version_2_entry_in_the_per_um_form_the_tool_reads_d_read(self):   # P10BC-R104
        with open(os.path.join(self.curved, "build-record.json")) as f:
            rec = json.load(f)
        self.assertEqual((rec["cell"]["entry_version"], rec["cell"]["gate"]), (2, "PASS"))
        cfg = json.load(open(os.path.join(self.curved, B.leg_tag("thick", LEVELS[-1]) + ".json")))
        key, r_e = cfg["Solver"]["Electrostatic"]["CellMatrix"], 1.0 / 0.05
        self.assertTrue(cfg["Model"]["Axisymmetric"])
        self.assertEqual(key["Sites"][0], [r_e, 0.0, 0])                     # the own edge's foot at (r_e, 0): (r, z)
        store = os.path.join(self.tmp, "store-curved")
        line, row = ST.write_build(store, self.curved, LIBRARY2, rank=0, station=REC2)
        self.assertTrue(line.startswith("ENTRY STORED sections/") and "/%s/" % ST.RECIPE_VERSION_V2 in line, line)
        with open(os.path.join(store, row["name"], "entry.json")) as f:
            e = json.load(f)
        self.assertEqual((e["entry_version"], e["cell"]["gate"]), (2, "PASS"))
        with np.load(os.path.join(store, row["name"], "entry.npz")) as z:
            A = {k: z[k] for k in z.files}
        self.assertAlmostEqual(A["VC_s0"][0] / A["VR_s0"][0], 1.0 + 5e-4, places=9)  # V / (2 pi r_e) against A_eq
        self.assertAlmostEqual(float(np.linalg.norm(A["VM_s0"] - A["MR_s0"])), 0.01, places=9)   # the SMP's frame
        self.assertLess(abs(A["MR_s0"][0]), 0.2)                              # not r: the section's x near the foot
        post = os.path.join(self.curved, "post-" + B.leg_tag("thick", LEVELS[-1]))
        raw = cellread.read_leg_cells(post, rec["n_lift"] + rec["K"], rec["n_sources"], [0], 2, True)   # the whole revolution
        self.assertTrue(np.allclose(np.sort(np.diag(A["D_s0"])), np.sort(np.diag(raw["slots"][0]["D"])) / (2 * np.pi * r_e),
                                    rtol=1e-15, atol=0.0))   # J per um of the own edge, as Q
        self.assertEqual(A["EC"].tolist(), (raw["EC"] * (1.0 / (2.0 * np.pi * r_e))).tolist())
        self.assertEqual(ST.publish_batch(store, [row], index), "INDEX WRITTEN")
        self.assertEqual(set(REF.read_library(store, developer=False)[1].values()), {"READ"})
        self.assertEqual({v[0] for v in REF.cell_states(store, developer=False).values()}, {"D-READ"})


if __name__ == "__main__":
    unittest.main()
