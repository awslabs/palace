# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""devcut.entry FOR VERSION 2 (the page of record draft 7e: entry_version 2, F8's cell arrays, the cell stamp, the K record's
box, K_cause ONE-COUNT; CONTRACT-B2 5, 6): the synthetic model of devcut.tests.synth_entry built at two corner levels with its
legs keyed (synth_entry.write_model(cell=True)), written by the writer and read by the tool of record (the product's copy of
r12, sections2d/tests/fixtures/schema2_reference.py): READ and D-READ; the gate G-CELL; the refusals by name; R12's plants."""
import gzip
import importlib.util
import json
import os
import shutil
import tempfile
import unittest
from unittest import mock

import numpy as np

from devcut import cellread, entry, entrycheck, recipe
from devcut.tests import synth_entry as se

_spec = importlib.util.spec_from_file_location("schema2_reference", os.path.join(
    os.path.dirname(__file__), "..", "..", "sections2d", "tests", "fixtures", "schema2_reference.py"))
REF = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(REF)
NAMES = {"base": "thick-r", "cr2": "thick-r2"}
BOX = dict(frame_M=[[1.0, 0.0], [0.0, 1.0]], frame_O=[0.0, 0.0], K_box=[0.0, 10.0, 0.0, 10.0])   # the plan's K record box


def record(target, name):
    """a stored record of the build (I2: <name>.gz)."""
    with open(os.path.join(target, "records", name + ".gz"), "rb") as f:
        return json.loads(gzip.decompress(f.read()))


class Version2(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def write(self, levels=("base", "cr2"), problem=None, raw=False, k_grow=0.25, **kw):
        """the synthetic version-2 model at LEVELS (its problem's K_grow K_GROW), the plan row's problem PROBLEM (default: the
        plan's bytes with the K record's box), written by the writer; (word, name, sha, the printed lines)."""
        mdir, prob, _ = se.write_model(self.tmp, levels, cell=True, **kw)
        se.dump(prob, dict(se.page_problem(), K_grow=k_grow))
        se.bind(mdir, prob)
        p = dict(se.PLAN_PROBLEM, K_grow=k_grow, **BOX) if problem is None else problem
        plan = dict(se.PLAN, problem=p, limit_form="THEORY" if len(levels) > 1 else "NONE",
                    legs=[{"name": "run-" + NAMES[t], "config": os.path.join(mdir, "lib", NAMES[t], "config.json"), "level": i}
                          for i, t in enumerate(levels)])
        legs = [{"leg": "run-" + NAMES[t], "dir": os.path.join(self.tmp, "runs", NAMES[t], "fetched"), "end_word": "DONE",
                 "node_h": 0.25} for t in levels]
        P = entry.read_problem(prob)
        self.store = os.path.join(self.tmp, "store")
        self.target = os.path.join(self.store, "3d", P["key"], recipe.RECIPE_VERSION_V2, entry.profile_stamp(P["profile"]),
                                   plan["limit_form"], "b0001")
        lines = []
        args = (prob, plan, legs, os.path.join(mdir, "drive", "basis.npz"), self.target)
        if raw:
            return entry.write_entry(*args, said=lines.append)
        return entry.write_entry(*args, said=lines.append) + (lines,)

    def tool(self, name):
        """the tool of record's read of the stored build (READ or REFUSED <check>) and its cell state (R12)."""
        e = REF.load_json(os.path.join(self.store, name, "entry.json"))
        st = e["stamps"]
        idx = REF.new_index(st["interface_layers"], st["substrate_permittivity"], st["profile"], mode_count=recipe.MODE_COUNT)
        idx.update(MatchingRadius=st["R_um"], MatchingTolerance=st["t_R"], MetalLaw=st["metal_law"], CrackForm=st["crack_form"],
                   RuleVersion=st["rule_version"], Test=False, LimitForm={"form": e["limit"]["form"],
                                                                         "exponents": e["limit"]["exponents"]})
        try:
            e, A = REF.read_build(self.store, REF.index_row(self.store, name), idx, "3D", field="electrostatic", facts=[])
        except REF.Refused as r:
            return "REFUSED " + r.name, None
        return "READ", REF.cell_state(e, A)[0]

    def test_a_version_2_entry_holds_the_finest_legs_cell_and_the_tool_reads_it_d_read(self):
        word, name, sha, lines = self.write()
        e = entry.load(os.path.join(self.target, "entry.json"))
        with np.load(os.path.join(self.target, "entry.npz")) as z:
            A = {k: z[k] for k in z.files}
        self.assertEqual((word, e["entry_version"], e["K"], e["K_cause"], e["problem"]["K"], e["problem"]["K_cause"]),
                         ("STORED", 2, recipe.MODE_COUNT, "ONE-COUNT", recipe.MODE_COUNT, "ONE-COUNT"))
        self.assertEqual({k: e["problem"][k] for k in BOX}, BOX)
        self.assertEqual(e["cell"], dict(cellread.STAMP_WORDS, R_um=e["stamps"]["R_um"], quadrature=entry.QUADRATURE_3D,
                                         routine_version="synthetic-routine", gate="PASS"))
        self.assertEqual(sorted(k for k in A if k[:2] in ("D_", "DC", "DX", "DB", "VC", "VR", "VM", "MR", "EC")),
                         sorted(["%s_s0" % a for a in entrycheck.F8] + ["EC"]))
        V, M = se.cell_exact()
        self.assertAlmostEqual(A["VC_s0"][0] / V, 1.0 + 3e-4, places=9)          # the finest level's leg (k = 1), not the base
        self.assertLessEqual(abs(A["VR_s0"][0] / V - 1.0), cellread.B_V / 10.0)  # the reference within its lattice bar
        self.assertLessEqual(float(np.linalg.norm(A["MR_s0"] - M)), 0.02)
        self.assertTrue(np.allclose(A["VM_s0"], M + [0.015, 0.0, 0.0], rtol=0, atol=1e-9))
        rec = record(self.target, "legs/0.005/thick-r2/cell.json")
        self.assertEqual((rec["stored"], sorted(rec["dDC_over_EC"])), (True, ["0"]))
        self.assertFalse(record(self.target, "legs/0.01/thick-r/cell.json")["stored"])
        self.assertIn("CELL D-READ %s" % name, lines)
        self.assertEqual(self.tool(name), ("READ", "D-READ"))

    def test_a_row_within_r_of_the_box_is_gated_g_cell_its_surface_responses_kept(self):
        with mock.patch.object(se, "CELL_OWNED", [9.0, 3.0, 0.0, 9.0, 7.0, 0.0]), \
                mock.patch.object(se, "CELL_OTHER", [[9.0, 0.5, 0.0, 9.0, 3.0, 0.0]]):
            word, name, sha, lines = self.write(levels=("base",))
        e = entry.load(os.path.join(self.target, "entry.json"))
        with np.load(os.path.join(self.target, "entry.npz")) as z:
            self.assertFalse(any(k.startswith(("D_s", "VR_s", "EC")) for k in z.files))
            self.assertIn("Q_s0_SA", z.files)
        self.assertEqual((word, e["state"], e["cell"]["gate"]), ("STORED", "BUILT", "G-CELL"))
        self.assertIn("CELL D-REFUSED G-CELL %s" % name, lines)
        self.assertEqual(self.tool(name), ("READ", "D-REFUSED G-CELL"))

    def test_the_writers_refusals_by_name(self):
        cases = {"K-BOX": dict(problem=dict(se.PLAN_PROBLEM, K_grow=0.25)),          # a plan row of version 1
                 "K-BOX:": dict(k_grow=0.0)}                                         # w = 0: R10's K-BOX
        for want, kw in cases.items():
            with self.subTest(want):
                shutil.rmtree(self.tmp)
                os.makedirs(self.tmp)
                with self.assertRaises(entry.InputRefused) as x:
                    self.write(levels=("base",), raw=True, **kw)
                self.assertTrue(str(x.exception).startswith(want.rstrip(":")), str(x.exception))
        shutil.rmtree(self.tmp)
        os.makedirs(self.tmp)
        cells = se.write_cells

        def broken(fetched, C, k):                    # a keyed leg without its cell-volume.csv
            cells(fetched, C, k)
            os.remove(os.path.join(fetched, "postpro", "cell-volume.csv"))
        with mock.patch.object(se, "write_cells", broken), self.assertRaises(entry.InputRefused) as x:
            self.write(levels=("base",), raw=True)
        self.assertIn("CELL-LEG", str(x.exception))
