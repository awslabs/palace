# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE CONFIGURATION OF A MODEL'S LEGS (devcut.configure; design note 7.1, the schema page S): the ownership file's rows and
slots, the last slot's pieces in the box grown by R, R from the problem with the micron constants unchanged (M11), one
leg's Palace configuration (sources in Palace's Index order, terminals, the reference's Ground, the owned-cell entries)."""
import inspect
import json
import os
import tempfile
import unittest
from unittest import mock

from devcut import configure, drive, gates, recipe

CLAIM = [[0.0, 0.0, 0.0, 5.0, 0.0, 0.0], [5.0, 0.0, 0.0, 5.0, 1e-12, 0.0]]   # the second piece is shorter than a row
PSET = {"Planes": [{"SurfaceZ": 0.0, "Polygons": [{"Outer": [[0.0, 0.0], [10.0, 0.0], [10.0, -3.0], [0.0, -3.0]],
                                                     "Holes": []}]},
                   {"SurfaceZ": 4.8, "Polygons": [{"Outer": [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]], "Holes": []}]}]}


class TestOwnership(unittest.TestCase):
    def rows(self, owned, other, R):
        with tempfile.TemporaryDirectory() as d:
            n = configure.write_ownership(os.path.join(d, "o.csv"), owned, other, R)
            with open(os.path.join(d, "o.csv")) as f:
                return n, f.read().splitlines()

    def test_rows_slots_and_radius(self):
        n, rows = self.rows([CLAIM[:1], [[5.0, 0.0, 0.0, 5.0, -0.0, 0.0]]], [[1.0, 2.0, 0.0, 3.0, 4.0, 0.0]], 1.9)
        self.assertEqual(n, [1, 0, 1])                         # two owned sub-slots (the second empty) + the last slot
        self.assertEqual(rows[0], "Group,Conductor,Slot,Role,Radius,X0,Y0,Z0,X1,Y1,Z1")
        self.assertEqual(rows[1], "1,1,0,Signature,1.900000,0.000000000,0.000000000,0.000000000,5.000000000,0.000000000,"
                                  "0.000000000")
        self.assertEqual(len(rows), 1 + 3 * 2)                # the same rows in OwnershipGroup 1, 2, 3
        self.assertEqual([r.split(",")[2] for r in rows[1:3]], ["0", "2"])
        self.assertEqual(self.rows([CLAIM[:1]], [], 2.09)[1][1].split(",")[4], "2.090000")   # M11: Radius = R

    def test_the_last_slot_is_the_claim_planes_other_pieces_in_the_box_grown_by_r(self):
        box = [0.0, 1.5, 10.0, 10.0]                            # the polygon's far edge y = -3 lies 4.5 um below the box
        got = lambda R: configure.other_pieces(PSET, 0.0, CLAIM[:1], box, R)  # noqa: E731
        self.assertEqual(len(got(1.9)), 3)                      # the claim's part of y = 0 removed; two sides and y = 0 rest
        self.assertEqual(len(got(1.9 * 2.5)), 4)                # M11: the growth is R: at 4.75 um the far edge enters
        self.assertTrue(all(p[2] == 0.0 and p[5] == 0.0 for p in got(1.9)))   # the facing plane's pieces never

    def test_r_parts_scale_and_the_micron_constants_stay(self):
        for R in (1.9, 1.9 * 1.1):
            e = configure.dielectric_entries({"SA": [6], "MS": [5], "MA": [4]}, [3], [0.0, 0.0, 1.0, 1.0], 0.0, R, 2, "o.csv")
            self.assertEqual([x["EdgeDistances"] for x in e], [[R]] * 6)
            self.assertEqual(e[0]["Region"], {"BoxMin": [0.0, 0.0, -1.7], "BoxMax": [1.0, 1.0, 1.7]})
            self.assertEqual([(x["Type"], x["OwnershipGroup"], x["OwnershipSlot"]) for x in e[:3]],
                             [("SA", 1, 0), ("SA", 1, 1), ("MS", 2, 0)])
        for mod in (configure, drive):                          # M11: no micron R survives in the drive set or the legs
            self.assertNotIn("1.9", inspect.getsource(mod))


MANIFEST = {n: {"attribute": a, "dimension": d} for n, a, d in (
    ("substrate", 1, 3), ("vacuum", 2, 3), ("exterior_boundary", 3, 2), ("ground_air", 4, 2), ("ground_substrate", 5, 2),
    ("substrate_air", 6, 2), ("c1_l1_x_air", 7, 2), ("c1_l1_x_substrate", 8, 2), ("substrate_backside", 9, 2))}
DRIVE = {"rows": ["lift-001"] + ["mode-%03d" % j for j in range(80)], "K": 80,
         "groups": [{"group": 0, "attributes": [4, 5]}, {"group": 1, "attributes": [7, 8]}]}
DRIVE4 = {"rows": ["lift-%03d" % k for k in (1, 2, 3)] + ["mode-%03d" % j for j in range(80)], "K": 80,
          "groups": [{"group": g, "attributes": a} for g, a in ((0, [4, 5]), (1, [7]), (2, [8]), (3, [10, 11]))]}


class TestLegConfig(unittest.TestCase):
    def test_one_leg(self):
        have = set(range(3, 10))
        c = configure.leg_config(DRIVE, MANIFEST, have, "/m/thick-base.msh2", "/t", "/o.csv", [0.0, 0.0, 1.0, 1.0], 0.0, 1.9, 2)
        pp, b = c["Boundaries"]["PrescribedPotential"], c["Boundaries"]
        self.assertEqual([p["Index"] for p in pp], list(range(1, 84)))
        self.assertEqual([os.path.basename(p["DataFile"]) for p in pp[:4]], ["check.csv", "check2.csv", "lift-001.csv",
                                                                             "mode-000.csv"])
        self.assertEqual([p.get("TerminalAttributes") for p in pp[:4]], [[7, 8], [7, 8], [7, 8], None])
        self.assertEqual({tuple(p["Attributes"]) for p in pp}, {(3, 9)})
        self.assertEqual(b["Ground"], {"Attributes": [4, 5]})   # the reference group, never lifted
        self.assertEqual([(e["Type"], e["Attributes"]) for e in b["Postprocessing"]["Dielectric"][::2]],
                         [("SA", [6]), ("MS", [5, 8]), ("MA", [4, 7])])
        self.assertEqual(c["Domains"]["Materials"], [{"Attributes": [1], "Permittivity": 11.45},
                                                     {"Attributes": [2], "Permittivity": 1.0}])
        self.assertEqual((c["Solver"]["Order"], c["Solver"]["Linear"]["Type"], c["Solver"]["Linear"]["MGMaxLevels"]),
                         (4, "MUMPS", 1))
        # P10BC-R76 (decision 2521): EstimatorTol 1.0; P10BC-R80 (3): EstimatorMG false; the estimator's iterations as they were
        self.assertEqual({k: c["Solver"]["Linear"][k] for k in ("EstimatorTol", "EstimatorMaxIts", "EstimatorMG", "Tol")},
                         {"EstimatorTol": 1.0, "EstimatorMaxIts": 5, "EstimatorMG": False, "Tol": 1e-12})
    def test_sch_r49_each_check_holds_at_1_v_exactly_the_lift_groups_c_weighs_1(self):
        """three lifts (j = 0, 1, 2): CHECK weighs (1, 1, 0), CHECK2 (1, 0, 1): their TerminalAttributes are the union of
        those groups' attributes; every lift row holds its own group; the reference group is never held. A leg_config
        that still held one lift per check (draft 7b's form) gives other terminals."""
        have = set(range(3, 12))
        terms = lambda c: [p.get("TerminalAttributes") for p in c["Boundaries"]["PrescribedPotential"][:6]]  # noqa: E731
        args = (MANIFEST, have, "/m.msh2", "/t", "/o.csv", [0.0, 0.0, 1.0, 1.0], 0.0, 1.9, 2)
        C = drive.check_rows(4, 80)
        self.assertEqual(C[:, :3].tolist(), [[1.0, 1.0, 0.0], [1.0, 0.0, 1.0]])
        want = [[7, 8], [7, 10, 11], [7], [8], [10, 11], None]
        self.assertEqual(terms(configure.leg_config(DRIVE4, *args)), want)
        old = C.copy()
        old[:, :3] = [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]   # the mutant: one lift per check
        with mock.patch.object(configure, "check_rows", return_value=old):
            self.assertNotEqual(terms(configure.leg_config(DRIVE4, *args)), want)

    def test_a_mesh_without_substrate_air_is_refused_never_configured(self):
        """P10BC-R39: no SA surface, no edge source (EdgeAttributes would be empty: Palace refuses that at load,
        palace/utils/configfile.cpp: EdgeDistances needs EdgeAttributes): NOT-BUILT, sub-cause NO-SA."""
        with self.assertRaises(configure.ConfigRefused) as x:
            configure.leg_config(DRIVE, MANIFEST, set(range(3, 10)) - {6}, "/m.msh2", "/t", "/o.csv", [0.0, 0.0, 1.0, 1.0],
                                 0.0, 1.9, 2)
        self.assertEqual(x.exception.sub, "NO-SA")


class TestCellKey(unittest.TestCase):   # page 7e's F8; the ecell CONTRACT s4; P10BC-R96
    ARGS = (DRIVE, MANIFEST, set(range(3, 10)), "/m/thick-base.msh2", "/t", "/o.csv", [0.0, 0.0, 1.0, 1.0], 0.0, 1.9, 3)

    def test_version_1_has_no_key_and_version_2_adds_only_the_key_on_the_legs_ownership_file(self):
        v1 = configure.leg_config(*self.ARGS)
        self.assertEqual(v1, configure.leg_config(*self.ARGS, cell=None))
        self.assertEqual(sorted(v1["Solver"]["Electrostatic"]),
                         ["AggregateResponseMatrix", "BlockSolveSize", "ResponseMatrix", "Save"])   # AC-R2: + the block solve
        v2 = configure.leg_config(*self.ARGS, cell=[0, 1])
        self.assertEqual(v2["Solver"]["Electrostatic"].pop("CellMatrix"),
                         {"OwnershipDataFile": "/o.csv", "OwnershipGroup": 1, "OwnedSlots": [0, 1]})
        self.assertEqual(v2, v1)
        self.assertEqual({d["OwnershipDataFile"] for d in v1["Boundaries"]["Postprocessing"]["Dielectric"]}, {"/o.csv"})

    def test_the_keyed_legs_are_the_corner_levels_all_or_the_finest_never_a_check_leg(self):
        from devcut import build_library as bl
        legs = [("thick-r", "base"), ("thick-r2", "cr2")]
        self.assertEqual(bl.cell_keyed(legs, 1), [])
        self.assertEqual(bl.cell_keyed(legs, 2), ["thick-r", "thick-r2"])
        with mock.patch.object(recipe, "CELL_KEY_LEVELS", "finest"):
            self.assertEqual(bl.cell_keyed(legs, 2), ["thick-r2"])
            self.assertEqual(bl.cell_keyed(legs + [("thick-r4", "cr4")], 2), ["thick-r4"])
            self.assertEqual(bl.cell_keyed([("thick-r", "half")], 2), ["thick-r"])
        with mock.patch.object(recipe, "CELL_KEY_LEVELS", "some"), self.assertRaises(bl.StepRefused):
            bl.cell_keyed(legs, 2)
        self.assertEqual((recipe.ENTRY_VERSION, recipe.CELL_KEY_LEVELS, recipe.CELL_GROUP), (2, "all", 1))  # P10BC-R142


def shifted(dy):
    """CLAIM's first piece moved DY um off its edge's line (y = 0)."""
    return [[0.0, dy, 0.0, 5.0, dy, 0.0]]


class TestPartition(unittest.TestCase):
    """P10BC-R57: the cover test at G6b's bar (gates.MOVE_TOL, 1 nm) and the check that the slots partition the edges."""
    BOX = [0.0, 1.5, 10.0, 10.0]

    def test_the_cover_bar_is_g6bs_one_constant(self):
        self.assertEqual(configure.MOVE_TOL, 1e-3)
        self.assertIs(configure.MOVE_TOL, gates.MOVE_TOL)
        self.assertEqual(inspect.signature(configure.other_pieces).parameters["tol"].default, gates.MOVE_TOL)

    def test_a_claim_1_5e_6_um_off_its_edge_covers_it_and_the_slots_partition(self):
        claim = shifted(1.5e-6)
        other = configure.other_pieces(PSET, 0.0, claim, self.BOX, 1.9)
        self.assertEqual(sorted(round(p[0], 6) for p in other if p[1] == p[4] == 0.0), [5.0])  # y = 0 from x = 5 only
        configure.check_partition(PSET, 0.0, [claim], other)       # no overlap: built
        old = configure.other_pieces(PSET, 0.0, claim, self.BOX, 1.9, tol=1e-6)   # the ported tolerance: the defect
        with self.assertRaises(configure.ConfigRefused) as x:
            configure.check_partition(PSET, 0.0, [claim], old)
        self.assertEqual(x.exception.sub, "OWNERSHIP")
        self.assertIn("0 um of the owned slots off them, 5 um of the last slot on an owned piece", str(x.exception))

    def test_a_claim_2_nm_off_its_edge_is_refused_ownership(self):
        claim = shifted(2e-3)
        with self.assertRaises(configure.ConfigRefused) as x:
            configure.check_partition(PSET, 0.0, [claim], configure.other_pieces(PSET, 0.0, claim, self.BOX, 1.9))
        self.assertEqual(x.exception.sub, "OWNERSHIP")
        self.assertIn("5 um of the owned slots off them, 0 um of the last slot", str(x.exception))

    def test_write_legs_refused_ownership_writes_no_ownership_file(self):
        with tempfile.TemporaryDirectory() as m:
            w = os.path.join(m, "mesh", "w0000")
            os.makedirs(w)
            for path, obj in ((os.path.join(m, "row.json"), {"windows": [{"z": 0.0, "claim_segments": shifted(2e-3)}]}),
                              (os.path.join(w, "facts.json"), {"box": self.BOX}), (os.path.join(w, "pset-thick.json"), PSET)):
                with open(path, "w") as f:
                    json.dump(obj, f)
            with self.assertRaises(configure.ConfigRefused) as x:
                configure.write_legs(m, DRIVE, [], {}, os.path.join(m, "lib"), 1.9)
            self.assertEqual(x.exception.sub, "OWNERSHIP")
            self.assertEqual(os.listdir(os.path.join(m, "lib")), ["legs.json"])   # no ownership file, no leg
            with open(os.path.join(m, "lib", "legs.json")) as f:
                self.assertEqual(json.load(f)["refused"]["sub"], "OWNERSHIP")


class TestOwnedTwice(unittest.TestCase):
    """P10BC-R73 (the review's MINOR-2): owned rows that overlap without being identical are refused OWNERSHIP; a repeated or
    reversed row is kept once; rows that only touch at an end are built."""
    PSET15 = {"Planes": [{"SurfaceZ": 0.0, "Polygons": [{"Outer": [[0.0, 0.0], [15.0, 0.0], [15.0, -3.0], [0.0, -3.0]],
                                                         "Holes": []}]}]}
    BOX = [0.0, 1.5, 15.0, 10.0]

    def check(self, owned):
        claim = [s for slot in owned for s in slot]
        configure.check_partition(self.PSET15, 0.0, owned, configure.other_pieces(self.PSET15, 0.0, claim, self.BOX, 1.9))

    def test_rows_0_to_10_and_6_to_15_on_a_15_um_edge_are_refused_in_one_slot_or_two(self):
        a, b = [0.0, 0.0, 0.0, 10.0, 0.0, 0.0], [6.0, 0.0, 0.0, 15.0, 0.0, 0.0]
        for owned in ([[a, b]], [[a], [b]], [[b[3:] + b[:3]], [a]]):
            with self.assertRaises(configure.ConfigRefused) as x:
                self.check(owned)
            self.assertEqual(x.exception.sub, "OWNERSHIP")
            self.assertIn("0 um of the owned slots off them, 0 um of the last slot on an owned piece, 4 um owned twice",
                          str(x.exception))

    def test_a_reversed_duplicate_row_is_kept_once_and_built(self):
        row = lambda g, p, q: [g, 1, 0, "Signature", 1.9] + p + [0.0] + q + [0.0]  # noqa: E731
        rows = [row(g, p, q) for g in (1, 2, 3) for p, q in (([0.0, 0.0], [10.0, 0.0]), ([10.0, 0.0], [0.0, 0.0]),
                                                              ([0.0, 0.0], [10.0, 0.0]))]
        pieces, _ = configure.problem_owned({"owned": rows}, [0.0, 0.0], [[1.0, 0.0], [0.0, 1.0]], 0.0)
        self.assertEqual(pieces, [[0.0, 0.0, 0.0, 10.0, 0.0, 0.0]])
        self.check([pieces])
        with self.assertRaises(configure.ConfigRefused) as x:              # not deduplicated: 10 um owned twice
            self.check([pieces + [pieces[0][3:] + pieces[0][:3]]])
        self.assertIn("10 um owned twice", str(x.exception))

    def test_rows_that_only_touch_at_an_end_are_built(self):
        self.check([[[0.0, 0.0, 0.0, 6.0, 0.0, 0.0], [6.0, 0.0, 0.0, 15.0, 0.0, 0.0]]])
        self.check([[[0.0, 0.0, 0.0, 6.0, 0.0, 0.0]], [[15.0, 0.0, 0.0, 6.0, 0.0, 0.0]]])
        self.check([[[0.0, 0.0, 0.0, 6.0 + 0.9e-3, 0.0, 0.0]], [[6.0, 0.0, 0.0, 15.0, 0.0, 0.0]]])   # within the bar: one


if __name__ == "__main__":
    unittest.main()
