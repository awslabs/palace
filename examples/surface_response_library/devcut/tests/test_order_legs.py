# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R104 (3), B5 (b): THE CHECK SAMPLE'S ELEMENT-ORDER LEGS (devcut.buildlist.ORDER_LEGS): at Order p - 1 and p + 1 on
level r's mesh, each configuration the r leg's at its own Order (no cut-cell key); planned at their own Order's H1 unknowns,
Order 3 by the node table of the legs' solver, Order 5 by its provisional row on two nodes at least; a leg no node count holds
is not made (SIZE); the plan step's record of the check sample. Synthetic folders only."""
import contextlib
import io
import json
import os
import shutil
import tempfile
import unittest
from unittest import mock

from devcut import build_library as bl, buildlist, configure, entry, recipe
from devcut.tests import synth_entry as se
from devcut.tests.test_configure import DRIVE
from devcut.tests.test_solver_setting import N17, configured


def run(argv):
    """(exit code, the printed lines) of the command."""
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = bl.main(argv)
    return rc, out.getvalue().splitlines()


class TheLegs(unittest.TestCase):
    def test_the_order_legs_are_p_minus_and_plus_one_and_carry_the_word_order(self):
        self.assertEqual(buildlist.ORDER_LEGS, {"thick-order3": configure.ORDER - 1, "thick-order5": configure.ORDER + 1})
        self.assertEqual({buildlist.sample_word(x) for x in buildlist.ORDER_LEGS}, {"order"})
        self.assertEqual(buildlist.sample_word("thick-r"), "-")

    def test_an_order_legs_configuration_is_the_r_legs_at_its_own_order_without_the_key(self):
        with tempfile.TemporaryDirectory() as m:
            configured(m, "MUMPS", N17)                       # the folder (lib/ of the r leg alone as before)
            legs = [("thick-r", "base")] + [(x, "base") for x in buildlist.ORDER_LEGS]
            run_ = {"mesh": {"base": "/m/thick-base.msh2"}, "traces": "/t", "ownership": "/o.csv"}
            with mock.patch.object(configure, "present_attributes", return_value=set(range(3, 10))):
                rec = configure.write_legs(m, DRIVE, legs, run_, os.path.join(m, "lib2"), 1.9, cell_legs=["thick-r"])
            cfgs = {n: json.load(open(os.path.join(m, "lib2", n, "config.json"))) for n, _ in legs}
            with open(os.path.join(m, "lib", "thick-r", "config.json")) as f:
                plain = json.load(f)
        self.assertEqual([(x["name"], x.get("order")) for x in rec["legs"]], [("thick-r", None), ("thick-order3", 3),
                                                                              ("thick-order5", 5)])
        self.assertEqual({n: c["Solver"]["Order"] for n, c in cfgs.items()}, {"thick-r": 4, "thick-order3": 3, "thick-order5": 5})
        key = cfgs["thick-r"]["Solver"]["Electrostatic"].pop("CellMatrix")      # the r leg keyed, the order legs never
        self.assertEqual(cfgs["thick-r"], plain)
        for n in buildlist.ORDER_LEGS:
            self.assertEqual(dict(cfgs[n], Solver=dict(cfgs[n]["Solver"], Order=4)), plain)
        self.assertEqual(key["OwnedSlots"], [0])

    def test_the_rows_order_3_by_the_solvers_table_order_5_by_its_own_on_two_nodes_at_least(self):
        T, S = buildlist.NODE_TABLES["MUMPS"], buildlist.NODE_TABLES["STRUMPACK"]
        est = buildlist.order_leg_estimate
        # 17.0 M at Order 3: 68 kB fits one node (4.62e12 <= 4.78e12 B), 73 kB two
        self.assertEqual((est(4e6, 163, 17e6, 3, S)[:2], est(4e6, 163, 17e6, 3, T)[:2]), ((1, "TABLE"), (2, "TABLE")))
        self.assertEqual(est(4e6, 163, 1e6, 5, T)[:3], (2, "TABLE", round(1e6 * 81000 / 2 / 1e9, 1)))   # never one node
        self.assertEqual(est(4e6, 163, 30e6, 5, T)[:3], (3, "TABLE", round(30e6 * 87000 / 3 / 1e9, 1)))
        self.assertEqual(est(4e6, 163, 30e6, 5, S)[:3], est(4e6, 163, 30e6, 5, T)[:3])               # the same row
        self.assertEqual(est(4e6, 163, 45e6, 5, T), (None, "SIZE", None, None, None))                  # no node count
        self.assertEqual(est(4e6, 163, 60e6, 3, T), (None, "SIZE", None, None, None))                  # no measurement leg
        self.assertEqual(est(4e6, 163, 30e6, 5, T)[3:], (round(buildlist.MIN_PER_MTET_SOURCE * 4 * 163 * 3.8 / 3, 1),
                                                          max(30, -(-3 * buildlist.MIN_PER_MTET_SOURCE * 4 * 163 * 3.8 // 3))))
        self.assertEqual(est(4e6, 163, 5e6, 3, T)[3], buildlist.estimate(4e6, 163, 5e6, T)[3])         # Order 4's price


def folders(root, scale=1.0, solver=None):
    """a sampled model's synthetic second build S (synth_entry at r, r / 2, r / 4 with its order legs in lib/legs.json and
    build.json's check_sample as the mesh step writes it; level r's counts x SCALE), a model P the sample holds not sampled,
    and the sample; returns (S, its problem, P, its problem, the sample's path, the sampled model's first folder)."""
    s, ps, _ = se.write_model(os.path.join(root, "s"), ("base", "cr2", "cr4"))
    p, pp, _ = se.write_model(os.path.join(root, "p"), ("base", "cr2"))
    first, sample = os.path.join(root, "first"), os.path.join(root, "sample.json")
    row = {"chip": "A", "kind": "corner-compound", "built": True, "meshes": {}}
    se.dump(sample, {"rule": buildlist.CHECK_SAMPLE_RULE, "models": [
        dict(row, model=first, order=0, sampled=True, forced=True, cause=None),
        dict(row, model=p, order=1, sampled=False, forced=False, cause=entry.NOT_SAMPLED)]})
    lp = os.path.join(s, "lib", "legs.json")
    lib = entry.load(lp)
    lib["legs"] += [{"name": x, "tag": "base", "sources": lib["legs"][0]["sources"], "order": o}
                    for x, o in buildlist.ORDER_LEGS.items()]
    se.dump(lp, dict(lib, legs=[dict(x, **({"solver": solver} if solver else {})) for x in lib["legs"]]))
    b = entry.load(os.path.join(s, "build.json"))
    b["sizes"][0]["thick_counts"] = {k: int(v * scale) for k, v in b["sizes"][0]["thick_counts"].items()}
    b["check_sample"] = {"sample_sha256": entry.entrycheck.sha256(sample), "first": first, "meshes_differ": [],
                         "third_level": {"tag": "cr4", "leg": "thick-r4", "built": True, "reason": None}}
    se.dump(os.path.join(s, "build.json"), b)
    return s, ps, p, pp, sample, first


class ThePlan(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="order-legs-")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def plan(self, mdir, prob, sample=None):
        """(exit code, the printed lines, the build list's rows) of the plan step at the library's form THEORY."""
        rc, out = run(["plan", "--model", mdir, "--problem", prob, "--prefix", "x", "--form", "THEORY"] + (
            ["--check-sample", sample] if sample else []))
        if rc != 0:
            return rc, out, []
        with open(os.path.join(mdir, "build-list.tsv")) as f:
            return rc, out, [r.rstrip("\n").split("\t") for r in f]

    def test_a_second_build_plans_its_third_level_and_order_legs_with_their_words_and_rows(self):
        for solver in recipe.LINEAR_SOLVERS_3D:
            s, ps, _, _, sample, first = folders(os.path.join(self.tmp, solver), solver=solver)
            rc, out, rows = self.plan(s, ps, sample)
            self.assertEqual(rc, 0, out)                      # two stored levels: THEORY (the third level a check)
            self.assertEqual([(r[0], r[19]) for r in rows], [("x-thick-r", "-"), ("x-thick-r2", "-"), ("x-thick-r4", "level3"),
                                                             ("x-thick-order3", "order"), ("x-thick-order5", "order")])
            c = se.counts(0)                                  # Order 3: 6.75 M, one node; Order 5: 31.3 M, three nodes
            self.assertEqual([(r[2], r[17]) for r in rows[3:]], [("r8g.48xlarge:1:192", str(buildlist.unknowns(c, 3))),
                                                                 ("r8g.48xlarge:3:192", str(buildlist.unknowns(c, 5)))])
            rec = entry.load(os.path.join(s, entry.CHECK_SAMPLE_PLAN))
            self.assertEqual((rec["cause"], rec["first"], rec["sampled"], rec["legs"]["thick-order5"]["cause"],
                              rec["legs"]["thick-order3"]["order"], rec["third_level"]["built"]), (None, first, True, None, 3, True))

    def test_an_order_leg_no_node_count_holds_is_not_made_and_recorded_size(self):
        s, ps, _, _, sample, _ = folders(self.tmp, scale=1.5)    # Order 5 at r: 46.9 M, above three nodes by its row
        rc, out, rows = self.plan(s, ps, sample)
        self.assertEqual((rc, [r[0] for r in rows][3:]), (0, ["x-thick-order3"]))
        leg = entry.load(os.path.join(s, entry.CHECK_SAMPLE_PLAN))["legs"]["thick-order5"]
        self.assertEqual((leg["cause"], leg["layout"], leg["unknowns"]), ("SIZE", None, buildlist.unknowns(
            entry.load(os.path.join(s, "build.json"))["sizes"][0]["thick_counts"], 5)))

    def test_a_model_not_sampled_is_recorded_and_the_wrong_folders_are_refused(self):
        s, ps, p, pp, sample, _ = folders(self.tmp)
        rc, out, rows = self.plan(p, pp, sample)
        self.assertEqual((rc, [r[0] for r in rows]), (0, ["x-thick-r", "x-thick-r2"]))   # its rows as without the sample
        self.assertEqual(entry.load(os.path.join(p, entry.CHECK_SAMPLE_PLAN))["cause"], entry.NOT_SAMPLED)
        self.assertEqual(self.plan(s, ps)[0], 2)                  # a second build without its sample
        smp = entry.load(sample)
        smp["models"][1].update(sampled=True, cause=None)        # P now a sampled model's first build: never planned
        se.dump(sample, smp)
        os.remove(os.path.join(p, "build-list.tsv"))
        rc, out, _ = self.plan(p, pp, sample)
        self.assertEqual((rc, "CHECK-SAMPLE" in " ".join(out)), (2, True))
        rc, out, _ = self.plan(s, ps, sample)                     # S was built for the sample before it changed
        self.assertEqual((rc, "CHECK-SAMPLE" in " ".join(out)), (2, True))


class TheConfigure(unittest.TestCase):
    def test_a_second_build_gets_the_order_legs_and_its_stored_levels_alone_carry_the_key(self):
        got = {}

        def write_legs(mdir, dr, legs, run_, out, R, *a, cell_legs=()):
            got[os.path.basename(os.path.dirname(mdir))] = ([x[0] for x in legs], sorted(cell_legs))
            return {}
        with tempfile.TemporaryDirectory() as tmp:
            s, ps, p, pp, _, _ = folders(tmp)
            for m in (s, p):                                  # every level passed its gates
                b = entry.load(os.path.join(m, "build.json"))
                se.dump(os.path.join(m, "build.json"), dict(b, levels=[dict(L, gates={"pass": True}) for L in b["levels"]]))
            for key_levels in ("all", "finest"):
                for m, prob in ((s, ps), (p, pp)):
                    shutil.rmtree(os.path.join(m, "drive"), ignore_errors=True)   # the step makes it anew
                    with mock.patch.object(bl.drive, "make", lambda *a, **k: {"K": 160, "K_cause": "ONE-COUNT"}), \
                            mock.patch.object(bl.configure, "write_legs", write_legs), \
                            mock.patch.object(recipe, "CELL_KEY_LEVELS", key_levels):
                        self.assertEqual(run(["configure", "--model", m, "--problem", prob, "--entry-version", "2"])[0], 0)
                self.assertEqual(got["s"], (["thick-r", "thick-r2", "thick-r4", "thick-order3", "thick-order5"],
                                            ["thick-r", "thick-r2"] if key_levels == "all" else ["thick-r2"]))
                self.assertEqual(got["p"], (["thick-r", "thick-r2"], ["thick-r", "thick-r2"] if key_levels == "all" else
                                            ["thick-r2"]))


if __name__ == "__main__":
    unittest.main()
