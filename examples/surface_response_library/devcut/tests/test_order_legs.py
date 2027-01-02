# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R104 (3), B5 (b): THE CHECK SAMPLE'S ELEMENT-ORDER LEGS (devcut.buildlist.ORDER_LEGS): at Order p - 1 and p + 1 on
level r's mesh, each configuration the r leg's at its own Order (no cut-cell key); planned at their own Order's H1 unknowns,
Order 3 by the node table of the legs' solver, Order 5 by its own row (one node to the measured 9,513,466 unknowns, P10BC-R130;
the provisional rows above); a leg no node count holds
is not made (SIZE); the plan step's record of the check sample. Synthetic folders only."""
import contextlib
import io
import json
import math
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

    def test_the_rows_order_3_by_the_solvers_table_order_5_by_its_own_row(self):
        T, S = buildlist.NODE_TABLES["MUMPS"], buildlist.NODE_TABLES["STRUMPACK"]
        est = buildlist.order_leg_estimate
        # 17.0 M at Order 3: 68 kB fits one node (4.62e12 <= 4.78e12 B), 73 kB two
        self.assertEqual((est("STRUMPACK", 163, 17e6, 3, S)[:2], est("MUMPS", 163, 17e6, 3, T)[:2]), ((1, "TABLE"), (2, "TABLE")))
        self.assertEqual(est("MUMPS", 163, 1e6, 5, T)[:3], (1, "TABLE", round(1e6 * 73000 / 1 / 1e9, 1)))   # one node (R130)
        self.assertEqual(est("MUMPS", 163, 12e6, 5, T)[:3], (2, "TABLE", round(12e6 * 81000 / 2 / 1e9, 1)))  # above it: two
        self.assertEqual(est("MUMPS", 163, 30e6, 5, T)[:3], (3, "TABLE", round(30e6 * 87000 / 3 / 1e9, 1)))
        self.assertEqual(est("STRUMPACK", 163, 30e6, 5, S)[:3], est("MUMPS", 163, 30e6, 5, T)[:3])               # the same row
        self.assertEqual(est("MUMPS", 163, 45e6, 5, T), (None, "SIZE", None, None, None))                  # no node count
        self.assertEqual(est("MUMPS", 163, 60e6, 3, T), (None, "SIZE", None, None, None))                  # no measurement leg
        self.assertEqual(est("MUMPS", 163, 30e6, 5, T)[3:], (round(buildlist.leg_minutes("MUMPS", 163, 30e6, 3) * 1.15, 1),
                                                            max(30, math.ceil(3 * buildlist.leg_minutes("MUMPS", 163, 30e6, 3) * 1.15))))
        self.assertEqual(est("MUMPS", 163, 5e6, 3, T)[3], buildlist.estimate("MUMPS", 163, 5e6, T)[3])    # Order 3: the law
        self.assertEqual(est("MUMPS", 163, 5e6, 4, T)[3], round(buildlist.leg_minutes("MUMPS", 163, 5e6, 1) * 1.15, 1))

    def test_the_order_5_row_admits_no_leg_above_the_sizes_measured_legs_held(self):
        """P10BC-R117 MINOR-6, R130: one node to 9,513,466 unknowns, two to 24,460,933, three to 31,871,244 (the largest
        measured legs), SIZE above (the bytes rows alone would admit 16.4 M on one node, 29.5 M on two and 41.2 M on three)."""
        for solver in ("MUMPS", "STRUMPACK"):
            est = lambda n: buildlist.order_leg_estimate(solver, 163, n, 5, buildlist.NODE_TABLES[solver])[:2]  # noqa: E731
            self.assertEqual([est(n) for n in (9513466, 9513467, 16e6)], [(1, "TABLE"), (2, "TABLE"), (2, "TABLE")])
            self.assertEqual([est(n) for n in (24460933, 24460934, 31871244)], [(2, "TABLE"), (3, "TABLE"), (3, "TABLE")])
            self.assertEqual([est(n) for n in (31871245, 41e6)], [(None, "SIZE")] * 2)
        self.assertEqual(buildlist.ORDER5_MEASURED_UNKNOWNS, {1: 9513466, 2: 24460933, 3: 31871244})
        self.assertEqual((buildlist.ORDER5_BYTES_PER_UNKNOWN[0], buildlist.ORDER5_MIN_NODES), (73000, 1))   # 72,303 B up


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
    # the third level within the node table (38.4 M unknowns, three nodes): one above it is not made (P10BC-R117 MAJOR-1)
    next(z for z in b["sizes"] if z["tag"] == "cr4")["thick_counts"] = {k: int(v * 1.2) for k, v in se.counts(1).items()}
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

    def test_a_third_level_no_node_count_holds_is_not_made_size_never_a_measurement_leg(self):
        """P10BC-R117 MAJOR-1: the third level by the node table alone: 39,000,815 unknowns (MUMPS's three-node line) on
        three nodes; one more: not made, recorded SIZE; and with r / 2 itself a measurement leg the plan still passes."""
        edge, meas = 39000815, "%s:%d:%d" % (buildlist.INSTANCE, buildlist.NODE_TABLE["measurement_nodes"], buildlist.RANKS)
        for n, n2, r4_layout, r2_layout, cause in ((edge, None, "r8g.48xlarge:3:192", None, None),
                                                    (edge + 1, None, None, None, "SIZE"), (5 * edge, edge + 1, None, meas, "SIZE")):
            s, ps, _, _, sample, _ = folders(os.path.join(self.tmp, str(n)))
            b = entry.load(os.path.join(s, "build.json"))
            for sz in b["sizes"]:
                m = {"cr4": n, "cr2": n2}.get(sz["tag"])
                sz["thick_counts"] = {"V": m - 7, "E": 1, "F": 1, "T": 1} if m else sz["thick_counts"]
            se.dump(os.path.join(s, "build.json"), b)
            rc, out, rows = self.plan(s, ps, sample)
            self.assertEqual(rc, 0, out)
            lay = {r[0]: r[2] for r in rows}
            tl = entry.load(os.path.join(s, entry.CHECK_SAMPLE_PLAN))["third_level"]
            self.assertEqual((lay.get("x-thick-r4"), tl["cause"], tl["unknowns"], tl["layout"]), (r4_layout, cause, n, r4_layout))
            if r2_layout:
                self.assertEqual(lay["x-thick-r2"], r2_layout)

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

        def write_legs(mdir, dr, legs, run_, out, R, *a, cell_legs=(), solver=None, entry_version=None):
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


class TheRecord(unittest.TestCase):
    """(c) the entry of a sampled model's second build: records/convergence.json check_sample (the three-level check in the
    product's words, the order legs against the Order-p leg by Type), no bar; the stored arrays those of its two levels."""

    def setUp(self):
        from devcut import drive
        self.tmp = tempfile.mkdtemp(prefix="order-record-")
        self.s, self.ps, self.p, self.pp, self.sample, _ = folders(self.tmp)
        rows = ["lift-001"] + ["mode-%03d" % j for j in range(se.K)]
        slots = len(entry.load(os.path.join(self.s, "lib", "legs.json"))["slots"])
        with open(os.path.join(self.s, "traces", "trace-manifest.tsv")) as f:
            man = dict(x.rstrip("\n").split("\t") for x in f)
        for leg, f in (("thick-order3", 1.01), ("thick-order5", 0.98)):     # level r's Q x F at Order 3 and 5 in the owned
            # slot 0, x (F + 0.05) in the others: the owned change is slot 0's alone (P10BC-R117 MINOR-7)
            q = {(t, k): se.rows_q(len(rows), 3 * i + k, 1.0) * (f if k == 0 else f + 0.05) for i, t in enumerate(se.TYPES)
                 for k in range(slots)}
            se.write_leg(os.path.join(self.tmp, "s", "runs", leg, "fetched"), rows, q, drive.check_rows(2, se.K), slots,
                         order=buildlist.ORDER_LEGS[leg])
            se.write_inputs(os.path.join(self.tmp, "s", "runs", leg), "%064x" % 0, man, os.path.join(self.s, "lib", "ownership.csv"))
        self.assertEqual(run(["plan", "--model", self.s, "--problem", self.ps, "--prefix", "x", "--form", "THEORY",
                              "--check-sample", self.sample])[0], 0)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)
    def write(self, ends, serial=1, mdir=None, prob=None, form="THEORY"):
        """the entry of MDIR (default the second build) with the legs of ENDS {leg: end word} (the plan's rows, run dirs under
        its root's runs/); returns (word, records/convergence.json, entry.json)."""
        import gzip
        mdir, prob = mdir or self.s, prob or self.ps
        with open(os.path.join(mdir, "build-list.tsv")) as f:
            rows = [r.rstrip("\n").split("\t") for r in f]
        plan = dict(se.PLAN, limit_form=form, legs=[{"name": r[0], "config": r[1], "level": i} for i, r in enumerate(rows)])
        legs = [{"leg": r[0], "dir": os.path.join(os.path.dirname(mdir), "runs", r[0][2:], "fetched"), "end_word": ends[r[0][2:]],
                 "node_h": 0.25} for r in rows if r[0][2:] in ends]
        P = entry.read_problem(prob)
        t = os.path.join(self.tmp, "store", "3d", P["key"], entry.RECIPE_VERSION, entry.profile_stamp(P["profile"]), form,
                         "b%04d" % serial)
        word = entry.write_entry(prob, plan, legs, os.path.join(mdir, "drive", "basis.npz"), t)[0]
        p = os.path.join(t, "records", "convergence.json")
        with open(p if os.path.isfile(p) else p + ".gz", "rb") as f:
            raw = f.read()
        return word, json.loads(raw if os.path.isfile(p) else gzip.decompress(raw)), entry.load(os.path.join(t, "entry.json"))
    def test_the_record_holds_the_three_level_check_and_the_order_legs_and_the_arrays_of_two_levels(self):
        all5 = {x: "DONE" for x in ("thick-r", "thick-r2", "thick-r4", "thick-order3", "thick-order5")}
        (w, c, e), (w2, c2, e2) = self.write(all5), self.write({"thick-r": "DONE", "thick-r2": "DONE"}, 2)
        self.assertEqual((w, w2, e["npz_sha256"], e["limit"]["levels_um"]), ("STORED", "STORED", e2["npz_sha256"],
                                                                           [0.01, 0.005]))   # the check legs serve nothing
        t, tp, _ = se.write_model(os.path.join(self.tmp, "t"), ("base", "cr2", "cr4"))   # the same three levels, plain
        self.assertEqual(run(["plan", "--model", t, "--problem", tp, "--prefix", "x", "--form", "THEORY+CHECK"])[0], 0)
        with mock.patch.object(self, "tmp", os.path.join(self.tmp, "t-store")):
            ct = self.write({"thick-r": "DONE", "thick-r2": "DONE", "thick-r4": "DONE"}, 1, t, tp, "THEORY+CHECK")[1]
        self.assertEqual(c["third_level_check"], ct["third_level_check"])             # the product's own three-level words
        self.assertNotIn("third_level_reason", c)
        cs = c["check_sample"]
        self.assertEqual((cs["cause"], cs["sampled"], cs["words"], cs["third_level"]["end_word"], sorted(cs["order_legs"])),
                         (None, True, "information, no bar", "DONE", ["thick-order3", "thick-order5"]))
        for leg, f in (("thick-order3", 1.01), ("thick-order5", 0.98)):
            ol = cs["order_legs"][leg]
            self.assertEqual((ol["cause"], ol["order"], ol["leg"], sorted(ol["types"])), (None, int(leg[-1]), "x-" + leg,
                                                                                          ["MA", "MS", "SA"]))
            for v in ol["types"].values():
                self.assertAlmostEqual(v["owned"], f - 1.0, places=12)
                self.assertTrue(all(abs(x - (f - 1.0 + 0.05 * (s != "0"))) < 1e-12 for s, x in v["per_slot"].items()))
                self.assertGreater(len(v["per_slot"]), 1)
    def test_the_order_record_in_the_builders_form_the_pair_limits_and_the_reasons(self):
        """P10BC-R183 (3), MINORS-OWED 159: check_sample.order_record = S2.12's summed probe at level r with Order p at r / 2
        as h_move's (information: convergence null); third_level_check[T].pair_limits; the NOT-MADE reason names the record."""
        from devcut import legread
        import numpy as np
        all5 = {x: "DONE" for x in ("thick-r", "thick-r2", "thick-r4", "thick-order3", "thick-order5")}
        w, c, e = self.write(all5)
        o = c["check_sample"]["order_record"]
        self.assertEqual((w, e["convergence"], c["state"], o["cause"], o["orders"], o["level_um"], o["pair_level_um"], o["words"]),
                         ("STORED", None, "NOT-MADE", None, [3, 4, 5], 0.01, 0.005, "information, no bar"))
        self.assertTrue(c["reason"].startswith("order legs on the check sample only: this sampled model's ran at level r"))
        runs, names = os.path.join(os.path.dirname(self.s), "runs"), ["lift-001"] + ["mode-%03d" % j for j in range(se.K)]
        lib = entry.load(os.path.join(self.s, "lib", "legs.json"))
        d = {leg: os.path.join(runs, leg, "fetched") for leg in ("thick-order3", "thick-r", "thick-order5", "thick-r2")}
        R = entry.drive_R([{"dir": d["thick-r"]}])
        E = {leg: legread.read_leg(p, names, R, len(lib["slots"]))["Q"] for leg, p in d.items()}
        for t in se.TYPES:
            lo, p, hi, p2 = (sum(float(np.trace(E[leg][(t, s)])) for s in range(lib["owned_slots"]))
                             for leg in ("thick-order3", "thick-r", "thick-order5", "thick-r2"))
            v = o["types"][t]
            self.assertAlmostEqual(v["delta"], abs(hi - p) / abs(hi), places=14)
            self.assertAlmostEqual(v["r"], abs(hi - p) / abs(p - lo), places=12)
            self.assertAlmostEqual(v["h_move"], abs(p2 - p) / abs(hi), places=14)
            self.assertIsNone(v["b_conv"])                                  # r = 2 here: b_conv infinite, stored null
            tl = c["third_level_check"][t]
            pl, sm = tl["pair_limits"], tl["summed"]
            self.assertEqual(pl["L_h_h2"], sm["L_theory"])                  # the check's own pair limit, bit for bit
            if tl["state"] == "CHECKED":
                self.assertEqual(pl["L_h2_h4"], sm["L_theory_fine"])
            self.assertEqual(pl["difference"], pl["L_h2_h4"] / pl["L_h_h2"] - 1.0)
        w, c, _ = self.write({"thick-r": "DONE", "thick-r2": "DONE", "thick-r4": "DONE", "thick-order5": "TIMEOUT"}, 2)
        self.assertEqual((c["check_sample"]["order_record"]["cause"], c["check_sample"]["order_record"]["types"]),
                         ("thick-order3 LEG:ABSENT; thick-order5 LEG:TIMEOUT", {}))
        self.assertEqual(c["reason"], "order legs on the check sample only: this sampled model's were not read (thick-order3 "
                         "LEG:ABSENT; thick-order5 LEG:TIMEOUT)")
        self.assertEqual(run(["plan", "--model", self.p, "--problem", self.pp, "--prefix", "x", "--form", "THEORY",
                              "--check-sample", self.sample])[0], 0)
        c = self.write({"thick-r": "DONE", "thick-r2": "DONE"}, 3, self.p, self.pp)[1]   # a model not sampled
        self.assertEqual((c["reason"], "order_record" in c["check_sample"]),
                         ("order legs on the check sample only: none in this build (P10BC-R38, R179)", False))

    def test_a_leg_not_made_or_not_ended_and_a_model_not_sampled_are_named_and_the_entry_stored(self):
        e0 = self.write({"thick-r": "DONE", "thick-r2": "DONE"})[2]["npz_sha256"]
        w, c, e = self.write({"thick-r": "DONE", "thick-r2": "DONE", "thick-r4": "STOPPED", "thick-order5": "TIMEOUT"}, 2)
        ol = c["check_sample"]["order_legs"]
        self.assertEqual((w, e["npz_sha256"], c["third_level_check"], c["third_level_reason"], ol["thick-order3"]["cause"],
                          ol["thick-order5"]["cause"], ol["thick-order5"]["types"]),
                         ("STORED", e0, None, "LEG:STOPPED", "LEG:ABSENT", "LEG:TIMEOUT", {}))
        pl = entry.load(os.path.join(self.s, entry.CHECK_SAMPLE_PLAN))
        pl["legs"]["thick-order5"].update(cause="SIZE", layout=None)
        for k, (tl, why) in enumerate((({"built": False, "reason": "CAP"}, "CAP"), ({"built": False, "reason": "G7"}, "NOT-BUILT:G7"))):
            se.dump(os.path.join(self.s, entry.CHECK_SAMPLE_PLAN), dict(pl, third_level=dict(pl["third_level"], **tl)))
            w, c, _ = self.write({"thick-r": "DONE", "thick-r2": "DONE", "thick-order3": "DONE"}, 3 + k)
            self.assertEqual((w, c["third_level_reason"], c["check_sample"]["order_legs"]["thick-order5"]["cause"],
                              c["check_sample"]["order_legs"]["thick-order3"]["cause"]), ("STORED", why, "SIZE", None))
        self.assertEqual(run(["plan", "--model", self.p, "--problem", self.pp, "--prefix", "x", "--form", "THEORY",
                              "--check-sample", self.sample])[0], 0)
        w, c, _ = self.write({"thick-r": "DONE", "thick-r2": "DONE"}, 7, self.p, self.pp)   # one key: its own serial
        self.assertEqual((w, c["check_sample"]["cause"], c["check_sample"]["order"], "order_legs" in c["check_sample"]),
                         ("STORED", entry.NOT_SAMPLED, 1, False))
        os.remove(os.path.join(self.s, entry.CHECK_SAMPLE_PLAN))              # a second build's legs without the record
        with self.assertRaisesRegex(entry.InputRefused, "^CHECK-SAMPLE"):
            self.write({"thick-r": "DONE", "thick-r2": "DONE", "thick-order3": "DONE"}, 9)

    def test_an_order_leg_run_at_another_order_is_named_leg_order_and_nothing_read(self):
        """P10BC-R117 MINOR-3: an Order-4 run passed as thick-order5 (its resolved Solver.Order 4): LEG:ORDER, no change
        read; level r's leg itself at another Order: every order leg LEG:ORDER. The entry stored each time."""
        runs, all5 = os.path.join(self.tmp, "s", "runs"), {x: "DONE" for x in ("thick-r", "thick-r2", "thick-r4", "thick-order3",
                                                                                "thick-order5")}
        res = lambda leg: os.path.join(runs, leg, "fetched", "postpro", "palace_config_resolved.json")  # noqa: E731
        for k, (leg, order, want) in enumerate((("thick-order5", 4, ("LEG:ORDER", None)), ("thick-r", 3, ("LEG:ORDER",) * 2))):
            cfg = entry.load(res(leg))
            se.dump(res(leg), dict(cfg, Solver=dict(cfg["Solver"], Order=order)))
            w, c, _ = self.write(all5, 1 + k)
            ol = c["check_sample"]["order_legs"]
            self.assertEqual((w, ol["thick-order5"]["cause"], ol["thick-order3"]["cause"], ol["thick-order5"]["types"]),
                             ("STORED", *want, {}))

    def test_a_refused_second_mesh_step_plans_the_first_build_named_check_sample_mesh_and_stores_it(self):
        """P10BC-R117 MINOR-5: a sampled model whose second build's meshes differ: its first build planned with --second,
        its record CHECK-SAMPLE-MESH (never silently one model fewer); refused without it or with a second build not refused."""
        f, pf, _ = se.write_model(os.path.join(self.tmp, "f"), ("base", "cr2"))
        smp = entry.load(self.sample)
        smp["models"][0]["model"] = f
        se.dump(self.sample, smp)
        b = entry.load(os.path.join(self.s, "build.json"))
        b["check_sample"].update(first=f, sample_sha256=entry.entrycheck.sha256(self.sample), meshes_differ=["thick-base"])
        se.dump(os.path.join(self.s, "build.json"), b)
        cmd = ["plan", "--model", f, "--problem", pf, "--prefix", "x", "--form", "THEORY", "--check-sample", self.sample]
        self.assertEqual((run(cmd)[0], run(cmd[:-2] + ["--second", self.s])[0]), (2, 2))   # a sampled model's first build
        rc, out = run(cmd + ["--second", self.s])
        self.assertEqual(rc, 0, out)
        rec = entry.load(os.path.join(f, entry.CHECK_SAMPLE_PLAN))
        why = "CHECK-SAMPLE-MESH: 1 of the first build's meshes differ: thick-base"
        self.assertEqual((rec["cause"], rec["second"], rec["sampled"]), ("CHECK-SAMPLE-MESH", {"folder": self.s, "refusal": why}, True))
        w, c, _ = self.write({"thick-r": "DONE", "thick-r2": "DONE"}, 1, f, pf)
        self.assertEqual((w, c["check_sample"]["cause"], c["check_sample"]["second"]["refusal"]), ("STORED", "CHECK-SAMPLE-MESH", why))
        b["check_sample"]["meshes_differ"] = []
        se.dump(os.path.join(self.s, "build.json"), b)
        os.remove(os.path.join(f, "build-list.tsv"))
        rc, out = run(cmd + ["--second", self.s])
        self.assertEqual((rc, "was not refused" in " ".join(out)), (2, True))

    def test_a_second_build_whose_front_the_check_level_decided_is_check_sample_front_read_from_its_record(self):
        """the stated limit CHECK-SAMPLE-FRONT: a second build whose front_decided_by is its check level and whose every differing
        mesh is of a level the front joined: its own word in the refusal, the record's cause and the stored entry; a front of
        another level, a differing level the front did not join, or no front: CHECK-SAMPLE-MESH, today's text."""
        f, pf, _ = se.write_model(os.path.join(self.tmp, "f"), ("base", "cr2"))
        smp = entry.load(self.sample)
        smp["models"][0]["model"] = f
        se.dump(self.sample, smp)
        b = entry.load(os.path.join(self.s, "build.json"))
        check = buildlist.THIRD_LEVEL   # the second build's check level (the build's record: the level marked check_level)
        b["levels"] = [x for x in b.get("levels", []) if not x.get("check_level")] + [{"tag": check, "check_level": True}]
        b["check_sample"].update(first=f, sample_sha256=entry.entrycheck.sha256(self.sample),
                                 meshes_differ=["thick-base.msh2", "thick-cr2-plane-L1.msh2"])
        mesh = "CHECK-SAMPLE-MESH: 2 of the first build's meshes differ: thick-base.msh2,thick-cr2-plane-L1.msh2"
        for front, joined, want in ((check, ["base", "cr2", check], "CHECK-SAMPLE-FRONT"), ("cr2", ["base", "cr2", check], mesh),
                                    (check, ["base", check], mesh), (None, None, mesh)):
            c = dict(b, **({"front_decided_by": {"tag": front}, "joined_by_front": joined} if front else {}))
            why = bl.mesh_refusal(c)
            self.assertEqual(why.split(":")[0] if want != mesh else why, want)
        self.assertTrue(bl.mesh_refusal(dict(b, front_decided_by={"tag": check}, joined_by_front=["base", "cr2"])).endswith(
            "(the check level %s decided the front; every differing level joined by it)" % check))
        se.dump(os.path.join(self.s, "build.json"), dict(b, front_decided_by={"tag": check}, joined_by_front=["base", "cr2"]))
        rc, out = run(["plan", "--model", f, "--problem", pf, "--prefix", "x", "--form", "THEORY", "--check-sample", self.sample,
                       "--second", self.s])
        rec = entry.load(os.path.join(f, entry.CHECK_SAMPLE_PLAN))
        w, c, _ = self.write({"thick-r": "DONE", "thick-r2": "DONE"}, 1, f, pf)
        self.assertEqual((rc, rec["cause"], w, c["check_sample"]["cause"]), (0, "CHECK-SAMPLE-FRONT", "STORED", "CHECK-SAMPLE-FRONT"))

    def test_a_third_level_not_made_size_is_named_and_the_entry_stored(self):
        """P10BC-R117 MAJOR-1: a third level above the node table: its leg not made, the reason SIZE, the entry stored."""
        e0 = self.write({"thick-r": "DONE", "thick-r2": "DONE"})[2]["npz_sha256"]
        b = entry.load(os.path.join(self.s, "build.json"))
        next(sz for sz in b["sizes"] if sz["tag"] == "cr4")["thick_counts"] = {"V": 39000809, "E": 1, "F": 1, "T": 1}
        se.dump(os.path.join(self.s, "build.json"), b)
        os.remove(os.path.join(self.s, "build-list.tsv"))
        self.assertEqual(run(["plan", "--model", self.s, "--problem", self.ps, "--prefix", "x", "--form", "THEORY",
                              "--check-sample", self.sample])[0], 0)
        w, c, e = self.write({"thick-r": "DONE", "thick-r2": "DONE", "thick-order3": "DONE", "thick-order5": "DONE"}, 2)
        self.assertEqual((w, e["npz_sha256"], c["third_level_check"], c["third_level_reason"],
                          c["check_sample"]["third_level"]["cause"], c["check_sample"]["third_level"]["unknowns"]),
                         ("STORED", e0, None, "SIZE", "SIZE", 39000816))

if __name__ == "__main__":
    unittest.main()
