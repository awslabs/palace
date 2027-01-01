# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R85 (4), R87 (ME-R41 (4) as amended by ME-R43 (2)): THE COUNT CHECK of the 3D models: the sample (drawn from the
plan: the first model of each (kind, class) and every 64th within it, devcut.samples, P10BC-R153 (5); a model's extract),
the leg's OWN ROW of the node table (one node only, its forced class in the build list's 19th column; SIZE
where it does not fit), the drive set at twice the count (F4's row precondition is the stored entry's, not this leg's), and
the record count_check in records/convergence.json (the trace share above the count and the check drives served at both
counts, from the one leg; information, no bar; NOT SAMPLED / SIZE / a leg not DONE named, the entry stored all the same)."""
import argparse
import contextlib
import gzip
import io
import json
import os
import shutil
import tempfile
import unittest
from unittest import mock

import numpy as np

from devcut import build_library as bl, buildlist, drive, entry, recipe, samples
from devcut.tests import synth_entry as se
from devcut.tests.test_samples import plan_samples
from devcut.tests.test_drive import two_conductor_wall

K2 = recipe.COUNT_CHECK_K


def run(argv):
    """(exit code, the printed lines) of the command."""
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = bl.main(argv)
    return rc, out.getvalue().splitlines()


def set_build(mdir, **kw):
    p = os.path.join(mdir, "build.json")
    b = dict(entry.load(p), **kw)
    se.dump(p, b)
    return b


def small(mdir, factor=0.5):
    """the model's r level made smaller (its thick counts x FACTOR): its count check leg fits one node by the row."""
    b = entry.load(os.path.join(mdir, "build.json"))
    sizes = [dict(s, thick_counts={k: int(v * factor) for k, v in s["thick_counts"].items()}) for s in b["sizes"]]
    return set_build(mdir, sizes=sizes)


class CountSample(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="p10i-countcheck-")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_the_first_model_of_each_kind_and_every_64th_in_build_order(self):
        kinds = ["corner-compound"] * 200
        kinds[5], kinds[70], kinds[71] = "window-plain", "corner-fillet", "window-plain"
        self.assertEqual(buildlist.count_check_sample(kinds), {0, 64, 128, 192, 5, 70})
        self.assertEqual(buildlist.count_check_sample(["corner-compound"] * 64), {0})
        self.assertIn(64, buildlist.count_check_sample(["corner-compound"] * 65))   # the stride's last block kept
        self.assertEqual(buildlist.count_check_sample([]), set())
        self.assertEqual((buildlist.COUNT_SAMPLE_EVERY, recipe.COUNT_CHECK_K, buildlist.COUNT_SAMPLE_RULE[:13]),
                         (64, 2 * recipe.MODE_COUNT, "P10BC-R87 (b)"))

    def test_the_leg_has_its_own_row_of_one_node_and_size_beyond_it(self):
        """80,000 B an unknown (the K-320 leg's 79,229 rounded up), the table's node and its share 3/4: one node holds
        14,950,312 unknowns; the count check leg's peak by its row; above it SIZE (no second node)."""
        self.assertEqual((buildlist.COUNT_CHECK_ROW["bytes_per_unknown"], buildlist.COUNT_CHECK_ROW["nodes"]), (80000, 1))
        self.assertTrue(buildlist.count_check_fits(14950312))
        self.assertFalse(buildlist.count_check_fits(14950313))
        self.assertTrue(buildlist.leg_nodes(14950313)[0] == 1)       # the table's own row would still say one node
        nodes, word, peak, minutes, limit = buildlist.count_check_estimate("MUMPS", 323, 8132362)
        self.assertEqual((nodes, word, peak), (1, "COUNT-CHECK-ROW", 650.6))
        self.assertEqual(minutes, round(buildlist.leg_minutes("MUMPS", 323, 8132362, 1), 2))   # no fill row: the upper law
        with self.assertRaises(ValueError) as e:
            buildlist.count_check_estimate("MUMPS", 323, 14950313)
        self.assertTrue(str(e.exception).startswith("SIZE"))

    def test_the_models_extract_records_its_kind_place_and_cause(self):
        """P10BC-R155 (2): drawn from the plan (devcut.samples.draw, by (kind, class)), a model's extract of the plan's samples
        (devcut.samples.count_extract) carries its word and cause: none, SIZE (its leg at twice the count does not fit one
        node by the row) or NOT SAMPLED; configure reads it (the drawing step of before, over built models, is gone)."""
        m = [se.write_model(os.path.join(self.tmp, k), ("base", "cr2"))[0] for k in "acd"]
        small(m[0])
        small(m[2])                                                   # m[1] keeps 16,007,538 unknowns: SIZE
        s, rows = plan_samples(os.path.join(self.tmp, "samples.json")), []
        for k, (mdir, kind, word) in enumerate(zip(m, ("corner-compound", "window-plain", "corner-compound"), (1, 1, 0))):
            n = buildlist.unknowns(entry.load(os.path.join(mdir, "build.json"))["sizes"][0]["thick_counts"], 4)
            p = samples.count_extract(os.path.join(self.tmp, "c%d.json" % k), s,
                                      {"rank": k, "kind": kind, "count": bool(word)}, mdir, n, buildlist.NODE_TABLE)
            rows.append(entry.load(p)["models"][0])
        self.assertEqual([(os.path.basename(os.path.dirname(r["model"])), r["order"], r["kind"], r["sampled"], r["cause"])
                          for r in rows], [("a", 0, "corner-compound", True, None), ("c", 1, "window-plain", True, "SIZE"),
                                           ("d", 2, "corner-compound", False, "NOT SAMPLED")])
        self.assertEqual(rows[1]["unknowns"], 16007538)

    def test_the_plan_gives_the_leg_its_row_one_node_and_its_class_in_column_19(self):
        mdir, prob, _ = se.write_model(self.tmp, ("base", "cr2"))
        small(mdir)
        lp = os.path.join(mdir, "lib", "legs.json")
        se.dump(lp, dict(entry.load(lp), legs=entry.load(lp)["legs"] + [
            {"name": buildlist.COUNT_CHECK_LEG, "tag": "base", "sources": 3 + K2}]))
        rc, out = run(["plan", "--model", mdir, "--problem", prob, "--prefix", "x", "--form", "THEORY"])
        self.assertEqual(rc, 0, out)                                  # the count check leg is no level: two levels, THEORY
        with open(os.path.join(mdir, "build-list.tsv")) as f:
            rows = [r.rstrip("\n").split("\t") for r in f]
        self.assertEqual([(r[0], len(r)) for r in rows], [("x-thick-r", 21), ("x-thick-r2", 21), ("x-thick-countcheck", 21)])
        self.assertEqual((rows[2][2], rows[2][4], rows[2][17], rows[2][18]), ("r8g.48xlarge:1:192", "640.3", "8003769",
                                                                            "r8g.48xlarge:1:192"))
        self.assertEqual([(r[18], r[19]) for r in rows], [("", "-"), ("", "-"), ("r8g.48xlarge:1:192", "count")])   # R102
        os.remove(os.path.join(mdir, "build-list.tsv"))
        b = entry.load(os.path.join(mdir, "build.json"))
        set_build(mdir, sizes=[dict(s, thick_counts=se.counts(k)) for k, s in enumerate(b["sizes"])])   # 16,007,538
        rc, out = run(["plan", "--model", mdir, "--problem", prob, "--prefix", "x", "--form", "THEORY"])
        self.assertEqual((rc, "SIZE" in out[-1]), (2, True))          # a leg that does not fit one node is never planned

    def test_the_drive_set_at_twice_the_count_is_not_held_to_f4s_row_precondition(self):
        X, T, cond = two_conductor_wall()
        g = np.array([0 if v == 0 else 1 if v == 7 else -1 for v in cond.tolist()], np.int32)
        c = {"gmap": {0: 0, 7: 1}, "K": recipe.MODE_COUNT, "K_cause": recipe.MODE_COUNT_CAUSE, "k_inputs": {"planted": 1},
             "X": X, "T": T, "group": g, "sheets_z": [0.0], "box": (X.min(axis=0), X.max(axis=0))}
        P = {"z0": 0.0, "R": 1.9, "K": recipe.MODE_COUNT, "K_cause": recipe.MODE_COUNT_CAUSE}
        for kw, cw, want in (({"count_check": True}, c, ("BASIS-REACHED", K2)), ({}, dict(c, K=K2), ("CHECK-ROWS", None))):
            with mock.patch.object(drive, "cut_wall", return_value=cw), mock.patch.object(drive, "wall_refusal"), \
                    mock.patch.object(drive, "wall_basis", side_effect=drive.Refused("BASIS-REACHED", "")) as wb, \
                    self.assertRaises(drive.Refused) as e:
                drive.make("/nonexistent", "base", P, **kw)
            self.assertEqual((e.exception.sub, wb.call_args[0][4] if wb.called else None), want)

    def test_the_configure_step_reads_the_sample_before_it_writes(self):
        mdir = se.write_model(self.tmp, ("base",))[0]
        s = os.path.join(self.tmp, "s.json")
        se.dump(s, {"rule": buildlist.COUNT_SAMPLE_RULE, "models": [{"model": mdir, "order": 3, "kind": "corner-compound",
                                                                      "unknowns": 1, "sampled": False, "cause": "NOT SAMPLED"}]})
        self.assertIsNone(bl.count_check_planned(argparse.Namespace(count_sample=s), mdir))
        self.assertEqual(entry.load(os.path.join(mdir, entry.COUNT_CHECK_PLAN))["cause"], "NOT SAMPLED")
        self.assertIsNone(bl.count_check_planned(argparse.Namespace(count_sample=None), os.path.join(self.tmp, "other")))
        with self.assertRaises(bl.StepRefused):
            bl.count_check_planned(argparse.Namespace(count_sample=s), os.path.join(self.tmp, "other"))
        self.assertFalse(os.path.exists(os.path.join(self.tmp, "other")))


class CountCheckRecord(unittest.TestCase):
    """the entry writer's record of the count check, on the synthetic two-level model (one owned slot) with a count check
    leg whose response is a known matrix over [CHECK, CHECK2, the 1 + 320 rows]."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="p10i-countrec-")
        self.mdir, self.prob, _ = se.write_model(self.tmp, ("base", "cr2"))

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def add_leg(self):
        """the count check leg (its drive set, traces manifest, legs.json row, fetched tables, run inputs) and the plan."""
        m, rows = self.mdir, ["lift-001"] + ["mode-%03d" % j for j in range(K2)]
        d = entry.load(os.path.join(m, "drive", "drive.json"))
        os.makedirs(os.path.join(m, buildlist.COUNT_CHECK_DRIVE))
        se.dump(os.path.join(m, buildlist.COUNT_CHECK_DRIVE, "drive.json"), {"K": K2, "K_cause": recipe.COUNT_CHECK_CAUSE,
                "rows": rows, "groups": d["groups"], "wall_sha256": d["wall_sha256"]})
        lp = os.path.join(m, "lib", "legs.json")
        lib = entry.load(lp)
        se.dump(lp, dict(lib, legs=lib["legs"] + [{"name": buildlist.COUNT_CHECK_LEG, "tag": "base", "sources": len(rows) + 2}]))
        os.makedirs(os.path.join(m, "lib", buildlist.COUNT_CHECK_LEG))
        self.q = {(t, s): se.rows_q(len(rows), 100 + 3 * i + s, 1.0) for i, t in enumerate(se.TYPES) for s in range(len(lib["slots"]))}
        se.write_leg(os.path.join(self.tmp, "runs", "cc", "fetched"), rows, self.q, drive.check_rows(2, K2), len(lib["slots"]))
        man = {n + ".csv": "%064x" % (k + 7) for k, n in enumerate(["check", "check2"] + rows)}
        os.makedirs(os.path.join(m, buildlist.COUNT_CHECK_TRACES))
        with open(os.path.join(m, buildlist.COUNT_CHECK_TRACES, "trace-manifest.tsv"), "w") as f:
            f.write("".join("%s\t%s\n" % kv for kv in man.items()))
        se.write_inputs(os.path.join(self.tmp, "runs", "cc"), "%064x" % 0, man, os.path.join(m, "lib", "ownership.csv"))
        self.plan({"cause": None, "sampled": True})

    def plan(self, kw):
        se.dump(os.path.join(self.mdir, entry.COUNT_CHECK_PLAN), dict({"model": self.mdir, "order": 0, "kind": "corner-compound",
                "unknowns": 8003769, "rule": buildlist.COUNT_SAMPLE_RULE, "sample": "/s", "sample_sha256": "0" * 64}, **kw))

    def write(self, word=None, serial=1):
        """the entry written by the writer with the count check leg (ending WORD) when WORD is given; its records."""
        names = {"base": "thick-r", "cr2": "thick-r2"}
        plan = dict(se.PLAN, limit_form="THEORY", legs=[{"name": "run-" + names[t], "config": os.path.join(
            self.mdir, "lib", names[t], "config.json"), "level": i} for i, t in enumerate(("base", "cr2"))])
        legs = [{"leg": "run-" + names[t], "dir": os.path.join(self.tmp, "runs", names[t], "fetched"), "end_word": "DONE",
                 "node_h": 0.25} for t in ("base", "cr2")]
        if word:
            plan["legs"].append({"name": "run-cc", "config": os.path.join(self.mdir, "lib", buildlist.COUNT_CHECK_LEG,
                                                                          "config.json"), "level": 2})
            legs.append({"leg": "run-cc", "dir": os.path.join(self.tmp, "runs", "cc", "fetched"), "end_word": word,
                         "node_h": 0.5})
        P = entry.read_problem(self.prob)
        t = os.path.join(self.tmp, "store", "3d", P["key"], entry.RECIPE_VERSION, entry.profile_stamp(P["profile"]), "THEORY",
                         "b%04d" % serial)
        out = entry.write_entry(self.prob, plan, legs, os.path.join(self.mdir, "drive", "basis.npz"), t)
        p = os.path.join(t, "records", "convergence.json")
        with open(p if os.path.isfile(p) else p + ".gz", "rb") as f:
            raw = f.read()
        return out, json.loads(raw if os.path.isfile(p) else gzip.decompress(raw)), entry.load(os.path.join(t, "entry.json"))

    def test_the_record_holds_the_trace_share_above_the_count_and_the_check_drives_at_both_counts(self):
        (w0, _, _), c0, e0 = self.write()
        self.assertNotIn("count_check", c0)                           # no sample, no leg: no record
        self.add_leg()
        (w1, _, _), c1, e1 = self.write("DONE", 2)
        self.assertEqual((w0, w1, e1["npz_sha256"], e1["limit"]["levels_um"]), ("STORED", "STORED", e0["npz_sha256"],
                                                                               [0.01, 0.005]))   # the stored entry unchanged
        cc, C, n = c1["count_check"], drive.check_rows(2, K2), 1 + recipe.MODE_COUNT
        self.assertEqual((cc["K"], cc["K2"], cc["cause"], cc["words"], cc["order"], cc["kind"]),
                         (160, 320, None, "information, no bar", 0, "corner-compound"))
        for t in se.TYPES:
            Q = self.q[(t, 0)]                                         # the one owned slot (slot 1: the other edges)
            d = np.diag(Q)[1:]
            self.assertAlmostEqual(cc["types"][t]["trace_share_above"], d[160:].sum() / d.sum(), places=14)
            for nm, c in zip(("CHECK", "CHECK2"), C):
                self.assertEqual(cc["types"][t][nm]["at_2K"], float(c @ Q @ c))
                self.assertAlmostEqual(cc["types"][t][nm]["at_K"] / float(c[:n] @ Q[:n, :n] @ c[:n]), 1.0, places=14)
                self.assertNotAlmostEqual(cc["types"][t][nm]["at_K"] / cc["types"][t][nm]["at_2K"], 1.0, places=3)

    def test_a_leg_not_done_and_a_model_not_sampled_are_named_and_the_entry_stored(self):
        self.add_leg()
        (w, _, _), c, _ = self.write("STOPPED")
        self.assertEqual((w, c["count_check"]["cause"], c["count_check"]["types"]), ("STORED", "LEG:STOPPED", {}))
        for cause in ("NOT SAMPLED", "SIZE"):
            self.plan({"cause": cause, "sampled": cause == "SIZE"})
            (w, _, _), c, _ = self.write(serial=3 if cause == "SIZE" else 2)
            self.assertEqual((w, c["count_check"]["word"], c["count_check"]["cause"], c["count_check"]["unknowns"]),
                             ("STORED", "NOT SAMPLED", cause, 8003769))   # R87 (c): NOT SAMPLED, cause SIZE


if __name__ == "__main__":
    unittest.main()
