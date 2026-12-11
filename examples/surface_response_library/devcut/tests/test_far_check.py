# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE FAR RECIPE'S FAR CHECK AND ITS POST-SOLVE NET. On the plan's check sample a model built in its far form takes one
more mesh in its second build: the passing attempt's numbers by today's far mesh with the cure (its gates recorded, no
cause); a model built by the net takes none (said in its record). Its entry reads the change of level r's wall trace and
of each lift over the owned slots against that leg, bar GAP_CHECK_BARS on SA and MS (MA recorded); a miss is NOT-BUILT,
cause CONVERGENCE, chain farcheck:<Type>:<change>. The plan's far-net file names the ranks the prepare builds again by
today's far mesh with the cure (build.json far: net post-solve). Synthetic records and matrices only.
    run: python3 -m unittest discover -s examples/surface_response_library/devcut/tests -t examples/surface_response_library"""
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from devcut import build, buildlist, entry, prepare, recipe, samples  # noqa: E402
from devcut.tests import synth_entry as se  # noqa: E402
from devcut.tests.test_far_net import FAR, PASS, forms, planted  # noqa: E402

CHECKED = dict(FAR, check=True)   # the plan's check sample's second build


def far_meshes(calls):
    return [(c[1], c[2], c[3]) for c in calls if c[0] == "level" and c[2][0] == recipe.FAR_CHECK_TAG]


class TheFarCheckMesh(unittest.TestCase):
    def test_a_sampled_model_built_in_its_form_takes_the_far_check_mesh_by_today(self):   # hand case R5a
        rec, calls = planted({"law": PASS}, far=CHECKED)
        self.assertEqual(far_meshes(calls), [("law", ("farcheck", False), "today")])   # once, no retry, today's far form
        self.assertEqual((rec["built"], rec["far"]["built"], rec["far_check"]["tag"]), (True, "law", "farcheck"))

    def test_a_far_check_mesh_failing_its_gates_is_no_cause_and_takes_no_retry(self):
        rec, calls = planted({"law": {"base": [], "farcheck": ["G7"]}}, far=CHECKED)
        self.assertEqual(len(far_meshes(calls)), 1)
        self.assertEqual((rec["built"], rec["cause"], rec["far"]["net"], rec["far_check"]["gates"]["failed"]),
                         (True, None, False, ["G7"]))

    def test_a_model_built_by_the_net_has_no_far_check_leg_and_says_so(self):   # hand case R5c
        rec, calls = planted({"law": {"base": ["G4"]}, "today": PASS}, far=CHECKED)
        self.assertEqual(far_meshes(calls), [])
        self.assertEqual((rec["far"]["built"], rec["far_check"]["leg"], rec["far_check"]["tag"]), ("today", None, "farcheck"))
        self.assertIn("today's far mesh", rec["far_check"]["why"])

    def test_the_level_s_job_carries_the_far_check_s_form_not_the_build_s(self):   # the real level(), its job planted
        w = mock.Mock(far={"recipe": recipe.RECIPE_VERSION_FAR, "form": "law", "ends": "/m/slot-ends.json"},
                      region_size_max_um=None, wall_end_extent_um=None)

        def mesher_record(w, job, d, tag):
            job()
            return "TIMEOUT", None, None
        with mock.patch.object(build.mesh, "mesher_record", side_effect=mesher_record):
            for form, want in ((None, "law"), (recipe.FAR_TODAY, "today")):
                rec = build.level(w, None, "/d", recipe.FAR_CHECK_TAG, (0.1, 0.1, 0.5, 1.0), "base", 1.9, far_form=form)
                self.assertEqual((w.job.call_args.kwargs["far_form"], rec["far_form"]), (want, want))
                self.assertEqual(w.job.call_args.kwargs["cure_ends"], "/m/slot-ends.json")   # the cure in both

    def test_the_far_check_mesh_of_a_class_cut_keeps_the_passing_attempt_s_gap_field(self):   # its job, planted
        w = mock.Mock(far={"recipe": recipe.RECIPE_VERSION_FAR, "form": "faced-sheet", "ends": "/m/slot-ends.json"},
                      region_size_max_um=None, wall_end_extent_um=None)

        def mesher_record(w, job, d, tag):
            job()
            return "TIMEOUT", None, None
        with mock.patch.object(build.mesh, "mesher_record", side_effect=mesher_record):
            for gf in ("fixed", None):   # a class cut's passing attempt (the gap field fixed); a cut of no class
                a0 = {"tag": "base", "recipe": [0.1, 0.1, 0.5, 1.0], "gap_field": gf}
                rec = build.far_check_leg(w, None, "/d", a0, "base", 1.9, retry=False)
                kw = w.job.call_args.kwargs
                self.assertEqual((rec["tag"], kw["far_form"], kw.get("gap_field")), (recipe.FAR_CHECK_TAG, "today", gf))

    def test_an_unsampled_model_and_today_s_recipe_have_none(self):   # hand case R5d
        self.assertNotIn("far_check", planted({"law": PASS})[0])
        self.assertNotIn("far_check", planted({None: PASS}, far=None)[0])

    def test_the_build_list_names_its_leg_far_and_today_s_words_are_today_s(self):
        self.assertEqual(buildlist.sample_word(buildlist.FAR_CHECK_LEG), "far")
        today = {k: v for k, v in buildlist.SAMPLE_WORDS.items() if k != buildlist.FAR_CHECK_LEG}
        self.assertEqual(today, {"thick-countcheck": "count", "thick-gapcheck": "gap", "thick-r4": "level3",
                                 "thick-order3": "order", "thick-order5": "order"})


class TheFarCheckLegPriced(unittest.TestCase):
    """the far check's mesh readings beside the build record's sizes (no cause, in-plane refusal or number reads them) and
    the build list's price of its leg by them: before they were recorded the plan step refused the leg (a prepare fault)."""

    def test_the_build_record_keeps_the_far_check_s_readings_beside_its_sizes(self):
        def readings(d, tag, gated=False):
            return {"tag": tag, "thick_tets": 1507538, "thick_counts": se.counts(0)}
        with mock.patch.object(build, "readings", side_effect=readings):
            rec, _ = planted({"law": PASS}, far=CHECKED)
            net, _ = planted({"law": {"base": ["G4"]}, "today": PASS}, far=CHECKED)
        self.assertEqual(rec["far_check"]["readings"], readings(None, recipe.FAR_CHECK_TAG))
        self.assertEqual([s["tag"] for s in rec["sizes"]], ["base", "cr2"])   # the model's meshes only
        self.assertNotIn("readings", net["far_check"])   # built by the net: no far check mesh, no readings

    def test_the_plan_step_prices_the_far_check_leg_by_its_readings(self):
        with tempfile.TemporaryDirectory() as tmp:
            mdir, prob, _ = se.write_model(tmp, ("base", "cr2"))
            lp, bp = os.path.join(mdir, "lib", "legs.json"), os.path.join(mdir, "build.json")
            legs, b = entry.load(lp)["legs"], entry.load(bp)
            leg = dict(legs[0], name=buildlist.FAR_CHECK_LEG, tag=recipe.FAR_CHECK_TAG)
            se.dump(lp, dict(entry.load(lp), legs=legs + [leg]))
            fc = {"tag": recipe.FAR_CHECK_TAG, "recipe": b["base"]["attempts"][0]["recipe"],
                  "gates": {"pass": True, "failed": []}}
            se.dump(bp, dict(b, far_check=fc))
            with self.assertRaisesRegex(ValueError, "leg thick-farcheck: no thick tetrahedra or mesh counts"):
                buildlist.model_rows(mdir, "x", prob, "3d/k")   # a far check without its readings: refused by name
            se.dump(bp, dict(b, far_check=dict(fc, readings=dict(b["sizes"][0], tag=recipe.FAR_CHECK_TAG))))
            rows = buildlist.model_rows(mdir, "x", prob, "3d/k")
        self.assertEqual([(r["name"], r["sample"]) for r in rows], [("x-thick-r", "-"), ("x-thick-r2", "-"),
                                                                    ("x-thick-farcheck", "far")])
        self.assertEqual((rows[2]["unknowns"], rows[2]["layout"]), (rows[0]["unknowns"], rows[0]["layout"]))


class ThePostSolveNet(unittest.TestCase):
    def test_a_rank_of_the_far_net_file_is_built_by_today_s_ladder_and_names_its_miss(self):   # hand case R5b
        miss = {"rank": 7, "asked": "law", "cause": "farcheck:SA:+0.6100%"}
        rec, calls = planted({"today": PASS}, far=dict(CHECKED, post_solve=miss))
        self.assertEqual((forms(calls, "worker"), [c[2] for c in calls if c[0] == "base"]), (["today"], [{}]))
        self.assertEqual({k: rec["far"][k] for k in ("asked", "built", "net", "cause")},
                         {"asked": "law", "built": "today", "net": "post-solve", "cause": "farcheck:SA:+0.6100%"})
        self.assertEqual(build.far_words(rec), "FAR NET post-solve today asked law cause farcheck:SA:+0.6100% cure 4/4")
        self.assertIsNone(rec["far_check"]["leg"])   # a build by today's far mesh: nothing to compare

    def reader(self, doc, rank=7, rv=recipe.RECIPE_VERSION_FAR):
        with tempfile.TemporaryDirectory() as D:
            if doc is not None:
                with open(os.path.join(D, recipe.FAR_NET_FILE), "w") as f:
                    f.write(doc if isinstance(doc, str) else json.dumps(doc))
            return prepare.far_net_row(D, rank, rv, {"models": [{"rank": 3}, {"rank": 7}]})

    def test_the_reader_returns_the_rank_s_row_or_none(self):
        row = {"rank": 7, "asked": "faced-sheet", "cause": "farcheck:MS:-0.5500%"}
        self.assertEqual(self.reader({"ranks": [row]}), row)
        self.assertIsNone(self.reader({"ranks": [row]}, rank=3))
        self.assertIsNone(self.reader(None))   # no file: no rank is netted

    def test_the_reader_refuses_by_name(self):
        ok = {"rank": 7, "asked": "law", "cause": "farcheck:SA:+0.6100%"}
        for doc, rv, words in (
                ("{not json", recipe.RECIPE_VERSION_FAR, "not of the form"),
                ({"rank": [7]}, recipe.RECIPE_VERSION_FAR, "not of the form"),
                ({"ranks": [{"rank": 7, "asked": "law"}]}, recipe.RECIPE_VERSION_FAR, "not of the form"),
                ({"ranks": [dict(ok, rank="7")]}, recipe.RECIPE_VERSION_FAR, "rows not of the form"),
                ({"ranks": [dict(ok, rank=True)]}, recipe.RECIPE_VERSION_FAR, "rows not of the form"),
                ({"ranks": [ok]}, recipe.RECIPE_VERSION, "a plan of today's recipe"),
                ({"ranks": [dict(ok, rank=9)]}, recipe.RECIPE_VERSION_FAR, "ranks not in the plan [9]"),
                ({"ranks": [ok, ok]}, recipe.RECIPE_VERSION_FAR, "ranks twice [7]"),
                ({"ranks": [dict(ok, asked="today")]}, recipe.RECIPE_VERSION_FAR, "ranks already built by the net [7]")):
            with self.subTest(doc=doc, rv=rv), self.assertRaises(samples.Refused) as e:
                self.reader(doc, rv=rv)
            self.assertIn("FAR-NET", str(e.exception))
            self.assertIn(words, str(e.exception))


ROWS = ["lift-001", "lift-002", "mode-000", "mode-001"]   # two lifts, then the wall modes (devcut.drive's rows)


def q_of(diag, slot1=None):
    """a leg's Q: every Type's matrix of slot 0 diagonal DIAG ({Type: 4 values}); slot 1 (not owned) SLOT1 or DIAG."""
    return {"Q": {(t, s): np.diag((slot1 if s == 1 and slot1 else diag)[t]) for t in ("SA", "MS", "MA") for s in (0, 1)}}


class TheFarCheckReading(unittest.TestCase):
    def read(self, mine, check, gates=None, farc=True, end=entry.DONE):
        fc = {"tag": "farcheck", "gates": gates if gates is not None else {"pass": True, "failed": []}}
        legs = {"R": mine, "F": check}
        with mock.patch.object(entry, "drive_R", return_value=1.9), \
                mock.patch.object(entry.legread, "read_leg", side_effect=lambda d, rows, R, n: legs[d]):
            return entry.far_check_record({"far_check": fc}, [{"leg": "m-thick-farcheck", "dir": "F", "end_word": end}]
                                          if farc else [], {"dir": "R"}, {"rows": ROWS}, {"slots_n": 2, "owned": 1})

    TODAY = {t: [2.0, 3.0, 5.0, 7.0] for t in ("SA", "MS", "MA")}

    def test_within_the_bar_on_the_wall_trace_and_every_lift_passes(self):
        rec, bad = self.read(q_of({t: [x * 1.004 for x in v] for t, v in self.TODAY.items()}), q_of(self.TODAY))
        self.assertEqual((bad, rec["word"], rec["types"]["SA"]["verdict"]), ([], "READ", "PASS"))
        self.assertAlmostEqual(rec["types"]["MS"]["wall_trace"], 0.004)

    def test_one_lift_beyond_the_bar_misses_ma_is_recorded_and_a_slot_not_owned_is_not_read(self):
        mine = dict(self.TODAY, SA=[2.0, 3.0 * 1.006, 5.0, 7.0], MA=[2.0 * 1.2, 3.0, 5.0, 7.0])
        rec, bad = self.read(q_of(mine, slot1={t: [9.0, 9.0, 9.0, 9.0] for t in self.TODAY}), q_of(self.TODAY))
        self.assertEqual((bad, rec["types"]["MA"]["verdict"], rec["types"]["MS"]["verdict"]), (["SA"], "RECORDED", "PASS"))
        self.assertAlmostEqual(rec["types"]["SA"]["largest"], 0.006)
        self.assertAlmostEqual(rec["types"]["SA"]["lifts"][0], 0.0)

    def test_a_zero_reference_has_no_value_and_misses(self):
        zero = dict(self.TODAY, MS=[0.0, 3.0, 5.0, 7.0])
        rec, bad = self.read(q_of(self.TODAY), q_of(zero))
        self.assertEqual((bad, rec["types"]["MS"]["largest"]), (["MS"], None))

    def test_a_leg_that_cannot_be_read_has_its_word_and_no_verdict(self):   # D: never a miss
        for kw, word in (({"gates": {}}, "NO-LEG"), ({"gates": {"pass": False, "failed": ["G4"]}}, "MESH:G4"),
                         ({"farc": False}, "NOT-MADE"), ({"end": "TIMEOUT"}, "LEG:TIMEOUT")):
            with self.subTest(word=word):
                rec, bad = self.read(None, None, **kw)
                self.assertEqual((rec["word"], bad, rec["types"]), (word, [], {}))


if __name__ == "__main__":
    unittest.main()
