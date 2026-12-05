# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R104 (3), R106 (2): THE CHECK SAMPLE OF THE REBUILD (devcut.buildlist.check_sample, the step checksample): 32 built
3D models pooled over the chips, the first built model of each kind held, the rest over (chip, kind) in proportion by largest
remainder, each stratum's share by a seeded permutation; synthetic strata and model folders only."""
import collections
import io
import json
import os
import shutil
import tempfile
import unittest
from contextlib import redirect_stdout
from unittest import mock

from devcut import build, build_library, buildlist, entry, recipe
from devcut.tests import synth_entry as se

# 100 built models: chip A 50 of corner-single then 30 of window-plain, chip B 20 of corner-single (list order)
STRATA = [("A", "corner-single")] * 50 + [("A", "window-plain")] * 30 + [("B", "corner-single")] * 20


class TheDraw(unittest.TestCase):
    def test_the_first_of_each_kind_is_held_and_the_strata_get_their_largest_remainder_quotas(self):
        picked, forced = buildlist.check_sample(STRATA)
        self.assertEqual((len(picked), forced, forced <= picked), (32, {0, 50}, True))
        # not forced: 49 / 29 / 20 of 98 for 30 places: 15.0, 8.88, 6.12 -> 15, 8, 6 and the one left to the largest remainder
        got = collections.Counter(STRATA[k] for k in picked)
        self.assertEqual(got, {("A", "corner-single"): 16, ("A", "window-plain"): 10, ("B", "corner-single"): 6})

    def test_the_draw_repeats_for_its_seed_and_moves_with_another(self):
        a, b = buildlist.check_sample(STRATA)[0], buildlist.check_sample(STRATA)[0]
        self.assertEqual(a, b)
        self.assertEqual(buildlist.check_sample(STRATA, seed=buildlist.CHECK_SAMPLE_SEED)[0], a)
        self.assertNotEqual(buildlist.check_sample(STRATA, seed=1)[0], a)
        self.assertEqual(collections.Counter(STRATA[k] for k in buildlist.check_sample(STRATA, seed=1)[0]),
                         collections.Counter(STRATA[k] for k in a))          # the quotas do not depend on the seed

    def test_fewer_built_than_the_size_are_all_held_and_too_many_kinds_are_refused(self):
        self.assertEqual(buildlist.check_sample(STRATA[:20])[0], set(range(20)))
        with self.assertRaisesRegex(ValueError, "CHECK-SAMPLE"):
            buildlist.check_sample([("A", "kind-%d" % k) for k in range(33)])

    def test_a_tie_goes_to_the_stratums_first_appearance_its_forced_model_included(self):
        """P10BC-R117 MINOR-1 (CONTRACT-B5 3 (b)): (A, k) first at 0 (forced), (B, k) at 1-3, (A, k) again at 4-6: the two
        tie at remainder 20 of 35 and (A, k) takes the seat by its first appearance (0 < 1), all three of 4-6."""
        picked = buildlist.check_sample(TIES)[0]
        self.assertEqual((len(picked), sorted(picked & {1, 2, 3, 4, 5, 6})), (32, [1, 2, 4, 5, 6]))

    def test_the_golden_set_of_a_tie_bearing_pool_at_the_seed(self):
        """P10BC-R117 MINOR-2: the drawn positions pinned (the tie rule, the one stream in the strata's order, the seed);
        the set is a function of the whole list's order: the same models in another order draw another set."""
        self.assertEqual(buildlist.CHECK_SAMPLE_SEED, 20261205)
        self.assertEqual(sorted(buildlist.check_sample(TIES)[0]), GOLDEN)
        self.assertIn("function of the whole list's order", buildlist.CHECK_SAMPLE_RULE)
        order = [1, 2, 3, 0] + list(range(4, len(TIES)))       # the same models, chip B's first: another set of models
        self.assertNotEqual(sorted(order[p] for p in buildlist.check_sample([TIES[i] for i in order])[0]), GOLDEN)


# P10BC-R117: the review's tie-bearing pool and its drawn set at seed 20261205 (the code of this commit's draw)
TIES = [("A", "k")] + [("B", "k")] * 3 + [("A", "k")] * 3 + [("A", "z")] * 30
GOLDEN = [0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 16, 17, 19, 20, 21, 22, 23, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36]


class TheStep(unittest.TestCase):
    def run_step(self, d, lines):
        lp, out = os.path.join(d, "list.tsv"), os.path.join(d, "sample.json")
        with open(lp, "w") as f:
            f.write("".join("%s\t%s\n" % x for x in lines))
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = build_library.main(["checksample", "--list", lp, "--out", out])
        return rc, buf.getvalue(), (entry.load(out) if rc == 0 else None)

    def test_every_listed_model_gets_its_row_and_cause(self):
        with tempfile.TemporaryDirectory() as d:
            lines = []
            for k, (chip, kind) in enumerate(STRATA + [("B", "window-plain")]):
                m = os.path.join(d, "m%03d" % k)
                os.makedirs(m)
                with open(os.path.join(m, "build.json"), "w") as f:
                    json.dump({"built": k != 100, "kind": kind, "meshes": {"thick-base.msh2": ["%064x" % k, 10],
                                                                         "thin-base.msh2": ["0" * 64, 5]}}, f)
                lines.append((chip, m))
            rc, out, s = self.run_step(d, lines)
            self.assertEqual((rc, out.split()[:2]), (0, ["CHECKSAMPLE", "OK"]))
            rows = s["models"]
            self.assertEqual((s["size"], s["seed"], len(rows), sum(r["sampled"] for r in rows)), (32, 20261205, 101, 32))
            self.assertEqual({r["cause"] for r in rows if not r["sampled"]}, {entry.NOT_SAMPLED, "NOT-BUILT"})
            self.assertEqual((rows[100]["cause"], rows[0]["forced"], rows[50]["forced"]), ("NOT-BUILT", True, True))
            self.assertEqual(rows[3]["meshes"], {"thick-base.msh2": ["%064x" % 3, 10]})   # the thick meshes of the first build
            rc, out, _ = self.run_step(os.path.join(d, "m000"), lines + lines[:1])           # a model listed twice
            self.assertEqual((rc, out.split()[:2]), (2, ["CHECKSAMPLE", "REFUSED"]))


def level(tag, failed, err=""):
    """a corner level's record as devcut.build.passing_level gives it (its gates and its thick mesh's error)."""
    return {"tag": tag, "gates": {"pass": not failed, "failed": list(failed)}, "thick_tets": 6000000,
            "mesh": {"thick": {"error": err}}}


class TheThirdLevel(unittest.TestCase):
    """(a) the check sample's third level cr4: CAP on G8 alone (NL-R15 as for the class), else not built by its gates; never
    a cause of its model, never read by the depth ladder."""

    def test_the_constants_name_one_level_and_one_leg(self):
        self.assertEqual((buildlist.THIRD_LEVEL, build_library.LEG_OF_LEVEL[buildlist.THIRD_LEVEL]),
                         (recipe.JGAP_CAP_LEVEL, buildlist.THIRD_LEVEL_LEG))

    def test_a_failing_third_level_of_a_check_sample_is_recorded_and_ends_nothing(self):
        ok = {"base": {"final": "PASS", "attempts": []}}
        for failed, key, reason in ((["G8"], "cap", "CAP"), (["G7"], "not_built", "G7"), (["G7", "G8"], "not_built", "G7+G8")):
            L = build.level_state(level("cr4", failed), False, "cr4")
            self.assertEqual((L["check_level"], L[key]["reason"], L[key]["built"]), (True, reason, None))
            rec = dict(ok, levels=[level("cr2", []), L])
            self.assertEqual((build.cause(rec), build.number(rec, "corner-compound")), (None, None))
        self.assertNotIn("not_built", build.level_state(level("cr4", []), False, "cr4"))      # a built one: only the word

    def test_without_the_check_level_the_rules_are_as_before(self):
        ok = {"base": {"final": "PASS", "attempts": []}}
        for jg, failed, cause in ((True, ["G8"], None), (True, ["G7"], "cr4:G7"), (False, ["G8"], "cr4:G8")):
            L = build.level_state(level("cr4", failed), jg, None)
            self.assertEqual(("check_level" in L, "not_built" in L, "cap" in L), (False, False, cause is None))
            self.assertEqual(build.cause(dict(ok, levels=[L])), cause)
        self.assertEqual(build.cause(dict(ok, levels=[build.level_state(level("cr2", ["G8"]), True, "cr4")])), "cr2:G8")

    def test_the_depth_ladder_does_not_read_the_check_level(self):
        deep = level("cr4", ["NO-MESH"], "graded sweep: " + recipe.SWEEP_DEPTH_REFUSAL)
        rec = {"base": {"attempts": [level("base", [])]}, "levels": [level("cr2", []), build.level_state(deep, False, "cr4")]}
        self.assertIsNone(build.depth_refusal(rec))
        rec["levels"][1] = build.level_state(level("cr4", ["NO-MESH"], deep["mesh"]["thick"]["error"]), False, None)
        self.assertEqual(build.depth_refusal(rec)["tag"], "cr4")                          # the same level, not a check


MESHES = {"thick-base.msh2": ["%064x" % 1, 10], "thick-cr2.msh2": ["%064x" % 2, 20]}   # the first build's thick meshes


class TheSecondMeshStep(unittest.TestCase):
    """(a) the mesh step again for a sampled model (--check-sample, --first, --levels cr2,cr4; the cut and the build stubbed):
    read and refused before anything is cut; its first build's r and r / 2 meshes proven equal by sha256 after it."""

    def setUp(self):
        from devcut.tests.test_build_library import twins
        self.tmp = tempfile.mkdtemp(prefix="check-sample-")
        self.prob = twins(self.tmp)[1]
        self.first = os.path.join(self.tmp, "first")
        os.makedirs(self.first)
        pf = entry.problem_file_record(entry.read_problem(self.prob))
        se.dump(os.path.join(self.first, "build.json"), {"built": True, "levels_asked": ["cr2"], "meshes": MESHES,
                                                         "problem_file": pf})
        self.sample = os.path.join(self.tmp, "sample.json")
        se.dump(self.sample, {"rule": buildlist.CHECK_SAMPLE_RULE, "models": [dict(
            model=self.first, chip="A", kind="corner-compound", order=4, built=True, sampled=True, forced=False, cause=None,
            meshes=MESHES)]})

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def mesh(self, name, levels="cr2,cr4", first=None, third=(), differ=False, absent=False):
        """(exit code, the printed words, the check levels the build was given, MODEL_DIR) of the second mesh step."""
        model, calls = os.path.join(self.tmp, name), []

        def build_model(m, R, kind, prof, lv, keep_meshes=False, check_level=None):
            calls.append(check_level)
            meshes = dict(MESHES, **{"thick-cr4.msh2": ["%064x" % 3, 30]})
            meshes.update({"thick-cr2.msh2": ["%064x" % 9, 20]} if differ else {})
            if absent:
                meshes.pop("thick-cr2.msh2")
            rec = {"built": True, "cause": None, "levels_asked": list(lv), "meshes": meshes, "base": {"final_tag": "base"},
                   "levels": [level("cr2", []), build.level_state(level("cr4", list(third)), False, check_level)]}
            se.dump(os.path.join(m, "build.json"), rec)
            return rec
        argv = ["mesh", "--device", "d.npz", "--problem", self.prob, "--model", model, "--levels", levels, "--check-sample",
                self.sample, "--first", first or self.first]
        out = io.StringIO()
        with mock.patch.object(build_library.cut, "cut_problem", lambda *a: os.makedirs(model)), \
                mock.patch.object(build_library.localdev, "Device", lambda p: None), \
                mock.patch.object(build_library.build, "build_model", build_model), redirect_stdout(out):
            rc = build_library.main(argv)
        return rc, out.getvalue().split(), calls, model

    def test_the_second_build_adds_the_third_level_and_proves_the_first_builds_meshes(self):
        rc, out, calls, m = self.mesh("second")
        cs = entry.load(os.path.join(m, "build.json"))["check_sample"]
        self.assertEqual((rc, out[:2], calls, cs["first"], cs["meshes_equal"], cs["meshes_differ"]),
                         (0, ["MESH", "OK"], ["cr4"], self.first, sorted(MESHES), []))
        self.assertEqual((cs["third_level"], cs["order"], cs["kind"], cs["sample_sha256"]),
                         ({"tag": "cr4", "leg": "thick-r4", "built": True, "reason": None}, 4, "corner-compound",
                          entry.entrycheck.sha256(self.sample)))
        rc, out, _, m = self.mesh("capped", third=["G8"])                 # over the cell cap: not built, CAP; the model built
        self.assertEqual((rc, out[:2], entry.load(os.path.join(m, "build.json"))["check_sample"]["third_level"]["reason"]),
                         (0, ["MESH", "OK"], "CAP"))

    def test_a_first_build_mesh_that_differs_is_refused_and_recorded(self):
        rc, out, _, m = self.mesh("differs", differ=True)
        self.assertEqual((rc, out[:2]), (2, ["MESH", "REFUSED"]))
        self.assertIn("CHECK-SAMPLE-MESH", " ".join(out))
        self.assertEqual(entry.load(os.path.join(m, "build.json"))["check_sample"]["meshes_differ"], ["thick-cr2.msh2"])

    def test_a_first_build_mesh_absent_from_the_second_build_is_refused_and_recorded(self):   # P10BC-R117 MINOR-7
        rc, out, _, m = self.mesh("absent", absent=True)
        self.assertEqual((rc, out[:2], "CHECK-SAMPLE-MESH" in " ".join(out)), (2, ["MESH", "REFUSED"], True))
        cs = entry.load(os.path.join(m, "build.json"))["check_sample"]
        self.assertEqual((cs["meshes_differ"], cs["meshes_equal"]), (["thick-cr2.msh2"], ["thick-base.msh2"]))

    def test_the_sample_the_levels_and_the_problem_are_read_before_anything_is_cut(self):
        other = os.path.join(self.tmp, "other")
        for name, kw in (("l", {"levels": "cr2"}), ("l2", {"levels": "cr4,cr2"}), ("o", {"first": other})):
            rc, out, calls, m = self.mesh(name, **kw)
            self.assertEqual((rc, out[:2], calls, os.path.exists(m)), (2, ["MESH", "REFUSED"], [], False), name)
        se.dump(os.path.join(self.first, "build.json"), dict(entry.load(os.path.join(self.first, "build.json")),
                                                           problem_file={"sha256": "0" * 64, "key_digest": "k" * 64}))
        rc, out, calls, _ = self.mesh("p")                                # another problem file than the first build's
        self.assertEqual((rc, out[:2], calls, "problem file" in " ".join(out)), (2, ["MESH", "REFUSED"], [], True))
        s = entry.load(self.sample)
        s["models"][0].update(sampled=False, cause=entry.NOT_SAMPLED)
        se.dump(self.sample, s)
        rc, out, calls, _ = self.mesh("n")                                # a model the sample does not hold sampled
        self.assertEqual((rc, out[:2], calls, "not sampled" in " ".join(out)), (2, ["MESH", "REFUSED"], [], True))


if __name__ == "__main__":
    unittest.main()
