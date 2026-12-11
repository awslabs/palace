# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""A FORCED CHECK SAMPLE THAT CANNOT RUN PASSES TO THE NEXT OF ITS KIND (P10BC-R183 (3), MINORS-OWED 160): the extra legs a
model cannot run by the rules that decide them at prepare (devcut.buildlist.check_legs_unfit: the third level over the cell
cap or no node count, an order leg no node count holds, a count check no one node holds), the walk of the samples step
(devcut.samples.pass_forced) and its record in samples.json, the forced model's own build at that step (check_fit)."""
import json
import os
import tempfile
import unittest
from unittest import mock

from devcut import buildlist, samples
from devcut.tests.test_samples import device, plan_dir

STRUMPACK = buildlist.NODE_TABLES["STRUMPACK"]


def counts(n):
    """a tetrahedral mesh's counts in the ratios V : E : F : T = 1 : 7 : 12 : 6 (Order 3, 4, 5: 27 n, 64 n, 125 n unknowns)."""
    return {"V": n, "E": 7 * n, "F": 12 * n, "T": 6 * n}


def record(n_r, n_r4, cap=False, r4_pass=True, built=True):
    """a build record with the third level as the check level: level r's counts (the base) N_R, the third level's N_R4."""
    r4 = dict({"tag": buildlist.THIRD_LEVEL, "gates": {"pass": r4_pass}, "check_level": True},
              **({"cap": {"reason": "CAP"}} if cap else {}))
    return {"built": built, "cause": None if built else "MESH-GATE", "base": {"final_tag": "base"},
            "sizes": [{"tag": "base", "thick_counts": counts(n_r)}, {"tag": "cr2", "thick_counts": counts(4 * n_r)},
                      {"tag": buildlist.THIRD_LEVEL, "thick_counts": counts(n_r4)}],
            "levels": [{"tag": "cr2", "gates": {"pass": True}}, r4]}


class LegsUnfit(unittest.TestCase):
    def test_rank_0s_sizes_end_its_third_level_order_5_and_count_check_size(self):
        b = record(368750, 800000)            # level r: 23.6 M at Order 4, 46.1 M at Order 5; r / 4: 51.2 M
        self.assertEqual(buildlist.check_legs_unfit(b, STRUMPACK, count=True),
                         {"thick-order5": "SIZE", buildlist.THIRD_LEVEL_LEG: "SIZE", buildlist.COUNT_CHECK_LEG: "SIZE"})
        self.assertEqual(buildlist.check_legs_unfit(b, STRUMPACK), {"thick-order5": "SIZE", buildlist.THIRD_LEVEL_LEG: "SIZE"})
        # rehearsal 2's own third level, 43.6 M: two nodes hold it by STRUMPACK's table of decision 2595 (to 49.3 M)
        self.assertEqual(buildlist.check_legs_unfit(record(368750, 681250), STRUMPACK, count=True),
                         {"thick-order5": "SIZE", buildlist.COUNT_CHECK_LEG: "SIZE"})

    def test_a_model_whose_legs_fit_gives_nothing_and_the_cap_and_a_failed_level_are_read(self):
        self.assertEqual(buildlist.check_legs_unfit(record(100000, 400000), STRUMPACK, count=True), {})
        self.assertEqual(buildlist.check_legs_unfit(record(100000, 400000, cap=True, r4_pass=False), STRUMPACK),
                         {buildlist.THIRD_LEVEL_LEG: "CAP"})
        self.assertEqual(buildlist.check_legs_unfit(record(100000, 10 ** 7, r4_pass=False), STRUMPACK), {})  # its gates
        with self.assertRaisesRegex(ValueError, "^NOT-BUILT: MESH-GATE"):
            buildlist.check_legs_unfit(record(100000, 400000, built=False), STRUMPACK)

    def test_the_size_rule_is_the_plans_own(self):
        for n in (9 * 10 ** 6, 9513466, 9513467, 24460933, 24460934, 31871244, 31871245, 39 * 10 ** 6, 4 * 10 ** 7):
            for p in (3, 4, 5):
                self.assertEqual(buildlist.order_leg_nodes(n, p, STRUMPACK),
                                 buildlist.order_leg_estimate("STRUMPACK", 160, n, p, STRUMPACK)[0])


def models(kinds, checked=()):
    """draw's rows: rank k of KINDS[k], the first of each kind forced, CHECKED sampled too; count words at rank 0."""
    first = {}
    for k, kind in enumerate(kinds):
        first.setdefault(kind, k)
    return [{"rank": k, "name": "r%05d" % k, "kind": kind, "label": None, "cut": "OK", "class": False, "gap_um": None,
             "count": k == 0, "check": k in first.values() or k in checked, "check_forced": k in first.values()}
            for k, kind in enumerate(kinds)]


class Walk(unittest.TestCase):
    def test_the_forced_model_passes_to_the_next_of_its_kind_that_fits_and_each_read_says_why(self):
        ms = models(["c", "w", "c", "c", "c", "w"], checked=(2,))
        ms[3]["cut"] = "CONDUCTORS"
        fit = {0: ({"thick-order5": "SIZE"}, None), 1: ({}, None), 4: ({}, None)}
        seen = []
        samples.pass_forced(ms, lambda m: seen.append(m["rank"]) or fit[m["rank"]])
        self.assertEqual(seen, [0, 4, 1])     # the sampled rank 2 is not read, the cut-refused rank 3 is not built
        self.assertEqual([(m["rank"], m["check"], m["check_forced"]) for m in ms if m["check"]],
                         [(1, True, True), (2, True, False), (4, True, True)])
        cp = {m["rank"]: m.get("check_pass") for m in ms}
        self.assertEqual(cp[0], {"word": "PASSED", "for": None, "to": 4, "unfit": {"thick-order5": "SIZE"}, "build": None})
        self.assertEqual(cp[3], {"word": "PASSED-OVER", "for": 0, "to": None, "unfit": {}, "build": "CUT:CONDUCTORS"})
        self.assertEqual(cp[4], {"word": "REPLACES", "for": 0, "to": None, "unfit": {}, "build": None})
        self.assertEqual((cp[1]["word"], cp[2], cp[5]), ("HELD", None, None))

    def test_a_forced_model_whose_build_is_refused_is_held_and_none_fitting_keeps_it(self):
        ms = models(["c", "c", "w"])
        fit = {0: ({}, "BUILD:MESH-GATE"), 2: ({"thick-r4": "CAP"}, None)}
        samples.pass_forced(ms, lambda m: fit[m["rank"]])
        self.assertEqual([(m["check"], m["check_forced"], (m.get("check_pass") or {}).get("word")) for m in ms],
                         [(True, True, "HELD"), (False, False, None), (True, True, "NO-REPLACEMENT")])

    def test_the_replacement_is_of_the_forced_models_kind_never_a_fitting_model_of_another_kind_ranked_before(self):
        """the check's MINOR-3 (its mutation O3): rank 2, of the other kind, fits and ranks before rank 3, of the forced
        model's kind: rank 3 replaces rank 0; rank 2 is never read and stays as the draw left it."""
        ms = models(["c", "w", "w", "c"])
        fit = {0: ({"thick-order5": "SIZE"}, None), 1: ({}, None), 2: ({}, None), 3: ({}, None)}
        seen = []
        samples.pass_forced(ms, lambda m: seen.append(m["rank"]) or fit[m["rank"]])
        self.assertEqual(seen, [0, 3, 1])
        self.assertEqual([(m["rank"], m["kind"]) for m in ms if m["check_forced"]], [(1, "w"), (3, "c")])
        self.assertEqual((ms[0]["check_pass"]["to"], ms[3]["check_pass"]["word"], "check_pass" in ms[2], ms[2]["check"]),
                         (3, "REPLACES", False, False))


class File(unittest.TestCase):
    def make(self, unfit):
        """samples.json of a 40-model plan (39 compound corners, a plain window) whose models named in UNFIT cannot run."""
        with tempfile.TemporaryDirectory() as t, mock.patch.object(samples.localdev, "Device", lambda p: p), \
                mock.patch("devcut.build_library.read_problem", lambda p: {"page_kind": samples.entry.load(p)["kind"]}), \
                mock.patch.object(samples, "cut_facts", lambda d, P, tmp, name: {"cut": "OK", "class": False, "gap_um": None}), \
                mock.patch.object(samples, "check_fit", lambda d, P, tmp, name, count, table: (
                    {"thick-r4": "SIZE"} if name in unfit else {}, None)):
            D = plan_dir(os.path.join(t, "p"), ["corner-compound"] * 39 + ["window-plain"])
            return samples.make(D, [(None, device(os.path.join(t, "d.npz"), "a" * 64))], "STRUMPACK")

    def test_the_samples_file_records_the_pass_and_the_rule_and_every_other_pick_stays(self):
        base, s = self.make(()), self.make(("r00000",))
        before, after = ({m["rank"] for m in x["models"] if m["check"]} for x in (base, s))
        k = min(m["rank"] for m in base["models"] if not m["check"] and m["kind"] == "corner-compound")
        self.assertEqual((after, len(after)), (before - {0} | {k}, 32))
        m = {x["rank"]: x for x in s["models"]}
        self.assertEqual((m[0]["check"], m[0]["check_forced"], m[0]["check_pass"]["word"], m[0]["check_pass"]["to"]),
                         (False, False, "PASSED", k))
        self.assertEqual((m[k]["check_forced"], m[k]["check_pass"]), (True, {"word": "REPLACES", "for": 0, "to": None,
                                                                            "unfit": {}, "build": None}))
        self.assertEqual((m[39]["check_pass"]["word"], s["rule"]["check_pass"]), ("HELD", samples.CHECK_PASS_RULE))
        self.assertEqual([x.get("check_pass", {}).get("word") for x in s["models"] if 0 < x["rank"] < k],
                         [None] * sum(1 for x in s["models"] if 0 < x["rank"] < k))   # the sampled ones are not read


class OwnBuild(unittest.TestCase):
    def fit(self, first, second):
        """check_fit with the mesh step's functions stood in: the first build's record FIRST, the second's SECOND."""
        calls, recs = [], [first, second]

        def build_model(mdir, *a, **k):                       # writes its record as devcut.build does
            calls.append((a[3], k))
            with open(os.path.join(mdir, "build.json"), "w") as f:
                json.dump(recs[0], f)
            return recs.pop(0)
        with tempfile.TemporaryDirectory() as t, mock.patch.object(samples.cut, "cut_problem", lambda d, P, m, n: os.makedirs(
                m)), mock.patch.object(samples.build, "build_model", build_model):
            got = samples.check_fit(None, {"R": 1.9, "page_kind": "corner-compound", "profile_list": []}, t, "r1", False,
                                    STRUMPACK)
            self.assertEqual(os.listdir(t), [])                   # both scratch builds removed
        return got, calls

    def test_the_first_build_decides_the_order_legs_and_the_second_adds_the_third_level(self):
        lv = tuple(samples.recipe.CORNER_LEVELS)
        first = dict(record(100000, 0), levels=[{"tag": "cr2", "gates": {"pass": True}}])   # no third level in it
        got, calls = self.fit(first, record(100000, 800000))
        self.assertEqual(got, ({buildlist.THIRD_LEVEL_LEG: "SIZE"}, None))
        self.assertEqual(calls, [(lv, {"check_level": None}), (lv + (buildlist.THIRD_LEVEL,),
                                                               {"check_level": buildlist.THIRD_LEVEL})])
        got, calls = self.fit(dict(first, sizes=record(368750, 0)["sizes"]), None)   # order 5 SIZE: no second build
        self.assertEqual((got, len(calls)), (({"thick-order5": "SIZE"}, None), 1))
        depth = {"reason": "MESH-GATE", "word": "DEPTH", "cause": "DEPTH", "cause_chain": "depth: the 15 rungs refused"}
        got, calls = self.fit(dict(first, built=False, cause="DEPTH", number=depth), None)   # prepare's NOT-BUILT reading
        self.assertEqual((got, len(calls)), (({}, "BUILD:MESH-GATE DEPTH"), 1))
        with self.assertRaisesRegex(samples.Refused, "^FAULT: r1's build cr2 at the samples step: BUILD-ERROR "):
            self.fit(dict(first, built=False, cause="BUILD-ERROR", error="RuntimeError: the mesh worker did not start"), None)


if __name__ == "__main__":
    unittest.main()
