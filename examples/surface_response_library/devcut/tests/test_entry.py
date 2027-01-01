# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""devcut.entry (the entry writer, design note P10b+c 7.4, 8.2 (c); the schema page B, F, I2, P2, Q, S, X; P10BC-R14, R38),
devcut.entrycheck (its read of what it made) and devcut.traces on the stored archive, on a synthetic solved model whose every
value is known (tests/synth_entry.py)."""
import contextlib
import gzip
import io
import json
import os
import shutil
import tempfile
import unittest

import numpy as np

from devcut import drive, entry, entrycheck, recipe, traces
from devcut.tests import synth_entry as se


class EntryWriter(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="p10b2-entry-")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def write(self, levels=("base",), form="NONE", words=None, serial=1, raw=False, **kw):
        """the synthetic model built at LEVELS, its legs ending with WORDS (default DONE), written by the writer."""
        mdir, prob, q = se.write_model(self.tmp, levels, **kw) if not os.path.isdir(os.path.join(self.tmp, "m")) else \
            (os.path.join(self.tmp, "m"), os.path.join(self.tmp, "problem.json"), getattr(self, "q", None))
        self.mdir, self.prob, self.q = mdir, prob, q
        names = {"base": "thick-r", "cr2": "thick-r2", "cr4": "thick-r4", "gapcheck": "thick-gapcheck"}
        plan = dict(se.PLAN, legs=[{"name": "run-" + names[t], "config": os.path.join(mdir, "lib", names[t], "config.json"),
                                    "level": i} for i, t in enumerate(levels)], limit_form=form)
        legs = [{"leg": "run-" + names[t], "dir": os.path.join(self.tmp, "runs", names[t], "fetched"),
                 "end_word": (words or {}).get(t, "DONE"), "node_h": 0.25} for t in levels]
        P = entry.read_problem(prob)
        self.target = os.path.join(self.tmp, "store", "3d", P["key"], entry.RECIPE_VERSION, entry.profile_stamp(P["profile"]),
                                   form, "b%04d" % serial)
        self.args = (prob, plan, legs, os.path.join(mdir, "drive", "basis.npz"), self.target)
        if raw:
            return entry.write_entry(*self.args)
        try:
            return entry.write_entry(*self.args)
        except entry.InputRefused as x:     # a valid model the writer refuses: a failure of the writer
            self.fail("the writer refused a valid model: %s" % x)

    def stored(self):
        with open(os.path.join(self.target, "entry.json")) as f:
            e = json.load(f)
        return e, (dict(np.load(os.path.join(self.target, "entry.npz"))) if e["npz_sha256"] else {})

    def test_a_built_entry_at_one_level_is_stored_in_the_page_form_and_never_replaced(self):
        word, name, sha = self.write()
        e, A = self.stored()
        self.assertEqual((word, e["state"], e["limit"], e["convergence"], e["flags"]),
                         ("STORED", "BUILT", {"form": "NONE", "levels_um": [0.01], "exponents": None}, None, []))
        self.assertEqual((name, e["build_serial"], sha), (os.path.relpath(self.target, os.path.join(self.tmp, "store")), 1,
                                                         entrycheck.sha256(os.path.join(self.target, "entry.npz"))))
        for (t, s), q in self.q["base"].items():                 # NONE: the level's Q itself; QC = c^T Q c
            self.assertTrue(np.array_equal(A["Q_s%d_%s" % (s, t)], q))
            self.assertTrue(np.allclose(A["QC_s%d_%s" % (s, t)], [c @ q @ c for c in A["C"]], rtol=1e-12, atol=0))
        self.assertEqual(A["seg_s0"].tolist(), [[[10.0, 3.0, 0.0], [10.0, 7.0, 0.0]]])
        self.assertEqual((e["groups"][0]["kind"], e["groups"][1]["served"], e["rep_conductors"]), ("GROUND", True, [[0], [7]]))
        self.assertEqual((e["frame"]["M"], e["frame"]["mirror"], e["slots"], e["owned_slots"]), ([[0.0, 1.0], [-1.0, 0.0]], False, 2, 1))
        self.assertEqual(sorted(e["stamps"]), sorted(entrycheck.STAMPS))
        entrycheck.check(self.target)
        got = entry.read_records(os.path.join(self.target, "records"))
        self.assertIn("legs/0.01/thick-r/postpro/surface-response-matrix.csv", got)
        with open(os.path.join(self.target, "records", "convergence.json")) as f:
            c = json.load(f)                                           # P10BC-R38: no order legs in this build
        self.assertEqual((c["state"], c["reason"]), ("NOT-MADE", "order legs on the check sample only: none in this build "
                                                     "(P10BC-R38, R179)"))   # MINORS-OWED 159: the reason's text
        self.assertEqual(entry.write_entry(*self.args), ("REFUSED-EXISTS", name, "-"))   # M6: nothing stored is replaced

    def test_the_trace_tool_remakes_the_traces_from_the_stored_archive_byte_for_byte(self):
        self.write()
        a = traces.make_traces(os.path.join(self.mdir, "drive", "basis.npz"), os.path.join(self.tmp, "staged"))
        b = traces.make_traces(os.path.join(self.target, "entry.npz"), os.path.join(self.tmp, "proved"))
        self.assertEqual(a, b)
        self.assertEqual(list(a)[:3], ["check.csv", "check2.csv", "lift-001.csv"])
        with self.assertRaises(traces.RefusedInput):                # an existing OUTDIR is never written over
            traces.make_traces(os.path.join(self.target, "entry.npz"), os.path.join(self.tmp, "proved"))

    def test_the_entry_keeps_the_build_records_rule_version(self):
        """MINORS-OWED 156: the build record's stamps.rule_version (devcut.build's) is kept in records/build.json."""
        mdir, _, self.q = se.write_model(self.tmp, ("base",))
        b = entry.load(os.path.join(mdir, "build.json"))
        se.dump(os.path.join(mdir, "build.json"), dict(b, stamps=dict(b["stamps"], rule_version=entry.RULE_VERSION)))
        self.write()
        p = os.path.join(self.target, "records", "build.json")
        rec = json.load(open(p)) if os.path.isfile(p) else json.loads(gzip.open(p + ".gz").read())
        self.assertEqual((rec["build"].get("stamps") or {}).get("rule_version"), entry.RULE_VERSION)
        self.assertEqual(self.stored()[0]["stamps"]["rule_version"], entry.RULE_VERSION)

    def test_the_entry_records_each_legs_iterations_and_solves_and_flags_more_iterations(self):
        """P10BC-R183 (3), the FGMRES check's MINOR-3: records/build.json linear_solver {leg: legread.solver_counts}."""
        mdir, _, self.q = se.write_model(self.tmp, ("base", "cr2"))
        se.dump(os.path.join(self.tmp, "runs", "thick-r", "fetched", "postpro", "palace.json"),
                {"LinearSolver": {"TotalIts": 324, "TotalSolves": 162}})       # a stand-in output: two iterations a solve
        self.assertEqual(self.write(("base", "cr2"))[0], "STORED")             # information: nothing refused
        p = os.path.join(self.target, "records", "build.json")
        rec = json.load(open(p)) if os.path.isfile(p) else json.loads(gzip.open(p + ".gz").read())
        self.assertEqual(rec["linear_solver"], {"run-thick-r": {"total_its": 324, "total_solves": 162, "its_above_solves": True},
                                                "run-thick-r2": {"total_its": None, "total_solves": None,
                                                                 "its_above_solves": None}})

    def test_two_levels_serve_the_theory_form_of_limit(self):
        from limit import exponents, forms, stamps
        word, _, _ = self.write(("base", "cr2"), "THEORY")
        e, A = self.stored()
        fab = dict(e["stamps"]["profile"], SubstratePermittivity=e["stamps"]["substrate_permittivity"])
        rates = exponents.exponents(stamps.process_from_fields(fab, {t: [v["Thickness"], v["Permittivity"]] for t, v in
                                                                     e["stamps"]["interface_layers"].items()}))
        self.assertEqual((word, e["limit"]["levels_um"], e["limit"]["exponents"]), ("STORED", [0.01, 0.005], rates))
        for (t, s), q in self.q["base"].items():
            want = q if rates[t] is None else forms.extrapolate(q, self.q["cr2"][(t, s)], rates[t])
            self.assertTrue(np.array_equal(A["Q_s%d_%s" % (s, t)], want))

    def test_three_levels_store_the_third_level_check_in_the_convergence_record(self):
        """NL-R8 (b): THEORY+CHECK at three levels: records/convergence.json holds third_level_check, MA by the two-term
        form (REPORTED, failing nothing); the entry is STORED; two levels hold none."""
        word, _, _ = self.write(("base", "cr2", "cr4"), "THEORY+CHECK")
        entry.read_records(os.path.join(self.target, "records"))         # the records as listed (I2)
        p = os.path.join(self.target, "records", "convergence.json")
        with open(p if os.path.isfile(p) else p + ".gz", "rb") as f:
            raw = f.read()
        rec = json.loads(raw if os.path.isfile(p) else gzip.decompress(raw))
        ma = rec["third_level_check"]["MA"]
        self.assertEqual((word, rec["state"], ma["form"], ma["state"], ma["pass"]), ("STORED", "NOT-MADE", "TWO-TERM",
                                                                                    "REPORTED", None))

    def convergence_json(self):
        p = os.path.join(self.target, "records", "convergence.json")
        with open(p if os.path.isfile(p) else p + ".gz", "rb") as f:
            raw = f.read()
        return json.loads(raw if os.path.isfile(p) else gzip.decompress(raw))

    def test_the_junction_gap_class_stores_its_gap_check_and_mas_named_uncertainty(self):
        """NL-R13, R14: the gap check leg's relative change a Type (summed, per slot, per drive) in records/convergence.json,
        SA and MS within their 0.5 % bars PASS, MA RECORDED; the class's MA uncertainty; the check leg is no level."""
        word, _, _ = self.write(("base", "cr2", "gapcheck"), "THEORY", gap_scale={"SA": 1.002, "MS": 0.998, "MA": 1.03})
        e, _ = self.stored()
        g, c = self.convergence_json()["gap_check"], self.convergence_json()["junction_gap_class"]
        self.assertEqual((word, e["limit"]["levels_um"], c["ma_uncertainty"], g["words"]), ("STORED", [0.01, 0.005], 0.07,
                                                                                            "an indicator, not a bound"))
        for t, d, v in (("SA", 0.002, "PASS"), ("MS", -0.002, "PASS"), ("MA", 0.03, "RECORDED")):
            self.assertAlmostEqual(g["types"][t]["summed"], d, places=12)
            self.assertEqual(g["types"][t]["verdict"], v)
            np.testing.assert_allclose(g["types"][t]["per_drive"] + list(g["types"][t]["per_slot"].values()), d, atol=1e-12)
        self.assertEqual(g["gap_measured"]["check"], [{"plane": "L1", "gap_um": 0.2, "size_um": 0.025, "floor_triangles": 40,
                                                        "median_floor_edge_um": 0.0125, "N2": 16.0}])   # gap / 8 (row 26)

    def test_the_gap_check_beyond_sas_bar_makes_the_entry_not_built_convergence(self):
        word, _, _ = self.write(("base", "cr2", "gapcheck"), "THEORY", gap_scale={"SA": 1.006, "MS": 1.0, "MA": 0.9})
        e, _ = self.stored()
        self.assertEqual((word, e["state"], e["not_built"]["cause"], e["not_built"]["chain"], e["not_built"]["node_h"]),
                         ("NOT-BUILT", "NOT-BUILT", "CONVERGENCE", ["gapcheck:SA:+0.6000%"], 0.75))
        self.assertEqual(e["flags"], ["JUNCTION-GAP"])   # MINOR-5 (P10BC-R86): a NOT-BUILT class entry is flagged too

    def test_the_class_is_one_boolean_of_build_json(self):
        """P10BC-R75: the writer reads the class from build.json junction_gap_class alone; a build.json without the
        boolean is refused by name; page 7d's flag (SCH-R53): [JUNCTION-GAP] iff the class (a plain entry: [])."""
        word, _, _ = self.write(("base", "cr2", "gapcheck"), "THEORY", gap_scale={"SA": 1.0, "MS": 1.0, "MA": 1.0})
        self.assertEqual((word, self.stored()[0]["flags"], entry.jgap_class({"junction_gap_class": True})),
                         ("STORED", ["JUNCTION-GAP"], True))
        entrycheck.check(self.target)                      # the package's own reader of the page reads the flag
        for bad in (["CLIPPED-BOX"], ["JUNCTION-GAP", "JUNCTION-GAP"], ["OTHER"]):   # any other flag: FIELD-TYPE
            t2 = self.target + "-plant"
            shutil.rmtree(t2, ignore_errors=True)
            shutil.copytree(self.target, t2)
            with open(os.path.join(t2, "entry.json")) as f:
                e = json.load(f)
            se.dump(os.path.join(t2, "entry.json"), dict(e, flags=bad))
            with self.assertRaisesRegex(entrycheck.EntryRefused, "FIELD-TYPE"):
                entrycheck.check(t2)
        for bad in ({}, {"junction_gap_class": 1}, {"junction_gap_class": None}):
            with self.assertRaisesRegex(entry.InputRefused, "JGAP-CLASS"):
                entry.jgap_class(bad)

    def test_an_entry_of_the_class_without_its_gap_check_leg_is_refused(self):
        self.write(("base", "cr2", "gapcheck"), "THEORY", gap_scale={"SA": 1.0, "MS": 1.0, "MA": 1.0})
        prob, plan, legs, b, t = self.args
        keep = lambda xs, k: [x for x in xs if "gapcheck" not in x[k]]       # noqa: E731
        with self.assertRaisesRegex(entry.InputRefused, "GAP-CHECK"):
            entry.write_entry(prob, dict(plan, legs=keep(plan["legs"], "name")), keep(legs, "leg"), b,
                              t.replace("/b0001", "/b0002"))

    def test_a_class_entry_whose_leg_the_sample_did_not_plan_is_stored_not_sampled(self):
        """P10BC-R80 (2): the plan step's record (cause NOT SAMPLED) lets the class's entry be stored without its gap
        check leg, the record in records/convergence.json gap_check; a record that says SAMPLED does not."""
        se.write_model(self.tmp, ("base", "cr2", "gapcheck"), gap_scale={"SA": 1.0, "MS": 1.0, "MA": 1.0})
        rec = {"model": "m", "order": 3, "gap_um": 0.2, "sampled": True, "rule": "r", "sample": "s.json",
               "sample_sha256": "5" * 64, "cause": None}
        se.dump(os.path.join(self.tmp, "m", entry.GAP_CHECK_PLAN), rec)
        with self.assertRaisesRegex(entry.InputRefused, "GAP-CHECK"):
            self.write(("base", "cr2"), "THEORY", raw=True)
        se.dump(os.path.join(self.tmp, "m", entry.GAP_CHECK_PLAN), dict(rec, sampled=False, cause="NOT SAMPLED"))
        word, _, _ = self.write(("base", "cr2"), "THEORY")
        self.assertEqual((word, self.convergence_json()["gap_check"]), ("STORED", {
            "cause": "NOT SAMPLED", "rule": "r", "order": 3, "gap_um": 0.2, "sample_sha256": "5" * 64,
            "words": "an indicator, not a bound", "types": {}}))

    def test_a_leg_that_ended_at_its_limit_makes_the_model_not_built_never_open(self):
        """M13 (P10BC-R14): a NUMBER with the end word and the node-h; the basis stored, no response."""
        word, _, sha = self.write(("base", "cr2"), "THEORY", words={"cr2": "LIMIT"})
        e, A = self.stored()
        self.assertEqual(e["state"], "NOT-BUILT")
        self.assertEqual((word, e["state"], e["not_built"]["cause"], e["not_built"]["chain"], e["not_built"]["node_h"]),
                         ("NOT-BUILT", "NOT-BUILT", "LEG", ["thick-r2:LIMIT"], 0.5))
        self.assertEqual(sorted(A), ["T", "V", "X", "group", "sheet"])
        entrycheck.check(self.target)

    def test_every_end_word_but_done_makes_the_model_not_built_leg(self):
        """P10BC-R54 (MAJOR-3): the harness's words (sprrun/packrule.classify: FAILED, LIMIT, CUT when the memory watch or
        the remote limit ended the job, CANCELED, NOT-RUN) and any other (SIGNAL): NOT-BUILT LEG; DONE alone is BUILT."""
        words, got = ("FAILED", "LIMIT", "CUT", "CANCELED", "NOT-RUN", "SIGNAL", "DONE"), []
        for w in words:
            shutil.rmtree(self.tmp), os.makedirs(self.tmp)
            word, _, _ = self.write(words={"base": w})
            nb = self.stored()[0]["not_built"]
            got.append((word, nb and (nb["cause"], nb["chain"], nb["end_words"])))
        self.assertEqual(got, [("NOT-BUILT", ("LEG", ["thick-r:%s" % w], {"run-thick-r": w})) for w in words[:-1]] +
                         [("STORED", None)])

    def test_a_profile_the_builder_does_not_draw_is_not_built_profile(self):
        """M10: the build refuses the profile by name (devcut.recipe.check_profile); the entry says PROFILE."""
        mdir, _, _ = se.write_model(self.tmp, built=False)
        b = json.load(open(os.path.join(mdir, "build.json")))
        b["number"] = {"reason": "STAMP", "word": "PROFILE", "cause": "PROFILE", "cause_chain": "SidewallAngle 80.0"}
        se.dump(os.path.join(mdir, "build.json"), b)
        shutil.rmtree(os.path.join(mdir, "drive"))
        self.write()
        e, _ = self.stored()
        self.assertEqual((e["not_built"]["cause"], e["not_built"]["chain"]), ("PROFILE", ["SidewallAngle 80.0"]))

    def test_a_check_trace_is_the_sum_of_the_printed_rows_in_row_order(self):
        """cfg/lib_config6.combination: CHECK = sum over C's nonzeros in row order of c x the '%.15g' value, '%.17g'."""
        self.write()
        traces.make_traces(os.path.join(self.target, "entry.npz"), os.path.join(self.tmp, "t"))
        A = dict(np.load(os.path.join(self.target, "entry.npz")))
        v = int(A["T"][0][0])
        want = 0
        for r in np.flatnonzero(A["C"][0]).tolist():
            want = want + float(A["C"][0][r]) * float("%.15g" % A["V"][r, v])
        with open(os.path.join(self.tmp, "t", "check.csv")) as f:
            self.assertEqual(f.read().splitlines()[1].split(",")[3], "%.17g" % want)

    def test_a_version_1_problem_is_refused_unless_the_test_option_and_names_its_kind_in_the_lanes_spellings(self):
        """P10BC-R53: REFUSED-INPUT VERSION by default; under TEST the lanes' spellings of the kind."""
        p = os.path.join(self.tmp, "p.json")
        got = []
        for mk in ("single vertex", "PORT", "FACING-OTHER", "PLAIN", "compound", "window"):
            se.dump(p, {"version": 1, "model_kind": mk, "kind": "x", "profile": [0.1, 0.05, 90.0, 0.0, 0.0], "z0": 0.0,
                        "R": se.R})
            with self.assertRaises(entry.InputRefused) as x:
                entry.read_problem(p)
            self.assertEqual(str(x.exception).split(":")[0], "VERSION")
            try:
                got.append(entry.read_problem(p, test=True)["kind"])
            except entry.InputRefused:
                got.append(None)
        self.assertEqual(got, ["corner-single-vertex", "window-port", "window-facing-other", "window-plain", "corner-compound",
                               None])

    def test_a_mesh_without_substrate_air_is_stored_not_built_never_a_zero(self):
        """P10BC-R39: the configuration refused NO-SA (lib/legs.json 'refused'): NOT-BUILT MESH-GATE with the sub-cause,
        the basis stored, no response member (never a stored zero)."""
        mdir, _, _ = se.write_model(self.tmp)
        lp = os.path.join(mdir, "lib", "legs.json")
        rec = json.load(open(lp))
        se.dump(lp, dict(rec, legs=[], refused={"sub": "NO-SA", "why": "no substrate-air surface"}))
        word, _, _ = self.write(levels=())
        e, A = self.stored()
        self.assertEqual((word, e["not_built"]["cause"], e["not_built"]["chain"]), ("NOT-BUILT", "MESH-GATE", ["configure:NO-SA"]))
        self.assertEqual(sorted(A), ["T", "V", "X", "group", "sheet"])

    def test_a_model_the_build_did_not_make_is_stored_not_built_with_its_cause(self):
        """X1, X2: the build's NUMBER (MESH-GATE, its chain), no wall made: no archive, npz_sha256 null; P10BC-R59: the box
        three numbers from the window's domain (facts.json), the levels every attempt meshed; a model refused before any
        mesh (no window, no attempt): the empty forms, named (entrycheck's exemption on a NOT-BUILT entry only)."""
        se.write_model(self.tmp, built=False)
        shutil.rmtree(os.path.join(self.tmp, "m", "drive"))
        os.makedirs(os.path.join(self.tmp, "m", "mesh", "w0000"))
        se.dump(os.path.join(self.tmp, "m", "mesh", "w0000", "facts.json"), {"box": [-2.5, -1, 3.0, 4.0], "z": [-21.68, 26.48]})
        word, _, sha = self.write(levels=())                    # no leg: the levels are build.json's
        e, _ = self.stored()
        self.assertEqual((word, sha, e["npz_sha256"], e["not_built"]["cause"], e["not_built"]["chain"]),
                         ("NOT-BUILT", "-", None, "MESH-GATE", ["r:G7", "half:G7"]))
        self.assertFalse(os.path.exists(os.path.join(self.target, "entry.npz")))
        self.assertEqual((e["K"], e["K_cause"], e["box"], e["limit"]["levels_um"]),
                         (160, "UNDECIDED", {"lo": [-2.5, -1.0, -21.68], "hi": [3.0, 4.0, 26.48]}, [0.01]))   # the record's K
        b = entry.load(os.path.join(self.mdir, "build.json"))
        se.dump(os.path.join(self.mdir, "build.json"), dict({k: v for k, v in b.items() if k != "base"}, number={
            "reason": "NOT-BUILT", "word": "CONDUCTORS", "cause": "CONDUCTORS", "cause_chain": "refused"}))   # the cut's
        shutil.rmtree(os.path.join(self.mdir, "mesh"))
        self.assertEqual(self.write(levels=(), serial=2)[0], "NOT-BUILT")
        e, _ = self.stored()
        self.assertEqual((e["not_built"]["cause"], e["box"], e["limit"]["levels_um"]), ("CONDUCTORS", {"lo": [], "hi": []}, []))

    def test_a_drive_set_refused_stores_the_k_and_box_it_computed_never_a_default(self):
        """P10BC-R54 (MINOR-3): refused.json's K, K_cause (the one count, P10BC-R85 (3)) and box are stored; with none
        computed and no record in the problem: NO-K."""
        mdir, prob, _ = se.write_model(self.tmp)
        os.remove(os.path.join(mdir, "drive", "basis.npz"))
        box = {"lo": [0.0, 0.0, -1.0], "hi": [10.0, 10.0, 1.0]}
        se.dump(os.path.join(mdir, "drive", "refused.json"), {"sub": "NO-SHEET-CONTACT", "why": "planted", "K": se.K,
                                                             "K_cause": se.KC, "k_inputs": se.K_INPUTS, "box": box})
        word, _, _ = self.write(levels=())
        e, _ = self.stored()
        self.assertEqual((word, e["not_built"]["chain"], e["K"], e["K_cause"], e["box"], e["limit"]["levels_um"]),
                         ("NOT-BUILT", ["drive:NO-SHEET-CONTACT"], 160, "UNDECIDED", box, [0.01]))   # R59: build.json's level
        shutil.rmtree(self.tmp), os.makedirs(self.tmp)
        mdir, _, _ = se.write_model(self.tmp, built=False, problem_version=1)
        shutil.rmtree(os.path.join(mdir, "drive"))
        P = entry.read_problem(os.path.join(self.tmp, "problem.json"), test=True)
        t = os.path.join(self.tmp, "store", "3d", P["key"], entry.RECIPE_VERSION, entry.profile_stamp(P["profile"]), "NONE", "b0001")
        os.makedirs(os.path.join(self.tmp, "store"))
        se.dump(os.path.join(self.tmp, "store", "process-library.json"), {"Test": True, "MatchingRadius": se.R,
                                                                           "RuleVersion": entry.RULE_VERSION})      # a test library (W17)
        with self.assertRaises(entry.InputRefused) as x:
            entry.write_entry(os.path.join(self.tmp, "problem.json"), dict(se.PLAN, legs=[], limit_form="NONE"), [],
                              os.path.join(mdir, "drive", "basis.npz"), t, test=True)
        self.assertEqual(str(x.exception).split(":")[0], "NO-K")

    def refused(self, plant, **kw):
        """the writer on the synthetic model after PLANT(mdir): REFUSED-INPUT, nothing at the target, no .partial left."""
        se.write_model(self.tmp, **kw)
        plant(os.path.join(self.tmp, "m"))
        with self.assertRaises(entry.InputRefused) as x:
            self.write(raw=True)
        self.assertFalse(os.path.exists(self.target) or os.path.exists(self.target + ".partial"))
        return str(x.exception)

    def test_the_writer_refuses_what_the_page_says_a_writer_refuses(self):
        def groups_differ(m):                                   # SCH-R15: an OwnershipGroup's rows differ
            p = os.path.join(m, "lib", "ownership.csv")
            rows = open(p).read().splitlines()
            k = next(i for i, r in enumerate(rows) if r.startswith("2,"))
            rows[k] = rows[k][:-1] + "9"
            open(p, "w").write("\n".join(rows) + "\n")
            se.write_inputs(os.path.join(self.tmp, "runs", "thick-r"), "%064x" % 0,     # the leg read that file
                            entry.trace_manifest(os.path.join(m, "traces", "trace-manifest.tsv")), p)

        def neg_zero(m):                                        # C3: a -0.0 in the stored X
            p = os.path.join(m, "drive", "basis.npz")
            A = dict(np.load(p))
            A["X"][np.flatnonzero(A["X"][:, 2] == 0.0)[0], 2] = -0.0
            np.savez(p, **A)
            dp = os.path.join(m, "drive", "drive.json")             # the drive set made that wall
            se.dump(dp, dict(json.load(open(dp)), wall_sha256=drive.wall_sha256(A["X"], A["T"], A["group"], A["sheet"])))

        def sources_reordered(m):                               # F3: Palace's sources are not CHECK, CHECK2, the rows
            p = os.path.join(self.tmp, "runs", "thick-r", "fetched", "postpro", "palace_config_resolved.json")
            c = json.load(open(p))
            pp = c["Boundaries"]["PrescribedPotential"]
            pp[2]["DataFile"], pp[3]["DataFile"] = pp[3]["DataFile"], pp[2]["DataFile"]
            json.dump(c, open(p, "w"))
        self.assertTrue(self.refused(groups_differ).startswith("SEGMENTS: the ownership file's groups differ"))   # R59
        shutil.rmtree(self.tmp), os.makedirs(self.tmp)
        self.assertIn("ZERO", self.refused(neg_zero))
        shutil.rmtree(self.tmp), os.makedirs(self.tmp)
        self.assertIn("sources", self.refused(sources_reordered))

    def edit_inputs(self, k, sha="%064x" % 7):
        """a plant: the leg's record of its inputs with file K's sha256 another (None: no record at all)."""
        p = os.path.join(self.tmp, "runs", "thick-r", "inputs.json")
        if k is None:
            return os.remove(p)
        r = json.load(open(p))
        r["files"][k]["sha256"] = sha
        se.dump(p, r)

    def test_a_leg_is_bound_to_the_models_mesh_traces_and_ownership_file(self):
        """P10BC-R52 (a) (the review's P05: a leg of another model): REFUSED-INPUT by name."""
        got = []
        for k in (0, 1, -1, None):
            shutil.rmtree(self.tmp), os.makedirs(self.tmp)
            got.append(self.refused(lambda m: self.edit_inputs(k)).split(":")[0])
        self.assertEqual(got, ["LEG-MESH", "LEG-TRACES", "LEG-OWNERSHIP", "LEG-INPUTS"])

    def edit_basis(self, m, edit):
        p = os.path.join(m, "drive", "basis.npz")
        A = dict(np.load(p))
        edit(A)
        np.savez(p, **A)

    def test_the_basis_is_bound_to_the_drive_sets_wall(self):
        """P10BC-R52 (b) (the review's P06: another wall's basis; P07: the wall moved by 1e-3 um): BASIS-WALL."""
        got = []
        for edit in (lambda A: A.update(T=A["T"][:-1]), lambda A: A["X"].__setitem__((0, 0), A["X"][0, 0] + 1e-3)):
            shutil.rmtree(self.tmp), os.makedirs(self.tmp)
            got.append(self.refused(lambda m: self.edit_basis(m, edit)).split(":")[0])
        self.assertEqual(got, ["BASIS-WALL", "BASIS-WALL"])

    def test_a_problem_given_with_another_models_folder_is_refused_problem_model(self):
        """P10BC-R58 (the narrow check's X2: one model's problem and plan row with another model's whole folder; the plan
        row's legs of another folder, W24; a folder meshed before R58, W25): REFUSED-INPUT PROBLEM-MODEL, nothing stored."""
        mo, po, _ = se.write_model(os.path.join(self.tmp, "other"))
        se.dump(po, dict(json.load(open(po)), O=[1.0, 0.0]))      # another model's problem (its folder meshed from it)
        se.bind(mo, po)
        self.assertEqual(self.write()[0], "STORED")               # the control: this model's problem and folder
        prob, plan, legs, basis, target = self.args
        theirs = json.loads(json.dumps(plan).replace(self.mdir, mo))
        cases = {"X2": (theirs, json.loads(json.dumps(legs).replace(self.tmp + "/runs", os.path.dirname(mo) + "/runs")),
                       os.path.join(mo, "drive", "basis.npz")), "plan-legs": (theirs, legs, basis), "no-record": (plan, legs, basis)}
        got = {}
        for name, (pl, lg, ba) in cases.items():
            if name == "no-record":                               # meshed before R58: build.json without problem_file
                b = json.load(open(os.path.join(self.mdir, "build.json")))
                se.dump(os.path.join(self.mdir, "build.json"), {k: v for k, v in b.items() if k != "problem_file"})
            t = target.replace("/b0001", "/b0002")
            with self.assertRaises(entry.InputRefused) as x:
                entry.write_entry(prob, pl, lg, ba, t)
            got[name] = str(x.exception).split(":")[0]
            self.assertFalse(os.path.exists(t) or os.path.exists(t + ".partial"))
        self.assertEqual(got, {"X2": "PROBLEM-MODEL", "plan-legs": "PROBLEM-MODEL", "no-record": "PROBLEM-MODEL"})

    def test_a_drive_set_off_the_one_count_is_refused_and_a_leg_needs_its_node_h(self):
        """P10BC-R85 (3): a drive set recording the K sentence's answer (K 80 NONE) in place of the one count: K-COUNT (the
        test of the sentence's re-read on its inputs, P10BC-R54's P09, left with the sentence); MINOR-5: a leg without
        node_h: LEG-NODE-H."""
        def k_planted(m):
            p = os.path.join(m, "drive", "drive.json")
            d = json.load(open(p))
            se.dump(p, dict(d, K=80, K_cause="NONE", K_check=dict(d["K_check"], builder={"K": 80, "K_cause": "NONE"})))
        got = [self.refused(k_planted).split(":")[0]]
        shutil.rmtree(self.tmp), os.makedirs(self.tmp)
        se.write_model(self.tmp)
        self.write()
        prob, plan, legs, b, t = self.args
        with self.assertRaises(entry.InputRefused) as x:
            entry.write_entry(prob, plan, [{k: v for k, v in legs[0].items() if k != "node_h"}], b, t.replace("/b0001", "/b0002"))
        self.assertEqual(got + [str(x.exception).split(":")[0]], ["K-COUNT", "LEG-NODE-H"])

    def test_every_dielectric_entry_of_a_leg_is_at_the_stamps_layer(self):
        """found by the review's plant P17 re-run on the real model (closing round C4): ONE slot's SA Thickness doubled in
        a leg's resolved configuration (the other SA slot kept) is REFUSED-INPUT LAYERS, never stored."""
        def one_slot(m):
            p = os.path.join(self.tmp, "runs", "thick-r", "fetched", "postpro", "palace_config_resolved.json")
            c = json.load(open(p))
            d = c["Boundaries"]["Postprocessing"]["Dielectric"][0]
            d["Thickness"] *= 2.0
            se.dump(p, c)
        self.assertEqual(self.refused(one_slot).split(":")[0], "LAYERS")

    def test_a_truncated_basis_ends_in_one_entry_line(self):
        """P10BC-R54 (MINOR-2; the review's P22): any exception of the writer: 'ENTRY REFUSED-INPUT <target> -', rc 2."""
        se.write_model(self.tmp)
        self.write()
        prob, plan, legs, b, t = self.args
        for n, obj in (("plan.json", plan), ("legs.json", legs)):
            se.dump(os.path.join(self.tmp, n), obj)
        with open(b, "r+b") as f:
            f.truncate(os.path.getsize(b) // 2)
        out, t2 = io.StringIO(), t.replace("/b0001", "/b0002")
        with contextlib.redirect_stdout(out):
            try:
                rc = entry.main(["--problem", prob, "--plan-row", os.path.join(self.tmp, "plan.json"), "--legs",
                                 os.path.join(self.tmp, "legs.json"), "--basis", b, "--target", t2])
            except Exception as x:                       # a traceback instead of the ENTRY line: a failure
                self.fail("the writer's command raised %r" % x)
        lines = out.getvalue().splitlines()
        self.assertEqual((rc, len(lines), lines[-1].split()[:2], lines[-1].split()[-1]), (2, 2, ["ENTRY", "REFUSED-INPUT"], "-"))
        self.assertFalse(os.path.exists(t2) or os.path.exists(t2 + ".partial"))

    def plan_refusal(self, edit_plan=None, edit_problem=None, test=False):
        """the writer's word on the synthetic model with its plan row (and problem file) edited: the refusal's name."""
        se.write_model(self.tmp)
        if edit_problem:
            P = json.load(open(os.path.join(self.tmp, "problem.json")))
            edit_problem(P)
            se.dump(os.path.join(self.tmp, "problem.json"), P)
            try:                                      # the folder meshed from the edited problem (P10BC-R58)
                se.bind(os.path.join(self.tmp, "m"), os.path.join(self.tmp, "problem.json"))
            except entry.InputRefused:                # a problem the read refuses is never meshed
                pass
        prob, plan = os.path.join(self.tmp, "problem.json"), dict(se.PLAN, legs=[], limit_form="NONE")
        plan = json.loads(json.dumps(plan))
        (edit_plan or (lambda p: None))(plan)
        try:
            P = entry.read_problem(prob, test)
            t = os.path.join(self.tmp, "store", "3d", P["key"], entry.RECIPE_VERSION, entry.profile_stamp(P["profile"]), "NONE",
                             "b0001")
        except entry.InputRefused:
            t = os.path.join(self.tmp, "store", "x", "b0001")
        with self.assertRaises(entry.InputRefused) as x:
            entry.write_entry(prob, plan, [], os.path.join(self.tmp, "m", "drive", "basis.npz"), t, test=test)
        shutil.rmtree(self.tmp), os.makedirs(self.tmp)
        return str(x.exception).split(":")[0]

    def test_the_problem_file_is_read_strictly_by_the_pages_a(self):
        """P10BC-R53 (draft 7b's A): a port field FIELD-EXTRA (decision 2493); 'window-port', K 120, a boolean K, a substrate
        side 0: FIELD-TYPE; a field missing: FIELD-MISSING; version 3: VERSION."""
        edits = [lambda P: P.update(junction_ports=[]), lambda P: P.update(kind="window-port"), lambda P: P.update(K=120),
                 lambda P: P.update(K=True), lambda P: P.update(substrate_side=0), lambda P: P.pop("device"),
                 lambda P: P.update(problem_version=3)]
        self.assertEqual([self.plan_refusal(edit_problem=f) for f in edits], ["FIELD-EXTRA"] + ["FIELD-TYPE"] * 4 +
                         ["FIELD-MISSING", "VERSION"])

    def test_the_plan_rows_rank_problem_and_box_are_checked(self):
        """W16 (P10BC-R53, R59): the plan's readings with another digest KEY; its K record not the problem file's K-RECORD; a
        rank missing or null RANK, a boolean or a non-integer FIELD-TYPE; a frame M = 2 I FIELD-TYPE; a box entry asked BOX."""
        edits = [lambda p: p["problem"]["readings"][0].update(S=[[0.0, 0.0], [3.0, 0.0]]),
                 lambda p: p["problem"].update(K_grow=0.5), lambda p: p.pop("rank"), lambda p: p.update(rank=None),
                 lambda p: p.update(rank=True), lambda p: p.update(rank=7.0),
                 lambda p: p["problem"]["frames"][0].update(M=[[2.0, 0.0], [0.0, 2.0]]),
                 lambda p: p.update(box_of={"declared": {"Box": [0, 1]}})]
        self.assertEqual([self.plan_refusal(edit_plan=f) for f in edits],
                         ["KEY", "K-RECORD", "RANK", "RANK", "FIELD-TYPE", "FIELD-TYPE", "FIELD-TYPE", "BOX"])
        se.write_model(self.tmp)
        P, got = entry.read_problem(os.path.join(self.tmp, "problem.json")), []   # refused at the plan row's read, not
        for rank in (True, 7.0, None):                                               # by the read-back of a written entry
            with self.assertRaises(entry.InputRefused) as x:
                entry.plan_record(dict(se.PLAN, rank=rank), P)
            got.append(str(x.exception).split(":")[0])
        self.assertEqual(got, ["FIELD-TYPE", "FIELD-TYPE", "RANK"])

    def build_record(self):
        import gzip
        p = os.path.join(self.target, "records", "build.json")
        return json.loads(open(p).read() if os.path.exists(p) else gzip.decompress(open(p + ".gz", "rb").read()))

    def test_the_k_record_and_its_check_and_a_drive_set_not_built_with_the_larger_k(self):
        """the page's B, K row: records/build.json K_check {product, builder, word}, 'K-CHECK AGREE <name>' said; a record
        above the drive set's K (a basis of 80 modes under the one count's check and the record's 160): K-RECORD (P10BC-R59:
        the page's R10 name)."""
        said = []
        se.write_model(self.tmp)
        self.write()
        word, name, _ = entry.write_entry(*self.args[:4], self.target.replace("/b0001", "/b0002"), said=said.append)
        self.assertEqual((said, self.build_record()["K_check"]), (["K-CHECK AGREE %s" % name], {
            "product": {"K": 160, "K_cause": "UNDECIDED"}, "builder": {"K": 160, "K_cause": "UNDECIDED"}, "word": "AGREE"}))
        shutil.rmtree(self.tmp), os.makedirs(self.tmp)

        def at_80(m):
            p = os.path.join(m, "drive", "drive.json")
            se.dump(p, dict(json.load(open(p)), K=80, K_cause="NONE"))
        self.assertEqual(self.refused(at_80).split(":")[0], "K-RECORD")

    def test_a_wall_failing_the_wall_checks_is_stored_not_built_without_its_basis(self):
        """SCH-R34 (draft 7b's G6): a group with FAR-FACE contacts only: NOT-BUILT CONDUCTORS, no entry.npz, the refusal in
        records/build.json 'wall'; never a stop of the writer."""
        def far_face(m):
            p, dp = os.path.join(m, "drive", "basis.npz"), os.path.join(m, "drive", "drive.json")
            A = dict(np.load(p))
            A["sheet"][A["group"] == 1] = 2
            np.savez(p, **A)
            se.dump(dp, dict(json.load(open(dp)), wall_sha256=drive.wall_sha256(A["X"], A["T"], A["group"], A["sheet"])))
        far_face(se.write_model(self.tmp)[0])
        word, _, sha = self.write()
        e, _ = self.stored()
        nb, wall = e["not_built"] or {}, self.build_record()["wall"] or {}
        self.assertEqual((word, sha, nb.get("cause"), nb.get("chain"), wall.get("refused")),
                         ("NOT-BUILT", "-", "CONDUCTORS", ["wall:NO-SHEET-CONTACT"], "NO-SHEET-CONTACT"))
        self.assertFalse(os.path.exists(os.path.join(self.target, "entry.npz")))

    def test_the_store_check_names_an_index_out_of_the_one_order(self):
        """SCH-R38: rows in the one order (rank null last, rank, key, build serial, name) pass; another order INDEX-ORDER."""
        rows = [{"rank": r, "key": k, "name": "3d/%s/x/y/NONE/b%04d" % (k, s)} for r, k, s in
                ((1, "b", 1), (1, "b", 2), (2, "a", 1), (None, "a", 3))]
        entrycheck.index_order({"Entries3D": rows, "Sections": []})
        with self.assertRaises(entrycheck.EntryRefused) as x:
            entrycheck.index_order({"Entries3D": rows[::-1], "Sections": []})
        self.assertEqual(x.exception.name, "INDEX-ORDER")

    def test_the_test_option_reads_version_1_into_a_test_library_only(self):
        """P10BC-R53, W17: no test library: TEST-LIBRARY; a version-2 problem under TEST: TEST; in a test library: stored,
        converted from its problem file, no problem record, the substrate side from the device's plane at z0."""
        v1 = {"version": 1, "kind": "compound", "model_kind": "compound", "profile": [0.1, 0.05, 90.0, 0.0, 0.0], "z0": 0.0,
              "R": se.R}
        got = [self.plan_refusal(edit_problem=lambda P: (P.clear(), P.update(v1)), test=True), self.plan_refusal(test=True)]
        self.assertEqual(got, ["TEST-LIBRARY", "TEST"])
        se.write_model(self.tmp, problem_version=1)
        bp = os.path.join(self.tmp, "m", "build.json")         # a folder meshed before P10BC-R58: read under TEST (W25)
        se.dump(bp, {k: v for k, v in json.load(open(bp)).items() if k != "problem_file"})
        os.makedirs(os.path.join(self.tmp, "store"))
        se.dump(os.path.join(self.tmp, "store", "process-library.json"), {"Test": True, "MatchingRadius": se.R,
                                                                           "RuleVersion": entry.RULE_VERSION})
        prob = os.path.join(self.tmp, "problem.json")
        P = entry.read_problem(prob, test=True)
        t = os.path.join(self.tmp, "store", "3d", P["key"], entry.RECIPE_VERSION, entry.profile_stamp(P["profile"]), "NONE", "b0001")
        mdir = os.path.join(self.tmp, "m")
        plan = dict(se.PLAN, legs=[{"name": "run-thick-r", "config": os.path.join(mdir, "lib", "thick-r", "config.json"),
                                    "level": 0}], limit_form="NONE")
        legs = [{"leg": "run-thick-r", "dir": os.path.join(self.tmp, "runs", "thick-r", "fetched"), "end_word": "DONE",
                 "node_h": 0.25}]
        try:
            word = entry.write_entry(prob, plan, legs, os.path.join(mdir, "drive", "basis.npz"), t, test=True)[0]
        except entry.InputRefused as x:
            self.fail("the TEST entry was refused: %s" % x)
        e = json.load(open(os.path.join(t, "entry.json")))
        self.assertEqual((word, (e["converted_from"] or {}).get("sha256"), e["problem"], e["substrate_side"],
                          e["recorded"]["metal_definition"]), ("STORED", entrycheck.sha256(prob), None, -1, None))

    def test_a_page_entry_copies_the_problems_substrate_side_and_names_its_metal_definition(self):
        """the page's B (substrate_side: A's, copied) and T2 (metal_definition '<name> <version>', W20); rank the plan's."""
        se.write_model(self.tmp)
        P = json.load(open(os.path.join(self.tmp, "problem.json")))
        se.dump(os.path.join(self.tmp, "problem.json"), dict(P, substrate_side=1))
        se.bind(os.path.join(self.tmp, "m"), os.path.join(self.tmp, "problem.json"))   # meshed from it (P10BC-R58)
        self.write()
        e, _ = self.stored()
        self.assertEqual((e["substrate_side"], e["recorded"]["metal_definition"], e["rank"], e["problem"], e["box_of"]),
                         (1, entry.METAL_DEFINITION, 7, se.PLAN_PROBLEM, None))
        self.assertTrue(entry.METAL_DEFINITION.startswith("devcut.device "))

    def test_the_builders_source_hash_covers_limit(self):
        """P10BC-R54 (MINOR-7): proof.builder_source_sha256 covers devcut/ and limit/ (which forms the served Q)."""
        lib = os.path.dirname(entry.HERE)
        for p in ("devcut", "limit"):
            shutil.copytree(os.path.join(lib, p), os.path.join(self.tmp, p), ignore=shutil.ignore_patterns("tests", "__pycache__"))
        self.assertEqual(entry.tree_sha(self.tmp), entry.tree_sha(lib))
        with open(os.path.join(self.tmp, "limit", "forms.py"), "a") as f:
            f.write("\n")
        self.assertNotEqual(entry.tree_sha(self.tmp), entry.tree_sha(lib))

    def test_a_built_entry_needs_its_trace_manifest_and_the_traces_its_basis_remakes(self):
        """P10BC-R52 (c) (the review's P27: no manifest): TRACE-MANIFEST; a mode's sign turned in the basis (its wall and
        its orthonormality kept, the legs' record unchanged): TRACES, before the rename."""
        got = [self.refused(lambda m: os.remove(os.path.join(m, "traces", "trace-manifest.tsv"))).split(":")[0]]
        shutil.rmtree(self.tmp), os.makedirs(self.tmp)
        got.append(self.refused(lambda m: self.edit_basis(m, lambda A: A["V"].__setitem__(5, -A["V"][5]))).split(":")[0])
        self.assertEqual(got, ["TRACE-MANIFEST", "TRACES"])

    def test_a_target_outside_the_name_rule_is_refused(self):
        se.write_model(self.tmp)
        self.write()
        prob, plan, legs, b, t = self.args
        with self.assertRaises(entry.InputRefused):             # I1: the form in the name is the stamped one
            entry.write_entry(prob, dict(plan, limit_form="THEORY"), legs, b, t.replace("/b0001", "/b0002"))

    def test_every_planted_fault_of_the_page_is_refused_by_name(self):
        """the page's reference tool's faults (schema2.py FAULTS, CASES3 'a segment twice') planted in a made entry."""
        self.write()

        def plant(edit_e=None, edit_a=None, deflate=()):
            d = os.path.join(self.tmp, "plant")
            shutil.rmtree(d, ignore_errors=True)
            shutil.copytree(self.target, d)
            e, A = self.stored()
            (edit_e or (lambda e, A: None))(e, A)
            (edit_a or (lambda e, A: None))(e, A)
            import zipfile
            with zipfile.ZipFile(os.path.join(d, "entry.npz"), "w") as z:
                for k in entrycheck.member_names(e) if "MEMBER" not in str(deflate) else A:
                    b = io.BytesIO()
                    np.lib.format.write_array(b, np.ascontiguousarray(A[k]))
                    z.writestr(k + ".npy", b.getvalue(), zipfile.ZIP_DEFLATED if k in deflate else zipfile.ZIP_STORED)
            e["npz_sha256"] = entrycheck.sha256(os.path.join(d, "entry.npz"))
            open(os.path.join(d, "entry.json"), "w").write(json.dumps(e))
            try:                                                # any other exception: a failure of the list below
                entrycheck.check(d)
            except entrycheck.EntryRefused as x:
                return x.name
            except Exception as x:  # noqa: BLE001
                return type(x).__name__
            return "READ"

        def first_wall_z0(e, A):
            A["X"][np.flatnonzero(A["X"][:, 2] == 0.0)[0], 2] = -0.0

        def pad_group(e, A):                                    # a group with no contact, the shapes kept consistent
            e["groups"].append({"group": len(e["groups"]), "kind": "OTHER", "served": False, "sheets": [0]})
            A["V"], A["C"] = np.vstack([np.zeros((1, A["V"].shape[1])), A["V"]]), np.hstack([np.zeros((2, 1)), A["C"]])
            for k in [k for k in A if k.startswith("Q_s")]:
                A[k] = np.pad(A[k], ((1, 0), (1, 0)))
            for k in [k for k in A if k.startswith("QX_s")]:      # F2 (P10BC-R62): the cross terms' rows too
                A[k] = np.pad(A[k], ((0, 0), (1, 0)))
        cases = [("DEFLATED", dict(deflate=("V",))), ("DTYPE", dict(edit_a=lambda e, A: A.update(T=A["T"].astype("<i8")))),
                 ("FIELD-MISSING", dict(edit_e=lambda e, A: e.pop("K_cause"))),
                 ("VERSION", dict(edit_e=lambda e, A: e.update(entry_version=3))),   # page 7e (F6): 1 and 2 read
                 ("NORMAL-INWARD", dict(edit_a=lambda e, A: A["T"].__setitem__(0, A["T"][0][[0, 2, 1]]))),
                 ("ZERO", dict(edit_a=first_wall_z0)),
                 ("NO-CONTACT", dict(edit_e=pad_group)),
                 ("CHECK-IN-Q", dict(edit_a=lambda e, A: A.update(Q_s0_SA=np.zeros((A["V"].shape[0] + 2,) * 2)))),
                 ("STAMP-CLASS", dict(edit_e=lambda e, A: e["stamps"].update(image=e["recorded"].pop("image")))),
                 ("SLOTS", dict(edit_a=lambda e, A: A.update(seg_s0=np.concatenate([A["seg_s0"], A["seg_s0"][:1]])))),
                 ("LEVELS", dict(edit_e=lambda e, A: e["limit"].update(levels_um=[0.005, 0.01]))),
                 ("FIELD-TYPE", dict(edit_e=lambda e, A: e.update(not_built={"cause": "LEG", "chain": [], "end_words": {},
                                                                            "node_h": 0.0}))),
                 ("TOPOLOGY", dict(edit_a=lambda e, A: A.update(T=np.vstack([A["T"], A["T"][:1]])))),     # draft 7b
                 # (K-RECORD, a stored K below its record's, has no plant at the one count: an entry of 80 modes under
                 # a record of 160 is SHAPE first; the writer's K-RECORD: test_the_k_record_and_its_check_...)
                 ("KEY", dict(edit_e=lambda e, A: e["problem"]["readings"][0].update(S=[[0.0, 0.0], [2.0, 0.0]]))),
                 ("BOX", dict(edit_e=lambda e, A: e.update(box_of={"parent": "3d/x/b0001", "region": {}, "region_sha256": "0",
                                                                    "declared": {}}))),
                 ("RANK", dict(edit_e=lambda e, A: e.update(rank=None))),
                 ("FIELD-TYPE", dict(edit_e=lambda e, A: e.update(rank=True))),            # a boolean is never an int
                 ("FIELD-TYPE", dict(edit_e=lambda e, A: e["problem"]["frames"][0].update(M=[[2.0, 0.0], [0.0, 2.0]]))),
                 ("FIELD-EXTRA", dict(edit_e=lambda e, A: e.update(junction_ports=[]))),   # no port field (D2493)
                 ("FIELD-TYPE", dict(edit_e=lambda e, A: e.update(box={"lo": [], "hi": []}))),   # R59: the exemption is
                 ("FIELD-TYPE", dict(edit_e=lambda e, A: e["box"].update(lo=e["box"]["lo"][:2]))),  # a NOT-BUILT's only
                 ("LEVELS", dict(edit_e=lambda e, A: e["limit"].update(levels_um=[]))),
                 ("STAMP", dict(edit_e=lambda e, A: e.update(K_cause="NONE")))]   # 160 with no cause
        self.assertEqual([plant(**kw) for _, kw in cases], [n for n, _ in cases])

    def convergence(self, e_hi_sa):
        """limit.convergence.model_record on stand-in energies (81 drives): orders 3, 4, 5 at 0.005 um, order 4 at 0.01."""
        from limit import convergence
        base = np.linspace(1.0, 2.0, 81)
        en = {t: (base * 0.98, base * 0.995, base * (e_hi_sa if t == "SA" else 0.999), base * 0.99) for t in se.TYPES}
        return convergence.model_record(en, 4, 0.005, 0.01)

    def test_a_convergence_record_given_is_stored_in_the_page_form(self):
        """P10BC-R38: the record stored when the order legs exist; a graded type REFUSED makes the model NOT-BUILT
        (Q2: a BUILT entry never carries REFUSED; the page gives this for 3D and sections alike)."""
        se.write_model(self.tmp, ("base", "cr2"))
        prob, plan, legs, b, t = (None,) * 5
        self.write(("base", "cr2"), "THEORY")
        prob, plan, legs, b, t = self.args
        for serial, e_hi, state in ((2, 0.999, "BUILT"), (3, 1.5, "NOT-BUILT")):
            word, _, _ = entry.write_entry(prob, dict(plan, convergence=self.convergence(e_hi)), legs, b,
                                           t.replace("/b0001", "/b%04d" % serial))
            with open(os.path.join(t.replace("/b0001", "/b%04d" % serial), "entry.json")) as f:
                e = json.load(f)
            self.assertEqual((e["state"], sorted(e["convergence"]["types"]), e["convergence"]["r_bar"]),
                             (state, ["MA", "MS", "SA"], 0.8))
            self.assertEqual(e["convergence"]["types"]["SA"]["verdict"], "PASS" if state == "BUILT" else "REFUSED")
        self.assertEqual((e["not_built"]["cause"], e["not_built"]["chain"]), ("CONVERGENCE", ["SA:REFUSED"]))

    def test_the_command_prints_one_entry_line(self):
        se.write_model(self.tmp)
        self.write()
        prob, plan, legs, b, t = self.args
        for n, obj in (("plan.json", plan), ("legs.json", legs)):
            se.dump(os.path.join(self.tmp, n), obj)
        argv = ["--problem", prob, "--plan-row", os.path.join(self.tmp, "plan.json"), "--legs", os.path.join(self.tmp, "legs.json"),
                "--basis", b, "--target", t.replace("/b0001", "/b0002")]
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            rc = entry.main(argv)
            rc2 = entry.main(argv)
            rc3 = entry.main(argv[:-1] + [t.replace("/b0001", "/x0003")])
        lines = out.getvalue().splitlines()
        name = os.path.relpath(argv[-1], os.path.join(self.tmp, "store"))
        self.assertEqual((rc, lines[0].split(), lines[1].split()[:3]), (0, ["K-CHECK", "AGREE", name], ["ENTRY", "STORED", name]))
        self.assertEqual((rc2, lines[2].split()[:2], rc3, lines[-1].split()[:2]), (3, ["ENTRY", "REFUSED-EXISTS"], 2,
                                                                                 ["ENTRY", "REFUSED-INPUT"]))
        self.assertEqual(len(lines[-1].split()), 4)

    def test_the_build_list_has_one_row_a_leg_in_the_drivers_columns(self):
        from devcut import buildlist
        mdir, prob, _ = se.write_model(self.tmp, ("base", "cr2"))
        rows = buildlist.model_rows(mdir, "p-m", prob, "3d/k/r/p/THEORY")
        self.assertEqual([(r["name"], r["level"], r["model"], r["layout"], r["limit_min"]) for r in rows],
                         [("p-m-thick-r", 0, "p-m", "r8g.48xlarge:1:192", 49),
                          ("p-m-thick-r2", 1, "p-m", "r8g.48xlarge:2:192", 126)])
        self.assertEqual([r["est_min"] for r in rows], [16.14, 41.98])   # MUMPS, no fill row: the upper law at the meshes' ~16 / 32 M, 163 sources
        buildlist.write(os.path.join(self.tmp, "build.tsv"), rows)
        with open(os.path.join(self.tmp, "build.tsv")) as f:
            fields = [l.rstrip("\n").split("\t") for l in f]
        self.assertEqual([len(x) for x in fields], [21, 21])   # T16-R4 (3): column 18 = the leg's H1 unknowns at its Order
        self.assertEqual([x[17] for x in fields], [str(r["unknowns"]) for r in rows])
        self.assertEqual([x[18:] for x in fields], [["", "-", "MUMPS"]] * 2)   # P10BC-R102: no class; 21: the solver
        self.assertEqual(buildlist.COLUMNS[-1], "unknowns")


class ThirdLevelCheck(unittest.TestCase):
    """NL-R8 (b), P10BC-R73 (4): the device-cut builder's limit step at three levels gives the third-level check, MA by
    the two-term form (REPORTED), each drive's energy = Q's diagonal summed over the slots; none below three levels."""

    def test_three_levels_summed_over_slots_and_two_term_ma(self):
        from limit import check as lcheck, exponents
        from limit.profile import PROCESS_OF_RECORD as P
        levels, rng = [0.4, 0.2, 0.1], np.random.default_rng(5)
        per = {h: {"Q": {(t, s): np.diag(rng.uniform(1, 2, 3)) for t in ("SA", "MS", "MA") for s in (0, 1)}} for h in levels}
        got = entry.third_level_check(per, levels, P)
        E = {t: [np.diag(per[h]["Q"][(t, 0)]) + np.diag(per[h]["Q"][(t, 1)]) for h in levels] for t in ("SA", "MS", "MA")}
        want = lcheck.check_model("3D", E, exponents.exponents(P), two_term=exponents.two_term_rates(P))
        self.assertEqual({t: {k: v for k, v in r.items() if k != "pair_limits"} for t, r in got.items()}, entry.json_safe(want))
        for t, a in exponents.exponents(P).items():       # P10BC-R183 (3): the two pair limits at the rate, their difference
            l12, l24 = (float(np.sum(E[t][k + 1]) + (np.sum(E[t][k + 1]) - np.sum(E[t][k])) / (2.0 ** a - 1.0)) for k in (0, 1))
            self.assertEqual(got[t]["pair_limits"], {"L_h_h2": l12, "L_h2_h4": l24, "difference": l24 / l12 - 1.0})
        self.assertEqual((got["MA"]["form"], got["MA"]["state"], got["MA"]["pass"]), ("TWO-TERM", "REPORTED", None))
        self.assertIsNone(entry.third_level_check(per, levels[:2], P))
        json.dumps(got)                                   # records/convergence.json: plain JSON


class KOfTheRefusedDriveSet(unittest.TestCase):   # P10BC-R97 (3), MINOR-3
    def test_a_drive_set_refused_before_its_k_never_stores_a_count_below_the_one_count(self):
        one = (recipe.MODE_COUNT, recipe.MODE_COUNT_CAUSE, None)
        self.assertEqual(entry.k_of(None, {"sub": "NO-CONTACT"}, {"K": 80, "K_cause": "NONE"}), one)
        self.assertEqual(entry.k_of(None, None, {"K": 160, "K_cause": "JUNCTION-GAP"}), (160, "JUNCTION-GAP", None))  # a tie: the record's
        with self.assertRaises(entry.InputRefused):
            entry.k_of(None, None, {"K": None, "K_cause": None})


if __name__ == "__main__":
    unittest.main()
