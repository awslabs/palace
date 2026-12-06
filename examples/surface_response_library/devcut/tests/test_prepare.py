# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE BUILDERS' ONE COMMAND A MODEL (devcut.prepare; rulings T20-R1 (2), P10BC-R155 (1), R157 C, E; DESIGN-20b (d)) on a
synthetic plan directory of 40 models (no mesher: the cut and the build stubbed by a corner's planted meshes' records,
the drive set by a planted basis; the configure, traces and plan steps the real ones): PREPARED with the rows in M; the
rows a function of the plan and the rank alone (two orders, byte for byte); a check-sampled model's second build planned;
NOT-BUILT with its closed cause and detail and M/not-built.tsv; a fault (a build word of the environment) a nonzero exit,
never a NOT-BUILT line; the refused inputs; THE CLOSED LISTS against every refusal site of the code."""
import contextlib
import hashlib
import io
import json
import os
import re
import shutil
import tempfile
import unittest
from unittest import mock

from devcut import build_library as BL, drive, entrycheck, gates, prepare, recipe, samples
from devcut.tests import synth_entry as se
from devcut.tests.test_configure import DRIVE, MANIFEST
from devcut.tests.test_samples import device, plan_dir
from devcut.tests.test_sub_slots import SQUARE

S = [[0.0, 10.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 10.0, 0.0, 0.0]]
BOX = dict(frame_M=[[1.0, 0.0], [0.0, 1.0]], frame_O=[0.0, 0.0], K_box=[0.0, 10.0, 0.0, 10.0])
N = 40                                   # more than the check sample's 32: some models are not check-sampled
CLASS = {5}                              # the one junction-gap class model (the samples' and its build's)


def counts(k):
    return {key: v // 10 for key, v in se.counts(k).items()}   # 1.6 M unknowns at r: one node, the count check fits


def fake_build(word):
    """devcut.build.build_model's stand-in: a corner's records at the levels asked (WORD: its NUMBER's word, else built)."""
    def build_model(mdir, R, kind, profile, levels=(), keep_meshes=False, check_level=None):
        w, cls = os.path.join(mdir, "mesh", "w0000"), os.path.basename(mdir.replace("/check-second", "")) == "m5"
        os.makedirs(w, exist_ok=True)
        tags = ["base"] + list(levels) + (["gapcheck"] if cls else [])
        for p, obj in [("row.json", {"windows": [{"z": 0.0, "claim_segments": S}]}), ("frame.json", {"O": [0.0, 0.0],
                       "M": [[1.0, 0.0], [0.0, 1.0]]}), ("kinds.json", {"conductors": {}}), ("mesh/w0000/facts.json", {
                       "box": [-2.0, -2.0, 12.0, 12.0], "z": [-1.0, 1.0]}), ("mesh/w0000/pset-thick.json", SQUARE)] + [
                ("mesh/w0000/thick-%s.json" % t, {"attributes": MANIFEST}) for t in tags]:
            se.dump(os.path.join(mdir, p), obj)
        rec = {"built": word is None, "R_um": R, "kind": kind, "cause": word, "levels_asked": list(levels),
               "levels": [dict({"tag": t, "recipe": [0.01 / recipe.LEVELS[t], 0.25, 0.25, 0.5], "gates": {"pass": True,
                                "failed": []}}, **({"check_level": True} if t == check_level else {})) for t in levels],
               "junction_gap_class": cls, "base": {"attempts": [{"tag": "base", "recipe": [0.01, 0.25, 0.25, 0.5]}],
                                                   "final": "PASS" if word is None else "FAIL", "final_tag": "base"},
               "number": None if word is None else {"reason": "NOT-BUILT" if word in prepare.FAULTS else "MESH-GATE",
                                                     "word": word, "cause": "r:" + word, "cause_chain": "r:" + word},
               "meshes": {"thick-%s.msh2" % t: [hashlib.sha256(t.encode()).hexdigest(), 1] for t in tags},
               "stamps": {}, "recipe": recipe.constants(),
               "sizes": [{"tag": t, "thick_tets": 150754 * (1 + k), "thick_counts": counts(k)} for k, t in enumerate(tags)]}
        if cls:
            rec["gap_check"] = {"tag": "gapcheck", "boxes": [{"plane": "L1", "gap_um": 0.2}], "gates": {"pass": True}}
        se.dump(os.path.join(mdir, "build.json"), rec)
        return rec
    return build_model


def fake_drive(mdir, tag, P, out=None, count_check=False):
    """devcut.drive.make's stand-in: the synthetic basis (synth_entry's) and its record (test_configure's DRIVE)."""
    X, T, g, sh, V, C, lam = se.basis()
    out = out or os.path.join(mdir, "drive")
    os.makedirs(out)
    drive.save_npz(os.path.join(out, "basis.npz"), X=X, T=T, group=g, sheet=sh, V=V, C=C)
    rec = dict(DRIVE, tag=tag, K=se.K, K_cause=se.KC, rows=["lift-001"] + ["mode-%03d" % j for j in range(se.K)])
    se.dump(os.path.join(out, "drive.json"), rec)
    return rec


class PlanFixture(unittest.TestCase):
    """the synthetic plan of N models, its samples, and one prepare a call (the cut and the build stubbed)."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.D = plan_dir(os.path.join(self.tmp, "plan"), ["corner-compound"] * N)
        for r in samples.plan_rows(self.D):         # the page's A; the rows of a version-2 plan (the K record's box)
            se.dump(os.path.join(self.D, r["problem"]), dict(se.page_problem(), K_grow=0.25))
            se.dump(os.path.join(self.D, r["plan_row"]), dict(r["row"], kind="corner-compound", box_of=None, supersedes=None,
                                                              problem=dict(se.PLAN_PROBLEM, K_grow=0.25, **BOX)))
        self.dev = device(os.path.join(self.tmp, "dev.npz"), "0" * 64)
        cls = lambda name: int(name[1:]) in CLASS  # noqa: E731
        with mock.patch.object(samples.localdev, "Device", lambda p: p), mock.patch.object(
                samples, "cut_facts", lambda d, P, t, name: {"cut": "OK", "class": cls(name), "gap_um": 0.2 if cls(name) else None}):
            self.s = samples.make(self.D, [(None, self.dev)])
        self.sampled = [m["rank"] for m in self.s["models"] if m["check"] and m["rank"] not in CLASS]
        self.plain = [m["rank"] for m in self.s["models"] if not m["check"] and m["rank"] not in CLASS]

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def run_prepare(self, rank, word=None, solver=None, M=None, extra=()):
        M = M or os.path.join(self.tmp, "prep", "m%d" % rank)
        argv = ["prepare", "--plan-dir", self.D, "--rank", str(rank), "--model-dir", M, "--run-dir",
                "/stage/" + os.path.basename(M)] + (["--solver", solver] if solver else []) + list(extra)
        out = io.StringIO()
        with contextlib.redirect_stdout(out), mock.patch.object(BL.cut, "cut_problem", lambda dv, P, d, lb: os.makedirs(d, exist_ok=True)), \
                mock.patch.object(BL.localdev, "Device", lambda p: None), mock.patch.object(BL.build, "build_model",
                                                                                            fake_build(word)), \
                mock.patch.object(BL.drive, "make", fake_drive), \
                mock.patch.object(BL.configure, "present_attributes", return_value=set(range(3, 10))):
            rc = BL.main(argv)
        return rc, out.getvalue().splitlines(), M

    def rows(self, M, name="build-list.tsv"):
        with open(os.path.join(M, name)) as f:
            return [x.rstrip("\n").split("\t") for x in f]


class Prepare(PlanFixture):
    def test_prepared_rows_depend_on_the_plan_and_the_rank_alone_two_orders_byte_for_byte(self):
        ks, got = (self.plain[0], self.sampled[1]), []
        for order in (ks, ks[::-1]):
            shutil.rmtree(os.path.join(self.tmp, "prep"), ignore_errors=True)
            for k in order:
                rc, out, M = self.run_prepare(k)
                self.assertEqual((rc, out[-1]), (0, "PREPARED m%d rows=%d" % (k, len(self.rows(M)))), out[-3:])
            got.append({k: open(os.path.join(self.tmp, "prep", "m%d" % k, "build-list.tsv"), "rb").read() for k in ks})
        self.assertEqual(got[0], got[1])
        plain, second = (self.rows(os.path.join(self.tmp, "prep", "m%d" % k)) for k in ks)
        self.assertEqual({(len(r), r[10], r[20]) for r in plain}, {(21, "m%d" % ks[0], "MUMPS")})   # the model = basename(M)
        self.assertEqual([r[0] for r in plain], ["m%d-thick-r" % ks[0], "m%d-thick-r2" % ks[0]])
        self.assertTrue(all("/check-second/" in r[1] for r in second))           # the second build is the one planned
        self.assertIn("m%d-thick-r4" % ks[1], [r[0] for r in second])             # with its third level (a check)
        cfg = json.load(open(os.path.join(self.tmp, "prep", "m%d" % ks[0], "lib", "thick-r", "config.json")))
        self.assertTrue(json.dumps(cfg).count("/stage/m%d/traces/" % ks[0]) > 0)  # the run folder handed in (gap B4)

    def test_the_class_model_and_the_first_model_get_their_count_and_gap_legs_from_the_samples(self):
        for k, legs in ((CLASS.copy().pop(), ("thick-gapcheck", "thick-countcheck")), (self.plain[0], ())):
            rc, out, M = self.run_prepare(k)
            self.assertEqual(rc, 0, out[-3:])
            names = [r[0] for r in self.rows(M)]
            self.assertEqual([n for n in names if n.endswith(("countcheck", "gapcheck"))], ["m%d-%s" % (k, x) for x in legs])

    def test_a_refusal_of_the_recipe_is_not_built_with_its_cause_detail_and_one_row(self):
        k = self.plain[0]
        rc, out, M = self.run_prepare(k, word="G4+G7")
        self.assertEqual((rc, out[-1]), (0, "NOT-BUILT m%d MESH-GATE G4+G7" % k))
        (row,) = self.rows(M, "not-built.tsv")
        self.assertEqual((len(row), row[0], row[1], row[10], row[13], row[19], row[20]),
                         (21, "m%d" % k, "", "m%d" % k, os.path.join(M, "drive", "basis.npz"), "-", "MUMPS"))
        self.assertEqual(row[15].split("/")[2:], [recipe.RECIPE_VERSION_V2, row[15].split("/")[3], recipe.LIMIT_FORM])
        self.assertFalse(os.path.exists(os.path.join(M, "build-list.tsv")))

    def test_a_fault_is_a_nonzero_exit_and_never_a_not_built_line(self):
        for word in prepare.FAULTS[:4]:
            with self.subTest(word=word):
                rc, out, M = self.run_prepare(self.plain[0], word=word, M=os.path.join(self.tmp, "f", word))
                self.assertEqual((rc, out[-1].split()[:2]), (3, ["PREPARE", "FAULT"]))
                self.assertFalse(any(x.startswith("NOT-BUILT") for x in out))
                self.assertFalse(os.path.exists(os.path.join(M, "not-built.tsv")))

    def test_the_refused_inputs_are_nonzero_by_name(self):
        k = self.plain[0]
        self.assertEqual(self.run_prepare(k)[0], 0)
        cases = [(dict(rank=k), "MODEL-DIR"), (dict(rank=k, solver="STRUMPACK", M=os.path.join(self.tmp, "x1")), "SOLVER"),
                 (dict(rank=N + 3, M=os.path.join(self.tmp, "x2")), "RANK")]
        for kw, word in cases:
            rc, out, _ = self.run_prepare(kw.pop("rank"), **kw)
            self.assertEqual((rc, out[-1].split()[:2], out[-1].split()[3].rstrip(":")), (2, ["PREPARE", "REFUSED"], word))
        os.remove(os.path.join(self.D, samples.SAMPLES_FILE))
        rc, out, _ = self.run_prepare(k, M=os.path.join(self.tmp, "x3"))
        self.assertEqual((rc, out[-1].split()[3].rstrip(":")), (2, "SAMPLES"))

    def test_the_version_built_is_named_and_a_row_of_another_than_the_default_is_refused_unless_asked(self):
        """P10BC-R163 (m4): configure names the version and its source (line and lib/legs.json); a version-1 plan row (an
        old option at the plan) is refused ENTRY-VERSION by prepare, built only with --entry-version 1."""
        k, j = self.plain[0], self.plain[1]
        rc, out, M = self.run_prepare(k)
        self.assertIn("entry_version=2 (row)", [x for x in out if x.startswith("CONFIGURE OK")][0])
        self.assertEqual(entry_load(os.path.join(M, "lib", "legs.json"))["entry_version"], {"version": 2, "source": "row"})
        r = next(x for x in samples.plan_rows(self.D) if x["rank"] == j)
        se.dump(os.path.join(self.D, r["plan_row"]), dict(r["row"], problem=dict(se.PLAN_PROBLEM, K_grow=0.25)))
        rc, out, _ = self.run_prepare(j)
        self.assertEqual((rc, out[-1].split()[3].rstrip(":")), (2, "ENTRY-VERSION"))
        rc, out, M = self.run_prepare(j, M=os.path.join(self.tmp, "v1"), extra=("--entry-version", "1"))
        self.assertEqual((rc, entry_load(os.path.join(M, "lib", "legs.json"))["entry_version"]), (0, {"version": 1,
                                                                                                    "source": "row"}))

    def test_a_samples_class_other_than_the_builds_is_a_fault(self):
        k = self.plain[0]
        s = entry_load(os.path.join(self.D, samples.SAMPLES_FILE))
        next(m for m in s["models"] if m["rank"] == k)["class"] = True
        se.dump(os.path.join(self.D, samples.SAMPLES_FILE), s)
        rc, out, _ = self.run_prepare(k)
        self.assertEqual((rc, out[-1].split()[:3]), (3, ["PREPARE", "FAULT", "m%d" % k]))
        self.assertIn("SAMPLE-CLASS", out[-1])


def entry_load(path):
    with open(path) as f:
        return json.load(f)


# words those sites hold that end no model before a leg: the K check's verdict (drive.py, recorded), a refusal of an input
# (the plan's: ENTRY-VERSION, K-BOX; the count check's SIZE: a record, the model builds)
NOT_REFUSALS = {"AGREE", "SIZE", "ENTRY-VERSION", "K-BOX"}
SOURCES = ("build.py", "mesh.py", "gates.py", "window.py", "cut.py", "drive.py", "configure.py")
SITES = (r'failed"?\]?\s*[=:]\s*\["([A-Z][A-Z0-9-]*)"', r'failed\.append\("([A-Z][A-Z0-9-]*)"', r'"word": "([A-Z][A-Z0-9-]*)"',
         r'cause="([A-Z][A-Z0-9-]*)"', r'Refused\("([A-Z][A-Z0-9-]*)"', r'raise DieError\("%s: .*\n?.*"(DIE-[A-Z]+)"',
         r'"(DIE-[A-Z]+)" if', r'raise (?:Union|CutGeometry)Error\("([A-Z-]+):', r'"(CUT-GEOMETRY): %s')


class ClosedLists(unittest.TestCase):
    def test_every_refusal_site_of_the_code_is_a_listed_detail_or_a_fault(self):
        """the words a step before a leg can end a model with, read from the code's own sites (P10BC-R157 E)."""
        here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        found = set()
        for name in SOURCES:
            with open(os.path.join(here, name)) as f:
                src = f.read()
            for pat in SITES:
                found |= set(re.findall(pat, src))
        found |= set(gates.GATE_NAMES)
        self.assertGreater(len(found), 30)
        self.assertEqual(sorted(found - set(prepare.DETAILS) - set(prepare.FAULTS) - NOT_REFUSALS), [])
        self.assertEqual(set(prepare.DETAILS.values()) | {"CAP", "CONTENT"}, set(prepare.CAUSES))
        self.assertTrue(set(prepare.CAUSES) <= set(entrycheck.CAUSES))

    def test_causes_prints_both_lists_and_the_map(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(BL.main(["prepare", "--causes"]), 0)
        lines = out.getvalue().splitlines()
        self.assertEqual(lines[0], "CAUSES " + " ".join(prepare.CAUSES))
        self.assertEqual(sum(x.startswith("DETAIL ") for x in lines), len(prepare.DETAILS))


if __name__ == "__main__":
    unittest.main()


class OwnRunThroughPrepare(PlanFixture):
    """P10BC-R159 (b) through prepare: a corner row whose own stretch is the middle third of S (its problem's owned rows; the
    cut's frame the identity here): slot 0 of M/lib/ownership.csv is exactly the run, the arms in the other slot, the keyed
    legs name slot 0, the rows follow; an owned end off S is a refused input (OWNED-S), never NOT-BUILT."""
    RUN = [((0.0, 10.0 / 3.0), (0.0, 0.0)), ((0.0, 0.0), (10.0 / 3.0, 0.0))]

    def own(self, rank, run):
        r = next(x for x in samples.plan_rows(self.D) if x["rank"] == rank)
        rows = [[g, 1, 0, "Signature", 1.9, a[0], a[1], 0.0, b[0], b[1], 0.0] for g in (1, 2, 3) for a, b in run]
        se.dump(os.path.join(self.D, r["problem"]), dict(entry_load(os.path.join(self.D, r["problem"])), owned=rows))

    def test_the_own_slot_is_the_run_through_prepare_and_an_end_off_s_is_refused(self):
        k = self.plain[0]
        self.own(k, self.RUN)
        rc, out, M = self.run_prepare(k)
        self.assertEqual(rc, 0, out[-3:])
        with open(os.path.join(M, "lib", "ownership.csv")) as f:
            rows = [x.strip().split(",") for x in f][1:]
        own = sorted({tuple(round(float(v), 6) for v in (x[5], x[6], x[8], x[9])) for x in rows if x[2] == "0"})
        self.assertEqual(own, [(0.0, 0.0, round(10.0 / 3.0, 6), 0.0), (0.0, round(10.0 / 3.0, 6), 0.0, 0.0)])
        self.assertTrue(any(x[2] == "1" and float(x[5]) == 0.0 and float(x[8]) == 0.0 and
                            min(float(x[6]), float(x[9])) >= 10.0 / 3.0 - 1e-5 for x in rows))   # the arm: the other slot
        cfg = entry_load(os.path.join(M, "lib", "thick-r", "config.json"))
        self.assertEqual(cfg["Solver"]["Electrostatic"]["CellMatrix"]["OwnedSlots"], [0])
        self.own(self.plain[1], [((0.0, 10.0 / 3.0), (0.0, 0.0)), ((0.0, 0.0), (3.0, -0.5))])
        rc, out, _ = self.run_prepare(self.plain[1])
        self.assertEqual((rc, out[-1].split()[:2], out[-1].split()[3].rstrip(":")), (2, ["PREPARE", "REFUSED"], "OWNED-S"))
