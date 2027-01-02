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
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

from devcut import build, build_library as BL, clip, cut, drive, entrycheck, gates, join, mesh, prepare, recipe, records, samples
from devcut.tests import mesher_env, synth_entry as se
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
                samples, "cut_facts", lambda d, P, t, name: {"cut": "OK", "class": cls(name), "gap_um": 0.2 if cls(name) else None}), \
                mock.patch.object(samples, "check_fit", lambda *a: ({}, None)):   # P10BC-R183 (3): the forced builds stood in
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
                                                                                            word if callable(word) else fake_build(word)), \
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

    def test_a_plan_read_on_another_host_prepares_by_the_device_root_byte_for_byte_another_file_refused_by_name(self):
        """--device-root (a plan made on another host): the set's device found under the root by the plan's sha256 (its
        recorded path gone), every prepared file byte for byte today's but prepare.json (its device_root named, its times);
        another file of the recorded name under the root: PREPARE REFUSED DEVICE-DIGEST, exit 2, no model folder."""
        k, files = self.plain[0], []
        root = os.path.join(self.tmp, "elsewhere")
        for extra in ((), ("--device-root", root)):
            if extra:
                os.makedirs(root)
                os.rename(self.dev, os.path.join(root, "dev.npz"))
            rc, out, M = self.run_prepare(k, extra=extra)
            self.assertEqual((rc, out[-1].split()[0]), (0, "PREPARED"), out[-3:])
            files.append({os.path.relpath(os.path.join(d, f), M): open(os.path.join(d, f), "rb").read()
                          for d, _, fs in os.walk(M) for f in fs if f != "prepare.json"})
            pj = json.load(open(os.path.join(M, "prepare.json")))
            self.assertEqual("device_root" in pj, bool(extra))   # named where given only: today's record without it
            shutil.rmtree(M)
        self.assertEqual(files[0], files[1])
        self.assertEqual((pj["device_root"], pj["result"].split()[0]), (root, "PREPARED"))
        device(os.path.join(root, "dev.npz"), "1" * 64)
        rc, out, M = self.run_prepare(k, extra=("--device-root", root))
        self.assertEqual((rc, out[-1].split()[:2], "DEVICE-DIGEST" in out[-1], os.path.exists(M)),
                         (2, ["PREPARE", "REFUSED"], True, False))

    def test_a_check_sample_whose_check_level_decided_the_front_plans_its_first_build_named_check_sample_front(self):
        """the stated limit CHECK-SAMPLE-FRONT at the prepare: the second build's front decided by its check level, its base
        joined again by the front (so it differs from the first build's): the first build planned (PREPARED), the record's
        cause the word; the front decided at r / 2 instead: CHECK-SAMPLE-MESH (today's)."""
        k = self.sampled[0]
        for front, word in ((BL.buildlist.THIRD_LEVEL, "CHECK-SAMPLE-FRONT"), ("cr2", "CHECK-SAMPLE-MESH")):
            def second_by_front(mdir, R, kind, profile, levels=(), keep_meshes=False, check_level=None, front=front):
                b = fake_build(None)(mdir, R, kind, profile, levels, keep_meshes, check_level)
                if mdir.endswith("/check-second"):
                    b["meshes"]["thick-base.msh2"] = ["f" * 64, 1]
                    b.update(front_decided_by={"tag": front}, joined_by_front=["base"] + list(levels))
                    se.dump(os.path.join(mdir, "build.json"), b)
                return b
            rc, out, M = self.run_prepare(k, word=second_by_front, M=os.path.join(self.tmp, "prep", word.lower()))
            self.assertEqual((rc, out[-1].split()[0], "MESH REFUSED" in " ".join(out), word + ":" in " ".join(out)),
                             (0, "PREPARED", True, True), out[-4:])
            self.assertEqual(json.load(open(os.path.join(M, "check-sample-plan.json")))["cause"], word)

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

    def test_a_refusal_of_the_cut_names_its_sub_cause_as_the_detail(self):
        """P10BC-R165 (3) m3: a model the cut refuses (kinds.json 'CONDUCTORS: <SUB-CAUSE>: ...', the build's NUMBER word
        CONDUCTORS as devcut.build writes it) ends 'NOT-BUILT <m> CONDUCTORS <SUB-CAUSE>'; each sub-cause is a listed detail."""
        for sub in cut.CUT_SUB_CAUSES:
            def build_model(mdir, *a, **kw):
                rec = fake_build("CONDUCTORS")(mdir, *a, **kw)
                why = "CONDUCTORS: %s: 3 of 7 edges" % sub
                se.dump(os.path.join(mdir, "kinds.json"), {"conductors": {}, "refused": why})
                rec.update(cause="CONDUCTORS", number={"reason": "NOT-BUILT", "word": "CONDUCTORS", "kind": "x",
                                                       "cause": "CONDUCTORS", "cause_chain": why, "sizes": []})
                se.dump(os.path.join(mdir, "build.json"), rec)
                return rec
            with self.subTest(sub=sub):
                rc, out, M = self.run_prepare(self.plain[0], word=build_model, M=os.path.join(self.tmp, "c", sub))
                self.assertEqual((rc, out[-1]), (0, "NOT-BUILT %s CONDUCTORS %s" % (sub, sub)))
                self.assertEqual(prepare.DETAILS[sub], "CONDUCTORS")

    def test_a_fault_at_the_check_samples_third_level_is_a_fault_its_gate_a_record(self):
        """P10BC-R165 (2): the third level of a check-sampled model's second build failing by a fault word (WORKER-DIED)
        ends PREPARE FAULT exit 3 (was planned as a level not built); by the gates on no mesh (NO-MESH, the mesher's own
        record twice) it stays the level's record and the model is PREPARED."""
        for word, want in (("WORKER-DIED", 3), ("NO-MESH", 0)):
            def build_model(mdir, *a, **kw):
                rec = fake_build(None)(mdir, *a, **kw)
                if mdir.endswith(prepare.SECOND):
                    L = next(x for x in rec["levels"] if x.get("check_level"))
                    L.update(gates={"pass": False, "failed": [word]}, not_built={"reason": word, "built": None})
                    se.dump(os.path.join(mdir, "build.json"), rec)
                return rec
            with self.subTest(word=word):
                rc, out, M = self.run_prepare(self.sampled[0], word=build_model, M=os.path.join(self.tmp, "t", word))
                self.assertEqual((rc, out[-1].split()[:4] if rc else out[-1].split()[0]),
                                 (want, ["PREPARE", "FAULT", word, "THIRD-LEVEL"] if want else "PREPARED"), out[-3:])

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

    def test_an_oserror_outside_the_named_input_checks_is_a_fault(self):
        """P10BC-R165 (3) m4: the host's error (here M's parent read-only: EACCES) is PREPARE FAULT exit 3, never a refused
        input; the named input checks (samples absent: SAMPLES, above) stay refusals."""
        ro = os.path.join(self.tmp, "ro")
        os.makedirs(ro)
        os.chmod(ro, 0o555)
        try:
            rc, out, _ = self.run_prepare(self.plain[0], M=os.path.join(ro, "m"))
        finally:
            os.chmod(ro, 0o755)
        self.assertEqual((rc, out[-1].split()[:4]), (3, ["PREPARE", "FAULT", "m", "OSERROR"]))

    def test_once_the_model_folder_exists_an_untyped_error_is_a_fault_before_it_a_refusal(self):
        """P10BC-R170: exit 2 is for a refusal of the plan's inputs; once M exists a KeyError or a ValueError (here in the
        traces step) and the builders' own drive/basis.npz unreadable (EACCES: traces re-raises an OSError as it is) are
        PREPARE FAULT exit 3 (the roll does not pause); before M an untyped error of the plan row stays REFUSED exit 2
        (the typed refusals after M, OWNED-S among them, stay exit 2: OwnRunThroughPrepare)."""
        real = BL.step_traces

        def unreadable(a):
            os.chmod(os.path.join(a.model, "drive", "basis.npz"), 0)
            return real(a)
        cases = [("key", mock.patch.object(BL, "step_traces", side_effect=KeyError("V")), 3, "KEYERROR"),
                 ("value", mock.patch.object(BL, "step_traces", side_effect=ValueError("V")), 3, "VALUEERROR"),
                 ("basis", mock.patch.object(BL, "step_traces", unreadable), 3, "OSERROR"),
                 ("row", mock.patch.object(prepare, "plan_row", side_effect=ValueError("V")), 2, "V")]
        for name, patch, rc_want, word in cases:
            with self.subTest(name=name), patch:
                rc, out, M = self.run_prepare(self.plain[0], M=os.path.join(self.tmp, "r170", name))
            self.assertEqual((rc, out[-1].split()[:4]), (rc_want, ["PREPARE", "FAULT" if rc_want == 3 else "REFUSED", name,
                                                                  word]), out[-2:])
            self.assertEqual(os.path.isdir(M), rc_want == 3)
            self.assertFalse(any(x.startswith("NOT-BUILT") for x in out))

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
         r'"(DIE-[A-Z]+)" if', r'raise (?:Union|CutGeometry|Pocket)Error\("([A-Z-]+):', r'"(CUT-GEOMETRY): %s',
         r'"(FREE-[A-Z]+): ')   # devcut.window.FreeMetalError's FREE-METAL, devcut.cut.free_plane_refusal's FREE-PLANE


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

    def test_the_cuts_sub_causes_are_the_refusals_label_partition_makes(self):
        """P10BC-R165 (3) m3: devcut.cut.CUT_SUB_CAUSES is exactly the set of label_partition's refusals (edges: (label,
        conductor, [device conductors under it]); the own pieces are labels 0 and 1)."""
        cases = ([(0, 1, [])], [(0, 1, [1, 2])], [(0, 1, [1]), (2, 5, [3]), (3, 5, [4])],
                 [(0, 1, [1]), (2, 5, [3]), (3, 6, [3])], [(0, 1, [1]), (1, 2, [2]), (0, 3, [3])])
        got = [cut.label_partition(e)[3].split(":")[0] for e in cases]
        self.assertEqual(tuple(got), cut.CUT_SUB_CAUSES)
        self.assertIsNone(cut.label_partition([(0, 1, [1]), (2, 5, [3])])[3])

    def test_causes_prints_both_lists_and_the_map(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(BL.main(["prepare", "--causes"]), 0)
        lines = out.getvalue().splitlines()
        self.assertEqual(lines[0], "CAUSES " + " ".join(prepare.CAUSES))
        self.assertEqual(sum(x.startswith("DETAIL ") for x in lines), len(prepare.DETAILS))
        self.assertTrue(all("DETAIL %s CONDUCTORS" % s in lines for s in cut.CUT_SUB_CAUSES))   # P10BC-R165 (3) m3
        self.assertIn("FAULTS " + " ".join(prepare.FAULTS), lines)
        self.assertTrue({"JOIN-FAULT", "MESHER-FAULT", "MESH-UNREPEATED"} <= set(prepare.FAULTS))   # R165 (2)


class OwnRunThroughPrepare(PlanFixture):
    """P10BC-R159 (b) through prepare: a corner row whose own stretch is the middle third of S (its problem's owned rows; the
    cut's frame the identity here): slot 0 of M/lib/ownership.csv is exactly the run, the arms in the other slot, the keyed
    legs name slot 0, the rows follow; an owned end off S is a refused input (OWNED-S), never NOT-BUILT."""
    RUN = [((0.0, 10.0 / 3.0), (0.0, 0.0)), ((0.0, 0.0), (10.0 / 3.0, 0.0))]

    def own(self, rank, run):
        r = next(x for x in samples.plan_rows(self.D) if x["rank"] == rank)
        rows = [[1, 1, 0, 1, 1.9, a[0], a[1], 0.0, b[0], b[1], 0.0] for a, b in run]   # the product's form (P10BC-R166)
        se.dump(os.path.join(self.D, r["problem"]), dict(entry_load(os.path.join(self.D, r["problem"])), owned=rows))

    def test_the_own_slot_is_the_run_through_prepare_and_an_end_off_s_is_refused(self):
        k = self.plain[0]
        self.own(k, self.RUN)
        rc, out, M = self.run_prepare(k)
        self.assertEqual(rc, 0, out[-3:])
        with open(os.path.join(M, "lib", "ownership.csv")) as f:
            rows = [x.strip().split(",") for x in f][1:]
        own = sorted({tuple(round(float(v), 6) for v in (x[5], x[6], x[8], x[9])) for x in rows if x[2] == "0"})
        self.assertEqual({(x[1], x[3]) for x in rows}, {("1", "Signature")})   # role code 1 -> the word (configure)
        self.assertEqual(own, [(0.0, 0.0, round(10.0 / 3.0, 6), 0.0), (0.0, round(10.0 / 3.0, 6), 0.0, 0.0)])
        self.assertTrue(any(x[2] == "1" and float(x[5]) == 0.0 and float(x[8]) == 0.0 and
                            min(float(x[6]), float(x[9])) >= 10.0 / 3.0 - 1e-5 for x in rows))   # the arm: the other slot
        cfg = entry_load(os.path.join(M, "lib", "thick-r", "config.json"))
        self.assertEqual(cfg["Solver"]["Electrostatic"]["CellMatrix"]["OwnedSlots"], [0])
        self.own(self.plain[1], [((0.0, 10.0 / 3.0), (0.0, 0.0)), ((0.0, 0.0), (3.0, -0.5))])
        rc, out, _ = self.run_prepare(self.plain[1])
        self.assertEqual((rc, out[-1].split()[:2], out[-1].split()[3].rstrip(":")), (2, ["PREPARE", "REFUSED"], "OWNED-S"))


GEOMETRY = "L1: Band collision in partition 1: edge (0, 1) meets edge (2, 3)"   # a mesher's own refusal of the geometry
TEXTS = {"geometry": GEOMETRY, "killrecord": GEOMETRY, "oom": "L2: OutOfMemoryError()",   # the stand-in's thick texts
         "geomoom": GEOMETRY + "; L2: OutOfMemoryError()",                   # a fault beside a geometry text (MINOR 1)
         "geomtype": GEOMETRY + "; L2: ArgumentError: invalid JSON at byte 7",  # a type in the second plane's part
         "badalloc": "std::bad_alloc", "nospace": "L1: write failed: No space left on device"}   # untyped, the host's
RUNG_REFUSAL = "L1: the graded sweep's row range " + recipe.SWEEP_DEPTH_REFUSAL   # the depth ladder's reading (no repeat)


class AfterTheBuild(Exception):
    """a test's stop after the build (prepare's next steps not under test)"""


def passing_gates(d, tag, dev, R):
    """the gates' stand-in of a passing mesh: its record written as devcut.gates.main writes it (build.readings reads it)."""
    g = {"id": "w", "tag": tag, "pass": True, "failed": [], "G8": {"thick_tets": 1}}
    se.dump(os.path.join(d, "gates-%s.json" % tag), g)
    return g


STANDIN = r'''
import json, os, signal, sys
mode, state = os.environ["STANDIN_MODE"], os.environ["STANDIN_STATE"]
n = len(os.listdir(state))
open(os.path.join(state, "worker-%%d" %% n), "w").close()
print("GMSH_LIB -\nGMSH_LIBPATH -\nGMSH_VERSION " + os.environ["STANDIN_GMSH"] + "\n" + os.environ["STANDIN_IMAGE"] + "\nREADY",
      flush=True)
for line in sys.stdin:
    d, tag = line.split()[:2]
    if mode == "kill":
        os.kill(os.getpid(), signal.SIGKILL)
    bad = (%r if n == 0 else None) if mode == "once" else %r.get(mode)
    if mode == "joinwayrung" and n == 2 and tag == "cr2":   # the first rung's seed-2 build: the sweep refuses the depth
        bad = %r
    per = mode.startswith("join") and (mode != "joinlevel" or tag == "cr2")   # joinlevel: a two-plane cr2 alone
    if mode.startswith("joinway"):   # which worker meshed in this folder (a window cleared between builds keeps one)
        open(os.path.join(d, "worker-pass-%%d" %% n), "w").close()
    rec = {"thick": {"ok": bad is None, "error": bad, "per_plane": per}, "thin": {"ok": True, "error": None}}
    if mode != "norecord":
        with open(os.path.join(d, "mesh-%%s.json" %% tag), "w") as f:
            json.dump(rec, f)
    if mode in ("levellost", "joinlevel") or mode.startswith("joinway"):   # the meshes written (the gates' stand-in)
        for side in ("thick", "thin"):
            open(os.path.join(d, "%%s-%%s.msh2" %% (side, tag)), "w").close()
        if mode == "levellost" and tag == "cr2":   # the corner level's thin mesh lost after the mesher's ok record
            os.remove(os.path.join(d, "thin-cr2.msh2"))
    if mode == "killrecord":   # killed between its record and its DONE line
        os.kill(os.getpid(), signal.SIGKILL)
    print("DONE %%s %%s" %% (d, tag), flush=True)
''' % (GEOMETRY, TEXTS, RUNG_REFUSAL)
JOIN_CALL = ("import json, os, signal, sys; m = os.path.dirname(sys.argv[1]); front = %r in sys.argv; "
             "seed = [a.split('=')[1] for a in sys.argv if a.startswith(%r)]; "   # the seed way's token
             "way = 'front' if front else ('seed' + seed[0] if seed else 'first'); "
             "n = len([f for f in os.listdir(m) if f.startswith('call-')]); open(os.path.join(m, 'call-%%d-%%s-%%s' %% (n, "
             "sys.argv[2], way)), 'w').close(); mark = os.path.join(sys.argv[1], %r %% sys.argv[2]); "
             ) % (join.FRONT_FLAG, join.SEED_FLAG + "=", join.CAVITY_MARK)   # the join child's calls counted beside its folder
SEGV_IN_CAVITY = "(open(mark, 'w').close(), os.kill(os.getpid(), signal.SIGSEGV))"   # a death that leaves the mark
JOIN_WAYS = {"joinwaycr2": {"first": ("cr2",)}, "joinwayfrontcr2": {"first": ("base",), "front": ("cr2",)},   # R185: the
             "joinwayseed2": {"first": ("cr2",), "front": ("cr2",)},   # crashes of each way, the seed way's too
             "joinwayseed3": {"first": ("cr2",), "front": ("cr2",), "seed2": ("base",)},
             "joinwaygate": {"first": ("cr2",)}, "joinwayretry": {"first": ("cr2",), "front": (recipe.RETRY_TAG,)},
             "joinwayrung": {"first": ("cr2",), "front": ("cr2",)}}   # each rung's first way and front die at cr2
JOIN_WAY = JOIN_CALL + ("tag = sys.argv[2]; tag in %r[os.environ['STANDIN_MODE']].get(way, ()) and %s; "
                        "open(os.path.join(sys.argv[1], 'thick-%%s.msh2' %% tag), 'w').write(way); "
                        "json.dump({'ok': True, 'error': None, 'record': {'join_method': 'front'} if front else "
                        "{'join_method': 'first-seed'} if seed else {}}, "
                        "open(os.path.join(sys.argv[1], 'join-%%s.json' %% tag), 'w'))") % (JOIN_WAYS, SEGV_IN_CAVITY)
JOIN_CHILD = {"join": "import os; os._exit(137)",   # the join's process killed (an out-of-memory kill, a crash)
              "joinlevel": "import os; os._exit(137)",   # the same at the corner level cr2 (MINOR 1)
              "joinmem": "import json, sys; json.dump({'ok': False, 'error': 'MemoryError()', 'record': {}}, open(sys.argv[1]"
                         " + '/join-' + sys.argv[2] + '.json', 'w'))",
              "joinoom": "import json, sys; json.dump({'ok': False, 'error': \"Exception('out of memory')\", 'record': {}}, "
                         "open(sys.argv[1] + '/join-' + sys.argv[2] + '.json', 'w'))",   # Gmsh's type, the host's text
              "joincheck": "import json, sys; json.dump({'ok': False, 'error': \"JoinError('tetrahedra cross z_m = 1')\", "
                           "'record': {}}, open(sys.argv[1] + '/join-' + sys.argv[2] + '.json', 'w'))",
              # P10BC-R181, R185: the first way dies by SIGSEGV in the cavity's mesher twice (the mark left), then the model's
              # front (a cleared window, a fresh worker) dies too / refuses by its own check
              "joinsegv3": JOIN_CALL + SEGV_IN_CAVITY,
              "joinsegvcheck": JOIN_CALL + "n < 2 and " + SEGV_IN_CAVITY + "; json.dump({'ok': False, 'error': "
                               "\"JoinError('tetrahedra cross z_m = 1')\", 'record': {}}, open(sys.argv[1] + '/join-' + "
                               "sys.argv[2] + '.json', 'w'))", "joinwaycr2": JOIN_WAY, "joinwayfrontcr2": JOIN_WAY,
              **{m: JOIN_WAY for m in ("joinwayseed2", "joinwayseed3", "joinwaygate", "joinwayretry", "joinwayrung")}}
# THE SEED WAY'S RULE: each way's act at a tag (segv / abrt: a death by SIGSEGV / SIGABRT that leaves the cavity's mark;
# invalid / refused / check: the join's own record of an invalid cavity, of Delaunay's refusal of its boundary recovery, of
# a failed check); every other join passes
JOIN_ACTS = {"joinwayinvalid": {("first", "base"): "invalid", ("front", "cr2"): "segv"},
             "joinwayrefused": {("first", "base"): "refused", ("front", "cr2"): "segv"},
             "joinwayabort": {("first", "cr2"): "segv", ("front", "cr2"): "abrt"},
             "joinwayseed2check": {("first", "cr2"): "segv", ("front", "cr2"): "segv", ("seed2", "cr2"): "check"},
             "joinwayseed2retry": {("first", "cr2"): "segv", ("front", "cr2"): "segv", ("seed2", recipe.RETRY_TAG): "segv"}}
ACT_ERRORS = {"invalid": mesh.CAVITY_INVALID + "'x')", "refused": mesh.DELAUNAY_REFUSED + "'x')",
              "check": "JoinError('tetrahedra cross z_m = 1')"}
JOIN_ACT = JOIN_CALL + (
    "act = %r[os.environ['STANDIN_MODE']].get((way, sys.argv[2]), 'ok'); jf = os.path.join(sys.argv[1], 'join-%%s.json' %% "
    "sys.argv[2]); act == 'segv' and %s; act == 'abrt' and (open(mark, 'w').close(), os.kill(os.getpid(), signal.SIGABRT)); "
    "act in %r and (json.dump({'ok': False, 'error': %r[act], 'record': {}}, open(jf, 'w')), sys.exit(0)); "
    "open(os.path.join(sys.argv[1], 'thick-%%s.msh2' %% sys.argv[2]), 'w').write(way); "
    "json.dump({'ok': True, 'error': None, 'record': {'join_method': 'front'} if front else "
    "{'join_method': 'first-seed'} if seed else {}}, open(jf, 'w'))") % (JOIN_ACTS, SEGV_IN_CAVITY, tuple(ACT_ERRORS), ACT_ERRORS)
JOIN_CHILD.update({m: JOIN_ACT for m in JOIN_ACTS})


class MesherFaultsThroughPrepare(PlanFixture):
    """P10BC-R165 (2): A FAULT IS NEVER A NOT-BUILT LINE. The real build (devcut.build, devcut.mesh) of one model with a
    stand-in mesher in place of devcut/mesher.jl (a Python worker of the same lines: GMSH_*, READY, the job, DONE) and, for
    the join, a real child process; the cut and the window builder's inputs stubbed (no planes: no gate before NO-MESH)."""

    def run_standin(self, mode, patches=(), rank=None):
        state, script = os.path.join(self.tmp, "state-" + mode), os.path.join(self.tmp, "standin.py")
        os.makedirs(state)
        with open(script, "w") as f:
            f.write(STANDIN)
        real = subprocess.Popen

        def popen(args, **kw):
            if args[0] == "julia":
                args = [sys.executable, "-B", script]
            elif "devcut.join" in args:
                args = [sys.executable, "-c", JOIN_CHILD[mode]] + args[5:]   # the folder, the tag, the bound, the token
            return real(args, **kw)

        def window_at(dev, mdir, d, R, zkeep_r):
            se.dump(os.path.join(d, "facts.json"), {"id": "w", "planes": []})
            se.dump(os.path.join(d, "pset-thick.json"), {"Planes": []})
        M = os.path.join(self.tmp, "prep", mode)
        argv = ["prepare", "--plan-dir", self.D, "--rank", str(self.plain[0] if rank is None else rank), "--model-dir", M,
                "--run-dir", "/stage/m"]   # RANK: a check-sampled model's (its second build) where given
        env = {"STANDIN_MODE": mode, "STANDIN_STATE": state, "STANDIN_GMSH": records.lock_check()["lock"]["gmsh"],
               "STANDIN_IMAGE": mesher_env.image_line()}
        out = io.StringIO()
        with contextlib.redirect_stdout(out), mock.patch.dict(os.environ, env), \
                mock.patch.object(mesh.subprocess, "Popen", popen), mock.patch.object(build, "window_at", window_at), \
                mock.patch.object(BL.cut, "cut_problem", lambda dv, P, d, lb: os.makedirs(d, exist_ok=True)), \
                mock.patch.object(BL.localdev, "Device", lambda p: None), mock.patch.object(gates, "DeviceIndex", lambda p: None), \
                mock.patch.object(records, "code_version", lambda: "test"), contextlib.ExitStack() as more:   # a reviewer's copy
            for p in patches:   # a case's own stand-ins (the gates' record, the device), over the ones above
                more.enter_context(p)
            rc = BL.main(argv)
        return rc, out.getvalue().splitlines(), M, len(os.listdir(state))

    def test_a_stale_compiled_image_is_a_fault_named_exit_3(self):
        """the worker names a file of its image whose sha256 is not the disk's: refused at its start (devcut.mesh.check_image),
        the prepare's FAULT line names it; nothing NOT-BUILT."""
        stale = mesher_env.image_line().rsplit("=", 1)[0] + "=" + "0" * 64
        rc, out, M, n = self.run_standin("geometry", patches=(mock.patch.dict(os.environ, {"STANDIN_IMAGE": stale}),))
        self.assertEqual((rc, out[-1].split()[:2]), (3, ["PREPARE", "FAULT"]), out[-3:])
        self.assertIn("MESHER-IMAGE-STALE: surface_response_library/devcut/mesh.py", out[-1])
        self.assertFalse(any("NOT-BUILT" in x for x in out))
        self.assertFalse(os.path.exists(os.path.join(M, "not-built.tsv")))

    def test_a_worker_killed_in_the_base_attempt_and_a_dead_join_child_are_faults_exit_3(self):
        for mode, word, workers in (("kill", "WORKER-DIED", 1), ("killrecord", "WORKER-DIED", 1), ("norecord", "WORKER-DIED", 1),
                                    ("join", "JOIN-FAULT", 1), ("joinmem", "JOIN-FAULT", 1), ("oom", "MESHER-FAULT", 1)):
            with self.subTest(mode=mode):
                rc, out, M, n = self.run_standin(mode)
                self.assertEqual((rc, out[-1].split()[:4], n), (3, ["PREPARE", "FAULT", mode, word], workers), out[-3:])
                self.assertFalse(any("NOT-BUILT" in x for x in out))
                self.assertFalse(os.path.exists(os.path.join(M, "not-built.tsv")))

    def test_no_mesh_needs_the_meshers_own_geometry_record_twice_in_two_worker_processes(self):
        rc, out, M, n = self.run_standin("geometry")
        self.assertEqual((rc, out[-1], n), (0, "NOT-BUILT geometry MESH-GATE NO-MESH", 2))
        a = entry_load(os.path.join(M, "build.json"))["base"]["attempts"][0]
        self.assertEqual(a["mesh_repeat"], {"first": {"thick": GEOMETRY}, "second": {"thick": GEOMETRY}})
        rc, out, M, n = self.run_standin("joincheck")      # the join's own check: a refusal, JOIN
        self.assertEqual((rc, out[-1], n), (0, "NOT-BUILT joincheck MESH-GATE JOIN", 1))

    def test_a_geometry_failure_once_then_a_success_is_a_fault_never_a_mesh_stored_without_a_word(self):
        rc, out, M, n = self.run_standin("once")
        self.assertEqual((rc, out[-1].split()[:4], n), (3, ["PREPARE", "FAULT", "once", "MESH-UNREPEATED"], 2))
        a = entry_load(os.path.join(M, "build.json"))["base"]["attempts"][0]
        self.assertEqual(a["mesh_repeat"], {"first": {"thick": GEOMETRY}, "second": {}})

    def test_a_corner_level_reads_its_mesh_job_as_the_attempts_do(self):
        """devcut.build.level: a DONE without its record is WORKER-DIED (was the unlisted word DONE); the mesher's geometry
        record twice (the worker stopped once between: a fresh process) NO-MESH; a different second text MESH-UNREPEATED."""
        for texts, want, stops in (([], ["WORKER-DIED"], 0), ([GEOMETRY, GEOMETRY], ["NO-MESH"], 1),
                                   ([GEOMETRY, GEOMETRY + " "], ["MESH-UNREPEATED"], 1)):
            with self.subTest(want=want), tempfile.TemporaryDirectory() as d:
                w, left = mock.Mock(region_size_max_um=None, wall_end_extent_um=None, far=None), list(texts)

                def job(d_, tag, *a, **kw):
                    if left:
                        se.dump(os.path.join(d_, "mesh-%s.json" % tag), {"thick": {"ok": False, "error": left.pop(0)},
                                                                       "thin": {"ok": True, "error": None}})
                    return "DONE"
                w.job.side_effect = job
                L = build.level(w, None, d, "cr2", (0.01, 0.25, 0.25, 0.5), "base", 1.9)
                self.assertEqual((L["gates"]["failed"], w.stop.call_count), (want, stops))

    def test_the_fault_texts_beside_a_geometry_untyped_and_of_the_join_child_are_faults_exit_3(self):
        """MINOR 1 of the BOF re-review: a typed or resource fault beside a geometry text, an untyped bad_alloc and a full
        disk are MESHER-FAULT without a repeat; the join child's out-of-memory exception is JOIN-FAULT; a join child dying
        (137) at the corner level cr2 is JOIN-FAULT there (never the level's JOIN): each exit 3, never a NOT-BUILT line."""
        for mode, word, chain in [(m, "MESHER-FAULT", "r:MESHER-FAULT") for m in ("geomoom", "geomtype", "badalloc", "nospace")] + [
                ("joinoom", "JOIN-FAULT", "r:JOIN-FAULT"), ("joinlevel", "JOIN-FAULT", "r:PASS -> cr2:JOIN-FAULT")]:
            with self.subTest(mode=mode):
                patches = [mock.patch.object(gates, "main", side_effect=passing_gates),
                           mock.patch.object(gates, "DeviceIndex", lambda p: {})] if mode == "joinlevel" else []
                rc, out, M, n = self.run_standin(mode, patches)
                self.assertEqual((rc, out[-1].split()[:4], n), (3, ["PREPARE", "FAULT", mode, word], 1), out[-3:])
                self.assertFalse(any("NOT-BUILT" in x for x in out))
                self.assertFalse(os.path.exists(os.path.join(M, "not-built.tsv")))
                self.assertEqual(entry_load(os.path.join(M, "build.json"))["number"]["cause_chain"], chain)

    def test_a_join_child_dying_in_the_cavity_twice_then_the_models_front_dying_or_refusing_is_join_fault_exit_3(self):
        """P10BC-R181, R185 through prepare: the first way dies by SIGSEGV in the cavity's mesher twice (two fresh children,
        the mark left); the model is built again (the window cleared, a fresh worker) with every join by the front, which
        refuses by its own check: JOIN-FAULT, no seed; or dies by SIGSEGV in the cavity too, and so does every
        join at seeds 2 and 3 (two builds more, every join by the first way at the seed): JOIN-FAULT. Exit 3, never
        a NOT-BUILT line; build.json says so."""
        for mode, n_want, way, seed, tail, mark in (("joinsegvcheck", 2, "front", None, [], 2),
                                                   ("joinsegv3", 4, "first-seed", 3, ["call-3-base-seed2", "call-4-base-seed3"],
                                                    "first-seed")):
            with self.subTest(mode=mode):
                rc, out, M, n = self.run_standin(mode)
                self.assertEqual((rc, out[-1].split()[:4], n), (3, ["PREPARE", "FAULT", mode, "JOIN-FAULT"], n_want), out[-3:])
                self.assertFalse(any("NOT-BUILT" in x for x in out))
                self.assertFalse(os.path.exists(os.path.join(M, "not-built.tsv")))
                b = entry_load(os.path.join(M, "build.json"))
                j = b["base"]["attempts"][0]["join"]
                self.assertEqual((j["join_way"], j["join_seed"], j["first_way_rc"], b["joined_after_signal"],
                                  b["number"]["cause_chain"]), (way, seed, [], {"base": mark}, "r:JOIN-FAULT"))   # the seed way named
                self.assertEqual({k: b["front_decided_by"][k] for k in ("tag", "first_way_rc", "first_way_cavity_mark",
                                  "first_pass")}, {"tag": "base", "first_way_rc": [-11, -11],
                                                   "first_way_cavity_mark": [True, True], "first_pass": {}})
                self.assertEqual(self.join_calls(M), ["call-0-base-first", "call-1-base-first", "call-2-base-front"] + tail)
                self.assertEqual([(c["tag"], c["join_way"], c["join_seed"]) for c in (b.get("seed_decided_by") or {}).get(
                    "crashed", [])], [("base", "front", None), ("base", "first-seed", 2)] if seed else [])
                self.assertEqual((b.get("seed_decided_by") or {}).get("seed"), seed)

    def join_calls(self, M):
        return sorted(f for f in os.listdir(os.path.join(M, "mesh")) if f.startswith("call-"))

    def test_one_way_a_model_a_level_crashing_twice_joins_every_level_again_by_the_front(self):
        """P10BC-R185 (1): the base joins by the first way and passes; cr2's first way dies in the cavity's mesher twice:
        the model is built again, base and cr2 joined by the front (fresh children), gated on the front's meshes; the
        first way's base mesh is gone before any gate of the second build; on disk at the end the front's meshes only."""
        seen = []   # what each gate call reads: (tag, the way that made thick-TAG.msh2)
        g = mock.Mock(side_effect=lambda d, tag, dev, R: seen.append((tag, open(os.path.join(d, "thick-%s.msh2" % tag)).read()))
                      or passing_gates(d, tag, dev, R))
        with self.assertRaises(AfterTheBuild):   # prepare's steps after the build (the sizes on) are not this test's
            self.run_standin("joinwaycr2", [mock.patch.object(gates, "main", g), mock.patch.object(gates, "DeviceIndex",
                             lambda p: {}), mock.patch.object(prepare.buildlist, "unknowns", side_effect=AfterTheBuild)])
        M, n = os.path.join(self.tmp, "prep", "joinwaycr2"), len(os.listdir(os.path.join(self.tmp, "state-joinwaycr2")))
        b = entry_load(os.path.join(M, "build.json"))
        self.assertEqual(self.join_calls(M), ["call-0-base-first", "call-1-cr2-first", "call-2-cr2-first",
                                              "call-3-base-front", "call-4-cr2-front"])
        self.assertEqual((n, g.call_count, b["joined_by_front"], b["joined_after_signal"], b["front_decided_by"]["tag"]),
                         (2, 3, ["base", "cr2"], {"cr2": 2}, "cr2"))
        self.assertEqual(b["front_decided_by"]["first_pass"], {"base": {"join_method": None, "cavity_tets_new": None,
                                                                    "min_sicn_cavity": None, "gates_failed": []}})
        steps = b["base"]["attempts"] + b["levels"]
        self.assertEqual([(s["tag"], s["join"]["join_way"], s["gates"]["pass"]) for s in steps],
                         [("base", "front", True), ("cr2", "front", True)])
        front = hashlib.sha256(b"front").hexdigest()
        self.assertEqual({f: v[0] == front for f, v in b["meshes"].items() if f.startswith("thick-")},
                         {"thick-base.msh2": True, "thick-cr2.msh2": True})
        self.assertEqual(b["cause"], None)
        self.assertEqual(seen, [("base", "first"), ("base", "front"), ("cr2", "front")])
        W = os.path.join(M, "mesh", "w0000")   # the first build's files cleared before the second build meshed
        self.assertEqual(sorted(f for f in os.listdir(W) if f.startswith("worker-pass-")), ["worker-pass-1"])

    def build_by_ways(self, mode, gate=passing_gates, rank=None):
        """the stand-in build of MODE (JOIN_WAYS: each way's crashes) to its record, prepare's steps after the build not run:
        (build.json, the join children's calls in order, the workers started)"""
        try:
            self.run_standin(mode, [mock.patch.object(gates, "main", side_effect=gate), mock.patch.object(
                gates, "DeviceIndex", lambda p: {}), mock.patch.object(prepare.buildlist, "unknowns", side_effect=AfterTheBuild)],
                rank)
        except AfterTheBuild:
            pass
        M = os.path.join(self.tmp, "prep", mode)
        return (entry_load(os.path.join(M, "build.json")), self.join_calls(M),
                len(os.listdir(os.path.join(self.tmp, "state-" + mode))))

    def test_a_front_build_dying_in_the_cavity_is_built_once_more_with_every_join_by_the_first_way_at_seed_2(self):
        """the first way dies in the cavity's mesher twice (at cr2, or at the base), the model's
        front build dies there too at cr2 (the mark left): built once more (a cleared window, a fresh worker), EVERY join by
        the first way at Gmsh's RandomSeed 2, which passes: built; every join names its way and seed, seed_decided_by the
        front's crash and the seed that built the model; the meshes kept are the seed way's."""
        for mode, calls in (("joinwayseed2", ["call-0-base-first", "call-1-cr2-first", "call-2-cr2-first", "call-3-base-front",
                                              "call-4-cr2-front", "call-5-base-seed2", "call-6-cr2-seed2"]),
                            ("joinwayfrontcr2", ["call-0-base-first", "call-1-base-first", "call-2-base-front",
                                                 "call-3-cr2-front", "call-4-base-seed2", "call-5-cr2-seed2"])):
            with self.subTest(mode=mode):
                b, got, n = self.build_by_ways(mode)
                self.assertEqual((got, n, b["cause"], b["seed_decided_by"]["seed"], "joined_by_front" in b), (calls, 3, None, 2, False))
                self.assertEqual([(c["tag"], c["join_way"], c["join_seed"], c["cavity_mark"]) for c in b["seed_decided_by"]["crashed"]],
                                 [("cr2", "front", None, True)])
                self.assertEqual([(s["tag"], s["join"]["join_way"], s["join"]["join_seed"], s["join"]["seed_way_rc"], s["gates"]["pass"])
                                  for s in b["base"]["attempts"] + b["levels"]], [("base", "first-seed", 2, [0], True),
                                                                                  ("cr2", "first-seed", 2, [0], True)])
                seed2 = hashlib.sha256(b"seed2").hexdigest()
                self.assertEqual({f: v[0] == seed2 for f, v in b["meshes"].items() if f.startswith("thick-")},
                                 {"thick-base.msh2": True, "thick-cr2.msh2": True})
                self.assertEqual((b["joined_after_signal"], build.seed_way_count([b, {"built": True}, dict(b, built=False)])),
                                 ({b["front_decided_by"]["tag"]: "first-seed"}, 1))   # the seed way named, never the front's 2

    def test_a_seed_2_build_dying_in_the_cavity_is_built_once_more_at_seed_3(self):
        b, got, n = self.build_by_ways("joinwayseed3")
        self.assertEqual((got[-3:], n, b["cause"], b["seed_decided_by"]["seed"]),
                         (["call-5-base-seed2", "call-6-base-seed3", "call-7-cr2-seed3"], 4, None, 3))
        self.assertEqual([(c["tag"], c["join_way"], c["join_seed"]) for c in b["seed_decided_by"]["crashed"]],
                         [("cr2", "front", None), ("base", "first-seed", 2)])
        self.assertEqual([(s["tag"], s["join"]["join_way"], s["join"]["join_seed"]) for s in b["base"]["attempts"] + b["levels"]],
                         [("base", "first-seed", 3), ("cr2", "first-seed", 3)])

    def test_a_seed_built_check_sample_s_second_build_starts_by_the_first_way_at_gmsh_s_default_seed(self):
        """a model of the plan's check sample is built at seed 2 (its front died in the cavity's mesher); its second build
        in the same process (the third level added) starts again by the first way with no seed set and reaches the seed
        way by its own crashes alone: nothing of the first build's seed is left in the process."""
        b, got, n = self.build_by_ways("joinwayseed2", rank=self.sampled[0])
        M = os.path.join(self.tmp, "prep", "joinwayseed2", prepare.SECOND)
        second = sorted(self.join_calls(M), key=lambda c: int(c.split("-")[1]))
        s = entry_load(os.path.join(M, "build.json"))
        self.assertEqual((b["seed_decided_by"]["seed"], second[:4]),
                         (2, ["call-0-base-first", "call-1-cr2-first", "call-2-cr2-first", "call-3-base-front"]))
        self.assertEqual((s["seed_decided_by"]["seed"], [c["tag"] for c in s["seed_decided_by"]["crashed"]]), (2, ["cr2"]))
        self.assertEqual([(x["tag"], x["join"]["join_seed"]) for x in s["base"]["attempts"]], [("base", 2)])

    def test_each_rung_of_the_depth_ladder_is_its_own_build_and_starts_the_seed_way_with_the_full_pair(self):
        """the first rung's build takes the seed way (its front died in the cavity's mesher) and at seed 2 the sweep refuses
        its depth at cr2 (a failed leg: the build keeps no seed, the ladder moves as before); the next rung is its own
        build: its first way, its front and, on its front's crash, seed 2 again (the full pair; nothing of the first
        rung's seeds or crashes carried over): built at the second rung."""
        b, got, n = self.build_by_ways("joinwayrung")
        rung = ["base-first", "cr2-first", "cr2-first", "base-front", "cr2-front", "base-seed2"]
        self.assertEqual((sorted(got, key=lambda c: int(c.split("-")[1])), n),
                         (["call-%d-%s" % (i, c) for i, c in enumerate(rung + rung + ["cr2-seed2"])], 6))
        self.assertEqual((b["built"], b["depth"]["z_keep_R"], b["seed_decided_by"]["seed"],
                          [(c["tag"], c["join_way"]) for c in b["seed_decided_by"]["crashed"]]),
                         (True, recipe.DEPTH_LADDER_R[1], 2, [("cr2", "front")]))

    def test_a_crash_of_the_fronts_join_in_a_gate_retry_is_join_fault_and_never_a_seed(self):
        """the front build's base fails G4, its one retry's join dies in the cavity's mesher (the mark left): a gate of the
        build failed before the crash (a build is never given another seed after any check or gate of it has failed), so
        the crash ends as before: JOIN-FAULT, no seed child, no seed_decided_by (a model-wide seed would re-try the gate)."""
        def gate(d, tag, dev, R):
            if tag == "base" and open(os.path.join(d, "thick-base.msh2")).read() == "front":
                g = {"id": "w", "tag": tag, "pass": False, "failed": ["G4"], "G8": {"thick_tets": 1}}
                se.dump(os.path.join(d, "gates-%s.json" % tag), g)
                return g
            return passing_gates(d, tag, dev, R)
        b, got, n = self.build_by_ways("joinwayretry", gate)
        self.assertEqual((got, n, "seed_decided_by" in b),
                         (["call-0-base-first", "call-1-cr2-first", "call-2-cr2-first", "call-3-base-front",
                           "call-4-%s-front" % recipe.RETRY_TAG], 2, False))
        self.assertIn("JOIN-FAULT", str(b["cause"]))

    def test_a_front_decided_by_an_invalid_cavity_or_a_refused_recovery_never_takes_the_seed_way(self):
        """the first way's base makes a cavity mesh the join's checks refuse, or meets Delaunay's refusal of its boundary
        recovery: the front is decided by a failed check, not by two marked crashes; the front's cr2 then dies in the
        cavity's mesher (the mark left): JOIN-FAULT as before, no seed child, no seed_decided_by."""
        for mode in ("joinwayinvalid", "joinwayrefused"):
            with self.subTest(mode=mode):
                b, got, n = self.build_by_ways(mode)
                self.assertEqual((got, n, "seed_decided_by" in b),
                                 (["call-0-base-first", "call-1-base-front", "call-2-cr2-front"], 2, False))
                self.assertIn("JOIN-FAULT", str(b["cause"]))

    def test_a_front_decided_after_a_failed_attempt_of_the_first_pass_never_takes_the_seed_way(self):
        """the first way's base fails G4 and its one retry passes; cr2's first way dies in the cavity's mesher twice: the
        front decides the model and its record names the first pass's failure (first_pass_failed: base); the front's cr2
        dies there too (the mark left): a gate of the build failed before, so JOIN-FAULT as before, no seed child."""
        def gate(d, tag, dev, R):
            if tag == "base" and open(os.path.join(d, "thick-base.msh2")).read() == "first":
                g = {"id": "w", "tag": tag, "pass": False, "failed": ["G4"], "G8": {"thick_tets": 1}}
                se.dump(os.path.join(d, "gates-%s.json" % tag), g)
                return g
            return passing_gates(d, tag, dev, R)
        b, got, n = self.build_by_ways("joinwayseed2", gate)
        self.assertEqual((got, n, "seed_decided_by" in b, b["front_decided_by"]["first_pass_failed"]),
                         (["call-0-base-first", "call-1-%s-first" % recipe.RETRY_TAG, "call-2-cr2-first", "call-3-cr2-first",
                           "call-4-base-front", "call-5-cr2-front"], 2, False, "base"))
        self.assertIn("JOIN-FAULT", str(b["cause"]))

    def test_a_gate_or_a_join_check_failing_inside_the_seed_2_build_is_its_outcome_and_never_seed_3(self):
        """inside the build at seed 2: cr2's gate refuses its mesh (G4, no retry): NOT-BUILT by its word; cr2's join refuses
        by its own check: JOIN-FAULT; the base fails G4 and its one retry's join then dies in the cavity's mesher (the mark
        left): JOIN-FAULT. In none a seed-3 child (a build is never given another seed after any check or gate of it has
        failed)."""
        def gate(d, tag, dev, R):   # the seed-2 build's mesh refused: cr2 (joinwayseed2) or the base (joinwayseed2retry)
            bad = {"joinwayseed2": "cr2", "joinwayseed2retry": "base"}.get(os.environ["STANDIN_MODE"])
            if tag == bad and open(os.path.join(d, "thick-%s.msh2" % tag)).read() == "seed2":
                g = {"id": "w", "tag": tag, "pass": False, "failed": ["G4"], "G8": {"thick_tets": 1}}
                se.dump(os.path.join(d, "gates-%s.json" % tag), g)
                return g
            return passing_gates(d, tag, dev, R)
        for mode, word in (("joinwayseed2", "cr2:G4"), ("joinwayseed2check", "JOIN-FAULT"), ("joinwayseed2retry", "JOIN-FAULT")):
            with self.subTest(mode=mode):
                b, got, n = self.build_by_ways(mode, gate)
                self.assertEqual(([c for c in got if c.endswith("seed3")], n, b["built"], b["seed_decided_by"]["seed"]),
                                 ([], 3, False, 2))
                self.assertIn(word, str(b["cause"]))

    def test_a_marked_death_of_the_front_that_is_not_a_segmentation_fault_is_join_fault_and_never_a_seed(self):
        """the front's cr2 child dies by SIGABRT after it left the cavity's mark: only a SIGSEGV inside the cavity's mesher
        is the seed way's crash: JOIN-FAULT as before, no seed child, no seed_decided_by."""
        b, got, n = self.build_by_ways("joinwayabort")
        self.assertEqual((got, n, "seed_decided_by" in b), (["call-0-base-first", "call-1-cr2-first", "call-2-cr2-first",
                                                            "call-3-base-front", "call-4-cr2-front"], 2, False))
        self.assertIn("JOIN-FAULT", str(b["cause"]))

    def test_a_gate_failure_after_the_front_is_never_retried_with_another_seed(self):
        """the front build's cr2 joins and its gate refuses it (a gate with no retry): the model's
        word, NOT-BUILT; no seed way (no third build, no seed child, no seed_decided_by)."""
        def gate(d, tag, dev, R):
            if tag == "cr2" and open(os.path.join(d, "thick-cr2.msh2")).read() == "front":
                g = {"id": "w", "tag": tag, "pass": False, "failed": ["G2"], "G8": {"thick_tets": 1}}
                se.dump(os.path.join(d, "gates-%s.json" % tag), g)
                return g
            return passing_gates(d, tag, dev, R)
        b, got, n = self.build_by_ways("joinwaygate", gate)
        self.assertEqual((got, n, b["built"], b["number"]["cause_chain"], "seed_decided_by" in b),
                         (["call-0-base-first", "call-1-cr2-first", "call-2-cr2-first", "call-3-base-front", "call-4-cr2-front"],
                          2, False, "r:PASS -> cr2:G2", False))
        self.assertEqual([(s["tag"], s["join"]["join_way"], s["join"]["join_seed"]) for s in b["base"]["attempts"] + b["levels"]],
                         [("base", "front", None), ("cr2", "front", None)])

    def test_a_mesh_lost_after_the_meshers_ok_record_is_the_fault_mesh_lost_never_not_built(self):
        """P10BC-R169b: the stand-in's record says ok and it writes no mesh (the base attempt); the base passes and the
        thin mesh of the corner level is removed after the level's record: MESH-LOST (the gates never called on the
        missing mesh), exit 3; a NO-MESH the gates read without the mesher's failure record twice (a loss after the
        check) is a fault too."""
        for mode, lost, chain in (("lost", None, "r:MESH-LOST"), ("levellost", ["thin"], "r:PASS -> cr2:MESH-LOST"),
                                  ("lostrace", None, "r:NO-MESH")):
            with self.subTest(mode=mode):
                g = mock.Mock(side_effect=passing_gates)
                patches = [mock.patch.object(gates, "main", g), mock.patch.object(gates, "DeviceIndex", lambda p: {})] if (
                    mode == "levellost") else [mock.patch.object(mesh, "lost_legs", return_value=[])] if mode == "lostrace" else []
                rc, out, M, n = self.run_standin(mode, patches)
                self.assertEqual((rc, out[-1].split()[:4], n), (3, ["PREPARE", "FAULT", mode, "MESH-LOST"], 1), out[-3:])
                self.assertFalse(any("NOT-BUILT" in x for x in out))
                self.assertFalse(os.path.exists(os.path.join(M, "not-built.tsv")))
                b = entry_load(os.path.join(M, "build.json"))
                self.assertEqual(b["number"]["cause_chain"], chain)
                if mode == "lost":
                    self.assertEqual(b["base"]["attempts"][0]["gates"], {"pass": False, "failed": ["MESH-LOST"],
                                                                         "lost": ["thick", "thin"]})
                if mode == "levellost":
                    self.assertEqual((b["levels"][0]["gates"]["lost"], g.call_count), (lost, 1))   # the base's gates only

    def test_no_mesh_unproved_reads_every_mesh_of_the_record_and_wants_the_two_outcomes_equal(self):
        twice = {"first": {"thick": GEOMETRY}, "second": {"thick": GEOMETRY}}
        for rep, level, want in ((twice, False, False), (None, False, True), ({"first": {}, "second": {}}, False, True),
                                 (dict(twice, second={"thick": GEOMETRY + " "}), False, True), (twice, True, False),
                                 (None, True, True)):
            a = dict({"tag": "cr2", "gates": {"pass": False, "failed": ["NO-MESH"]}}, **({"mesh_repeat": rep} if rep else {}))
            b = {"base": {"attempts": [{"tag": "base", "gates": {"pass": True, "failed": []}}]}, "levels": [a]} if level else {
                "base": {"attempts": [dict(a, tag="base")]}}
            with self.subTest(rep=rep, level=level):
                self.assertEqual(prepare.no_mesh_unproved(b), want)

    def test_only_the_clips_own_refusal_is_clip_no_face_any_other_exception_a_fault(self):
        """the clip after a passing gate (mesh.attempt; build.level the same): ClipNoFace is the refusal CLIP-NO-FACE; any
        other exception of the clip (a ValueError of numpy or json among them) leaves the attempt: the build's fault."""
        for exc, want in ((clip.ClipNoFace("CLIP-NO-FACE: no exterior triangle"), ["CLIP-NO-FACE"]), (ValueError("x"), None)):
            with self.subTest(exc=type(exc).__name__), tempfile.TemporaryDirectory() as d, \
                    mock.patch.object(mesh.gates, "main", return_value={"pass": True, "failed": []}), \
                    mock.patch.object(mesh.clip, "apply", side_effect=exc):
                w = mock.Mock(region_size_max_um=None, wall_end_extent_um=None, far=None)

                def job(d_, tag, *a, **kw):   # the mesher's ok record and its two meshes (P10BC-R169b: else MESH-LOST)
                    se.dump(os.path.join(d_, "mesh-%s.json" % tag), {"thick": {"ok": True, "error": None},
                                                                   "thin": {"ok": True, "error": None}})
                    for side in ("thick", "thin"):
                        open(os.path.join(d_, "%s-%s.msh2" % (side, tag)), "w").close()
                    return "DONE"
                w.job.side_effect = job
                run = lambda: mesh.attempt(w, {"clip_json": "{}"}, d, "base", (0.01, 0.25, 0.25, 0.5), 1.9)  # noqa: E731
                if want is None:
                    self.assertRaises(ValueError, run)
                else:
                    self.assertEqual(run()["gates"]["failed"], want)


if __name__ == "__main__":
    unittest.main()
