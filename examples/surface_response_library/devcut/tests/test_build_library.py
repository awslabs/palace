# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""devcut.build_library (THE COMMAND, design note P10b+c 9.3, 11): the problem read of both versions, the steps' one line and
their refusals, the steps traces / plan / entry on the synthetic solved model (tests/synth_entry.py), the device step's
save on the synthetic device (tests/synth_mesh.py) and THE NO-HAND TABLE on planted model directories."""
import contextlib
import io
import json
import os
import shutil
import tempfile
import unittest
from unittest import mock

import numpy as np

from devcut import build_library as bl, device, entry, entrycheck, localdev, traces
from devcut.tests import synth_entry as se, synth_mesh

PROFILE = [0.1, 0.05, 90.0, 0.0, 0.0]
NAMES = ("MetalThickness", "OveretchDepth", "SidewallAngle", "TopRoundingRadius", "BottomRoundingRadius")


def run(argv):
    """(exit code, the printed lines) of the command."""
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = bl.main(argv)
    return rc, out.getvalue().splitlines()


def twins(root):
    """one model problem written in version 1 (the lanes' file) and version 2 (the page's A), both with R the profile's literal
    (P10BC-R134: the version-1 file of base 12's round-off, 1.9000000000000001, was read as 1.9 by a snap that is gone)."""
    geo = {"O": [1.0, 2.0], "chord": [[1.0, 0.0], [0.0, 1.0]], "S": [[[0.0, 0.0], [5.0, 0.0]]], "z0": 0.0,
           "A": [[0.0, 0.0], [5.0, 0.0]], "B": [[5.0, 0.0], [5.0, 5.0]], "lab": [0, 2], "cond": [7, 0]}
    v1 = dict(geo, version=1, kind="compound", model_kind="compound", R=1.9, own=7, ground=[0], profile=PROFILE)
    v2 = dict(geo, problem_version=2, kind="corner-compound", key_digest="k" * 64, t_R=0.02, R=1.9, own=[7], ground=[0],
              zf=None, dz_R=None, profile=dict(zip(NAMES, PROFILE)), owned=[], members=[], substrate_side=-1, K=80,
              K_cause="NONE", K_grow=0.0, device={"mesh_sha256": "0" * 64, "config_sha256": "0" * 64})   # A of draft 7b
    paths = []
    for name, p in (("v1.json", v1), ("v2.json", v2)):
        paths.append(os.path.join(root, name))
        with open(paths[-1], "w") as f:
            json.dump(p, f)
    return paths


def planted(root, name, kind, built=True, final="base", number=None, drive_sub=None, config_sub=None, configured=False):
    """a model directory holding only the records the table reads (build.json, drive/refused.json, lib/legs.json)."""
    d = os.path.join(root, name)
    os.makedirs(os.path.join(d, "drive"))
    os.makedirs(os.path.join(d, "lib"))
    b = {"kind": kind, "built": built, "cause": None if built else number[2], "base": {"final_tag": final if built else None},
         "number": None if built else {"reason": number[0], "word": number[1], "cause": number[2]}}
    se.dump(os.path.join(d, "build.json"), b)
    if drive_sub:
        se.dump(os.path.join(d, "drive", "refused.json"), {"sub": drive_sub, "why": "planted"})
    if config_sub or configured:
        se.dump(os.path.join(d, "lib", "legs.json"), {"slots": [], "legs": [], **({"refused": {"sub": config_sub}} if config_sub else {})})
    return d


class BuildLibrary(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="p10b2-cmd-")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_both_problem_versions_read_as_the_same_cut_inputs(self):
        v1, v2 = twins(self.tmp)
        with self.assertRaises(entry.InputRefused):                 # P10BC-R53: version 1 only under the TEST option
            bl.read_problem(v1)
        p1, p2 = bl.read_problem(v1, test=True), bl.read_problem(v2)
        for k in ("O", "chord", "A", "B", "lab", "cond"):
            self.assertTrue(np.array_equal(p1[k], p2[k]) and p1[k].dtype == p2[k].dtype, k)
        self.assertTrue(all(np.array_equal(a, b) for a, b in zip(p1["S"], p2["S"])))
        self.assertEqual((p1["R"], p1["page_kind"], p1["profile_list"]), (1.9, "corner-compound", PROFILE))
        self.assertEqual((p2["R"], p2["page_kind"], p2["profile_list"]), (1.9, "corner-compound", PROFILE))
        self.assertEqual(sorted(np.atleast_1d(p1["own"]).tolist()), sorted(np.atleast_1d(p2["own"]).tolist()))

    def test_a_version_2_problem_lacking_a_page_field_or_off_the_page_is_refused_by_name(self):
        _, p2 = twins(self.tmp)
        P = entry.load(p2)
        for edit, word in ((lambda d: d.pop("cond"), "cond"), (lambda d: d.pop("own"), "own"),
                           (lambda d: d.update(kind="corner"), "kind"), (lambda d: d.update(problem_version=3), "version")):
            Q = json.loads(json.dumps(P))
            edit(Q)
            with open(p2, "w") as f:
                json.dump(Q, f)
            try:
                bl.read_problem(p2)
            except (bl.StepRefused, entry.InputRefused) as e:
                self.assertIn(word, str(e))
            except Exception as e:  # noqa: BLE001  (anything else is not a refusal by name)
                self.fail("%s: not refused by name: %r" % (word, e))
            else:
                self.fail("%s: read" % word)

    def test_traces_plan_and_entry_steps_on_a_solved_model(self):
        mdir, prob, _ = se.write_model(self.tmp, staged=False)
        rc, out = run(["traces", "--model", mdir])
        self.assertEqual((rc, out[-1].split()[:2]), (0, ["TRACES", "OK"]))
        ref = traces.make_traces(os.path.join(mdir, "drive", "basis.npz"), os.path.join(self.tmp, "ref-traces"))
        with open(os.path.join(mdir, "traces", "trace-manifest.tsv")) as f:
            self.assertEqual(dict(x.rstrip("\n").split("\t") for x in f), ref)
        self.assertEqual(run(["traces", "--model", mdir])[0], 2)                      # never overwritten
        for form in ("THEORY", "FAMILY-TAIL", "NO-SUCH-FORM"):      # one level is served as NONE
            self.assertEqual(run(["plan", "--model", mdir, "--problem", prob, "--prefix", "m", "--form", form])[0], 2)
        rc, out = run(["plan", "--model", mdir, "--problem", prob, "--prefix", "m"])
        self.assertEqual((rc, out[-1].split()[:3]), (0, ["PLAN", "OK", mdir]))
        with open(os.path.join(mdir, "build-list.tsv")) as f:
            rows = [r.rstrip("\n").split("\t") for r in f]
        parent, said = out[-1].split("entry=")[1].split(" EST-MIN ")
        self.assertEqual(said, "UPPER: the fill not asked (--fill)")                  # est_min: the upper minutes
        self.assertEqual((len(rows), rows[0][0], rows[0][15], rows[0][11]), (1, "m-thick-r", parent, "0"))
        self.assertEqual(run(["plan", "--model", mdir, "--problem", prob, "--prefix", "m"])[0], 2)
        plan, legs = os.path.join(self.tmp, "plan-row.json"), os.path.join(self.tmp, "legs.json")
        se.dump(plan, dict(se.PLAN, legs=[{"name": rows[0][0], "config": rows[0][1], "level": 0}], limit_form="NONE"))
        se.dump(legs, [{"leg": rows[0][0], "dir": os.path.join(self.tmp, "runs", "thick-r", "fetched"), "end_word": "DONE",
                        "node_h": 0.25}])
        target = os.path.join(self.tmp, "store", parent, "b0001")
        argv = ["entry", "--problem", prob, "--plan-row", plan, "--legs", legs, "--basis", rows[0][13], "--target", target]
        rc, out = run(argv)
        self.assertEqual((rc, out[-1].split()[:3]), (0, ["ENTRY", "STORED", parent + "/b0001"]))
        self.assertEqual(run(argv)[1][-1].split()[1], "REFUSED-EXISTS")

    def test_a_model_meshed_under_another_recipe_is_refused_at_plan_and_at_entry(self):   # P10BC-R109 (MINORS-OWED 68)
        mdir, prob, _ = se.write_model(self.tmp, staged=False)
        self.assertEqual(run(["traces", "--model", mdir])[0], 0)
        with open(os.path.join(mdir, "build.json")) as f:
            b = json.load(f)
        b["recipe"]["recipe_version"] = "p10b-recipe-6"            # meshed before the recipe moved
        se.dump(os.path.join(mdir, "build.json"), b)
        rc, out = run(["plan", "--model", mdir, "--problem", prob, "--prefix", "m"])
        self.assertEqual(rc, 2)
        self.assertIn("RECIPE: the model's meshes are p10b-recipe-6", " ".join(out))
        self.assertFalse(os.path.exists(os.path.join(mdir, "build-list.tsv")))
        with self.assertRaisesRegex(entry.InputRefused, "^RECIPE: the model's meshes are p10b-recipe-6, this builder names "):
            entry.write_entry(prob, dict(se.PLAN, legs=[], limit_form="NONE"), [], os.path.join(mdir, "drive", "basis.npz"),
                              os.path.join(self.tmp, "store", "3d", "x", "b0001"))
        self.assertFalse(os.path.exists(os.path.join(self.tmp, "store")))

    def test_a_model_without_its_recipe_record_is_refused_at_plan(self):   # P10BC-R117 MINOR-7
        mdir, prob, _ = se.write_model(self.tmp, staged=False)
        self.assertEqual(run(["traces", "--model", mdir])[0], 0)
        b = entry.load(os.path.join(mdir, "build.json"))
        for k, drop in enumerate((lambda r: r["recipe"].pop("recipe_version"), lambda r: r.pop("recipe"))):
            drop(b)
            se.dump(os.path.join(mdir, "build.json"), b)
            rc, out = run(["plan", "--model", mdir, "--problem", prob, "--prefix", "m%d" % k])
            self.assertEqual((rc, "RECIPE: the model's meshes are None" in " ".join(out)), (2, True))
        self.assertFalse(os.path.exists(os.path.join(mdir, "build-list.tsv")))

    def test_the_device_step_saves_what_the_cut_reads(self):
        mesh, cfg, out = (os.path.join(self.tmp, n) for n in ("device.msh", "config.json", "dev.npz"))
        se.dump(cfg, synth_mesh.write(mesh))
        rc, lines = run(["device", "--mesh", mesh, "--config", cfg, "--out", out])
        self.assertEqual((rc, lines[-2].split()[:2]), (0, ["DEVICE", "OK"]))   # then the plan phase's END line
        self.assertRegex(lines[-1], r"^STEP device END rc=0 done=1 total=1 wall=\d+$")
        dev, back = device.read_device(mesh, entry.load(cfg)), localdev.Device(out)
        self.assertEqual(sorted(dev), sorted(k for k in back if k in dev))
        for k in dev:
            self.assertTrue(np.array_equal(np.asarray(dev[k]), np.asarray(back[k])), k)
        self.assertEqual(run(["device", "--mesh", mesh, "--config", cfg, "--out", out])[0], 2)
        self.assertEqual(run(["device", "--mesh", mesh, "--config", cfg, "--out", out[:-4]])[0], 2)

    def test_a_built_model_is_never_cut_again_and_a_number_is_not_configured(self):
        _, p2 = twins(self.tmp)
        mdir, _, _ = se.write_model(self.tmp, built=False)
        rc, out = run(["mesh", "--device", "-", "--problem", p2, "--model", mdir])
        self.assertEqual((rc, out[-1].split()[:2]), (2, ["MESH", "REFUSED"]))
        rc, out = run(["configure", "--model", mdir, "--problem", p2])
        self.assertEqual((rc, out[-1].split()[:2]), (0, ["CONFIGURE", "NUMBER"]))
        self.assertIn("r:G7", out[-1])

    def test_the_mesh_step_records_the_problem_file_the_folder_is_meshed_from(self):
        """P10BC-R58: build.json's problem_file = the problem file's sha256 and key digest (the cut and the build stubbed:
        the record is the mesh step's, whatever the build ended in)."""
        _, p2 = twins(self.tmp)
        mdir = os.path.join(self.tmp, "m")

        def build_model(m, *a, **kw):
            rec = {"built": False, "cause": "PROFILE", "number": {"word": "PROFILE"}}
            se.dump(os.path.join(m, "build.json"), rec)
            return rec
        with mock.patch.object(bl.cut, "cut_problem", lambda *a: os.makedirs(mdir)), \
                mock.patch.object(bl.localdev, "Device", lambda p: None), mock.patch.object(bl.build, "build_model", build_model):
            rc, out = run(["mesh", "--device", os.path.join(self.tmp, "d.npz"), "--problem", p2, "--model", mdir])
        self.assertEqual((rc, out[-1].split()[:2]), (0, ["MESH", "NUMBER"]))
        self.assertEqual(entry.load(os.path.join(mdir, "build.json")).get("problem_file"),
                         {"sha256": entrycheck.sha256(p2), "key_digest": "k" * 64})

    def test_every_path_is_made_absolute_before_a_step_runs(self):
        """devcut.mesh.join runs in the package's directory: a relative --model failed the join (P10b-2's JGAP13)."""
        cwd = os.getcwd()
        os.chdir(self.tmp)
        try:
            here = os.getcwd()
            a = bl.parser().parse_args(["mesh", "--device", "d.npz", "--problem", "p.json", "--model", "m"])
            p = bl.parser().parse_args(["plan", "--model", "m", "--problem", "p.json", "--prefix", "x-"])
        finally:
            os.chdir(cwd)
        self.assertEqual([a.device, a.problem, a.model], [os.path.join(here, f) for f in ("d.npz", "p.json", "m")])
        self.assertEqual((p.model, p.prefix), (os.path.join(here, "m"), "x-"))

    def test_the_no_hand_table_counts_each_model_once_by_the_step_that_ended_it(self):
        t = self.tmp
        ms = [planted(t, "a", "compound", configured=True), planted(t, "b", "corner-compound"),
              planted(t, "c", "compound", built=False, number=("NOT-BUILT", "CONDUCTORS", "CONDUCTORS")),
              planted(t, "d", "PORT", final="gapgrade", configured=True),
              planted(t, "e", "window-port", built=False, number=("MESH-GATE", "G4+G7", "half:G4+G7")),
              planted(t, "f", "single vertex", drive_sub="NO-SHEET-CONTACT"), planted(t, "g", "PLAIN", config_sub="NO-SA")]
        rc, out = run(["table"] + ms + ["--out", os.path.join(t, "models.tsv")])
        self.assertEqual(rc, 0)
        rows = {line.split()[0]: line for line in out[1:-1]}
        self.assertEqual(sorted(rows), ["all", "corner-compound", "corner-single-vertex", "depth", "seed", "window-plain",
                                        "window-port"])
        self.assertEqual(rows["depth"].split()[1:4], ["0", "of", "7"])   # P10BC-R85 (1): no planted model left the first rung
        self.assertEqual(rows["seed"].split()[1:4], ["0", "of", "7"])   # no planted model was built by the seed way
        self.assertEqual(rows["corner-compound"].split()[1:4], ["3", "2", "0"])
        self.assertIn("CUT NOT-BUILT CONDUCTORS: 1", rows["corner-compound"])
        self.assertEqual(rows["window-port"].split()[1:4], ["2", "1", "1"])
        self.assertIn("MESH MESH-GATE G4+G7: 1", rows["window-port"])
        self.assertIn("DRIVE NOT-BUILT CONDUCTORS:NO-SHEET-CONTACT: 1", rows["corner-single-vertex"])
        self.assertIn("CONFIGURE NOT-BUILT MESH-GATE:configure:NO-SA: 1", rows["window-plain"])
        self.assertEqual(rows["all"].split()[1:4], ["7", "3", "1"])
        with open(os.path.join(t, "models.tsv")) as f:
            self.assertEqual(len(f.read().splitlines()), 8)

    def test_an_ownership_refusal_is_tabled_not_built_by_name(self):
        """P10BC-R57: slots that do not partition the edges: the model NOT-BUILT OWNERSHIP, never a stored entry."""
        m = planted(self.tmp, "h", "PLAIN", config_sub="OWNERSHIP")
        self.assertEqual(bl.model_state(m), ("window-plain", "CONFIGURE", "NOT-BUILT OWNERSHIP", "-"))

    def test_an_ownership_refusal_ends_the_configure_step_by_name_and_its_record_is_stored_0_0(self):  # P10BC-R67, SCH-R46
        mdir, prob, _ = se.write_model(self.tmp)
        b = entry.load(os.path.join(mdir, "build.json"))
        se.dump(os.path.join(mdir, "build.json"), dict(b, base=dict(b["base"], final_tag="base")))
        dr, kept = entry.load(os.path.join(mdir, "drive", "drive.json")), os.path.join(self.tmp, "drive-kept")
        shutil.move(os.path.join(mdir, "drive"), kept)
        with mock.patch.object(bl, "read_problem", lambda p, test=False: {"R": se.R}), \
                mock.patch.object(bl.drive, "make", return_value=dr), mock.patch.object(
                    bl.configure, "write_legs", side_effect=bl.configure.ConfigRefused("OWNERSHIP", "planted")):
            rc, out = run(["configure", "--model", mdir, "--problem", prob])
        self.assertEqual((rc, out[-1].split()[1], out[-1].split()[-2:]), (0, "NUMBER", ["OWNERSHIP:", "planted"]))
        shutil.rmtree(os.path.join(mdir, "drive"), ignore_errors=True)
        shutil.move(kept, os.path.join(mdir, "drive"))
        se.dump(os.path.join(mdir, "lib", "legs.json"), {"slots": [], "owned_slots": 1, "legs": [],   # as write_legs records it
                                                          "refused": {"sub": "OWNERSHIP", "why": "planted"}})
        P = entry.read_problem(prob)
        target = os.path.join(self.tmp, "store", "3d", P["key"], entry.RECIPE_VERSION, entry.profile_stamp(P["profile"]),
                              "NONE", "b0001")
        try:
            word, name, sha = entry.write_entry(prob, dict(se.PLAN, legs=[], limit_form="NONE"), [],
                                                os.path.join(mdir, "drive", "basis.npz"), target)
        except entry.InputRefused as x:      # the writer's own check refusing its own record: a failure, not an error
            self.fail("the OWNERSHIP record refused by the writer's own check: %s" % x)
        e = entry.load(os.path.join(target, "entry.json"))
        self.assertEqual((word, sha, e["state"], e["not_built"]["cause"], e["not_built"]["chain"], e["slots"], e["owned_slots"],
                          e["npz_sha256"]), ("NOT-BUILT", "-", "NOT-BUILT", "OWNERSHIP", ["configure:OWNERSHIP"], 0, 0, None))
        self.assertFalse(os.path.exists(os.path.join(target, "entry.npz")))     # no response, no basis
        self.assertFalse(any("ownership" in n for n in entry.read_records(os.path.join(target, "records"))))  # nor its file
        entrycheck.check(target)

    def test_a_drive_set_refusal_is_recorded_tabled_and_stored_not_built(self):
        mdir, prob, _ = se.write_model(self.tmp)
        b = entry.load(os.path.join(mdir, "build.json"))
        b["base"].update(final_tag="base")
        se.dump(os.path.join(mdir, "build.json"), dict(b, kind="compound"))
        shutil.rmtree(os.path.join(mdir, "drive"))
        r = bl.drive.Refused("NO-SHEET-CONTACT", "planted")
        box = {"lo": [0.0, 0.0, -1.0], "hi": [10.0, 10.0, 1.0]}       # P10BC-R54: what the drive set computed is kept
        r.computed = {"K": se.K, "K_cause": se.KC, "k_inputs": se.K_INPUTS, "box": box}   # the one count (P10BC-R85 (3))
        with mock.patch.object(bl, "read_problem", lambda p, test=False: {"R": se.R}), \
                mock.patch.object(bl.drive, "make", side_effect=r):
            rc, out = run(["configure", "--model", mdir, "--problem", prob])
        self.assertEqual((rc, out[-1].split()[1], out[-1].split()[-1]), (0, "NUMBER", "CONDUCTORS:NO-SHEET-CONTACT"))
        self.assertIn("DRIVE NOT-BUILT CONDUCTORS:NO-SHEET-CONTACT: 1", run(["table", mdir])[1][1])
        P = entry.read_problem(prob)
        target = os.path.join(self.tmp, "store", "3d", P["key"], entry.RECIPE_VERSION, entry.profile_stamp(P["profile"]),
                              "NONE", "b0001")
        word, _, sha = entry.write_entry(prob, dict(se.PLAN, legs=[], limit_form="NONE"), [], os.path.join(mdir, "drive", "basis.npz"),
                                         target)
        e = entry.load(os.path.join(target, "entry.json"))
        nb = e["not_built"]
        self.assertEqual((word, sha, nb["cause"], nb["chain"]), ("NOT-BUILT", "-", "CONDUCTORS", ["drive:NO-SHEET-CONTACT"]))
        self.assertEqual((e["K"], e["K_cause"], e["box"]), (160, "UNDECIDED", box))

    def test_more_than_256_rows_end_the_configure_step_and_are_stored_not_built_check_rows(self):  # SCH-R47, X2
        mdir, prob, _ = se.write_model(self.tmp)
        b = entry.load(os.path.join(mdir, "build.json"))
        se.dump(os.path.join(mdir, "build.json"), dict(b, base=dict(b["base"], final_tag="base")))
        shutil.rmtree(os.path.join(mdir, "drive"))
        r = bl.drive.Refused("CHECK-ROWS", "257 basis rows (G 98 - 1 + K 160) above F4's 256")
        box = {"lo": [0.0, 0.0, -1.0], "hi": [10.0, 10.0, 1.0]}
        r.computed = {"K": se.K, "K_cause": se.KC, "k_inputs": se.K_INPUTS, "box": box}
        with mock.patch.object(bl, "read_problem", lambda p, test=False: {"R": se.R}), \
                mock.patch.object(bl.drive, "make", side_effect=r):
            rc, out = run(["configure", "--model", mdir, "--problem", prob])
        self.assertEqual((rc, out[-1].split()[1], out[-1].split()[-1]), (0, "NUMBER", "CONDUCTORS:CHECK-ROWS"))
        P = entry.read_problem(prob)
        target = os.path.join(self.tmp, "store", "3d", P["key"], entry.RECIPE_VERSION, entry.profile_stamp(P["profile"]),
                              "NONE", "b0001")
        word, _, sha = entry.write_entry(prob, dict(se.PLAN, legs=[], limit_form="NONE"), [], os.path.join(mdir, "drive", "basis.npz"),
                                         target)
        e = entry.load(os.path.join(target, "entry.json"))
        self.assertEqual((word, sha, e["not_built"]["cause"], e["not_built"]["chain"], e["slots"], e["owned_slots"]),
                         ("NOT-BUILT", "-", "CONDUCTORS", ["drive:CHECK-ROWS"], 0, 0))
        entrycheck.check(target)


if __name__ == "__main__":
    unittest.main()
