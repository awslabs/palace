# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE SAMPLES OF A PLAN DIRECTORY (devcut.samples; rulings P10BC-R153 (5), R155 (2), R157 A and F): drawn from the plan
alone (a synthetic plan directory; the cut of each model stubbed with its class and gap): the count sample by (kind, class)
with every 64th WITHIN the stratum, the gap sample per set, the check sample of 32 by rank; the file written once; its
reader refuses another plan or solver; each model's device by its set (one set: the problems' digest; pooled: POOL.json)."""
import json
import os
import tempfile
import unittest
from unittest import mock

import numpy as np

from devcut import buildlist, samples

COLUMNS = ("name", "kind", "K", "K_cause", "rank", "key", "members", "weight", "problem", "plan_row", "entry", "supersedes",
           "edge_length_R", "box_x_um", "box_y_um")


def plan_dir(root, kinds, digests=None, owners=None):
    """a plan directory of len(KINDS) models (rank k = the k-th kind), each problem naming its device by DIGESTS[k]."""
    for d in ("problems", "rows"):
        os.makedirs(os.path.join(root, d), exist_ok=True)
    lines = ["\t".join(COLUMNS)]
    for k, kind in enumerate(kinds):
        key = "%064x" % (k + 1)
        with open(os.path.join(root, "problems", key + ".problem.json"), "w") as f:
            json.dump({"kind": kind, "device": {"mesh_sha256": (digests or ["a" * 64] * len(kinds))[k]}}, f)
        with open(os.path.join(root, "rows", key + ".plan-row.json"), "w") as f:
            json.dump(dict({"key": key, "rank": k}, **({"owner": owners[k]} if owners else {})), f)
        lines.append("\t".join(str(v) for v in ("r%05d" % k, kind, 160, "UNDECIDED", k, key, 1, 1, "problems/%s.problem.json"
                                                 % key, "rows/%s.plan-row.json" % key, "", "", 1.0, 1.0, 1.0)))
    with open(os.path.join(root, "build-list.tsv"), "w") as f:
        f.write("\n".join(lines) + "\n")
    return root


def device(path, digest):
    np.savez(path, spec_json=np.array(json.dumps({"mesh_sha256": digest})))
    return path


def plan_samples(path, solver="MUMPS"):
    """a plan's samples as their per-model extracts name them (devcut.samples.load's dict without its models): the readers'
    tests write a model's extract from it (the drawing steps of before are gone: P10BC-R155 (2))."""
    return {"path": path, "sha256": "0" * 64, "solver": solver, "rule": {
        "count": samples.COUNT_RULE, "count_every": buildlist.COUNT_SAMPLE_EVERY, "count_row": buildlist.COUNT_CHECK_ROW,
        "gap": samples.GAP_RULE, "gap_every": buildlist.GAP_SAMPLE_EVERY, "check": samples.CHECK_RULE,
        "check_size": buildlist.CHECK_SAMPLE_SIZE, "check_seed": buildlist.CHECK_SAMPLE_SEED}}


def fits():
    """the forced samples' own builds (samples.check_fit) stood in: every extra leg fits (P10BC-R183 (3))."""
    return mock.patch.object(samples, "check_fit", lambda *a: ({}, None))


class Draw(unittest.TestCase):
    def models(self, n, kind_of, class_of=lambda k: False, label_of=lambda k: "chip1", gap_of=lambda k: 0.2):
        return [dict(rank=k, kind=kind_of(k), label=label_of(k), **{"class": class_of(k)}, gap_um=gap_of(k)) for k in range(n)]

    def test_the_count_stratum_is_kind_and_class_its_first_and_every_64th_within_it(self):
        ms = samples.draw(self.models(300, lambda k: "window-plain", class_of=lambda k: k % 3 == 1))
        plain, cls = ([m["rank"] for m in ms if m["count"] and m["class"] == c] for c in (False, True))
        self.assertEqual(plain, [0, 96, 192, 288])        # positions 0, 64, 128, 192 of the 200 plain windows
        self.assertEqual(cls, [1, 193])                    # the first class window (B3) and the 65th
        old = buildlist.count_check_sample(["window-plain"] * 300)   # main's: the first of each kind and every 64th overall
        self.assertNotIn(1, old)                           # the class window that main's rule left without a count check

    def test_the_gap_sample_is_each_sets_narrowest_and_every_eighth_class_model(self):
        ms = samples.draw(self.models(40, lambda k: "window-plain", class_of=lambda k: k % 2 == 0,
                                      label_of=lambda k: "chip1" if k < 20 else "chip2", gap_of=lambda k: 0.1 if k == 6 else 0.3))
        self.assertEqual([m["rank"] for m in ms if m["gap"]], [0, 6, 16, 20, 36])
        self.assertTrue(all(m["gap"] is None for m in ms if not m["class"]))

    def test_the_check_sample_is_32_of_the_plan_by_rank_with_the_first_of_each_kind_forced(self):
        ms = samples.draw(self.models(400, lambda k: ("corner-compound", "window-plain", "corner-fillet")[k % 3] if k > 2 else
                                      ("corner-compound", "window-plain", "corner-fillet")[k]))
        self.assertEqual((sum(m["check"] for m in ms), [m["rank"] for m in ms if m["check_forced"]]), (32, [0, 1, 2]))
        picked, _ = buildlist.check_sample([(m["label"], m["kind"]) for m in ms])
        self.assertEqual({m["rank"] for m in ms if m["check"]}, picked)   # the plan's rows by rank, as main's rule

    def test_a_model_its_cut_refuses_keeps_its_place_a_sampled_one_is_never_replaced(self):
        """R155 (2): every row of the plan is in the draw; one whose cut refuses (NOT-BUILT to come) keeps its words."""
        def drawn(refused):
            facts = {"r%05d" % k: ({"cut": "CONDUCTORS", "class": False, "gap_um": None} if k in refused else
                                   {"cut": "OK", "class": k % 5 == 0, "gap_um": 0.2}) for k in range(80)}
            with tempfile.TemporaryDirectory() as t, mock.patch.object(samples.localdev, "Device", lambda p: p), \
                    mock.patch("devcut.build_library.read_problem", lambda p: {"page_kind": "window-plain"}), \
                    mock.patch.object(samples, "cut_facts", lambda d, P, tmp, name: facts[name]), fits():
                D = plan_dir(os.path.join(t, "p"), ["window-plain"] * 80)
                return [(m["rank"], m["check"], m["count"]) for m in samples.make(D, [(None, device(
                    os.path.join(t, "d.npz"), "a" * 64))])["models"]]
        base = drawn(set())
        picked = [k for k, c, _ in base if c and k % 5]
        got = drawn(set(picked[:3]))
        self.assertEqual([(k, c) for k, c, _ in got], [(k, c) for k, c, _ in base])   # the check sample: the same models
        self.assertEqual(sum(c for _, c, _ in got), 32)


class File(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.D = plan_dir(os.path.join(self.tmp.name, "plan"), ["corner-compound", "window-plain", "window-plain"])
        self.dev = device(os.path.join(self.tmp.name, "dev.npz"), "a" * 64)

    def tearDown(self):
        self.tmp.cleanup()

    def make(self, solver=None):
        facts = {"r00000": (False, None), "r00001": (True, 0.12), "r00002": (False, 0.9)}
        with mock.patch.object(samples.localdev, "Device", lambda p: p), \
                mock.patch("devcut.build_library.read_problem", lambda p: {"page_kind": samples.entry.load(p)["kind"]}), \
                mock.patch.object(samples, "cut_facts", lambda dev, P, tmp, name: {"cut": "OK", "class": facts[name][0],
                                                                                   "gap_um": facts[name][1]}), fits():
            return samples.make(self.D, [(None, self.dev)], solver)

    def test_written_once_from_the_plan_and_read_back_for_its_plan_and_solver_only(self):
        s = self.make("STRUMPACK")
        self.assertEqual([(m["rank"], m["class"], m["count"], m["gap"], m["check"]) for m in s["models"]],
                         [(0, False, True, None, True), (1, True, True, True, True), (2, False, True, None, True)])
        self.assertEqual(samples.load(self.D, "STRUMPACK")["devices"][0]["mesh_sha256"], "a" * 64)
        with self.assertRaises(samples.Refused) as x:
            self.make("STRUMPACK")
        self.assertTrue(str(x.exception).startswith("SAMPLES-EXISTS"))
        with self.assertRaises(samples.Refused) as x:
            samples.load(self.D, "MUMPS")
        self.assertTrue(str(x.exception).startswith("SOLVER"))
        with open(os.path.join(self.D, "build-list.tsv"), "a") as f:
            f.write("\n")
        with self.assertRaises(samples.Refused) as x:
            samples.load(self.D, "STRUMPACK")
        self.assertTrue(str(x.exception).startswith("SAMPLES-PLAN"))

    def test_one_set_binds_the_device_its_problems_name(self):
        rows = samples.plan_rows(self.D)
        self.assertEqual(samples.bind_devices(self.D, rows, [(None, self.dev)])[1], [None, None, None])
        other = device(os.path.join(self.tmp.name, "other.npz"), "b" * 64)
        for given in ([(None, other)], [(None, self.dev), ("x", other)]):
            with self.assertRaises(samples.Refused):
                samples.bind_devices(self.D, rows, given)


class Pooled(unittest.TestCase):
    """P10BC-R157 A: a pooled plan's model is cut from the device of its representative's set (POOL.json's owners)."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        t = self.tmp.name
        self.D = plan_dir(os.path.join(t, "plan"), ["corner-compound"] * 3, ["a" * 64 + "b" * 64] * 3, owners=[0, 1, 3])
        with open(os.path.join(self.D, samples.POOL_FILE), "w") as f:
            json.dump({"sets": [{"label": "chip1", "mesh_sha256": "a" * 64}, {"label": "chip2", "mesh_sha256": "b" * 64}],
                       "owners": [["chip1", 0], ["chip1", 1], ["chip2", 0], ["chip2", 1]]}, f)
        self.a, self.b = (device(os.path.join(t, n + ".npz"), n * 64) for n in "ab")

    def tearDown(self):
        self.tmp.cleanup()

    def test_each_model_takes_its_representatives_set_and_every_device_is_bound_by_its_digest(self):
        rows = samples.plan_rows(self.D)
        devs, labels = samples.bind_devices(self.D, rows, [("chip2", self.b), ("chip1", self.a)])
        self.assertEqual(labels, ["chip1", "chip1", "chip2"])
        self.assertEqual({d["label"]: d["mesh_sha256"][0] for d in devs}, {"chip1": "a", "chip2": "b"})
        for given, word in (([("chip1", self.a), ("chip2", self.a)], "DEVICE-DIGEST"), ([("chip1", self.a)], "DEVICE"),
                            ([(None, self.a), ("chip2", self.b)], "DEVICE")):
            with self.assertRaises(samples.Refused) as x:
                samples.bind_devices(self.D, rows, given)
            self.assertEqual(str(x.exception).split(":")[0], word)
        rows[2]["row"].pop("owner")
        with self.assertRaises(samples.Refused) as x:
            samples.bind_devices(self.D, rows, [("chip1", self.a), ("chip2", self.b)])
        self.assertTrue(str(x.exception).startswith("OWNER"))

    def test_a_plan_read_on_another_host_finds_each_device_under_a_root_by_its_recorded_sha256(self):
        """a plan made on another host (prepare --device-root): the device of the recorded file name under the root, bound by the
        recorded sha256 alone (the recorded path is not read); another file of that name refused DEVICE-DIGEST; no root: the
        recorded path, as the samples step wrote it."""
        devs, _ = samples.bind_devices(self.D, samples.plan_rows(self.D), [("chip1", self.a), ("chip2", self.b)])
        s, m, root = {"devices": devs}, {"label": "chip2"}, os.path.join(self.tmp.name, "elsewhere")
        self.assertEqual(samples.device_of(s, m), self.b)
        os.makedirs(root)
        os.rename(self.b, os.path.join(root, "b.npz"))   # the recorded path gone, as on another host
        self.assertEqual(samples.device_of(s, m, root), os.path.join(root, "b.npz"))
        for r in (None, root):
            r is None or device(os.path.join(root, "b.npz"), "c" * 64)   # another file of the recorded name
            with self.assertRaises(samples.Refused) as x:
                samples.device_of(s, m, r)
            self.assertEqual(str(x.exception).split(":")[0], "DEVICE-DIGEST")

    def test_a_moved_pool_file_refuses_the_samples_by_samples_plan(self):
        """P10BC-R165 (3) m5 (the review's mutant R2): the samples of a pooled plan are bound to its POOL.json's sha256 too;
        a POOL.json changed or removed after the draw is another plan: SAMPLES-PLAN."""
        pool = os.path.join(self.D, samples.POOL_FILE)
        with mock.patch.object(samples.localdev, "Device", lambda p: p), \
                mock.patch("devcut.build_library.read_problem", lambda p: {"page_kind": "corner-compound"}), \
                mock.patch.object(samples, "cut_facts", lambda dev, P, tmp, name: {"cut": "OK", "class": False, "gap_um": None}), \
                fits():
            samples.make(self.D, [("chip1", self.a), ("chip2", self.b)], "MUMPS")
        self.assertEqual(samples.load(self.D, "MUMPS")["plan"]["pool_sha256"], samples.sha256(pool))
        with open(pool) as f:
            kept = f.read()
        for moved in (kept + " ", None):
            with self.subTest(removed=moved is None):
                if moved is None:
                    os.remove(pool)
                else:
                    with open(pool, "w") as f:
                        f.write(moved)
                with self.assertRaises(samples.Refused) as x:
                    samples.load(self.D, "MUMPS")
                self.assertTrue(str(x.exception).startswith("SAMPLES-PLAN"))


class Strata(unittest.TestCase):
    def test_the_check_sample_of_a_two_set_plan_is_drawn_by_set_and_kind(self):
        """P10BC-R165 (3) m5 (the review's mutant R6): THE RULED STRATA ARE (SET, KIND) (buildlist.check_sample; CONTRACT-B5 3
        (b), P10BC-R117): on a two-set plan where the two readings differ, the drawn sample is the (set, kind) one."""
        ms = samples.draw(Draw.models(self, 400, lambda k: ("window-plain", "corner-compound")[k % 5 == 0],
                                      label_of=lambda k: "chip1" if k % 4 else "chip2"))
        by_set, by_kind = (buildlist.check_sample([(f(m), m["kind"]) for m in ms])[0] for f in (lambda m: m["label"],
                                                                                                  lambda m: None))
        self.assertNotEqual(by_set, by_kind)              # a plan on which the strata matter
        self.assertEqual({m["rank"] for m in ms if m["check"]}, by_set)


class WindowStep(unittest.TestCase):
    def test_an_exception_of_the_window_step_is_nonzero_and_writes_no_file(self):
        """P10BC-R165 (3) m5 (the review's mutant R7): only the window builder's named refusals (UNION, DIE-*, CUT-GEOMETRY)
        are cut words; any other exception of the samples' window step ends the step nonzero with no samples file."""
        for exc, rc in ((RuntimeError("a fault of the window step"), None), (KeyError("Planes"), 2)):
            with self.subTest(exc=type(exc).__name__), tempfile.TemporaryDirectory() as t:
                D = plan_dir(os.path.join(t, "p"), ["window-plain"] * 3)
                dev = device(os.path.join(t, "d.npz"), "a" * 64)

                def cut_problem(dv, P, mdir, name):
                    os.makedirs(mdir)
                    for n in ("kinds.json", "frame.json"):
                        with open(os.path.join(mdir, n), "w") as f:
                            json.dump({"conductors": {}} if n == "kinds.json" else {}, f)

                def window_at(*a):
                    raise exc
                with mock.patch.object(samples.localdev, "Device", lambda p: p), \
                        mock.patch("devcut.build_library.read_problem", lambda p: {"page_kind": "window-plain", "R": 1.9,
                                                                                    "profile_list": []}), \
                        mock.patch.object(samples.recipe, "check_profile", lambda p: None), \
                        mock.patch.object(samples.cut, "cut_problem", cut_problem), \
                        mock.patch.object(samples.gates, "DeviceIndex", lambda p: None), \
                        mock.patch.object(samples.build, "window_at", window_at):
                    if rc is None:
                        with self.assertRaises(RuntimeError):
                            samples.main(["--plan-dir", D, "--device", dev])
                    else:
                        self.assertEqual(samples.main(["--plan-dir", D, "--device", dev]), rc)
                self.assertEqual([f for f in os.listdir(D) if f.startswith(samples.SAMPLES_FILE)], [])


if __name__ == "__main__":
    unittest.main()
