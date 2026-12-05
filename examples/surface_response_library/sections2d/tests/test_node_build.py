# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""B2, B7 (design sec-scale 3): the node command of one section on the planted Palace."""

import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

from sections2d import build as B
from sections2d import buildlist as BL
from sections2d import node_build as N
from sections2d import smp as S
from sections2d import stations as STN
from sections2d.tests.test_build import FAKE, LEVELS, chip
from sections2d.tests.test_mesh2d import needs_gmsh
from sections2d.tests.test_smp import as_raw

STATION = dict(source=STN.SCHEMA_P3B, substrate_side=-1, K=160, K_cause="UNDECIDED", K_grow=0.0)
STATION["metal_definition"] = "planted 1"
IMAGE = "pin-planted:" + "ab" * 32
HERE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# THE SUBPROCESS FORM of the command at the tests' coarse levels (the levels of record mesh in minutes)
COARSE = "import sys; from sections2d import build as B; B.LEVELS_UM = %r; from sections2d import node_build as N; " \
         "sys.exit(N.main(sys.argv[1:]))" % (LEVELS,)


def write_row(d, rank, smp, station=STATION, **change):
    """ROW.json of one representative (buildlist.row_of), its SMP beside it; returns its path."""
    BL.write_smp(d, smp)
    row = dict(BL.row_of(rank, smp, station, BL.library()), **change)
    path = os.path.join(d, "row-%d.json" % rank)
    with open(path, "w") as f:
        json.dump(row, f)
    return path


def args(row, store, work, launcher=None, image=IMAGE):
    launcher = launcher or "%s -B %s" % (sys.executable, FAKE)
    return [row, "--store", store, "--work", work, "--launcher", launcher, "--palace", "planted",
            "--image", image, "--np", "1", "--timeout", "60"]


def node(argv, env=None):
    """(rc, the last line) of the command in this process at the tests' levels."""
    with mock.patch.object(B, "LEVELS_UM", LEVELS), mock.patch.dict(os.environ, env or {}), mock.patch(
        "sys.stdout", new_callable=io.StringIO
    ) as said:
        rc = N.main(argv)
        left = sorted(k for k in os.environ if k.startswith("PBS_"))
    return rc, said.getvalue().strip().split("\n")[-1], left


def entries(store):
    """The stored entries' names under store."""
    return sorted(os.path.relpath(d, store) for d, _, f in os.walk(store) if "entry.json" in f)


@needs_gmsh
class NodeBuildTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="sections2d-node-")
        self.store = os.path.join(self.tmp, "store")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_stored_work_removed_image_and_launch_form_recorded_pbs_unset(self):
        row, work = write_row(self.tmp, 3, chip()), os.path.join(self.tmp, "w")
        rc, line, left = node(args(row, self.store, work), {"PBS_JOBID": "1.pbs", "PBS_NODEFILE": "/x"})
        word, name, sha = line.split()[1:4]
        self.assertEqual((rc, word, left, os.path.exists(work)), (0, "STORED", [], False), line)
        self.assertEqual(entries(self.store), [name])
        with open(os.path.join(self.store, name, "entry.json")) as f:
            e = json.load(f)
        self.assertEqual((e["npz_sha256"], e["rank"], e["key"]), (sha, 3, S.sha(chip())))
        img = e["recorded"]["image"]
        self.assertEqual((img["image"], img["launcher"]), ({"name": "pin-planted", "sha256": "ab" * 32},
                                                           "%s -B %s" % (sys.executable, FAKE)))
        self.assertFalse(os.listdir(os.path.join(self.store, ".lock")))  # released
        rc, line, _ = node(args(row, self.store, os.path.join(self.tmp, "w2")))  # MINOR-3: the stored name
        self.assertEqual((rc, line), (2, "ENTRY REFUSED-EXISTS %s - (CLAIM: stored)" % name))

    def test_not_run_keeps_the_work_and_stores_nothing(self):
        row, work = write_row(self.tmp, 0, chip()), os.path.join(self.tmp, "w")
        rc, line, _ = node(args(row, self.store, work, launcher="/nonexistent/mpirun -n"))
        self.assertEqual(rc, 3)
        self.assertTrue(line.startswith("ENTRY NOT-RUN - - (LAUNCH: the launcher did not start"), line)
        self.assertTrue(os.path.isfile(os.path.join(work, "build-record.json")))
        self.assertFalse(os.path.exists(os.path.join(work, "build.npz")))
        self.assertEqual((entries(self.store), os.listdir(os.path.join(self.store, ".lock"))), ([], []))

    def test_a_launcher_killed_before_palace_or_ending_0_without_it_is_not_run_rc_3(self):  # X1, MINOR-6
        for k, (body, rc_said) in enumerate((("os.kill(os.getpid(), signal.SIGKILL)", -9), ("sys.exit(0)", 0))):
            with self.subTest(rc=rc_said):
                stand_in = os.path.join(self.tmp, "launch%d.py" % k)
                with open(stand_in, "w") as f:
                    f.write("import os, signal, sys\n%s\n" % body)
                row, work = write_row(self.tmp, k, chip()), os.path.join(self.tmp, "w%d" % k)
                rc, line, _ = node(args(row, self.store, work, launcher="%s -B %s" % (sys.executable, stand_in)))
                self.assertEqual((rc, line), (3, "ENTRY NOT-RUN - - (LAUNCH: rc %d with no Palace record)" % rc_said))
                self.assertTrue(os.path.isfile(os.path.join(work, "build-record.json")))
                self.assertEqual((entries(self.store), os.listdir(os.path.join(self.store, ".lock"))), ([], []))

    def test_an_unwritable_store_and_a_held_claim_are_named_lines_rc_2(self):  # MINOR-3
        row = write_row(self.tmp, 0, chip())
        os.makedirs(self.store)
        os.chmod(self.store, 0o555)
        try:
            rc, line, _ = node(args(row, self.store, os.path.join(self.tmp, "w0")))
        finally:
            os.chmod(self.store, 0o755)
        self.assertEqual(rc, 2)
        self.assertTrue(line.startswith("ENTRY REFUSED-INPUT - - (STORE: [Errno 13]"), line)
        lock = os.path.join(self.store, ".lock", S.sha(chip()))
        os.makedirs(lock)
        with open(os.path.join(lock, "owner.json"), "w") as f:
            json.dump({"host": "node-elsewhere", "pid": 4242, "start": 0.0}, f)
        rc, line, _ = node(args(row, self.store, os.path.join(self.tmp, "w1")))
        self.assertEqual((rc, line), (2, "ENTRY REFUSED-EXISTS - - (CLAIM: %s held by node-elsewhere:4242)" % S.sha(chip())))
        self.assertFalse(os.path.exists(os.path.join(self.tmp, "w1")))  # nothing built

    def test_not_built_is_stored_and_its_work_removed(self):
        row, work = write_row(self.tmp, 0, chip()), os.path.join(self.tmp, "w")
        rc, line, _ = node(args(row, self.store, work), {"FAKE_PALACE_END": "fail"})
        self.assertEqual((rc, line.split()[1], os.path.exists(work)), (1, "NOT-BUILT", False), line)
        self.assertEqual(len(entries(self.store)), 1)

    def test_refusals_by_name_rc_2(self):
        row = write_row(self.tmp, 0, chip())
        cases = [
            (write_row(self.tmp, 1, chip(), K="80"), "w1", IMAGE, "ENTRY REFUSED-INPUT - - (ROW: K '80', the builder"),
            (write_row(self.tmp, 2, chip(), sample="count"), "w2", IMAGE, "ENTRY REFUSED-INPUT - - (ROW: kind"),
            (write_row(self.tmp, 4, chip(), smp_sha256="0" * 64), "w4", IMAGE, "ENTRY REFUSED-INPUT - - (SMP: "),
            (row, "w5", "pin-planted", "ENTRY REFUSED-INPUT - - (IMAGE: 'pin-planted' is not NAME:SHA256"),
            (row, "full", IMAGE, "ENTRY REFUSED-INPUT - - (WORK: "),
            (write_row(self.tmp, 6, chip(), G="9"), "w6", IMAGE, "ENTRY REFUSED-INPUT - - (ROW: G '9', the builder"),
            (write_row(self.tmp, 7, chip(), curved="1"), "w7", IMAGE, "ENTRY REFUSED-INPUT - - (ROW: curved '1', the"),
            (write_row(self.tmp, 8, chip(), entry="sections/x"), "w8", IMAGE, "ENTRY REFUSED-INPUT - - (ROW: entry "),
        ]
        os.makedirs(os.path.join(self.tmp, "full", "old"))
        for path, work, image, want in cases:
            with self.subTest(want=want):
                rc, line, _ = node(args(path, self.store, os.path.join(self.tmp, work), image=image))
                self.assertEqual(rc, 2)
                self.assertTrue(line.startswith(want), line)
        self.assertEqual(entries(self.store), [])

    def test_a_writer_refusal_after_the_build_keeps_the_work_for_reading(self):
        # the batch's model 12220: BUILT, then refused by the writer's R9 (CHECK): its work is the evidence
        from sections2d import store as ST

        row, work = write_row(self.tmp, 0, chip()), os.path.join(self.tmp, "w")
        with mock.patch.object(ST, "check_arrays", return_value="CHECK"):
            rc, line, _ = node(args(row, self.store, work))
        self.assertEqual((rc, line.split()[1], line.split()[3], line[-7:]), (2, "REFUSED-INPUT", "-", "(CHECK)"), line)
        self.assertTrue(os.path.isfile(os.path.join(work, "build.npz")))
        self.assertEqual((entries(self.store), os.listdir(os.path.join(self.store, ".lock"))), ([], []))

    def test_concurrent_writers_on_one_store_one_build_a_sha_two_shas_never_meet(self):
        smps = [chip(), chip(own=[[0.0, 5.7, "sig"]]), S.canonical(dict(as_raw(chip()), kappa=0.05))]
        rows = [write_row(self.tmp, k, m) for k, m in enumerate(smps)] + [os.path.join(self.tmp, "row-0.json")]
        procs = [subprocess.Popen([sys.executable, "-B", "-c", COARSE] + args(r, self.store, os.path.join(self.tmp, "w%d" % k)),
                                  cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                 for k, r in enumerate(rows)]
        lines = [p.communicate(timeout=900)[0].strip().split("\n")[-1] for p in procs]
        words = sorted(line.split()[1] for line in lines)
        self.assertEqual(words, ["REFUSED-EXISTS", "STORED", "STORED", "STORED"], lines)
        got = sorted((line.split()[1], p.returncode) for line, p in zip(lines, procs))
        self.assertEqual(got, [("REFUSED-EXISTS", 2)] + [("STORED", 0)] * 3, lines)  # the codes as the design words them
        names = entries(self.store)
        self.assertEqual(sorted(n.split("/")[1] for n in names), sorted(S.sha(m) for m in smps))
        self.assertTrue(all(n.endswith("/b0001") for n in names))
        left = [f for d, ds, fs in os.walk(self.store) for f in ds + fs if f.endswith(".partial")]
        self.assertEqual((left, os.listdir(os.path.join(self.store, ".lock"))), ([], []))


if __name__ == "__main__":
    unittest.main()
