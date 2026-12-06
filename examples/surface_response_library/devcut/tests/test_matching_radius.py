# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE MATCHING RADIUS IS THE PROFILE'S LITERAL (rulings P6-R93, P10BC-R134; MINORS-OWED 130): one definition,
limit.profile.MATCHING_RADIUS_UM = 1.9, which the 2D builder's smp.R_UM names and the 3D builder reads; devcut.entry.read_problem
refuses by the word MATCHING-RADIUS a problem of either version whose R is not that double (type and bits): the plan, the
mesh and the entry steps all read through it, and nothing is snapped (the version-1 snap within 1e-12 is gone). The entry step
also refuses a store whose index (process-library.json) carries another MatchingRadius. The doubles: 1.9, its next above
1.9000000000000001 (the quotient 1.9e-6 / 1e-6 met in the field) and its next below 1.8999999999999997."""
import contextlib
import io
import json
import math
import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import build_library as bl  # noqa: E402
from devcut import entry  # noqa: E402
from devcut.tests.test_build_library import twins  # noqa: E402
from limit import profile  # noqa: E402
from sections2d import smp  # noqa: E402

ABOVE, BELOW = 1.9000000000000001, 1.8999999999999997


def with_R(path, R):
    with open(path) as f:
        P = json.load(f)
    P["R"] = R
    with open(path, "w") as f:
        json.dump(P, f)
    return path


class MatchingRadius(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.v1, self.v2 = twins(self.tmp)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_one_definition_and_the_doubles_beside_it(self):
        self.assertEqual(profile.MATCHING_RADIUS_UM.hex(), "0x1.e666666666666p+0")
        self.assertIs(smp.R_UM, profile.MATCHING_RADIUS_UM)
        self.assertFalse(hasattr(bl, "R_UM_OF_RECORD"))
        self.assertEqual((math.nextafter(1.9, 2.0), math.nextafter(1.9, 0.0)), (ABOVE, BELOW))
        self.assertEqual((1.9e-6 / 1e-6, 19 * 0.1), (ABOVE, ABOVE))   # the arithmetic forms met in the field

    def test_both_versions_read_the_literal_and_refuse_its_neighbours_by_name(self):
        for path, test in ((self.v2, False), (self.v1, True)):
            self.assertEqual(entry.read_problem(with_R(path, 1.9), test)["kind"], "corner-compound")
            self.assertEqual(bl.read_problem(path, test)["R"].hex(), profile.MATCHING_RADIUS_UM.hex())
            for R in (ABOVE, BELOW):
                with self.subTest(path=os.path.basename(path), R=R):
                    with self.assertRaisesRegex(entry.InputRefused, r"^MATCHING-RADIUS: problem .*: R %r is not the "
                                                "profile's literal 1.9" % R):
                        entry.read_problem(with_R(path, R), test)
        with self.assertRaisesRegex(entry.InputRefused, r"^MATCHING-RADIUS: .*R 2 is not"):   # an int: the type
            entry.read_problem(with_R(self.v1, 2), True)

    def test_the_plan_and_mesh_steps_refuse_by_the_word(self):
        with_R(self.v2, ABOVE)
        for argv in (["plan", "--model", self.tmp, "--problem", self.v2, "--prefix", "p"],
                     ["mesh", "--device", "/nonexistent.npz", "--problem", self.v2, "--model", os.path.join(self.tmp, "m")]):
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                rc = bl.main(argv)
            self.assertEqual(rc, 2)
            self.assertRegex(out.getvalue(), r"^%s REFUSED \S+ MATCHING-RADIUS: problem " % argv[0].upper())

    def test_the_entry_step_refuses_a_store_index_of_another_radius(self):
        store = os.path.join(self.tmp, "store")
        target = os.path.join(store, "3d", "k", "r", "p", "NONE", "b0001")
        os.makedirs(store)
        for R, refused in ((ABOVE, True), (BELOW, True), (None, True), (1.9, False)):
            with open(os.path.join(store, "process-library.json"), "w") as f:
                json.dump({} if R is None else {"MatchingRadius": R}, f)
            with self.subTest(R=R):
                try:
                    entry.write_entry(self.v2, {}, [], "/nonexistent/drive/basis.npz", target)
                    word = None
                except (entry.InputRefused, OSError, KeyError, ValueError) as x:   # later inputs absent: another refusal
                    word = str(x).split(":")[0]
                self.assertEqual(word == "MATCHING-RADIUS", refused)


if __name__ == "__main__":
    unittest.main()
