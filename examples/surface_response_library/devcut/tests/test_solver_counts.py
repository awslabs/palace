# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE FGMRES CHECK'S MINOR-3 (lanes/build-speed2/fgmres-review.md; P10BC-R183 (3)): the builders' leg reading records each
solved leg's linear-solver iterations and solves from the leg's own output (postpro/palace.json LinearSolver TotalIts,
TotalSolves) and a flag where the iterations exceed the solves: information, never a refusal (devcut.legread.solver_counts;
the entry keeps them in records/build.json linear_solver; its test: tests/test_entry.py
test_the_entry_records_each_legs_iterations_and_solves_and_flags_more_iterations)."""
import json
import os
import tempfile
import unittest

from devcut import legread


def stand_in(root, doc):
    """a leg's fetched folder whose postpro/palace.json is DOC (None: no palace.json)."""
    os.makedirs(os.path.join(root, "postpro"), exist_ok=True)
    if doc is not None:
        with open(os.path.join(root, legread.PALACE_JSON), "w") as f:
            json.dump(doc, f)
    return root


class SolverCounts(unittest.TestCase):
    def test_one_iteration_a_solve_is_no_flag_more_is_the_flag(self):
        with tempfile.TemporaryDirectory() as t:
            one = stand_in(os.path.join(t, "a"), {"GitTag": "x", "LinearSolver": {"TotalIts": 162, "TotalSolves": 162}})
            more = stand_in(os.path.join(t, "b"), {"LinearSolver": {"TotalIts": 163, "TotalSolves": 162}})
            self.assertEqual(legread.solver_counts(one), {"total_its": 162, "total_solves": 162, "its_above_solves": False})
            self.assertEqual(legread.solver_counts(more), {"total_its": 163, "total_solves": 162, "its_above_solves": True})

    def test_an_output_without_the_numbers_records_nulls_and_refuses_nothing(self):
        nulls = {"total_its": None, "total_solves": None, "its_above_solves": None}
        with tempfile.TemporaryDirectory() as t:
            for k, doc in enumerate((None, {"GitTag": "x"}, {"LinearSolver": {"TotalIts": 5}},
                                     {"LinearSolver": {"TotalIts": 5.0, "TotalSolves": 4}})):
                self.assertEqual(legread.solver_counts(stand_in(os.path.join(t, str(k)), doc)), nulls)


if __name__ == "__main__":
    unittest.main()
