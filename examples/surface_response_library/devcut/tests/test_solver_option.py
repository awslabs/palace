# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""P10BC-R145, R146 (4): THE 3D LEGS' SOLVER BY OPTION, A PROPERTY OF THE BUILD. configure --solver (default the recipe's,
MUMPS) writes every leg on it (STRUMPACK with its explicit ColumnOrdering PTScotch), the gap check's leg too; the plan step
reads it from the legs (node table, leg law) and writes it into the list's column 21; the plan's --solver is a check
(SOLVER); countsample --solver is recorded and configure refuses a sample made for another; the entry's recorded tools
name it. Synthetic folders only."""

import io
import json
import os
import tempfile
import unittest
from unittest import mock

from devcut import build_library as BLD
from devcut import buildlist, configure, entry, recipe
from devcut.tests.test_configure import DRIVE
from devcut.tests.test_solver_setting import N17, N34, configured

SMALL = {k: v // 10 for k, v in N17.items()}  # 1.7 M unknowns: a count check leg fits one node


def legs_on(m, solver, counts=N17, legs=(("thick-r", "base"),)):
    """configured()'s folder, its legs written by write_legs(solver=SOLVER): the option, the recipe untouched."""
    rec = configured(m, "MUMPS", counts)
    run = {"mesh": {"base": "/m/thick-base.msh2"}, "traces": "/t", "ownership": "/o.csv"}
    with mock.patch.object(configure, "present_attributes", return_value=set(range(3, 10))):
        return rec, configure.write_legs(m, DRIVE, list(legs), run, os.path.join(m, "lib"), 1.9, solver=solver)


class SolverOption(unittest.TestCase):
    def test_every_leg_follows_the_option_and_strumpack_names_ptscotch(self):
        self.assertEqual(recipe.LINEAR_SOLVER_3D, "MUMPS")  # the default stays
        for solver in recipe.LINEAR_SOLVERS_3D:
            with tempfile.TemporaryDirectory() as m:
                _, rec = legs_on(m, solver, legs=(("thick-r", "base"), (buildlist.GAP_CHECK_LEG, "base")))
                for leg in rec["legs"]:
                    with open(os.path.join(m, "lib", leg["name"], "config.json")) as f:
                        lin = json.load(f)["Solver"]["Linear"]
                    self.assertEqual((leg["solver"], lin["Type"], lin.get("ColumnOrdering")),
                                     (solver, solver, "PTScotch" if solver == "STRUMPACK" else None), leg["name"])
        p = BLD.parser()
        self.assertEqual([p.parse_args([s, "--model", "/m", "--problem", "/p"] + x).solver for s, x in
                          (("configure", []), ("configure", ["--solver", "STRUMPACK"]), ("plan", ["--prefix", "q"]))],
                         [None, "STRUMPACK", None])

    def test_the_plan_follows_the_legs_writes_column_21_and_its_option_is_a_check(self):
        got = {}
        for solver in recipe.LINEAR_SOLVERS_3D:
            for name, counts in (("17M", N17), ("34M", N34)):
                with tempfile.TemporaryDirectory() as m:
                    legs_on(m, solver, counts)
                    r = buildlist.model_rows(m, "p", "/p.json", "3d/k", solver=solver)[0]
                    other = "MUMPS" if solver == "STRUMPACK" else "STRUMPACK"
                    with self.assertRaises(ValueError) as c:
                        buildlist.model_rows(m, "p", "/p.json", "3d/k", solver=other)
                    self.assertTrue(str(c.exception).startswith("SOLVER: the plan asks %s" % other))
                    buildlist.write(os.path.join(m, "list.tsv"), [r])
                    with open(os.path.join(m, "list.tsv")) as f:
                        cols = f.read().rstrip("\n").split("\t")
                got[solver, name] = (r["layout"], cols[2], len(cols), cols[20])
        self.assertEqual(got, {("MUMPS", "17M"): ("r8g.48xlarge:2:192",) * 2 + (21, "MUMPS"),
                               ("MUMPS", "34M"): ("r8g.48xlarge:3:192",) * 2 + (21, "MUMPS"),
                               ("STRUMPACK", "17M"): ("r8g.48xlarge:1:192",) * 2 + (21, "STRUMPACK"),
                               ("STRUMPACK", "34M"): ("r8g.48xlarge:2:192",) * 2 + (21, "STRUMPACK")})

    def test_the_count_sample_names_its_solver_and_configure_refuses_another(self):
        with tempfile.TemporaryDirectory() as t:
            m = os.path.join(t, "m")
            os.makedirs(m)
            with open(os.path.join(m, "build.json"), "w") as f:
                json.dump({"built": True, "kind": "corner-single-vertex", "base": {"final_tag": "r"},
                           "sizes": [{"tag": "r", "thick_counts": SMALL}]}, f)
            for solver in (None, "STRUMPACK"):
                out = os.path.join(t, "s-%s.json" % solver)
                with mock.patch("sys.stdout", new_callable=io.StringIO) as said:
                    rc = BLD.main(["countsample", m, "--out", out] + (["--solver", solver] if solver else []))
                self.assertEqual(rc, 0, said.getvalue())
                self.assertEqual(entry.load(out)["solver"], solver or "MUMPS")
                for asked in recipe.LINEAR_SOLVERS_3D:
                    a = mock.Mock(count_sample=out)
                    if asked == (solver or "MUMPS"):
                        self.assertIsNotNone(BLD.count_check_planned(a, m, asked))  # sampled: the first model
                    else:
                        with self.assertRaises(BLD.StepRefused) as c:
                            BLD.count_check_planned(a, m, asked)
                        self.assertIn("SOLVER: the count sample ", str(c.exception))

    def test_the_entry_s_recorded_tools_name_the_legs_solver(self):
        build = {"stamps": {"code_version": "x"}}
        tools = [entry.recorded_of(build, [], {}, legs)["tools"] for legs in ([{"solver": "STRUMPACK"}], [{}], [])]
        self.assertEqual([t.get("linear_solver") for t in tools], ["STRUMPACK", "MUMPS", None])


if __name__ == "__main__":
    unittest.main()
