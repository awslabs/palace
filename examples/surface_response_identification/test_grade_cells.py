#!/usr/bin/env python3
# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Tests of grade_cells.py (the scorer of record, fix round R-7): the ported letter rules on fixtures, the fail-closed cell rule
over sources / frequencies (decisions 1210 / 1213), the Q1 static-limit C form, a synthetic ES window and a synthetic Maxwell
window graded end to end against a values reference, and -- when the records are present -- the REPRODUCTION of the 47 stage-E
cells of decision 1215 (bit-exact per cell and per source / frequency), the Q1 letters on the two ported Maxwell windows and the
995 Maxwell card's 7 re-scored windows (letters identical, |dx| < 1e-6 pt; the 4 carried pembed-form windows read from the card
JSON as CARRIED: supervisor decision 1233 (1)). The fixed-shell tail form (USER 1308 F-C5 (b); decisions 1310 / 1312 / 1314): the
FIXED_SHELL_TAILS table from its provenance constants, tail_of under both forms, the reference-rings rule (exit 3 / the information
override) and the reference-depth rule (converged / coarser / not recorded, decisions 1314 / 1318) on a synthetic window, and -- when the records are present -- W12's MA_sharp cell under the fixed-shell form against its r10 p4
reference (the depth label INFORMATION); the DEFAULT tail form = fixed-shell since the P4 re-freeze (decision 1360), the 422
records reproduced with an explicit --tail-form 422."""

import contextlib
import io
import json
import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # examples/: lane_names
import grade_cells as gc  # noqa: E402
import coverage_marks as cm  # noqa: E402
from lane_names import lane_name  # noqa: E402

# Decisions 1934 / 1942: a --band report is read ONLY with the provenance of the allowed writer (coverage_report.py beside this file).
CR_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "coverage_report.py")


def allowed_band_report(block_c, **extra):
    """A band report in the form coverage_report.write_report writes it: block_C + the writer's provenance object."""
    return dict({"block_C": block_c, cm.PROVENANCE_KEY: cm.provenance(CR_PATH)}, **extra)

RECORDS = "/Users/simlap/bedrock-tests/coupon-accuracy-assessment-20260913"
E = os.path.join(RECORDS, "readiness-20261029", "stageE")
V3H = os.path.join(RECORDS, "stage2-20261004", "v3h")
LIBRARY_E = os.path.join(E, "lib", "library", "s2-r1p9-v3-k-2d-E", "process-library.json")
SHELLS = os.path.join(E, "grade", "records", "configs")
ES_WINDOWS = ("W01p", "W03", "W05", "W06", "W10", "W11", "W12", "W13", "W31")
MX_REFERENCES = {"W06": {5.2: "W06-mx-r10-p4-a2", 5.7: "W06-mx-r10-p4-a2", 6.2: "W06-mx-r10-p4-a2"},
                 "W05": {5.2: "W05-mx-r10-p4-a3-f5p2", 5.7: "W05-mx-r10-p4-a3-f5p7", 6.2: "W05-mx-r10-p4-a3-f6p2"},
                 "FE6": {5.2: "FE6-mx-r10-p4-a2-f5p2", 5.7: "FE6-mx-r10-p4-a2-f5p7", 6.2: "FE6-mx-r10-p4-a2-f6p2"}}
# The 995 card: the 7 RE-SCORED windows (junction-driven followers; the E_cap renormalisation of the card tools) and the 4 CARRIED
# pembed-form windows (read from the card JSON, decision 1233 (1)); by the names the records keep (lane_names.py).
CARD_995 = os.path.join(V3H, "mx-stretchfix-rescore", "results", "scorecard-11windows-mx-v3j-stretchfix.json")
RESCORED_995 = tuple(map(lane_name, ("designb-S1", "designd-C1", "designd-C2", "designd-C2p", "designd-C3", "designb-S3p", "designb-S4")))
CARRIED_995 = tuple(map(lane_name, ("designd-C4", "designe-O2", "designb-S5", "designb-S6")))
LIBRARY_V3J = os.path.join(V3H, "boxgrow", "campaign", "records", "library", "s2-r1p9-v3-j", "process-library.json")
REFRESH = os.path.join(RECORDS, "stage2-20261004", "reference-refresh-17", "results", "refresh.json")
# Ruling 1948 / decision 1966 item (3): the stage-E --band reports RE-CREATED by the allowed writer (coverage_report of this branch, with its
# provenance) in a view of the record trees (DECLARATION-STAGEE-v1); the records themselves carry no provenance (StageEBandReportsRefused).
STAGE_E_RECREATED = os.path.join(RECORDS, "readiness-20261029", "stageF", "coverage-prevention", "L4", "policy-merge-1966", "stageE-recreated-v1")


def write_csv(path, header, rows):
    with open(path, "w") as handle:
        handle.write(",".join(header) + "\n")
        for r in rows:
            handle.write(",".join(str(v) for v in r) + "\n")


def synthetic_es_run(root, sources, p_ft, c_ft, c_off, e_elec=1.0e-12):
    """A one-cycle ES run: interfaces 1 / 2 / 3 (SA / MS / MA), one isolated-edge model carrying half of the MA energy."""
    post = os.path.join(root, "postpro")
    os.makedirs(post)
    with open(os.path.join(post, "config_resolved.json"), "w") as handle:
        json.dump({"Boundaries": {"Postprocessing": {"Dielectric": [{"Index": 1, "Type": "SA"}, {"Index": 2, "Type": "MS"}, {"Index": 3, "Type": "MA"}]}}}, handle)
    with open(os.path.join(post, "palace.json"), "w") as handle:
        json.dump({"SurfaceResponse": {"ModelCatalog": [{"Index": 0, "Name": "isolated-edge"}]}}, handle)
    hq = ["i", "E_elec raw (J)", "E_elec postprocessed fixed-trace (J)"]
    for k in (1, 2, 3):
        hq += [f"p_surf raw[{k}]", f"p_surf postprocessed fixed-trace[{k}]", f"E_surf raw[{k}] (J)", f"E_surf postprocessed fixed-trace[{k}] (J)"]
    rows = []
    for s in sources:
        r = [s, e_elec, e_elec]
        for k in (1, 2, 3):
            p = p_ft[s][k]
            r += [0.9 * p, p, 0.9 * p * e_elec, p * e_elec]
        rows.append(r)
    write_csv(os.path.join(post, "surface-Q-corrected.csv"), hq, rows)
    write_csv(os.path.join(post, "surface-Q-edge.csv"), ["i", "interface", "R (m)", "E_out (J)"],
              [[s, k, 1.9e-6, 0.0] for s in sources for k in (1, 2, 3)])
    hc = ["i"] + [f"C fixed-trace[i][{j}] (F)" for j in sources]
    # the off-diagonal entries equal the reference's (-0.1 x the reference diagonal c_off): the untargeted rows read 0
    write_csv(os.path.join(post, "terminal-C-corrected.csv"), hc, [[s] + [c_ft[s] if j == s else c_off[s] for j in sources] for s in sources])
    hr = ["i"] + [f"C[i][{j}] (F)" for j in sources]
    write_csv(os.path.join(post, "terminal-C.csv"), hr, [[s] + [0.95 * c_ft[s] if j == s else c_off[s] for j in sources] for s in sources])
    write_csv(os.path.join(post, "surface-response-model-energy.csv"),
              ["source", "evaluation", "model", "fabricated surface energy[1] (J)", "fabricated surface energy[2] (J)", "fabricated surface energy[3] (J)"],
              [[s, ev, 0, 0.0, 0.0, 0.5 * p_ft[s][3] * e_elec] for s in sources for ev in (0, 1)])
    return root


PARTIAL_SUFFIX = " partial (uncovered part raw)"  # kCoveragePartialColumnSuffix (surfaceresponsecoverage.hpp)


def mark_es_run(root, marked_sources, interfaces=None, explicit=True, token="nan", exposure=0.0123):
    """The MarkNotApplied form of a synthetic ES run (decisions 1829 / 1914; DESIGN-L4-v2 s2.3 E1 / E2): every corrected column of
    surface-Q-corrected.csv and terminal-C-corrected.csv gets an appended partial twin. A marked source's E_elec and its interfaces
    `interfaces` (None: every interface) print `token` (Palace: nan), their values moved to the twins (the twin is nan where
    unmarked); terminal-C-corrected entry (i, j) is marked iff source i or j is (E-1). `explicit` (the product since decision 1914)
    appends the exposure column and the explicit mark columns (`coverage mark E_elec`, `coverage mark[k]`, `coverage mark[i][j]`:
    1 where marked); False = the form of a policy binary before decision 1914 (twins only)."""
    post = os.path.join(root, "postpro")
    for name in ("surface-Q-corrected.csv", "terminal-C-corrected.csv"):
        path = os.path.join(post, name)
        with open(path) as handle:
            lines = [ln.rstrip("\n").split(",") for ln in handle]
        header, rows = lines[0], lines[1:]
        matrix = name.startswith("terminal")
        if matrix:
            index = {j: int(h.split("[i][")[1].split("]")[0]) for j, h in enumerate(header) if "fixed-trace[i][" in h}
            marks = [cm.MARK_MATRIX_ENTRY.format(c) for c in sorted(set(index.values()))] if explicit else []
        else:
            index = {j: (int(h.split("[")[1].split("]")[0]) if "[" in h else None) for j, h in enumerate(header)
                     if "postprocessed fixed-trace" in h}
            ks = sorted({k for k in index.values() if k is not None})
            marks = ([cm.EXPOSURE_HEADERS[1], cm.MARK_E_ELEC] + [cm.MARK_INTERFACE.format(k) for k in ks]) if explicit else []
        cols = sorted(index)
        out = [header + [header[j] + PARTIAL_SUFFIX for j in cols] + marks]
        for r in rows:
            src = int(float(r[0]))
            whole = src in marked_sources
            if matrix:
                cell_marked = {j: whole or index[j] in marked_sources for j in cols}
                flags = ["1" if (whole or c in marked_sources) else "0" for c in sorted(set(index.values()))]
            else:
                def iface_marked(k):
                    return whole and (interfaces is None or k in interfaces)
                cell_marked = {j: (whole if index[j] is None else iface_marked(index[j])) for j in cols}
                flags = [f"{exposure if whole else 0.0:+.12e}", "1" if whole else "0"] + ["1" if iface_marked(k) else "0" for k in ks]
            twins = [r[j] if cell_marked[j] else "nan" for j in cols]
            out.append([(token if cell_marked.get(j) else v) for j, v in enumerate(r)] + twins + (flags if explicit else []))
        with open(path, "w") as handle:
            handle.write("".join(",".join(r) + "\n" for r in out))
    return root


def es_values_reference(sources, p_ref, c_ref, ma_sharp_ref):
    return {"members": {str(s): {"SA_p": p_ref[s][1], "MS_p": p_ref[s][2], "MA_p": p_ref[s][3], "MA_sharp_p": ma_sharp_ref[s],
                                 "C_F": c_ref[s], "E_elec_J": 1.0e-12, "C_offdiag_F": {str(j): -0.1 * c_ref[s] for j in sources if j != s}}
                        for s in sources}}


class LetterRules(unittest.TestCase):
    def test_verdict(self):
        self.assertEqual(gc.verdict(4.9, 5.0), "PASS")
        self.assertEqual(gc.verdict(-5.1, 5.0), "FAIL")
        self.assertEqual(gc.verdict(1.0, 5.0, [-6.0, 2.0]), "INCONCLUSIVE (ft inside, bracket outside)")
        self.assertEqual(gc.verdict(1.0, 5.0, [-4.0, 2.0]), "PASS")
        # a non-finite x (a MarkNotApplied corrected cell prints nan; decision 1847 E-1) is NOT-APPLIED, never PASS (it was "n/a",
        # which the cell rule read as PASS)
        self.assertEqual(gc.verdict(float("nan"), 5.0), gc.NOT_APPLIED)
        self.assertEqual(gc.verdict(float("inf"), 5.0), gc.NOT_APPLIED)
        self.assertEqual(gc.verdict(float("nan"), 5.0, [-1.0, 1.0]), gc.NOT_APPLIED)

    def test_model_class_and_tails(self):
        self.assertEqual(gc.model_class("convex-corner-90deg"), "corner")
        self.assertEqual(gc.model_class("parallel-edge-cluster-95b13e7fdc7c-pieces3"), "stack (ParallelEdgeCluster)")
        self.assertEqual(gc.model_class("spatialedgecluster_edgecount-10_13c7cc02fd9b"), "spatial cluster 10-edge")
        self.assertEqual(gc.model_class("different-conductor-gap-3um"), "gap pair")
        # the 422 table of record, EXPLICIT (the default is fixed-shell since the P4 re-freeze, decision 1360)
        self.assertEqual(gc.tail_of("convex-corner-90deg", {}, "422")[0], gc.TAILS["corner"])
        self.assertEqual(gc.tail_of("isolated-edge", {}, "422")[0], gc.TAILS["isolated"])
        self.assertEqual(gc.tail_of("spatialedgecluster_edgecount-3_abc@1", {"spatialedgecluster_edgecount-3_abc": (0.02, 0.01, 0.03)})[0], (0.02, 0.01, 0.03))
        self.assertEqual(gc.tail_of("spatialedgecluster_edgecount-3_zzz", {})[0], gc.SPATIAL_DEFAULT_TAIL)

    def test_fixed_shell_tails_table(self):
        """FIXED_SHELL_TAILS = S* / raw(library rung) - 1 with the bar [S*_min / raw - 1 - step, S*_max / raw - 1 + step] (1312 / 1314)."""
        for cls in ("isolated", "corner"):
            s_mean, s_min, s_max = gc.FIXED_SHELL_S_STAR_J[cls]
            raw = gc.FIXED_SHELL_RAW_LIBRARY_RUNG_J[cls][1]
            t, lo, hi = gc.FIXED_SHELL_TAILS[cls]
            self.assertAlmostEqual(t, s_mean / raw - 1.0, places=12)
            self.assertAlmostEqual(lo, s_min / raw - 1.0 - gc.FIXED_SHELL_REFERENCE_STEP, places=12)
            self.assertAlmostEqual(hi, s_max / raw - 1.0 + gc.FIXED_SHELL_REFERENCE_STEP, places=12)
            self.assertTrue(lo < t < hi)
        self.assertAlmostEqual(gc.FIXED_SHELL_TAILS["isolated"][0], 0.0994, places=4)
        self.assertAlmostEqual(gc.FIXED_SHELL_TAILS["corner"][0], 0.1396, places=4)
        self.assertEqual(gc.FIXED_SHELL_TAILS["curved"], gc.FIXED_SHELL_TAILS["isolated"])
        self.assertEqual(gc.FIXED_SHELL_TAILS["strip"], gc.FIXED_SHELL_TAILS["isolated"])
        self.assertEqual(gc.FIXED_SHELL_RINGS_UM, (0.01, 0.03, 0.05))
        # the 422 table of record is untouched by the form
        self.assertEqual(gc.TAILS["isolated"], (0.0678, 0.0600, 0.0726))
        self.assertEqual(gc.TAILS["corner"], (0.1891, 0.1369, 0.1891))

    def test_tail_of_by_form(self):
        self.assertEqual(gc.tail_of("convex-corner-90deg", {}, "fixed-shell")[0], gc.FIXED_SHELL_TAILS["corner"])
        self.assertEqual(gc.tail_of("isolated-edge", {}, "fixed-shell")[0], gc.FIXED_SHELL_TAILS["isolated"])
        self.assertEqual(gc.tail_of("different-conductor-gap-3um", {}, "fixed-shell")[0], gc.FIXED_SHELL_TAILS["strip"])
        # the DEFAULT since the P4 re-freeze (decision 1360) = fixed-shell; 422 is explicit
        self.assertEqual(gc.DEFAULT_TAIL_FORM, "fixed-shell")
        self.assertEqual(gc.tail_of("convex-corner-90deg", {}, "fixed-shell"), gc.tail_of("convex-corner-90deg", {}))
        self.assertNotEqual(gc.tail_of("convex-corner-90deg", {}, "422"), gc.tail_of("convex-corner-90deg", {}))
        # the spatial clusters keep their library record under both forms (1314 Q2)
        sp = {"spatialedgecluster_edgecount-3_abc": (0.02, 0.01, 0.03)}
        self.assertEqual(gc.tail_of("spatialedgecluster_edgecount-3_abc@1", sp, "fixed-shell")[0], (0.02, 0.01, 0.03))
        sharp = gc.ma_sharp_convention_b(2.0, {0: 1.0}, {0: "isolated-edge"}, {}, "fixed-shell")
        self.assertAlmostEqual(sharp["device_sharp_E_J"], 1.0 + 1.0 + gc.FIXED_SHELL_TAILS["isolated"][0])
        self.assertEqual(sharp["tail_form"], "fixed-shell")

    def test_reference_rings_rule(self):
        self.assertTrue(gc.rings_of_record([0.01, 0.03, 0.05]))
        self.assertFalse(gc.rings_of_record([0.005, 0.015, 0.035, 0.05]))
        self.assertIsNone(gc.check_reference_rings([0.005, 0.015, 0.035, 0.05], "x", "422", False))
        self.assertIsNone(gc.check_reference_rings([0.01, 0.03, 0.05], "x", "fixed-shell", False))
        with self.assertRaises(gc.ReferenceRingsNotOfRecord):
            gc.check_reference_rings([0.005, 0.015, 0.035, 0.05], "x", "fixed-shell", False)
        self.assertEqual(gc.check_reference_rings([0.005, 0.015, 0.035, 0.05], "x", "fixed-shell", True), gc.INFORMATION_RINGS)

    def test_reference_depth_rule(self):
        """depth_information (decisions 1314 / 1318): converged at r5 p5 or finer; coarser -> INFORMATION_DEPTH; absent -> INFORMATION_DEPTH_UNRECORDED;
        never under 422, where reference_depth_information reads nothing."""
        self.assertIsNone(gc.depth_information({"r_um": 0.005, "order": 5}, "fixed-shell"))
        self.assertIsNone(gc.depth_information({"r_um": 0.0025, "order": 5}, "fixed-shell"))
        self.assertEqual(gc.depth_information({"r_um": 0.01, "order": 4}, "fixed-shell"), gc.INFORMATION_DEPTH)
        self.assertEqual(gc.depth_information({"r_um": 0.0025, "order": 3}, "fixed-shell"), gc.INFORMATION_DEPTH)
        self.assertEqual(gc.depth_information({"r_um": 0.005, "order": 4}, "fixed-shell"), gc.INFORMATION_DEPTH)
        self.assertEqual(gc.depth_information(None, "fixed-shell"), gc.INFORMATION_DEPTH_UNRECORDED)
        self.assertIsNone(gc.depth_information(None, "422"))
        self.assertIsNone(gc.depth_information({"r_um": 0.01, "order": 4}, "422"))
        self.assertEqual(gc.reference_depth_information({"RowHeightsUm": [0.01]}, os.path.join("/nonexistent", "run"), "422"), (None, None))

    def test_ma_sharp_convention_b(self):
        sharp = gc.ma_sharp_convention_b(2.0, {0: 1.0}, {0: "isolated-edge"}, {}, "422")
        self.assertAlmostEqual(sharp["device_sharp_E_J"], 1.0 + 1.0678)
        self.assertEqual(sharp["tail_form"], "422")
        default = gc.ma_sharp_convention_b(2.0, {0: 1.0}, {0: "isolated-edge"}, {})
        self.assertEqual(default["tail_form"], "fixed-shell")
        self.assertAlmostEqual(default["device_sharp_E_J"], 1.0 + 1.0 + gc.FIXED_SHELL_TAILS["isolated"][0])
        self.assertEqual(sharp["bracket_E_J"], [1.0 + 1.06, 1.0 + 1.0726])
        spatial = gc.ma_sharp_convention_b(2.0, {0: 1.0}, {0: "spatialedgecluster_edgecount-3_abc"}, {"spatialedgecluster_edgecount-3_abc": (0.03, 0.02, 0.04)}, "422")
        self.assertEqual(spatial["bracket_E_J"], [2.0, 1.0 + 1.06])  # the spatial bar [0, 2 x record]


class CellRules(unittest.TestCase):
    def grades(self, xs, letters):
        return {m: {"x_pct": {"SA": x}, "letters": {"SA": l}, "band": {"SA": {"in": x < 1.0}}} for m, (x, l) in zip(xs, zip(xs, letters))}

    def test_fail_closed_over_members(self):
        g = self.grades([0.5, -5.5, 2.0], ["PASS", "FAIL", "PASS"])
        cell = gc.aggregate_cell([0.5, -5.5, 2.0], g, "SA", "rule")
        self.assertEqual(cell["letter"], "FAIL")
        self.assertEqual(cell["x_pct"], -5.5)
        self.assertEqual(cell["x_range_pct"], [-5.5, 2.0])
        self.assertEqual((cell["n_pass"], cell["n_fail"], cell["n_members"]), (2, 1, 3))
        self.assertFalse(cell["in_band"])
        g = self.grades([0.5, 0.2], ["PASS", "INCONCLUSIVE (ft inside, bracket outside)"])
        self.assertTrue(gc.aggregate_cell([0.5, 0.2], g, "SA", "rule")["letter"].startswith("INCONCLUSIVE"))
        g = self.grades([0.5, 0.2], ["PASS", "PASS"])
        cell = gc.aggregate_cell([0.5, 0.2], g, "SA", "rule")
        self.assertEqual(cell["letter"], "PASS")
        self.assertTrue(cell["in_band"])

    def test_not_applied_members(self):
        """Decision 1847 E-1: a member whose x is not finite (a marked corrected cell) is NOT-APPLIED: the cell is FAIL if any member
        FAILs, else NOT-APPLIED (never PASS); the worst / range are over the finite members; no band reading."""
        nan = float("nan")
        g = {1: {"x_pct": {"SA": nan}, "letters": {"SA": gc.NOT_APPLIED}, "band": {"SA": {"in": None}}},
             2: {"x_pct": {"SA": nan}, "letters": {"SA": gc.NOT_APPLIED}, "band": {"SA": {"in": None}}}}
        cell = gc.aggregate_cell([1, 2], g, "SA", "rule")
        self.assertEqual(cell["letter"], gc.NOT_APPLIED)
        self.assertIsNone(cell["x_pct"])
        self.assertIsNone(cell["x_range_pct"])
        self.assertEqual((cell["n_not_applied"], cell["n_members"], cell["n_pass"]), (2, 2, 0))
        self.assertIsNone(cell["in_band"])
        # one PASS member beside a marked one: NOT-APPLIED, not PASS; the unmarked member's x is quoted under its own names only
        # (decision 1875: never as the Type's x_pct / worst_member / x_range_pct)
        g[1] = {"x_pct": {"SA": 0.5}, "letters": {"SA": "PASS"}, "band": {"SA": {"in": True}}}
        cell = gc.aggregate_cell([1, 2], g, "SA", "rule")
        self.assertEqual(cell["letter"], gc.NOT_APPLIED)
        self.assertEqual((cell["x_pct"], cell["worst_member"], cell["x_range_pct"]), (None, None, None))
        self.assertEqual((cell["unmarked_members_x_pct"], cell["unmarked_members_worst_member"], cell["unmarked_members_x_range_pct"],
                          cell["n_unmarked_members"]), (0.5, 1, [0.5, 0.5], 1))
        self.assertEqual(cell["not_applied_members"], ["2"])
        line = gc.summary_line("m", {"member_kind": "source", "members": [1, 2], "cells": {"SA": cell}})
        self.assertIn("SA NOT-APPLIED (1 of 2 members: a non-finite corrected value); 1 of 2 members only, the others NOT-APPLIED: "
                      "worst +0.500 % [+0.500, +0.500] (not the Type's value)", line)
        # one FAIL member beside a marked one: FAIL
        g[1] = {"x_pct": {"SA": -5.5}, "letters": {"SA": "FAIL"}, "band": {"SA": {"in": False}}}
        cell = gc.aggregate_cell([1, 2], g, "SA", "rule")
        self.assertEqual(cell["letter"], "FAIL")
        self.assertEqual(cell["x_pct"], -5.5)
        # a finite cell set carries no NOT-APPLIED key (a Warn tree's grade is unchanged)
        g[2] = {"x_pct": {"SA": 0.1}, "letters": {"SA": "PASS"}, "band": {"SA": {"in": True}}}
        self.assertNotIn("n_not_applied", gc.aggregate_cell([1, 2], g, "SA", "rule"))
        self.assertEqual(gc.band_check({"SA": nan}, {"SA": {"low_pt": -1.0, "high_pt": 1.0}})["SA"]["in"], None)

    def test_static_limit_fit(self):
        freqs = [5.2, 5.7, 6.2]
        c_s, a = 2.0e-13, 0.004
        fit = gc.static_limit_fit(freqs, [c_s * (1.0 + a * f * f) for f in freqs])
        self.assertAlmostEqual(fit["C_s"] / c_s, 1.0, places=12)
        self.assertAlmostEqual(fit["a_per_GHz2"], a, places=12)
        self.assertLess(fit["max_residual_pct"], 1e-9)
        with self.assertRaises(ValueError):
            gc.static_limit_fit([5.2], [1.0])


class SyntheticWindows(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def test_es_two_sources_fail_closed(self):
        sources = [1, 2]
        p_ref = {1: {1: 1.0e-4, 2: 2.0e-4, 3: 1.0e-5}, 2: {1: 1.0e-4, 2: 2.0e-4, 3: 1.0e-5}}
        # source 1 inside every bar; source 2's SA 6 % high -> the SA cell FAILS fail-closed, the others PASS
        p_ft = {1: {1: 1.01e-4, 2: 2.0e-4, 3: 1.0e-5}, 2: {1: 1.06e-4, 2: 2.0e-4, 3: 1.0e-5}}
        c_ref = {1: 1.0e-14, 2: 2.0e-14}
        c_ft = {1: 1.001e-14, 2: 2.004e-14}
        # the device MA_sharp (B) = (E_MA - F) + F (1 + 0.0678) with F = 0.5 E_MA -> p_MA (1 + 0.0339): the reference set so x = 0
        ma_sharp_ref = {s: p_ref[s][3] * (1.0 + 0.5 * 0.0678) for s in sources}
        run = synthetic_es_run(os.path.join(self.tmp, "run"), sources, p_ft, c_ft, {s: -0.1 * c_ref[s] for s in sources})
        values = os.path.join(self.tmp, "ref.json")
        with open(values, "w") as handle:
            json.dump(es_values_reference(sources, p_ref, c_ref, ma_sharp_ref), handle)
        out = os.path.join(self.tmp, "grade.json")
        rc = gc.main(["--form", "es", "--device", run, "--reference-values", values, "--out", out, "--label", "syn", "--tail-form", "422"])
        self.assertEqual(rc, 0)
        with open(out) as handle:
            g = json.load(handle)
        self.assertEqual(g["members"], [1, 2])
        self.assertEqual(g["cells"]["SA"]["letter"], "FAIL")
        self.assertEqual(g["cells"]["SA"]["worst_member"], 2)
        self.assertAlmostEqual(g["cells"]["SA"]["x_pct"], 6.0, places=9)
        self.assertEqual(g["cells"]["SA"]["letters_by_member"], {"1": "PASS", "2": "FAIL"})
        self.assertEqual(g["cells"]["MS"]["letter"], "PASS")
        self.assertEqual(g["cells"]["MA_sharp"]["letter"], "PASS")
        self.assertAlmostEqual(g["cells"]["MA_sharp"]["x_pct"], 0.0, places=9)
        self.assertEqual(g["cells"]["C"]["letter"], "PASS")
        self.assertAlmostEqual(g["cells"]["C"]["x_pct"], 0.2, places=9)
        # the off-diagonal C rows (910): identical on both sides -> 0 absolute deviation
        off = g["per_member"]["1"]["grade"]["C_offdiag"]
        self.assertEqual(list(off), ["2"])
        self.assertAlmostEqual(off["2"]["abs_over_Cii_pct"], 0.0)
        # a single source graded with --sources 1 -> the single-source rule
        rc = gc.main(["--form", "es", "--device", run, "--reference-values", values, "--out", out, "--sources", "1", "--tail-form", "422"])
        self.assertEqual(rc, 0)
        with open(out) as handle:
            g1 = json.load(handle)
        self.assertEqual(g1["cells"]["SA"]["rule"], "single source")
        self.assertEqual(g1["cells"]["SA"]["letter"], "PASS")

    def test_es_marked_window_not_applied(self):
        """Decision 1847 E-1: a MarkNotApplied tree (a marked source's corrected cells print nan, the value in the appended
        `... partial (uncovered part raw)` twin) grades NOT-APPLIED in every Type, never PASS; the twins are never graded; a FAIL
        source beside a marked one keeps the cell FAIL. On the same window without marks (the Warn form) every cell PASSES."""
        sources = [1, 2]
        p_ref = {s: {1: 1.0e-4, 2: 2.0e-4, 3: 1.0e-5} for s in sources}
        p_ft = {s: dict(p_ref[s]) for s in sources}
        c_ref = {1: 1.0e-14, 2: 2.0e-14}
        c_ft = dict(c_ref)
        ma_sharp_ref = {s: p_ref[s][3] * (1.0 + 0.5 * 0.0678) for s in sources}
        values = os.path.join(self.tmp, "ref.json")
        with open(values, "w") as handle:
            json.dump(es_values_reference(sources, p_ref, c_ref, ma_sharp_ref), handle)
        out = os.path.join(self.tmp, "grade.json")

        def grade(run):
            self.assertEqual(gc.main(["--form", "es", "--device", run, "--reference-values", values, "--out", out, "--tail-form", "422"]), 0)
            with open(out) as handle:
                return json.load(handle)

        warn = synthetic_es_run(os.path.join(self.tmp, "warn"), sources, p_ft, c_ft, {s: -0.1 * c_ref[s] for s in sources})
        g = grade(warn)
        for T in gc.TYPES:
            self.assertEqual(g["cells"][T]["letter"], "PASS")
            self.assertNotIn("n_not_applied", g["cells"][T])
        # every source marked: the product's MarkNotApplied form of the same window
        mark = synthetic_es_run(os.path.join(self.tmp, "mark"), sources, p_ft, c_ft, {s: -0.1 * c_ref[s] for s in sources})
        mark_es_run(mark, sources)
        g = grade(mark)
        for T in gc.TYPES:
            self.assertEqual(g["cells"][T]["letter"], gc.NOT_APPLIED, T)
            self.assertIsNone(g["cells"][T]["x_pct"])
            self.assertEqual(g["cells"][T]["n_not_applied"], 2)
            self.assertEqual(g["cells"][T]["n_pass"], 0)
        self.assertNotIn("PASS", gc.summary_line("m", g))
        self.assertIn("SA NOT-APPLIED (2 of 2 members", gc.summary_line("m", g))
        # the off-diagonal C rows (information) read the corrected column (nan), never its twin (the partial value)
        off = g["per_member"]["1"]["grade"]["C_offdiag"]["2"]
        self.assertNotEqual(off["dev_ft_F"], off["dev_ft_F"])
        self.assertEqual(gc.PARTIAL_COLUMN_SUFFIX, PARTIAL_SUFFIX)
        # source 1 FAILS SA (6 % high), source 2 marked: SA FAIL; MS / MA_sharp / C NOT-APPLIED (source 1 PASSES them)
        p_ft[1][1] = 1.06e-4
        mixed = synthetic_es_run(os.path.join(self.tmp, "mixed"), sources, p_ft, c_ft, {s: -0.1 * c_ref[s] for s in sources})
        mark_es_run(mixed, [2])
        g = grade(mixed)
        self.assertEqual(g["cells"]["SA"]["letter"], "FAIL")
        self.assertAlmostEqual(g["cells"]["SA"]["x_pct"], 6.0, places=9)
        self.assertEqual(g["cells"]["SA"]["not_applied_members"], ["2"])
        for T in ("MS", "MA_sharp", "C"):
            self.assertEqual(g["cells"][T]["letter"], gc.NOT_APPLIED, T)
            self.assertEqual(g["cells"][T]["letters_by_member"], {"1": "PASS", "2": gc.NOT_APPLIED})
            self.assertIsNone(g["cells"][T]["x_pct"], T)
            self.assertEqual(g["cells"][T]["n_unmarked_members"], 1, T)
        self.assertIn("(1 of 2 members NOT-APPLIED)", gc.summary_line("m", g))
        self.assertIn("MS NOT-APPLIED (1 of 2 members: a non-finite corrected value); 1 of 2 members only, the others NOT-APPLIED",
                      gc.summary_line("m", g))

    def test_band_rows_withheld_by_coverage_report(self):
        """Decision 1884: a --band report whose block_C rows are coverage_report's NOT-APPLIED form (calibrated, not_applied, no
        low_pt: a marked solve) is read DIRECTLY (no pre-filter): no crash; a marked member reads NOT-APPLIED; an UNMARKED member of
        a mixed window reads its grade exactly as on the Warn twin, without a band, the reason said ('band NOT-APPLIED (marked
        solve)'); the pre-filter route (band_calibrated_only_v1's rule: keep the calibrated rows with low_pt) gives the same
        letters, x and in-band readings as the direct route."""
        sources = [1, 2]
        p_ref = {s: {1: 1.0e-4, 2: 2.0e-4, 3: 1.0e-5} for s in sources}
        p_ft = {s: dict(p_ref[s]) for s in sources}
        p_ft[1][2] = 2.02e-4  # source 1 MS +1 %: a non-zero x to compare
        c_ref = {1: 1.0e-14, 2: 2.0e-14}
        ma_sharp_ref = {s: p_ref[s][3] * (1.0 + 0.5 * 0.0678) for s in sources}
        values = os.path.join(self.tmp, "ref.json")
        with open(values, "w") as handle:
            json.dump(es_values_reference(sources, p_ref, c_ref, ma_sharp_ref), handle)
        withheld = {T: {"calibrated": True, "predictors": {}, "not_applied": True, "note": f"NOT-APPLIED ES / {T}: no band"}
                    for T in ("SA", "MS", "MA", "C")}
        direct = os.path.join(self.tmp, "band-direct.json")
        with open(direct, "w") as handle:
            json.dump(allowed_band_report(withheld), handle)
        prefiltered = os.path.join(self.tmp, "band-prefiltered.json")
        with open(prefiltered, "w") as handle:
            json.dump(allowed_band_report({T: v for T, v in withheld.items() if v.get("calibrated") is True and "low_pt" in v}), handle)

        def grade(run, band, name):
            out = os.path.join(self.tmp, f"{name}.json")
            args = ["--form", "es", "--device", run, "--reference-values", values, "--out", out, "--tail-form", "422", "--label", name]
            self.assertEqual(gc.main(args + (["--band", band] if band else [])), 0)
            with open(out) as handle:
                return json.load(handle)

        def run_of(name, marked):
            run = synthetic_es_run(os.path.join(self.tmp, name), sources, p_ft, dict(c_ref), {s: -0.1 * c_ref[s] for s in sources})
            return mark_es_run(run, marked) if marked else run

        warn = grade(run_of("warn", []), None, "warn")
        for name, marked in (("all", sources), ("mixed", [2])):
            run = run_of(name, marked)
            g = grade(run, direct, name)
            self.assertEqual(g["band_not_applied_types"], ["C", "MA", "MS", "SA"])
            self.assertEqual(g["band"], {})
            for T in gc.TYPES:
                self.assertEqual(g["cells"][T]["letter"], gc.NOT_APPLIED, (name, T))
                self.assertEqual(g["cells"][T]["band_note"], gc.BAND_NOT_APPLIED, (name, T))
                self.assertIsNone(g["cells"][T]["in_band"], (name, T))
            if name == "mixed":
                got, ref = g["per_member"]["1"]["grade"], warn["per_member"]["1"]["grade"]
                self.assertEqual(got["x_pct"], ref["x_pct"])
                self.assertEqual(got["letters"], ref["letters"])
                self.assertTrue(all(b["band"] is None and b["band_note"] == gc.BAND_NOT_APPLIED for b in got["band"].values()))
                self.assertAlmostEqual(g["cells"]["MS"]["unmarked_members_x_pct"], 1.0, places=9)
            pre = grade(run, prefiltered, name + "-pre")
            for T in gc.TYPES:
                for k in ("letter", "x_pct", "in_band", "n_members", "n_pass", "n_fail", "letters_by_member", "unmarked_members_x_pct"):
                    self.assertEqual(pre["cells"][T].get(k), g["cells"][T].get(k), (name, T, k))
                self.assertNotIn("band_note", pre["cells"][T])
        self.assertIn("band NOT-APPLIED (marked solve)", gc.summary_line("m", grade(run_of("mixed2", [2]), direct, "mixed2")) +
                      gc.summary_line("w", {"member_kind": "source", "members": [1], "cells": {"SA": dict(
                          gc.aggregate_cell([1], {1: {"x_pct": {"SA": 0.5}, "letters": {"SA": "PASS"},
                                                      "band": {"SA": {"in": None, "band_note": gc.BAND_NOT_APPLIED}}}}, "SA", "r"))}}))

    def test_es_fixed_shell_form(self):
        """--tail-form fixed-shell on the synthetic window: a values reference without the R10 rings is refused (exit 3), graded as
        INFORMATION with --reference-rings-information; with MA_sharp_rings_um = the R10 rings it is INFORMATION (depth not recorded)
        without MA_sharp_reference_depth (1318), INFORMATION (depth) at r10 p4, and a counted letter at r5 p5."""
        sources = [1]
        p_ref = {1: {1: 1.0e-4, 2: 2.0e-4, 3: 1.0e-5}}
        p_ft = {1: {1: 1.0e-4, 2: 2.0e-4, 3: 1.0e-5}}
        c_ref = {1: 1.0e-14}
        c_ft = {1: 1.0e-14}
        t_iso = gc.FIXED_SHELL_TAILS["isolated"][0]
        ma_sharp_ref = {1: p_ref[1][3] * (1.0 + 0.5 * t_iso)}  # the device (B) under the fixed-shell tail: x = 0
        run = synthetic_es_run(os.path.join(self.tmp, "run"), sources, p_ft, c_ft, {1: 0.0})
        values = os.path.join(self.tmp, "ref.json")
        ref = es_values_reference(sources, p_ref, c_ref, ma_sharp_ref)
        with open(values, "w") as handle:
            json.dump(ref, handle)
        out = os.path.join(self.tmp, "grade.json")
        base = ["--form", "es", "--device", run, "--reference-values", values, "--out", out, "--label", "fs"]
        self.assertEqual(gc.main(base + ["--tail-form", "fixed-shell"]), 3)
        self.assertEqual(gc.main(base + ["--tail-form", "fixed-shell", "--reference-rings-information"]), 0)
        with open(out) as handle:
            g = json.load(handle)
        self.assertEqual(g["tail_form"], "fixed-shell")
        self.assertEqual(g["fixed_shell"]["rings_um"], [0.01, 0.03, 0.05])
        self.assertTrue(g["cells"]["MA_sharp"]["letter"].startswith(gc.INFORMATION_RINGS))
        self.assertFalse(g["cells"]["MA_sharp"]["counted"])
        self.assertAlmostEqual(g["cells"]["MA_sharp"]["x_pct"], 0.0, places=9)
        self.assertTrue(g["cells"]["SA"]["counted"])
        # the R10 rings without a recorded depth: not shown converged -> INFORMATION (depth not recorded), fail-closed (decision 1318)
        ref["members"]["1"]["MA_sharp_rings_um"] = [0.01, 0.03, 0.05]
        with open(values, "w") as handle:
            json.dump(ref, handle)
        self.assertEqual(gc.main(base + ["--tail-form", "fixed-shell"]), 0)
        with open(out) as handle:
            g = json.load(handle)
        self.assertEqual(g["cells"]["MA_sharp"]["letter"], f"{gc.INFORMATION_DEPTH_UNRECORDED}: PASS")
        self.assertFalse(g["cells"]["MA_sharp"]["counted"])
        self.assertEqual(g["cells"]["MA_sharp"]["reference_depth"], ["null"])
        # the R10 rings at a depth coarser than r5 p5 -> INFORMATION (depth), decision 1314
        ref["members"]["1"]["MA_sharp_reference_depth"] = {"r_um": 0.01, "order": 4}
        with open(values, "w") as handle:
            json.dump(ref, handle)
        self.assertEqual(gc.main(base + ["--tail-form", "fixed-shell"]), 0)
        with open(out) as handle:
            g = json.load(handle)
        self.assertEqual(g["cells"]["MA_sharp"]["letter"], f"{gc.INFORMATION_DEPTH}: PASS")
        self.assertFalse(g["cells"]["MA_sharp"]["counted"])
        self.assertEqual(g["cells"]["MA_sharp"]["reference_depth"], ['{"r_um": 0.01, "order": 4}'])
        # the R10 rings at a converged depth (r5 p5) -> a counted letter
        ref["members"]["1"]["MA_sharp_reference_depth"] = {"r_um": 0.005, "order": 5}
        with open(values, "w") as handle:
            json.dump(ref, handle)
        self.assertEqual(gc.main(base + ["--tail-form", "fixed-shell"]), 0)
        with open(out) as handle:
            g = json.load(handle)
        self.assertEqual(g["cells"]["MA_sharp"]["letter"], "PASS")
        self.assertTrue(g["cells"]["MA_sharp"]["counted"])
        # the DEFAULT form (no --tail-form) = fixed-shell since the P4 re-freeze (decision 1360): identical to the explicit call
        self.assertEqual(gc.main(base), 0)
        with open(out) as handle:
            g_default = json.load(handle)
        self.assertEqual(g_default["tail_form"], "fixed-shell")
        self.assertEqual(g_default["cells"], g["cells"])
        # the 422 form EXPLICIT on the same window: the reference was set for the fixed-shell tail, so the 422 device (B) reads lower
        self.assertEqual(gc.main(base + ["--tail-form", "422"]), 0)
        with open(out) as handle:
            g = json.load(handle)
        self.assertEqual(g["tail_form"], "422")
        self.assertIsNone(g["fixed_shell"])
        self.assertAlmostEqual(g["cells"]["MA_sharp"]["x_pct"], 100.0 * ((1.0 + 0.5 * 0.0678) / (1.0 + 0.5 * t_iso) - 1.0), places=9)

    def test_missing_input_exit_2(self):
        rc = gc.main(["--form", "es", "--device", os.path.join(self.tmp, "absent"), "--reference-values", os.path.join(self.tmp, "x.json"), "--out",
                      os.path.join(self.tmp, "g.json")])
        self.assertEqual(rc, 2)

    def synthetic_mx_run(self, root, freqs, p_ft, v2, e_norm=1.0e-12, e_cap=0.0):
        post = os.path.join(root, "postpro")
        os.makedirs(post)
        with open(os.path.join(post, "config_resolved.json"), "w") as handle:
            json.dump({"Boundaries": {"Postprocessing": {"Dielectric": [{"Index": 1, "Type": "SA"}, {"Index": 2, "Type": "MS"}, {"Index": 3, "Type": "MA"}]}}}, handle)
        with open(os.path.join(post, "palace.json"), "w") as handle:
            json.dump({"SurfaceResponse": {"ModelCatalog": [{"Index": 0, "Name": "isolated-edge"}]}}, handle)
        hq = ["f (GHz)", "exc", "interface", "E_norm raw (J)", "E_norm corrected (J)", "E_surf raw (J)", "p_surf raw", "E_surf corrected (J)", "p_surf corrected",
              "E_surf corrected fixed-flux (J)", "p_surf corrected fixed-flux"]
        rows = []
        for F in freqs:
            for k in (1, 2, 3):
                p = p_ft[F][k]
                rows.append([F, 1, k, e_norm, e_norm, 0.9 * p * e_norm, 0.9 * p, p * e_norm, p, p * e_norm, p])
        write_csv(os.path.join(post, "surface-Q-corrected.csv"), hq, rows)
        write_csv(os.path.join(post, "surface-Q-edge.csv"), ["f (GHz)", "interface", "R (m)", "E_out (J)"], [[F, k, 1.9e-6, 0.0] for F in freqs for k in (1, 2, 3)])
        write_csv(os.path.join(post, "domain-E.csv"), ["f (GHz)", "E_elec (J)", "E_mag (J)", "E_cap (J)"], [[F, e_norm, 0.5 * e_norm, e_cap] for F in freqs])
        write_csv(os.path.join(post, "port-V.csv"), ["f (GHz)", "Re{V[1]} (V)", "Im{V[1]} (V)"], [[F, v2[F] ** 0.5, 0.0] for F in freqs])
        write_csv(os.path.join(post, "surface-response-model-energy.csv"),
                  ["f (GHz)", "source", "evaluation", "model", "fabricated surface energy[1] (J)", "fabricated surface energy[2] (J)", "fabricated surface energy[3] (J)"],
                  [[F, 1, ev, 0, 0.0, 0.0, 0.5 * p_ft[F][3] * e_norm] for F in freqs for ev in (0, 1)])
        return root

    def test_maxwell_c_forms(self):
        freqs = [5.2, 5.7, 6.2]
        p = {1: 1.0e-4, 2: 2.0e-4, 3: 1.0e-5}
        p_ft = {F: dict(p) for F in freqs}
        c_s_thin, c_s_thick, a_thin, a_thick = 2.004e-13, 2.0e-13, 0.0060, 0.0055
        e_norm = 1.0e-12
        v2 = {F: 2.0 * e_norm / (c_s_thin * (1.0 + a_thin * F * F)) for F in freqs}
        run = self.synthetic_mx_run(os.path.join(self.tmp, "mx"), freqs, p_ft, v2)
        ref = {"members": {str(F): {"SA_p": p[1], "MS_p": p[2], "MA_p": p[3], "MA_sharp_p": p[3] * (1.0 + 0.5 * 0.0678), "E_elec_J": e_norm,
                                    "C_eff_F": c_s_thick * (1.0 + a_thick * F * F)} for F in freqs}}
        values = os.path.join(self.tmp, "ref.json")
        with open(values, "w") as handle:
            json.dump(ref, handle)
        out = os.path.join(self.tmp, "g.json")
        # direct: C_eff(f) grows past the 0.5 % bar at the upper frequencies -> FAIL fail-closed
        self.assertEqual(gc.main(["--form", "maxwell", "--device", run, "--reference-values", values, "--c-form", "direct", "--out", out, "--tail-form", "422"]), 0)
        with open(out) as handle:
            direct = json.load(handle)
        self.assertEqual(direct["cells"]["C"]["letter"], "FAIL")
        self.assertEqual(direct["cells"]["C"]["worst_member"], 6.2)
        self.assertEqual(direct["cells"]["SA"]["letter"], "PASS")
        self.assertEqual(direct["cells"]["SA"]["rule"][:28], "every frequency must PASS (f")
        # static-limit (Q1): C_s thin / C_s thick - 1 = +0.2 % -> PASS; C_eff(f) printed beside
        self.assertEqual(gc.main(["--form", "maxwell", "--device", run, "--reference-values", values, "--c-form", "static-limit", "--out", out, "--tail-form", "422"]), 0)
        with open(out) as handle:
            sl = json.load(handle)
        self.assertEqual(sl["cells"]["C"]["letter"], "PASS")
        self.assertAlmostEqual(sl["cells"]["C"]["x_pct"], 0.2, places=6)
        self.assertEqual(sorted(sl["cells"]["C"]["C_eff_by_f_pct"]), ["5.2", "5.7", "6.2"])
        self.assertEqual(sl["cells"]["C"]["direct_form_beside"]["letter"], "FAIL")
        # information (F-40): not counted
        self.assertEqual(gc.main(["--form", "maxwell", "--device", run, "--reference-values", values, "--c-form", "information", "--out", out, "--tail-form", "422"]), 0)
        with open(out) as handle:
            info = json.load(handle)
        self.assertFalse(info["cells"]["C"]["counted"])
        self.assertTrue(info["cells"]["C"]["letter"].startswith("INFORMATION (F-40)"))
        # the E_cap renormalisation (the junction-driven form): p = E / (E_norm - E_cap)
        run2 = self.synthetic_mx_run(os.path.join(self.tmp, "mx2"), [1.0], {1.0: dict(p)}, {1.0: 1.0}, e_norm=e_norm, e_cap=0.5 * e_norm)
        ref2 = {"members": {"1.0": {"SA_p": 2.0 * p[1], "MS_p": 2.0 * p[2], "MA_p": 2.0 * p[3], "MA_sharp_p": 2.0 * p[3] * (1.0 + 0.5 * 0.0678), "E_elec_J": e_norm}}}
        with open(values, "w") as handle:
            json.dump(ref2, handle)
        self.assertEqual(gc.main(["--form", "maxwell", "--device", run2, "--reference-values", values, "--c-form", "information", "--frequencies", "1.0",
                                  "--p-denominator", "E_norm-minus-E_cap", "--out", out, "--tail-form", "422"]), 0)
        with open(out) as handle:
            cap = json.load(handle)
        for T in ("SA", "MS", "MA_sharp"):
            self.assertAlmostEqual(cap["cells"][T]["x_pct"], 0.0, places=9)
        self.assertEqual(gc.main(["--form", "maxwell", "--device", run2, "--reference-values", values, "--c-form", "information", "--frequencies", "1.0", "--out", out, "--tail-form", "422"]), 0)
        with open(out) as handle:
            nocap = json.load(handle)
        self.assertAlmostEqual(nocap["cells"]["SA"]["x_pct"], -50.0, places=9)


def load(path):
    with open(path) as handle:
        return json.load(handle)


def refresh_values(window, path):
    """The Richardson reference of record (refresh.json, decision 423) as a grade_cells values file at 1 GHz."""
    w = load(REFRESH)["Windows"][window]
    e_elec = w["Levels"]["r2p5p5"]["E_elec_J"]
    member = {"SA_p": w["Richardson"]["SA"]["E_inf_J"] / e_elec, "MS_p": w["Richardson"]["MS"]["E_J"] / e_elec,
              "MA_p": w["Richardson"]["MA"]["E_inf_J"] / e_elec, "MA_sharp_p": w["MA_sharp"]["r2p5p5"]["MA_sharp_J"] / e_elec,
              "C_F": w["Richardson"]["C"]["C_F"], "E_elec_J": e_elec}
    with open(path, "w") as handle:
        json.dump({"source": REFRESH, "window": window, "members": {"1.0": member}}, handle)
    return path


@unittest.skipUnless(os.path.isdir(os.path.join(E, "thin", "runs")) and os.path.isfile(LIBRARY_E) and os.path.isdir(STAGE_E_RECREATED),
                     "the stage-E records or their re-created band reports are not present")
class StageERecords(unittest.TestCase):
    """The 47 cells of decision 1215 reproduced from the stored CSVs: per cell and per source / frequency x_pct, letter, in_band. The --band
    reports are the RE-CREATED ones (STAGE_E_RECREATED; ruling 1948); band_reports = "record" names the reports of record instead."""

    band_reports = "recreated"

    def band_path(self, kind, w):
        if self.band_reports == "record":
            return os.path.join(E, kind, "predicted", w, "coverage-report.json")
        return os.path.join(STAGE_E_RECREATED, kind, w, "coverage-report.json")

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def es_args(self, w, tail_form="422"):
        """The 1215 records were read under the 422 tail form: explicit here (the default is fixed-shell since the P4 re-freeze); tail_form=None = the default."""
        args = ["--form", "es", "--device", os.path.join(E, "thin", "runs", f"{w}-thin-corr"), "--reference", os.path.join(E, "ref", "runs", "ref", f"{w}-ref-r10-p4"),
                "--shells-dir", SHELLS, "--library", LIBRARY_E, "--band", self.band_path("thin", w), "--label", w,
                "--out", os.path.join(self.tmp, f"{w}.json")]
        if tail_form is not None:
            args += ["--tail-form", tail_form]
        if not os.path.isfile(os.path.join(E, "thin", "runs", f"{w}-thin-corr", "postpro", "palace.json")):
            args += ["--model-catalog", os.path.join(E, "grade", "records", f"{w}-thin-corr-model-catalog.json")]
        return args

    def mx_args(self, w, c_form):
        args = ["--form", "maxwell", "--device", os.path.join(E, "mxthin", "runs", f"{w}-mxthin-corr"), "--shells-dir", SHELLS, "--library", LIBRARY_E,
                "--band", self.band_path("mxthin", w), "--c-form", c_form, "--label", f"{w}-mx",
                "--out", os.path.join(self.tmp, f"{w}-mx-{c_form}.json"), "--tail-form", "422"]
        if not os.path.isfile(os.path.join(E, "mxthin", "runs", f"{w}-mxthin-corr", "postpro", "palace.json")):
            args += ["--model-catalog", os.path.join(E, "grade", "records", f"{w}-mxthin-corr-model-catalog.json")]
        for F, run in MX_REFERENCES[w].items():
            args += ["--reference-at", f"{F}={os.path.join(E, 'ref', 'runs', 'mx', run)}"]
        return args

    def assert_cells_identical(self, got, record, members_key):
        for T in ("SA", "MS", "MA_sharp", "C"):
            g, r = got["cells"][T], record["cells"][T]
            self.assertEqual((g["x_pct"], g["letter"], g["in_band"]), (r["x_pct"], r["letter"], r["in_band"]), f"{record['window']} {T}")
        for m, v in record[members_key].items():
            g = got["per_member"][m]["grade"]
            self.assertEqual(g["x_pct"], v["grade"]["x_pct"], f"{record['window']} member {m}")
            self.assertEqual(g["letters"], v["grade"]["letters"], f"{record['window']} member {m}")

    def test_es_36_cells(self):
        for w in ES_WINDOWS:
            if w == "W10":
                continue  # the 46-source window is its own test (the longest read)
            if w == "W31":
                # RETIRED from this test BY NAME (ruling 1948; decision 1966 item (3)): W31's band of record cannot be re-created: it was
                # written by coverage_report 1928a4f2 (uncapped F2 owner credit); every later writer caps the credit at the clipped CSV
                # (fix round 2A (i)), and the re-created band moves the MA_sharp in_band reading of record (False -> True).
                continue
            self.assertEqual(gc.main(self.es_args(w)), 0)
            self.assert_cells_identical(load(os.path.join(self.tmp, f"{w}.json")), load(os.path.join(E, "grade", "results", f"{w}-grade.json")), "per_source")

    def test_es_w10_46_sources(self):
        self.assertEqual(gc.main(self.es_args("W10")), 0)
        got = load(os.path.join(self.tmp, "W10.json"))
        self.assertEqual(len(got["members"]), 46)
        self.assert_cells_identical(got, load(os.path.join(E, "grade", "results", "W10-grade.json")), "per_source")

    def test_es_w12_fixed_shell_form_information(self):
        """The fixed-shell form on W12 against its r10 p4 reference (rings {10, 30, 50} = of record): the reference is coarser than r5 p5,
        so the MA_sharp cell is INFORMATION (1314), its letters-as-read PASS; the 422 cells of this window are unchanged by the form."""
        self.assertEqual(gc.main(self.es_args("W12", "fixed-shell")), 0)
        got = load(os.path.join(self.tmp, "W12.json"))
        record = load(os.path.join(E, "grade", "results", "W12-grade.json"))
        cell = got["cells"]["MA_sharp"]
        self.assertEqual(cell["letter"], f"{gc.INFORMATION_DEPTH}: PASS")
        self.assertFalse(cell["counted"])
        self.assertEqual(cell["reference_depth"], ['{"r_um": 0.01, "order": 4}'])
        self.assertAlmostEqual(cell["x_pct"], 4.312724261723555, places=9)
        for T in ("SA", "MS", "C"):
            self.assertEqual((got["cells"][T]["x_pct"], got["cells"][T]["letter"]), (record["cells"][T]["x_pct"], record["cells"][T]["letter"]))
        self.assertEqual(got["per_member"]["4"]["reference"]["MA_sharp"]["Rings_um"], [0.01, 0.03, 0.05])

    def test_es_w12_default_form_is_fixed_shell(self):
        """The DEFAULT tail form since the P4 re-freeze (decision 1360; REFREEZE-DESIGN s3 step 2): W12 read WITHOUT --tail-form = the
        fixed-shell reading (MA_sharp INFORMATION (depth) +4.313 % as read against its r10 p4 reference), not the 422 record."""
        self.assertEqual(gc.main(self.es_args("W12", None)), 0)
        got = load(os.path.join(self.tmp, "W12.json"))
        self.assertEqual(got["tail_form"], "fixed-shell")
        cell = got["cells"]["MA_sharp"]
        self.assertEqual(cell["letter"], f"{gc.INFORMATION_DEPTH}: PASS")
        self.assertFalse(cell["counted"])
        self.assertAlmostEqual(cell["x_pct"], 4.312724261723555, places=9)
        record = load(os.path.join(E, "grade", "results", "W12-grade.json"))
        self.assertNotEqual(cell["x_pct"], record["cells"]["MA_sharp"]["x_pct"])

    def test_maxwell_11_cells_direct_form(self):
        for w, c_form in (("W06", "direct"), ("W05", "direct"), ("FE6", "information")):
            self.assertEqual(gc.main(self.mx_args(w, c_form)), 0)
            self.assert_cells_identical(load(os.path.join(self.tmp, f"{w}-mx-{c_form}.json")), load(os.path.join(E, "grade", "results", f"{w}-mx-grade.json")), "per_frequency")

    def test_maxwell_q1_static_limit(self):
        """USER 1230 Q1: the static-limit C is the graded cell on the two ported lines; the pre-registered form change moves exactly these two letters."""
        expected = {"W06": 0.330861738517374, "W05": 0.3165595747347316}
        for w, x in expected.items():
            self.assertEqual(gc.main(self.mx_args(w, "static-limit")), 0)
            cell = load(os.path.join(self.tmp, f"{w}-mx-static-limit.json"))["cells"]["C"]
            self.assertEqual(cell["letter"], "PASS")
            self.assertAlmostEqual(cell["x_pct"], x, places=9)
            self.assertTrue(cell["in_band"])
            self.assertEqual(cell["direct_form_beside"]["letter"], "FAIL")
            self.assertEqual(sorted(cell["C_eff_by_f_pct"]), ["5.2", "5.7", "6.2"])


class StageEBandReportsRefused(unittest.TestCase):
    """Decisions 1942 / 1948 (1): the stage-E band reports of record that StageERecords passes to --band carry no provenance: grade_cells
    refuses each with EXACTLY the 1942 line (one line on stdout, nothing on stderr), exit 5, no output file. (StageERecords reads the
    reports re-created by the allowed writer instead: ruling 1948, decision 1966 item (3).)"""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.records = StageERecords()
        self.records.tmp = self.tmp
        self.records.band_reports = "record"  # the reports of record (no provenance), not the re-created ones

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def test_stage_e_band_reports_of_record_refused(self):
        cases = [(w, self.records.es_args(w)) for w in ES_WINDOWS] + [(f"{w}-mx", self.records.mx_args(w, "direct")) for w in MX_REFERENCES]
        for name, args in cases:
            band, out = args[args.index("--band") + 1], args[args.index("--out") + 1]
            buf, err = io.StringIO(), io.StringIO()
            with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(err):
                rc = gc.main(args)
            self.assertEqual(rc, cm.REFUSAL_EXIT, (name, buf.getvalue(), err.getvalue()))
            self.assertEqual(buf.getvalue(), f"grade_cells.py: REFUSED (decision 1942): {band}: {cm.REPORT_REFUSAL_TEXT} (no provenance)\n", name)
            self.assertEqual(err.getvalue(), "", name)
            self.assertFalse(os.path.exists(out), name)


@unittest.skipUnless(os.path.isfile(CARD_995) and os.path.isfile(LIBRARY_V3J) and os.path.isfile(REFRESH), "the 995 card records are not present")
class MaxwellCard995(unittest.TestCase):
    """The 995 Maxwell card (43 P / 1 I / 0 F; G2): the 7 RE-SCORED windows re-scored by grade_cells.py from the stored junction-driven
    followers (p = E / (E_norm - E_cap), the A1.1.1 renormalisation of the card tools) against refresh.json's Richardson references
    -> the card's letters, |dx| < 1e-6 pt; the 4 CARRIED pembed-form windows are read from the card JSON as CARRIED (decision 1233 (1))."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.card = {row["window"]: row for row in load(CARD_995)["rows"]}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_seven_rescored_windows(self):
        runs = os.path.join(V3H, "mx-stretchfix-rescore", "runs")
        for w in RESCORED_995:
            run = os.path.join(runs, f"mxp-{w}-driven-p4-1GHz-jjdrive-follower-v3j-mxsf")
            if not os.path.isdir(run):
                self.skipTest(f"{run} is not present")
            values = refresh_values(w, os.path.join(self.tmp, f"ref-{w}.json"))
            out = os.path.join(self.tmp, f"{w}.json")
            rc = gc.main(["--form", "maxwell", "--device", run, "--reference-values", values, "--library", LIBRARY_V3J, "--frequencies", "1.0",
                          "--p-denominator", "E_norm-minus-E_cap", "--c-form", "information", "--label", w, "--out", out, "--tail-form", "422"])
            self.assertEqual(rc, 0)
            got = load(out)["cells"]
            for T in ("SA", "MS", "MA_sharp"):
                card = self.card[w]["cells"][T]
                self.assertEqual(got[T]["letter"][0], card["letter"], f"{w} {T}")
                self.assertLess(abs(got[T]["x_pct"] - card["value"]), 1e-6, f"{w} {T}: {got[T]['x_pct']} vs the card {card['value']}")

    def test_four_carried_windows_read_from_the_card(self):
        for w in CARRIED_995:
            row = self.card[w]
            self.assertTrue(row["status"].startswith("CARRIED"), w)
            for T in ("SA", "MS", "MA_sharp"):
                self.assertEqual(row["cells"][T]["letter"], "P", f"{w} {T}")


class ExplicitMarkWindows(unittest.TestCase):
    """Decisions 1908 / 1914: grade_cells keys on the product's EXPLICIT marks (coverage_marks.py), never on a token: a marked cell
    whatever its token reads NOT-APPLIED; an unmarked cell that is not a finite number, or a MarkNotApplied table without its mark
    columns, is a REFUSAL (exit 5, no output file); the USER's Q3 (keep + flag): the kept p of an unmarked Type under a marked E_elec
    is graded WITH the flag, and what this reader builds from the marked E_elec (MA_sharp, C) is NOT-APPLIED."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.sources = [1, 2]
        self.p_ref = {s: {1: 1.0e-4, 2: 2.0e-4, 3: 1.0e-5} for s in self.sources}
        self.c_ref = {1: 1.0e-14, 2: 2.0e-14}
        ma_sharp_ref = {s: self.p_ref[s][3] * (1.0 + 0.5 * 0.0678) for s in self.sources}
        self.values = os.path.join(self.tmp, "ref.json")
        with open(self.values, "w") as handle:
            json.dump(es_values_reference(self.sources, self.p_ref, self.c_ref, ma_sharp_ref), handle)

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def run_of(self, name, p_ft=None):
        p_ft = p_ft or {s: dict(self.p_ref[s]) for s in self.sources}
        return synthetic_es_run(os.path.join(self.tmp, name), self.sources, p_ft, dict(self.c_ref),
                                {s: -0.1 * self.c_ref[s] for s in self.sources})

    def grade(self, run, name):
        out = os.path.join(self.tmp, f"{name}.json")
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = gc.main(["--form", "es", "--device", run, "--reference-values", self.values, "--out", out, "--tail-form", "422"])
        self.stdout = buf.getvalue()
        g = None
        if os.path.isfile(out):
            with open(out) as handle:
                g = json.load(handle)
        return rc, g, out

    def assert_one_refusal_line(self, needle):
        """Decision 1938: a refusal prints ONE line (the refusal) and nothing else: no grade, no number before it."""
        lines = self.stdout.splitlines()
        self.assertEqual(len(lines), 1, self.stdout)
        self.assertTrue(lines[0].startswith("grade_cells.py: REFUSED (decision 19"), self.stdout)
        self.assertIn(needle, lines[0])

    def edit_cell(self, run, column, source, token):
        path = os.path.join(run, "postpro", "surface-Q-corrected.csv")
        with open(path) as handle:
            lines = [ln.rstrip("\n").split(",") for ln in handle]
        j = [h.strip() for h in lines[0]].index(column)
        for r in lines[1:]:
            if int(float(r[0])) == source:
                r[j] = token
        with open(path, "w") as handle:
            handle.write("".join(",".join(r) + "\n" for r in lines))

    def test_marked_cell_is_not_applied_whatever_its_token(self):
        """The review's HT5 / HT5b form: a marked cell whose token is '' or 'NA' (a re-writer) reads NOT-APPLIED (no grade), never a
        traceback and never a number."""
        for token in ("nan", "", "NA"):
            run = mark_es_run(self.run_of(f"tok-{token or 'empty'}"), [2], token=token)
            rc, g, _ = self.grade(run, f"tok-{token or 'empty'}")
            self.assertEqual(rc, 0, token)
            for T in gc.TYPES:
                self.assertEqual(g["cells"][T]["letters_by_member"]["2"], gc.NOT_APPLIED, (token, T))
                self.assertEqual(g["cells"][T]["letters_by_member"]["1"], "PASS", (token, T))
                self.assertEqual(g["cells"][T]["letter"], gc.NOT_APPLIED, (token, T))
            self.assertEqual(g["mark_not_applied_signals"][:1], ["twin column in surface-Q-corrected.csv"])

    def test_refusal_unmarked_non_number_and_no_explicit_mark(self):
        """REFUSAL (exit 5, one line, no output file): an unmarked cell holding nan / '' / NA on a marked tree; a marked tree whose
        tables carry the twins but no mark column (a policy binary before decision 1914); a TEXT token on a Warn tree."""
        cases = {}
        for token in ("nan", "", "NA", "+inf"):
            run = mark_es_run(self.run_of(f"un-{token or 'empty'}"), [2])
            self.edit_cell(run, "p_surf postprocessed fixed-trace[1]", 1, token)
            cases[f"unmarked {token!r}"] = run
        cases["no mark column"] = mark_es_run(self.run_of("old-form"), [2], explicit=False)
        warn = self.run_of("warn-text")
        self.edit_cell(warn, "p_surf postprocessed fixed-trace[2]", 1, "NA")
        cases["Warn text token"] = warn
        for name, run in cases.items():
            rc, g, out = self.grade(run, name.replace(" ", "-").replace("'", ""))
            self.assertEqual(rc, cm.REFUSAL_EXIT, name)
            self.assertIsNone(g, name)
            self.assertFalse(os.path.exists(out), name)
            self.assert_one_refusal_line("")

    def test_warn_nan_keeps_the_frozen_reading(self):
        """A Warn tree (no signal) with a nan in a corrected cell: the reading of 4cadc9516f (NOT-APPLIED letter, exit 0), not a
        refusal: the Warn readings are frozen (decision 1914 (2): only a text token is refused there)."""
        run = self.run_of("warn-nan")
        self.edit_cell(run, "p_surf postprocessed fixed-trace[1]", 1, "nan")
        rc, g, _ = self.grade(run, "warn-nan")
        self.assertEqual(rc, 0)
        self.assertEqual(g["cells"]["SA"]["letters_by_member"]["1"], gc.NOT_APPLIED)
        self.assertNotIn("mark_not_applied_signals", g)

    def test_q3_kept_value_graded_with_the_flag(self):
        """USER 1867 Q3: source 2's E_elec and its MA interface marked, SA / MS unmarked: SA / MS of source 2 are graded on the kept
        p WITH the flag beside the letter (never counted in n_pass; the cell letter carries the flag), MA_sharp (built from the
        marked E_elec) and C (entry (2, 2) marked) are NOT-APPLIED; source 1 reads as on the Warn twin."""
        warn_rc, warn, _ = self.grade(self.run_of("q3-warn"), "q3-warn")
        self.assertEqual(warn_rc, 0)
        run = mark_es_run(self.run_of("q3"), [2], interfaces=(3,))
        rc, g, _ = self.grade(run, "q3")
        self.assertEqual(rc, 0)
        flagged = "PASS" + gc.FLAG_SUFFIX
        for T in ("SA", "MS"):
            self.assertEqual(g["cells"][T]["letters_by_member"], {"1": "PASS", "2": flagged}, T)
            self.assertEqual(g["cells"][T]["letter"], flagged, T)
            self.assertEqual(g["cells"][T]["n_pass"], 1, T)
            self.assertEqual(g["cells"][T]["n_flagged"], 1, T)
            self.assertEqual(g["cells"][T]["x_pct"], warn["cells"][T]["x_pct"], T)
            self.assertIn(cm.FLAG_Q3, g["per_member"]["2"]["grade"]["flags"][T])
        for T in ("MA_sharp", "C"):
            self.assertEqual(g["cells"][T]["letters_by_member"]["2"], gc.NOT_APPLIED, T)
            self.assertEqual(g["cells"][T]["letter"], gc.NOT_APPLIED, T)
        self.assertEqual(g["per_member"]["1"]["grade"]["letters"], warn["per_member"]["1"]["grade"]["letters"])
        line = gc.summary_line("q3", g)
        self.assertIn(f"SA +0.000 % [+0.000, +0.000] PASS [{cm.FLAG_Q3}]", line)
        self.assertNotIn("SA +0.000 % [+0.000, +0.000] PASS band", line)
        # a flagged FAIL stays FAIL (counted as a fail) with the flag beside it in the summary
        p_ft = {s: dict(self.p_ref[s]) for s in self.sources}
        p_ft[2][1] = 1.06e-4
        rc, g, _ = self.grade(mark_es_run(self.run_of("q3-fail", p_ft), [2], interfaces=(3,)), "q3-fail")
        self.assertEqual(g["cells"]["SA"]["letter"], "FAIL")
        self.assertEqual(g["cells"]["SA"]["n_fail"], 1)
        self.assertIn(f"FAIL [{cm.FLAG_Q3}: 1 of 2 members", gc.summary_line("q3-fail", g))

    def test_q3_ma_sharp_not_applied_with_its_interface_unmarked(self):
        """Decision 1934 (the round-2 gc7 mutation's discriminating form): source 2's E_elec marked and NO interface marked: MA_sharp
        (built from the marked E_elec) is NOT-APPLIED although its MA interface is kept; SA / MS are graded flagged."""
        rc, g, _ = self.grade(mark_es_run(self.run_of("q3-noiface"), [2], interfaces=()), "q3-noiface")
        self.assertEqual(rc, 0)
        self.assertEqual(g["cells"]["MA_sharp"]["letters_by_member"]["2"], gc.NOT_APPLIED)
        self.assertEqual(g["cells"]["MA_sharp"]["letter"], gc.NOT_APPLIED)
        for T in ("SA", "MS"):
            self.assertEqual(g["cells"][T]["letters_by_member"]["2"], "PASS" + gc.FLAG_SUFFIX, T)

    def test_duplicate_mark_column_refused(self):
        """Decision 1934 (R-3; the review's N3): the product's 'coverage mark[1]' = 1 AND an appended second 'coverage mark[1]' = 0,
        with a FINITE token in the marked cell: a REFUSAL (exit 5, no output file), never the last statement's reading."""
        run = mark_es_run(self.run_of("dup"), [2])
        path = os.path.join(run, "postpro", "surface-Q-corrected.csv")
        with open(path) as handle:
            lines = [ln.rstrip("\n").split(",") for ln in handle]
        j = lines[0].index("p_surf postprocessed fixed-trace[1]")
        lines[0].append(cm.MARK_INTERFACE.format(1))
        for r in lines[1:]:
            if int(float(r[0])) == 2:
                r[j] = "1.0e-4"
            r.append("0")
        with open(path, "w") as handle:
            handle.write("".join(",".join(r) + "\n" for r in lines))
        rc, g, out = self.grade(run, "dup")
        self.assertEqual(rc, cm.REFUSAL_EXIT)
        self.assertIsNone(g)
        self.assertFalse(os.path.exists(out))
        self.assert_one_refusal_line("a duplicate mark / twin / exposure column name")

    def test_refusal_at_the_last_source_is_the_only_output(self):
        """Ruling 1939 (validate first): source 1 marked, an UNMARKED nan in the LAST source's cell: exit 5, the ONE refusal line
        printed (no grade of source 1 before it), no output file."""
        run = mark_es_run(self.run_of("late"), [1])
        self.edit_cell(run, "p_surf postprocessed fixed-trace[2]", 2, "nan")
        rc, g, out = self.grade(run, "late")
        self.assertEqual(rc, cm.REFUSAL_EXIT)
        self.assertFalse(os.path.exists(out))
        self.assert_one_refusal_line("source 2")

    def test_mark_token_read_one_way(self):
        """Decision 1934 (R-4; the review's N2): a mark token '1.0' is a REFUSAL (as in every reader), not a mark."""
        run = mark_es_run(self.run_of("tok10"), [2])
        path = os.path.join(run, "postpro", "surface-Q-corrected.csv")
        with open(path) as handle:
            lines = [ln.rstrip("\n").split(",") for ln in handle]
        j = lines[0].index(cm.MARK_INTERFACE.format(1))
        for r in lines[1:]:
            if int(float(r[0])) == 2:
                r[j] = "1.0"
        with open(path, "w") as handle:
            handle.write("".join(",".join(r) + "\n" for r in lines))
        rc, g, out = self.grade(run, "tok10")
        self.assertEqual(rc, cm.REFUSAL_EXIT)
        self.assertFalse(os.path.exists(out))
        self.assert_one_refusal_line("neither the token 0 nor the token 1")


class ReportProvenanceWindows(unittest.TestCase):
    """Decisions 1934 (R-1) / 1942: grade_cells reads a --band report ONLY with the provenance of the allowed writer (its sha256, its
    coverage_marks sha256, explicit_marks true); any other report, whatever its tree, is a REFUSAL: exactly ONE line
    'grade_cells.py: REFUSED (decision 1942): <report>: report without an allowed provenance: re-create it with the allowed reader
    (<why>)' on stdout, nothing on stderr, exit 5, no output file. Its own grade JSON carries its provenance."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.sources = [1, 2]
        self.p_ref = {s: {1: 1.0e-4, 2: 2.0e-4, 3: 1.0e-5} for s in self.sources}
        self.c_ref = {1: 1.0e-14, 2: 2.0e-14}
        ma_sharp_ref = {s: self.p_ref[s][3] * (1.0 + 0.5 * 0.0678) for s in self.sources}
        self.values = os.path.join(self.tmp, "ref.json")
        with open(self.values, "w") as handle:
            json.dump(es_values_reference(self.sources, self.p_ref, self.c_ref, ma_sharp_ref), handle)
        self.band = {T: {"calibrated": True, "low_pt": -9.0, "high_pt": 9.0} for T in ("SA", "MS", "MA", "C")}

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def run_of(self, name, marked=()):
        run = synthetic_es_run(os.path.join(self.tmp, name), self.sources, {s: dict(self.p_ref[s]) for s in self.sources},
                               dict(self.c_ref), {s: -0.1 * self.c_ref[s] for s in self.sources})
        return mark_es_run(run, list(marked)) if marked else run

    def grade(self, run, report, name):
        band = os.path.join(self.tmp, f"{name}-band.json")
        with open(band, "w") as handle:
            json.dump(report, handle)
        out = os.path.join(self.tmp, f"{name}.json")
        buf, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(err):
            rc = gc.main(["--form", "es", "--device", run, "--reference-values", self.values, "--out", out, "--tail-form", "422",
                          "--band", band])
        self.stdout, self.stderr, self.band_path = buf.getvalue(), err.getvalue(), band
        g = None
        if os.path.isfile(out):
            with open(out) as handle:
                g = json.load(handle)
        return rc, g, out

    def test_allowed_provenance_read(self):
        run = self.run_of("marked", [2])
        rc, g, _ = self.grade(run, allowed_band_report(self.band, postpro="/elsewhere/postpro"), "allowed")
        self.assertEqual(rc, 0)
        self.assertEqual(g["cells"]["SA"]["letters_by_member"], {"1": "PASS", "2": gc.NOT_APPLIED})
        self.assertEqual(g["band"]["SA"], [-9.0, 9.0])

    def test_old_reader_report_refused(self):
        """The round-2 review's B-1 report attack: a report WITHOUT provenance (an old reader's) of a MARKED tree: refused with the
        tree on this host and with the tree absent; a forged writer sha refused."""
        marked = self.run_of("marked", [2])
        forms = {"tree on host, marked": {"block_C": self.band, "postpro": os.path.join(marked, "postpro")},
                 "tree absent": {"block_C": self.band, "postpro": "/data/home/simlap/elsewhere/postpro"},
                 "no postpro key": {"block_C": self.band},
                 "a writer not on the list": dict(allowed_band_report(self.band),
                                                  **{cm.PROVENANCE_KEY: dict(cm.provenance(CR_PATH), writer_sha256="f" * 64)})}
        for name, report in forms.items():
            rc, g, out = self.grade(marked, report, name.replace(" ", "-").replace(",", ""))
            self.assertEqual(rc, cm.REFUSAL_EXIT, name)
            self.assertIsNone(g, name)
            self.assertFalse(os.path.exists(out), name)
            lines = self.stdout.splitlines()
            self.assertEqual(len(lines), 1, (name, self.stdout))
            self.assertIn(cm.REPORT_REFUSAL_TEXT, lines[0], name)

    def assert_refused(self, forms, run, why):
        """Every (name, report) form: exit 5, no grade JSON, stdout = exactly the 1942 line with `why` (a str, or a dict by name),
        stderr empty."""
        for name, report in forms.items():
            rc, g, out = self.grade(run, report, name.replace(" ", "-").replace(",", "").replace("'", ""))
            self.assertEqual(rc, cm.REFUSAL_EXIT, (name, self.stdout))
            self.assertIsNone(g, name)
            self.assertFalse(os.path.exists(out), name)
            reason = why if isinstance(why, str) else why[name]
            self.assertEqual(self.stdout, f"grade_cells.py: REFUSED (decision 1942): {self.band_path}: {cm.REPORT_REFUSAL_TEXT} ({reason})\n", name)
            self.assertEqual(self.stderr, "", name)

    def test_no_provenance_report_refused(self):
        """Decision 1942 (R-2 (b) removed): a report WITHOUT provenance is refused whatever its tree: the device tree unmarked on this
        host (a postpro or a run directory), marked, absent, no 'postpro', and an unmarked follower whose ladder was borrowed from a
        MARKED run (the review's N5 form)."""
        warn, marked = self.run_of("warn"), self.run_of("marked", [2])
        forms = {"unmarked postpro on host": {"block_C": self.band, "postpro": os.path.join(warn, "postpro")},
                 "unmarked run directory on host": {"block_C": self.band, "postpro": warn},
                 "marked tree on host": {"block_C": self.band, "postpro": os.path.join(marked, "postpro")},
                 "tree absent": {"block_C": self.band, "postpro": "/data/home/simlap/elsewhere/postpro"},
                 "no postpro key": {"block_C": self.band},
                 "borrowed marked ladder": {"block_C": self.band, "postpro": os.path.join(warn, "postpro"),
                                            "block_D": {"ladder": {"source": os.path.join(marked, "postpro"), "borrowed": True}}}}
        self.assert_refused(forms, warn, "no provenance")

    def test_wrong_writer_sha_refused(self):
        """A provenance whose writer sha256 is not the allowed writer's (another file; the ROUND-3 coverage_report 7e120dd6 with its
        module b5ae7f33: a report of round 3 is re-created, decision 1944 (2); the ROUND-4 coverage_report 6dec7256: decisions 1966 /
        1967 (A), it gave a silently empty ladder for a run-directory --ladder-run; upper case; 16 digits only; absent), or whose
        module sha256 is not the allowed writer's: refused."""
        good = cm.provenance(CR_PATH)
        r3 = {"writer": "coverage_report.py", "writer_sha256": "7e120dd655eec0babc9cf5fdb275c5d9adaaed6f0a2e3e38d334b767de2ab588",
              "coverage_marks_sha256": "b5ae7f33385046c157e80282c310ef8f0e9dbb841e301663692efdbdd6401239", "explicit_marks": True}
        r4 = dict(good, writer_sha256="6dec72560bf54b9d8f42abed5e03599bac68b584edc87a75e1c225bbaf2a5580")
        self.assertNotEqual(good["writer_sha256"], r4["writer_sha256"])
        # The two allowed writers: this coverage_report and the merge-preparation one before the v1 cut's records file.
        self.assertEqual(sorted(gc.ALLOWED_REPORT_WRITERS), sorted([good["writer_sha256"], "0aae7cce91666be3bc3175aca448d92de811efc50e539e20797b0d47cbd3eed2"]))
        provs = {"another writer": dict(good, writer_sha256="f" * 64), "the round-3 writer": r3, "the round-4 writer": r4,
                 "upper case": dict(good, writer_sha256=good["writer_sha256"].upper()),
                 "16 digits": dict(good, writer_sha256=good["writer_sha256"][:16]),
                 "no writer sha": {k: v for k, v in good.items() if k != "writer_sha256"},
                 "module differs": dict(good, coverage_marks_sha256="1" * 64)}
        forms = {name: dict(allowed_band_report(self.band), **{cm.PROVENANCE_KEY: p}) for name, p in provs.items()}
        why = {name: (f"its provenance names coverage_marks sha256 {'1' * 16}: not the module of the allowed writer {good['writer_sha256'][:16]}"
                      if name == "module differs" else
                      f"its provenance names 'coverage_report.py' sha256 {str(p.get('writer_sha256'))[:16]}: not an allowed writer")
               for name, p in provs.items()}
        self.assert_refused(forms, self.run_of("warn"), why)

    def test_explicit_marks_false_refused(self):
        """A provenance of the allowed writer that does not state explicit_marks true (false, the string 'true', absent; the
        provenance not an object): refused."""
        good = cm.provenance(CR_PATH)
        provs = {"explicit_marks false": dict(good, explicit_marks=False), "explicit_marks string": dict(good, explicit_marks="true"),
                 "explicit_marks absent": {k: v for k, v in good.items() if k != "explicit_marks"}}
        forms = {name: dict(allowed_band_report(self.band), **{cm.PROVENANCE_KEY: p}) for name, p in provs.items()}
        self.assert_refused(forms, self.run_of("warn"),
                            f"its provenance does not state explicit_marks true (the allowed writer {good['writer_sha256'][:16]})")
        self.assert_refused({"provenance a string": dict(allowed_band_report(self.band), **{cm.PROVENANCE_KEY: "coverage_report.py"})},
                            self.run_of("warn2"), "its provenance is not an object")

    def test_grade_json_carries_the_provenance(self):
        rc, g, _ = self.grade(self.run_of("warn"), allowed_band_report(self.band), "prov")
        self.assertEqual(rc, 0)
        self.assertEqual(g[cm.PROVENANCE_KEY], cm.provenance(gc.__file__))


class BandWithheldBySource(unittest.TestCase):
    """Decisions 1954 / 1955 (the round-4 review's M-1): an ES member reads the --band marks of ITS OWN source block (and the
    default source's: the band values are the default source's block_C): a Type the report withholds for the member's source reads
    'band NOT-APPLIED (marked solve)' for that member (no band interval, `in` null), never a band pass or fail, and is listed in
    band_not_applied_types; the band values of the unmarked members stay the default source's; a report without a withheld row
    reads exactly as before; a member whose source has no block reads the default block only."""

    WIDE = {T: {"calibrated": True, "low_pt": -9.0, "high_pt": 9.0} for T in ("SA", "MS", "MA", "C")}

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.sources = [1, 2, 3, 4]
        self.p_ref = {s: {1: 1.0e-4, 2: 2.0e-4, 3: 1.0e-5} for s in self.sources}
        self.c_ref = {s: 1.0e-14 * s for s in self.sources}
        ma_sharp_ref = {s: self.p_ref[s][3] * (1.0 + 0.5 * 0.0678) for s in self.sources}
        self.values = os.path.join(self.tmp, "ref.json")
        with open(self.values, "w") as handle:
            json.dump(es_values_reference(self.sources, self.p_ref, self.c_ref, ma_sharp_ref), handle)

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def run_of(self, name, sources=None):
        sources = sources or self.sources
        return synthetic_es_run(os.path.join(self.tmp, name), sources, {s: dict(self.p_ref[s]) for s in sources},
                                {s: self.c_ref[s] for s in sources}, {s: -0.1 * self.c_ref[s] for s in sources})

    @staticmethod
    def block(withheld=()):
        """A per-source block_C in coverage_report's form: the wide band, the `withheld` Types in the NOT-APPLIED form."""
        out = {T: dict(v) for T, v in BandWithheldBySource.WIDE.items()}
        for T in withheld:
            out[T] = {"calibrated": True, "predictors": {}, "not_applied": True, "note": f"NOT-APPLIED ES / {T}: no band"}
        return out

    def report(self, withheld_by_source, with_sources=True):
        """A multi-source report of the allowed writer: source 1 the default (headline) block, `withheld_by_source` {s: Types}."""
        head = withheld_by_source.get(1, ())
        extra = {"source": 1, "sources_in_run": list(self.sources)}
        if head:
            extra["not_applied_types"] = sorted(T for T in head if T != "C")
        if with_sources:
            extra["sources"] = {}
            for s in self.sources:
                blk = {"block_C": self.block(withheld_by_source.get(s, ()))}
                if withheld_by_source.get(s):
                    blk["not_applied_types"] = sorted(T for T in withheld_by_source[s] if T != "C")
                extra["sources"][str(s)] = blk
        return allowed_band_report(self.block(head), **extra)

    def grade(self, run, report, name, band_name="band.json"):
        band = os.path.join(self.tmp, band_name)
        with open(band, "w") as handle:
            json.dump(report, handle)
        out = os.path.join(self.tmp, "grade.json")
        buf, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(err):
            rc = gc.main(["--form", "es", "--device", run, "--reference-values", self.values, "--out", out, "--tail-form", "422",
                          "--label", "w", "--band", band])
        self.assertEqual((rc, err.getvalue()), (0, ""), (name, buf.getvalue()))
        with open(out) as handle:
            text = handle.read()
        return json.loads(text), text, buf.getvalue()

    def withheld_members(self, g):
        """{(member, Type)} read 'band NOT-APPLIED (marked solve)', each checked to carry no band interval and `in` null."""
        out = set()
        for m, v in g["per_member"].items():
            for T, b in v["grade"]["band"].items():
                if b.get("band_note") == gc.BAND_NOT_APPLIED:
                    self.assertEqual((b["band"], b["in"]), (None, None), (m, T))
                    out.add((m, T))
        return out

    def test_ht2b_form_member_reads_its_own_source(self):
        """The review's HT2b: source 2's MS withheld (a marked FIRST solve of its ladder), every final value unmarked: member 2 MS
        reads NOT-APPLIED; members 1 / 3 / 4 MS keep the default source's band reading; the MS cell is no band pass or fail; MS in
        band_not_applied_types; the top-level band (the default source's values) unchanged."""
        g, _, stdout = self.grade(self.run_of("ht2b"), self.report({2: ("MS",)}), "ht2b")
        self.assertEqual(self.withheld_members(g), {("2", "MS")})
        for m in ("1", "3", "4"):
            self.assertEqual(g["per_member"][m]["grade"]["band"]["MS"]["band"], [-9.0, 9.0], m)
            self.assertIs(g["per_member"][m]["grade"]["band"]["MS"]["in"], True, m)
        self.assertIsNone(g["cells"]["MS"]["in_band"])
        self.assertEqual(g["cells"]["MS"]["n_in_band"], 3)
        self.assertEqual(g["cells"]["MS"]["band_note"], gc.BAND_NOT_APPLIED)
        self.assertIs(g["cells"]["SA"]["in_band"], True)
        self.assertEqual(g.get("band_not_applied_types"), ["MS"])
        self.assertEqual(g["band"], {T: [-9.0, 9.0] for T in ("SA", "MS", "MA", "C")})
        self.assertIn("MS +0.000 % [+0.000, +0.000] PASS band NOT-APPLIED (marked solve)", stdout)

    def test_ht4_form_own_and_default_marks(self):
        """The review's HT4: the default source 1 withholds SA (and C), source 2 MS (and C): every member reads SA and C NOT-APPLIED
        (no value exists: the default row is withheld), member 2 MS too; members 1 / 3 / 4 MS keep the band reading."""
        g, _, _ = self.grade(self.run_of("ht4"), self.report({1: ("SA", "C"), 2: ("MS", "C")}), "ht4")
        want = {(str(s), T) for s in self.sources for T in ("SA", "C")} | {("2", "MS")}
        self.assertEqual(self.withheld_members(g), want)
        self.assertEqual(g["band_not_applied_types"], ["C", "MS", "SA"])
        self.assertIs(g["per_member"]["3"]["grade"]["band"]["MS"]["in"], True)

    def test_report_without_withheld_rows_reads_as_before(self):
        """Keyed on withheld rows only: a report whose per-source blocks withhold nothing, and a headline-only withheld form whose
        other sources are clean, give byte-identical stdout and grade JSON to the same report without its per-source blocks (the
        reading of round 4, which never opened them)."""
        run = self.run_of("same")
        for name, withheld in (("unmarked", {}), ("headline", {1: ("SA", "C")})):
            _, text_with, out_with = self.grade(run, self.report(withheld), name)
            _, text_without, out_without = self.grade(run, self.report(withheld, with_sources=False), name)
            self.assertEqual(text_with, text_without, name)
            self.assertEqual(out_with, out_without, name)
        g, _, _ = self.grade(run, self.report({}), "unmarked")
        self.assertNotIn("band_not_applied_types", g)
        self.assertEqual(self.withheld_members(g), set())

    def test_default_not_applied_types_without_its_rows_withholds_every_member(self):
        """The round-5 review's m-4 (decision 1966 item 2b): a report whose headline not_applied_types names MS while its headline
        block_C MS row carries a band (an EDITED report: the allowed writer never writes it) and whose per-source blocks are clean:
        every member reads MS NOT-APPLIED (the default source's marks enter every member), never a band reading."""
        report = self.report({})
        report["not_applied_types"] = ["MS"]
        g, _, _ = self.grade(self.run_of("m4"), report, "m4")
        self.assertEqual(self.withheld_members(g), {(str(s), "MS") for s in self.sources})
        self.assertEqual(g.get("band_not_applied_types"), ["MS"])
        self.assertIsNone(g["cells"]["MS"]["in_band"])

    def test_member_without_a_source_block_reads_the_default_block(self):
        """A member whose source has no block in the report (here source 4) reads the default block only; source 2's own withheld MS
        is NOT-APPLIED for member 2 only."""
        report = self.report({2: ("MS",)})
        del report["sources"]["4"]
        g, _, _ = self.grade(self.run_of("noblock"), report, "noblock")
        self.assertEqual(self.withheld_members(g), {("2", "MS")})
        self.assertIs(g["per_member"]["4"]["grade"]["band"]["MS"]["in"], True)
        self.assertEqual(g["band_not_applied_types"], ["MS"])



class UncalibratedBandRow(unittest.TestCase):
    """Decision 1966 (FLIP-LIST-v5 s0; OI-GRADE-CELLS-BAND-KEYERROR-ON-UNCALIBRATED-ROW): a --band row that is not withheld and has
    no band ends (coverage_report's UNCALIBRATED row, or its 'no calibration' row) is no band of record: a member with an x for that
    Type reads band null, in null, band_note 'band n/a (uncalibrated)', never a band pass or fail; the cell's in_band is null; the
    top-level 'band' lists the Type in band_uncalibrated_types without ends. Before, main() ended with KeyError 'low_pt' (exit 1,
    nothing written). A report without such a row writes no such key and no such note."""

    WIDE = {"calibrated": True, "low_pt": -9.0, "high_pt": 9.0}
    UNCAL = {"calibrated": False, "uncalibrated": True, "predictors": {}, "note": "UNCALIBRATED ES / MA (bands v6 rule (5)): r"}
    NO_CAL = {"calibrated": False, "predictors": {}, "note": "no calibration for ES / C"}
    WITHHELD = {"calibrated": True, "predictors": {}, "not_applied": True, "note": "NOT-APPLIED ES / MA: no band"}

    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def main(self, args, report):
        band = os.path.join(self.tmp, "band.json")
        with open(band, "w") as handle:
            json.dump(report, handle)
        out = os.path.join(self.tmp, "grade.json")
        if os.path.exists(out):
            os.remove(out)
        buf, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(err):
            rc = gc.main(args + ["--band", band, "--out", out, "--tail-form", "422", "--label", "w"])
        self.assertEqual((rc, err.getvalue()), (0, ""), buf.getvalue())
        with open(out) as handle:
            return json.load(handle), buf.getvalue()

    def es(self, block_c, with_c=True, **extra):
        sources = [1, 2]
        p_ref = {s: {1: 1.0e-4, 2: 2.0e-4, 3: 1.0e-5} for s in sources}
        c_ref = {1: 1.0e-14, 2: 2.0e-14}
        run = synthetic_es_run(os.path.join(self.tmp, "es"), sources, {s: dict(p_ref[s]) for s in sources}, dict(c_ref),
                               {s: -0.1 * c_ref[s] for s in sources})
        ref = es_values_reference(sources, p_ref, c_ref, {s: p_ref[s][3] * (1.0 + 0.5 * 0.0678) for s in sources})
        if not with_c:
            for m in ref["members"].values():
                m.pop("C_F")
        values = os.path.join(self.tmp, "ref.json")
        with open(values, "w") as handle:
            json.dump(ref, handle)
        try:
            return self.main(["--form", "es", "--device", run, "--reference-values", values], allowed_band_report(block_c, **extra))
        finally:
            shutil.rmtree(os.path.join(self.tmp, "es"))

    def assert_no_band_of_record(self, g, T, members):
        for m in members:
            b = g["per_member"][m]["grade"]["band"][T]
            self.assertEqual((b["band"], b["in"], b.get("band_note")), (None, None, gc.BAND_UNCALIBRATED), (m, T))
        self.assertIsNone(g["cells"][T]["in_band"], T)
        self.assertEqual(g["cells"][T]["n_in_band"], 0, T)
        self.assertEqual(g["cells"][T].get("band_note"), gc.BAND_UNCALIBRATED, T)

    def test_es_uncalibrated_rows_x_present(self):
        """ES, x present for every Type: MA uncalibrated, C 'no calibration' (both without ends) -> no band of record for MA_sharp
        and C; SA / MS keep their band readings; the letters are unchanged; the top-level band holds only the rows with ends."""
        g, stdout = self.es({"SA": dict(self.WIDE), "MS": dict(self.WIDE), "MA": dict(self.UNCAL), "C": dict(self.NO_CAL)})
        self.assert_no_band_of_record(g, "MA_sharp", ("1", "2"))
        self.assert_no_band_of_record(g, "C", ("1", "2"))
        self.assertIs(g["cells"]["SA"]["in_band"], True)
        self.assertNotIn("band_note", g["cells"]["SA"])
        self.assertEqual(g["cells"]["C"]["letter"], "PASS")
        self.assertEqual(g["band"], {"SA": [-9.0, 9.0], "MS": [-9.0, 9.0]})
        self.assertEqual(g.get("band_uncalibrated_types"), ["C", "MA"])
        self.assertNotIn("band_not_applied_types", g)
        self.assertIn("C +0.000 % [+0.000, +0.000] PASS band n/a (uncalibrated)", stdout)
        self.assertNotIn("band band", stdout)

    def test_es_uncalibrated_row_x_absent(self):
        """ES, no C reference (no member has an x for C): the C row uncalibrated -> the members' C band reading is the no-x form,
        the cell n/a; the top-level band still lists C without ends (it describes the report, not the members)."""
        g, _ = self.es({"SA": dict(self.WIDE), "MS": dict(self.WIDE), "MA": dict(self.WIDE), "C": dict(self.UNCAL)}, with_c=False)
        for m in ("1", "2"):
            self.assertEqual(g["per_member"][m]["grade"]["band"]["C"], {"x_pt": None, "band": None, "in": None})
        self.assertEqual(g["cells"]["C"]["letter"], "n/a")
        self.assertIs(g["cells"]["MA_sharp"]["in_band"], True)
        self.assertEqual(g["band"], {"SA": [-9.0, 9.0], "MS": [-9.0, 9.0], "MA": [-9.0, 9.0]})
        self.assertEqual(g.get("band_uncalibrated_types"), ["C"])

    def test_es_withheld_row_beside_an_uncalibrated_row(self):
        """The row withheld and not: the default withholds MA (not_applied) and leaves C uncalibrated; source 2's own block withholds
        C. MA reads NOT-APPLIED for both members; C reads NOT-APPLIED for member 2 (its own block) and no band of record for member 1;
        the C cell carries the NOT-APPLIED note (the withheld reading outranks); the withheld MA is never listed as uncalibrated."""
        g, _ = self.es({"SA": dict(self.WIDE), "MS": dict(self.WIDE), "MA": dict(self.WITHHELD), "C": dict(self.UNCAL)},
                       source=1, not_applied_types=["MA"],
                       sources={"1": {"block_C": {"MA": dict(self.WITHHELD), "C": dict(self.UNCAL)}, "not_applied_types": ["MA"]},
                                "2": {"block_C": {"C": dict(self.WITHHELD)}}})
        for m in ("1", "2"):
            self.assertEqual(g["per_member"][m]["grade"]["band"]["MA_sharp"].get("band_note"), gc.BAND_NOT_APPLIED, m)
        self.assertEqual(g["per_member"]["2"]["grade"]["band"]["C"].get("band_note"), gc.BAND_NOT_APPLIED)
        b1 = g["per_member"]["1"]["grade"]["band"]["C"]
        self.assertEqual((b1["band"], b1["in"], b1.get("band_note")), (None, None, gc.BAND_UNCALIBRATED))
        self.assertEqual(g["cells"]["C"].get("band_note"), gc.BAND_NOT_APPLIED)
        self.assertIsNone(g["cells"]["C"]["in_band"])
        self.assertEqual(g.get("band_not_applied_types"), ["C", "MA"])
        self.assertEqual(g.get("band_uncalibrated_types"), ["C"])
        self.assertEqual(g["band"], {"SA": [-9.0, 9.0], "MS": [-9.0, 9.0]})

    def test_maxwell_uncalibrated_rows(self):
        """Maxwell (the bands v6 form of every Maxwell-family report: MA and C uncalibrated), x present for MA_sharp and C: rc 0;
        MA_sharp and the direct C cell read no band of record; the static-limit C cell reads band null, in null."""
        freqs = [5.2, 5.7, 6.2]
        p = {1: 1.0e-4, 2: 2.0e-4, 3: 1.0e-5}
        e_norm, c_s = 1.0e-12, 2.0e-13
        v2 = {F: 2.0 * e_norm / (c_s * (1.0 + 0.006 * F * F)) for F in freqs}
        run = SyntheticWindows.synthetic_mx_run(self, os.path.join(self.tmp, "mx"), freqs, {F: dict(p) for F in freqs}, v2)
        values = os.path.join(self.tmp, "ref.json")
        with open(values, "w") as handle:
            json.dump({"members": {str(F): {"SA_p": p[1], "MS_p": p[2], "MA_p": p[3], "MA_sharp_p": p[3] * (1.0 + 0.5 * 0.0678),
                                            "E_elec_J": e_norm, "C_eff_F": c_s * (1.0 + 0.006 * F * F)} for F in freqs}}, handle)
        block_c = {"SA": dict(self.WIDE), "MS": dict(self.WIDE), "MA": dict(self.UNCAL), "C": dict(self.UNCAL)}
        base = ["--form", "maxwell", "--device", run, "--reference-values", values]
        g, stdout = self.main(base + ["--c-form", "direct"], allowed_band_report(block_c))
        members = [str(F) for F in freqs]
        self.assert_no_band_of_record(g, "MA_sharp", members)
        self.assert_no_band_of_record(g, "C", members)
        self.assertIs(g["cells"]["SA"]["in_band"], True)
        self.assertEqual(g["band"], {"SA": [-9.0, 9.0], "MS": [-9.0, 9.0]})
        self.assertEqual(g.get("band_uncalibrated_types"), ["C", "MA"])
        self.assertIn("MA_sharp", stdout)
        sl, _ = self.main(base + ["--c-form", "static-limit"], allowed_band_report(block_c))
        self.assertEqual((sl["cells"]["C"]["band"], sl["cells"]["C"]["in_band"]), (None, None))
        self.assertEqual(sl.get("band_uncalibrated_types"), ["C", "MA"])

    def test_report_without_an_uncalibrated_row_writes_no_new_key(self):
        """Every row with ends (or withheld): no band_uncalibrated_types key and no uncalibrated note anywhere in the grade JSON."""
        g, _ = self.es({"SA": dict(self.WIDE), "MS": dict(self.WIDE), "MA": dict(self.WITHHELD), "C": dict(self.WIDE)},
                       not_applied_types=["MA"])
        self.assertNotIn("band_uncalibrated_types", g)
        self.assertNotIn(gc.BAND_UNCALIBRATED, json.dumps(g))
        self.assertEqual(g["band"], {"SA": [-9.0, 9.0], "MS": [-9.0, 9.0], "C": [-9.0, 9.0]})


if __name__ == "__main__":
    unittest.main()
