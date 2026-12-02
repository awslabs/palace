# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""limit/check.py: the third-level check per drive and summed, against stored readings."""

import json
import math
import unittest
from pathlib import Path

import numpy as np

from limit import check

FIXTURES = Path(__file__).resolve().parent / "fixtures"
LIBCORNER_RATES = {"SA": 0.4486, "MS": 0.7431, "MA": 1.0 / 3.0}  # libcorner buildcheck.py
LANE_BUILDER_RATES = {"SA": 0.449, "MS": 0.743, "MA": 1.0 / 3.0}  # bld-section, bld-cut
WRONG2 = (0.2, 0.3, 0.6, 0.75, 1.0)
WRONG3 = (0.2, 0.3, 1.0 / 3.0, 0.6, 0.7431, 0.75, 1.0)


def load(name):
    return json.loads((FIXTURES / name).read_text())


def libcorner_row(E, a, bar):
    """buildcheck.py's record of one scalar ladder, from limit/check.py's clauses."""
    c = {k: v[0] for k, v in check.clauses(*E, a).items()}
    fit = not math.isnan(c["a_free"])
    i = 100 * c["i"] if fit else math.inf
    return {
        "tail_th_pct": 100 * (c["L_theory"] / E[0] - 1),
        "tail_free_pct": 100 * (c["L_free"] / E[0] - 1) if fit else None,
        "a_free": c["a_free"] if fit else None,
        "i_pct": i,
        "ii_pct": 100 * c["ii"],
        "error_pct": i + 100 * c["ii"],
        "pass": bool(c["i"] <= bar and c["ii"] <= bar),
    }


def series2d():
    d = load("libcorner-c2-trace2d-ladder.json")
    keys = (("4", "lc4"), ("2", "lc2"), ("1", "lc1"), ("0.5", "lc0p5"))
    return {lev: {t: sum(d[k][t].values()) for t in LIBCORNER_RATES} for lev, k in keys}


class FormulaTest(unittest.TestCase):
    def ladder(self, a, n=3, limit=1.0, c=0.02):
        return [np.array([limit - c * 2.0 ** (-a * k)] * n) for k in range(3)]

    def test_a_planted_asymptotic_ladder_passes_with_its_own_rate(self):
        r = check.check_type(*self.ladder(0.4486), 0.4486, 1e-3)
        self.assertTrue(r["pass"])
        self.assertEqual(r["per_drive_passed"], 3)
        self.assertAlmostEqual(r["summed"]["a_free"], 0.4486, delta=1e-9)
        self.assertAlmostEqual(r["summed"]["L_free"], 3.0, delta=1e-12)
        self.assertLess(r["error"], 1e-12)

    def test_a_wrong_rate_fails_clause_i(self):
        r = check.check_type(*self.ladder(0.36), 0.4486, 1e-3)
        self.assertFalse(r["pass"])
        self.assertGreater(r["summed"]["i"], 1e-3)

    def test_no_free_fit_fails_clause_i(self):
        for E in ([1.0, 1.1, 1.3], [1.0, 1.1, 1.1], [1.0, 1.1, 1.05]):
            with self.subTest(E=E):
                r = check.check_type(*[np.array([x]) for x in E], 0.4486, 1e-2)
                self.assertIsNone(r["summed"]["a_free"])
                self.assertIsNone(r["summed"]["i"])
                self.assertFalse(r["pass"])

    def test_the_verdict_is_the_summed_forms(self):
        """Two drives off the asymptote in opposite senses: each fails, their sum passes."""
        e = self.ladder(0.4486, n=2)
        e[1] = e[1] + np.array([+1e-3, -1e-3])
        r = check.check_type(*e, 0.4486, 1e-3)
        self.assertEqual(r["per_drive_passed"], 0)
        self.assertTrue(r["pass"])

    def test_a_converged_type_has_no_check(self):
        r = check.check_type(*self.ladder(0.4486), None, 1e-3)
        self.assertEqual((r["state"], r["pass"]), ("CONVERGED", None))

    def test_the_bars_of_s2_7(self):
        self.assertEqual(check.BARS["2D"], {"SA": 1e-3, "MS": 1e-3, "MA": 1e-2})
        self.assertEqual(check.BARS["3D"], {"SA": 5e-3, "MS": 5e-3, "MA": 1e-2})
        e = {t: self.ladder(0.5) for t in ("SA", "MS", "MA")}
        got = check.check_model("3D", e, {"SA": 0.5, "MS": 0.5, "MA": 0.5})
        self.assertEqual({t: r["bar"] for t, r in got.items()}, check.BARS["3D"])
        self.assertEqual(json.loads(json.dumps(got)), got)


class LibcornerTest(unittest.TestCase):
    """T-D: libcorner's R4 rows (runs/r2/buildcheck.json, r3/buildcheck3.json) to 1e-12."""

    def same(self, got, want):
        for k, v in want.items():
            if k.startswith("wrong_a") or k == "E_J":
                continue
            with self.subTest(k=k):
                if isinstance(v, bool) or v is None:
                    self.assertEqual(got[k], v)
                else:
                    self.assertAlmostEqual(got[k], v, delta=1e-12 * max(1.0, abs(v)))

    def test_round_2_rows_and_their_wrong_exponents(self):
        want = load("libcorner-r2-buildcheck.json")
        s2 = series2d()
        for name, levs in (
            ("lc 2/1/0.5 nm", ("2", "1", "0.5")),
            ("lc 4/2/1 nm", ("4", "2", "1")),
        ):
            rows = want["isolated-edge (2D, P4) %s" % name]
            for t, a in LIBCORNER_RATES.items():
                E = [s2[x][t] for x in levs]
                bar = check.BARS["2D"][t]
                with self.subTest(name=name, t=t):
                    self.same(libcorner_row(E, a, bar), rows[t])
                    wrong = {str(w): libcorner_row(E, w, bar)["pass"] for w in WRONG2}
                    self.assertEqual(wrong, rows[t]["wrong_a"])

    def test_round_3_cluster_rows_2d_rows_and_the_positive_control(self):
        want = load("libcorner-r3-buildcheck3.json")
        for key, row in want["cluster"].items():
            t = key.split()[-1]
            with self.subTest(key=key):
                self.same(
                    libcorner_row(row["E_J"], LIBCORNER_RATES[t], check.BARS["3D"][t]), row
                )
        s2 = series2d()
        for key, row in want["rows"].items():
            if not key.startswith("isolated-edge 2D"):
                continue
            t, levs = key.split()[-1], key.split()[3].split("/")
            E = [s2[x][t] for x in levs]
            bar, a = check.BARS["2D"][t], LIBCORNER_RATES[t]
            passing = [
                "%.4g" % w
                for w in WRONG3
                if abs(w - a) > 1e-3 and libcorner_row(E, w, bar)["pass"]
            ]
            with self.subTest(key=key):
                self.same(libcorner_row(E, a, bar), row)
                self.assertEqual(passing, row["wrong_a_passing"])
        controls = {}
        for ref, f in (("D3-prime", "d3p"), ("pocket", "pkt"), ("D3-prime", "b2d3p")):
            d = load("libcorner-r2-piece-%s-O3.json" % f)
            for box in d:
                if f.startswith("b2") and box != "B2-L2":
                    continue
                E = d[box]["SA"]["piece_J"]
                controls["%s O3 %s SA" % (ref, box)] = libcorner_row(E, 0.4486, 5e-3)
        self.assertEqual(sorted(controls), sorted(want["positive_control"]))
        for key, row in want["positive_control"].items():
            with self.subTest(key=key):
                self.same(controls[key], row)
                self.assertTrue(controls[key]["pass"])


class BldSectionTest(unittest.TestCase):
    """T-D: bld-section's R4 on the flat-r4 stations' device traces (r4-flat, r4-third).

    The lane tool divides (i) by |L_free| and (ii) by |L_theory_fine|; limit/ divides both
    by |L_theory| (buildcheck.py's form): the values compare to 1e-12, the verdicts equal.
    """

    def test_the_four_stations(self):
        want = dict(load("bldsection-r4-flat.json"), **load("bldsection-r4-third.json"))
        self.assertEqual(len(want), 4)
        counts = {}
        for name, row in want.items():
            rec = load("flatr4-%s-record.json" % name)
            for t, a in LANE_BUILDER_RATES.items():
                for kind in ("direct", "library"):
                    e = rec["device"][t][kind]
                    c = check.check_type(
                        e["2nm"], e["1nm"], e["0.5nm"], a, check.BARS["2D"][t]
                    )
                    w = row["r4"]["%s %s" % (t, kind)]
                    s = c["summed"]
                    with self.subTest(name=name, t=t, kind=kind):
                        self.assertAlmostEqual(s["a_free"], w["a_free"], delta=1e-12)
                        vs = s["L_free"] / s["L_theory"] - 1
                        self.assertAlmostEqual(vs, w["free_vs_theory"], delta=1e-12)
                        self.assertEqual(s["i"] <= c["bar"], w["i"])
                        self.assertEqual(s["ii"] <= c["bar"], w["ii"])
                        self.assertEqual(c["pass"], w["pass"])
                    if name in load("bldsection-r4-flat.json"):
                        counts[(t, kind)] = counts.get((t, kind), 0) + int(c["pass"])
        for kind in ("direct", "library"):
            self.assertEqual([counts[(t, kind)] for t in ("SA", "MS", "MA")], [0, 3, 0])


class BldCutTest(unittest.TestCase):
    """T-E: bld-cut's R4 readings of 8 models (ANALYSIS-f3.json r4) from drives' energies.

    The summed spread of the lane tool is relative to the finer pair's limit; it is re-made
    here from limit/'s two limits. Per drive no model passes in all three types; the summed
    pairs agree within 0.13 / 0.23 / 0.58 % (SA / MS / MA)."""

    def test_the_eight_models(self):
        want = load("bldcut-ANALYSIS-f3.json")["r4"]
        energies = load("bldcut-energies-f3.json")
        self.assertEqual(len(energies), 8)
        spread = {t: 0.0 for t in LANE_BUILDER_RATES}
        passed = {}
        for key, model in energies.items():
            for t, a in LANE_BUILDER_RATES.items():
                E1, E2, E4 = (np.array(x) for x in model["E"][t])
                c = check.check_type(E1, E2, E4, a, check.BARS["3D"][t])
                w, per, s = want[key][t], c["per_drive"], c["summed"]
                with self.subTest(key=key, t=t):
                    i = [math.inf if x is None else x for x in per["i"]]
                    self.assertAlmostEqual(max(i), w["i_worst"], delta=1e-12)
                    self.assertAlmostEqual(max(per["ii"]), w["ii_worst"], delta=1e-12)
                    got_a = [x for x in per["a_free"]]
                    for x, y in zip(got_a, w["a_free"]):
                        if y is None or math.isnan(y):
                            self.assertIsNone(x)
                        else:
                            self.assertAlmostEqual(x, y, delta=1e-12)
                    self.assertEqual(all(c["per_drive_pass"]), w["pass"])
                    passed[key] = passed.get(key, True) and w["pass"]
                    l12, l24 = np.array(per["L_theory"]), np.array(per["L_theory_fine"])
                    tail = float(np.max(np.abs(l12 - E2) / np.abs(l12))) * 100
                    self.assertAlmostEqual(tail, w["tail_pct"], delta=1e-10)
                    ws, s4 = w["sum"], float(E4.sum())
                    self.assertAlmostEqual(
                        s["L_theory"] / s4 - 1, ws["L12_over_Er4"], delta=1e-12
                    )
                    self.assertAlmostEqual(
                        s["L_theory_fine"] / s4 - 1, ws["L24_over_Er4"], delta=1e-12
                    )
                    sp = abs(s["L_theory_fine"] - s["L_theory"]) / abs(s["L_theory_fine"])
                    self.assertAlmostEqual(sp, ws["spread"], delta=1e-12)
                    if ws["a_free"] is not None and ws["a_free"] > 0:
                        self.assertAlmostEqual(s["a_free"], ws["a_free"], delta=1e-12)
                    spread[t] = max(spread[t], sp)
        self.assertEqual(
            [round(100 * spread[t], 2) for t in ("SA", "MS", "MA")], [0.13, 0.23, 0.58]
        )
        self.assertEqual(
            sum(passed.values()), 0
        )  # per drive no model passes in all three types


if __name__ == "__main__":
    unittest.main()
