# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The third-level check of a model's limit (spec S2.7; MODEL-PROBLEM-RULE R4; P10AE-R8).

Three corner levels h, h / 2, h / 4 of one model, per interface type, before any device
solve (decision 2393): on the stored basis's drives EACH and on their SUM with unit weights
(the sum of the drives' energies). With the type's rate a (exponents.py):
  L_theory       = limit(E_h, E_h/2), the (h, h / 2) limit
  L_theory_fine  = limit(E_h/2, E_h/4)
  a_free         = log2((E_h/2 - E_h) / (E_h/4 - E_h/2)) where the steps shrink in one
                   direction (their ratio above 1)
  L_free         = E_h/4 + (E_h/4 - E_h/2) / (2^a_free - 1)
  (i)  |L_free - L_theory| / |L_theory| <= bar (no free fit = a fail of (i))
  (ii) |L_theory_fine - L_theory| / |L_theory| <= bar
Bars (S2.7): 2D SA and MS 0.1 %, MA 1 %; 3D SA and MS 0.5 %, MA 1 %. The per-model error is
(i) + (ii). Both forms are recorded; THE VERDICT OF A TYPE IS THE SUMMED FORM'S (P10AE-R8).
The check refuses nothing at build time: S2.7 gives a failing family one more level before
release. A type with no singular point left (rate None) has no check (state CONVERGED).
MA'S CHECK BY THE TWO-TERM FORM (NL-R8; the nested-levels lane): MA touches two singular lines (the top corner in air,
a = 1/3; the triple line, a = 0.743 at the profile of record), both from exponents.two_term_rates of the profile. Given
them, the check solves E(h) = L + c1 h^a1 + c2 h^a2 through the three levels (three unknowns) and REPORTS the bias of
the stored two-level value limit(E_h, E_h/2) at a1 against that L (state REPORTED, no verdict: it fails nothing, as MA
is reported and never graded, P10AE-R15); the stored value is unchanged. SA and MS keep the clauses above; a type of
one line left (a rounded top) keeps them too.
"""

import math

import numpy as np

from .forms import extrapolate

BARS = {
    "2D": {"SA": 1e-3, "MS": 1e-3, "MA": 1e-2},
    "3D": {"SA": 5e-3, "MS": 5e-3, "MA": 1e-2},
}


def clauses(e_h, e_h2, e_h4, rate):
    """The check's quantities on arrays of drives (or one summed drive), as numpy arrays."""
    e_h, e_h2, e_h4 = (np.atleast_1d(np.asarray(x, dtype=float)) for x in (e_h, e_h2, e_h4))
    d1, d2 = e_h2 - e_h, e_h4 - e_h2
    l12, l24 = extrapolate(e_h, e_h2, rate), extrapolate(e_h2, e_h4, rate)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(d2 != 0.0, d1 / np.where(d2 != 0.0, d2, 1.0), np.nan)
        fit = ratio > 1.0
        a_free = np.where(fit, np.log2(np.where(fit, ratio, 2.0)), np.nan)
        l_free = np.where(fit, e_h4 + d2 / (2.0**a_free - 1.0), np.nan)
        i = np.where(fit, np.abs(l_free - l12) / np.abs(l12), np.inf)
        ii = np.abs(l24 - l12) / np.abs(l12)
    return {
        "L_theory": l12,
        "L_theory_fine": l24,
        "a_free": a_free,
        "L_free": l_free,
        "i": i,
        "ii": ii,
    }


def _plain(x):
    """A JSON-safe float: None for a value that is not finite (no free fit)."""
    x = float(x)
    return x if math.isfinite(x) else None


def check_type(e_h, e_h2, e_h4, rate, bar):
    """The record of one type: per drive and summed; the verdict by the summed form."""
    if rate is None:
        return {"state": "CONVERGED", "rate": None, "bar": bar, "pass": None}
    per = clauses(e_h, e_h2, e_h4, rate)
    passes = (per["i"] <= bar) & (per["ii"] <= bar)
    summed = clauses(np.sum(e_h), np.sum(e_h2), np.sum(e_h4), rate)
    s_pass = bool(summed["i"][0] <= bar and summed["ii"][0] <= bar)
    return {
        "state": "CHECKED",
        "rate": rate,
        "bar": bar,
        "per_drive": {k: [_plain(x) for x in v] for k, v in per.items()},
        "per_drive_pass": [bool(x) for x in passes],
        "per_drive_passed": int(np.sum(passes)),
        "n": int(passes.size),
        "summed": {k: _plain(v[0]) for k, v in summed.items()},
        "error": _plain(summed["i"][0] + summed["ii"][0]),
        "pass": s_pass,
    }


def two_term_limit(e_h, e_h2, e_h4, a1, a2):
    """L of E(h) = L + c1 h^a1 + c2 h^a2 through the levels h, h / 2, h / 4 (three unknowns, three levels), as an array."""
    h = np.array([1.0, 0.5, 0.25])
    w = np.linalg.solve(
        np.column_stack([np.ones(3), h**a1, h**a2]).T, np.array([1.0, 0.0, 0.0])
    )
    e = (np.atleast_1d(np.asarray(x, dtype=float)) for x in (e_h, e_h2, e_h4))
    return sum(wk * ek for wk, ek in zip(w, e))


def check_type_two_term(e_h, e_h2, e_h4, rates, bar):
    """NL-R8 (b): the record of a type of two singular lines (RATES (a1, a2), a1 its rate of record): the two-term limit
    per drive and summed, and THE BIAS of the stored two-level value L_theory = limit(E_h, E_h/2) at a1 against it (a
    fraction of |L_two_term|). REPORTED: no verdict, it fails nothing (pass None)."""
    a1, a2 = rates
    out = {}
    for name, x in (
        ("per_drive", (e_h, e_h2, e_h4)),
        ("summed", tuple(np.sum(v) for v in (e_h, e_h2, e_h4))),
    ):
        l2 = np.atleast_1d(
            extrapolate(np.asarray(x[0], float), np.asarray(x[1], float), a1)
        )
        lt = two_term_limit(*x, a1, a2)
        out[name] = {"L_theory": l2, "L_two_term": lt, "bias": (l2 - lt) / np.abs(lt)}
    return {
        "state": "REPORTED",
        "form": "TWO-TERM",
        "rate": a1,
        "rates": [a1, a2],
        "bar": bar,
        "per_drive": {k: [_plain(x) for x in v] for k, v in out["per_drive"].items()},
        "n": int(out["per_drive"]["bias"].size),
        "per_drive_passed": None,
        "summed": {k: _plain(v[0]) for k, v in out["summed"].items()},
        "bias": _plain(out["summed"]["bias"][0]),
        "error": None,
        "pass": None,
    }


def check_model(dimension, energies, rates, two_term=None):
    """{type: record} of one model; energies: {type: (E_h, E_h/2, E_h/4) over drives}; TWO_TERM {type: (a1, a2)}
    (limit.exponents.two_term_rates of the profile: MA's two lines, NL-R8) takes those types' two-term record.
    """
    bars, two_term = BARS[dimension], two_term or {}
    return {
        t: (
            check_type_two_term(*energies[t], two_term[t], bars[t])
            if t in two_term
            else check_type(*energies[t], rates[t], bars[t])
        )
        for t in energies
    }
