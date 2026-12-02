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


def check_model(dimension, energies, rates):
    """{type: record} of one model; energies: {type: (E_h, E_h/2, E_h/4) over drives}."""
    bars = BARS[dimension]
    return {t: check_type(*energies[t], rates[t], bars[t]) for t in energies}
