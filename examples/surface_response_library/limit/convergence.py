# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The convergence record of a model, 2D and 3D (spec S2.12; R-MESH; P10AE-R13, R15).

ON the served quantity, the thick owned-cell energy per interface type of the model's probe
drives: before any device solve (decision 2393) the stored basis's drives EACH and their SUM
with unit weights (the sum of their energies). AT three orders p - 1, p, p + 1 on the FINEST
corner level, plus the h / 2 step: order p at the next coarser level, the limit form's own
pair (no extra solve). Per probe:
  delta   |E_(p+1) - E_p| / |E_(p+1)|
  r       |E_(p+1) - E_p| / |E_p - E_(p-1)|, stored raw (R-MESH's cap of r at the corner's
          analytic ratio is not in S2.12's words: the spec lane's)
  b_conv  delta r / (1 - r), infinite for r >= 1
  h_move  |E_p(coarser level) - E_p| / |E_(p+1)|, recorded beside them
and the probe is REFUSED where r > 0.8 or b_conv > eps_conv. A type's verdict is its summed
form's. THE GRADED TYPES ARE SA AND MS (P10AE-R15, version 1): the refusal and the one
automatic retry are taken on them only; MA's delta, r and b_conv are computed, recorded and
stamped on every entry (MA is reported, never graded), never a refusal or a retry by
themselves. eps_conv is a stamped parameter, 1 % until E6's twins set it (provisional).
A model whose graded types pass is BUILT; one that fails a graded type takes THE ONE
AUTOMATIC RETRY (every leg rebuilt with the corner level and the near-edge growth halved);
failing again it is NOT BUILT with the cause CONVERGENCE. The served value stays the
library's stamped limit form at order p (S2.6); the orders p - 1 and p + 1 are the record.
"""

import math

import numpy as np

from .profile import INTERFACE_TYPES

GRADED_TYPES = ("SA", "MS")
EPS_CONV = 0.01
R_MAX = 0.8
CAUSE = "CONVERGENCE"


def refused(r, b_conv, eps_conv):
    """S2.12's refusal of each probe: r above R_MAX or b_conv above eps_conv."""
    return (np.asarray(r) > R_MAX) | (np.asarray(b_conv) > eps_conv)


def probe_record(e_lo, e_p, e_hi, e_p_coarse, eps_conv):
    """The record over probes (arrays, or one summed probe) of orders p - 1, p, p + 1 at the
    finest level and order p at the coarser level."""
    e_lo, e_p, e_hi, e_c = (
        np.atleast_1d(np.asarray(x, dtype=float)) for x in (e_lo, e_p, e_hi, e_p_coarse)
    )
    den = np.where(np.abs(e_hi) > 0, np.abs(e_hi), 1.0)
    d_hi, d_lo = np.abs(e_hi - e_p), np.abs(e_p - e_lo)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(
            d_lo > 0, d_hi / np.where(d_lo > 0, d_lo, 1.0), np.where(d_hi > 0, np.inf, 0.0)
        )
        b = np.where(r < 1, (d_hi / den) * r / (1 - np.minimum(r, 0.999999)), np.inf)
    out = refused(r, b, eps_conv)
    return {
        "delta": (d_hi / den).tolist(),
        "r": r.tolist(),
        "b_conv": b.tolist(),
        "h_move": (np.abs(e_p - e_c) / den).tolist(),
        "refused": out.tolist(),
        "n_refused": int(out.sum()),
        "n": int(out.size),
    }


def type_record(e_lo, e_p, e_hi, e_p_coarse, eps_conv):
    """One type: per drive and summed; converged = the summed probe is not refused."""
    summed = probe_record(
        *(np.sum(np.asarray(x, dtype=float)) for x in (e_lo, e_p, e_hi, e_p_coarse)),
        eps_conv
    )
    return {
        "per_drive": probe_record(e_lo, e_p, e_hi, e_p_coarse, eps_conv),
        "summed": summed,
        "converged": not summed["refused"][0],
    }


def model_record(energies, order, finest_um, coarse_um, eps_conv=EPS_CONV):
    """The record of one model; energies maps each type to its four arrays over drives:
    orders order - 1, order, order + 1 at finest_um and order at coarse_um (coarse_um =
    2 finest_um: the limit form's pair)."""
    if sorted(energies) != sorted(INTERFACE_TYPES):
        raise ValueError(
            "the record needs %s, got %s" % (INTERFACE_TYPES, sorted(energies))
        )
    if not (eps_conv > 0.0 and math.isfinite(eps_conv)):
        raise ValueError("eps_conv must be a positive number, got %r" % eps_conv)
    if not abs(coarse_um - 2.0 * finest_um) <= 1e-9 * coarse_um:
        raise ValueError(
            "the h / 2 step needs coarse_um = 2 finest_um, got %r" % [coarse_um, finest_um]
        )
    types = {t: type_record(*energies[t], eps_conv) for t in INTERFACE_TYPES}
    return {
        "orders": [order - 1, order, order + 1],
        "finest_um": float(finest_um),
        "coarse_um": float(coarse_um),
        "eps_conv": float(eps_conv),
        "r_max": R_MAX,
        "graded_types": list(GRADED_TYPES),
        "types": types,
        "refused_types": [t for t in GRADED_TYPES if not types[t]["converged"]],
        "not_converged_ungraded": [
            t
            for t in INTERFACE_TYPES
            if t not in GRADED_TYPES and not types[t]["converged"]
        ],
    }


def decide(record, attempt):
    """(state, cause) of a model after its build attempt 0 or its one retry (attempt 1)."""
    if attempt not in (0, 1):
        raise ValueError(
            "a model has one build and one automatic retry, got attempt %r" % attempt
        )
    if not record["refused_types"]:
        return "BUILT", None
    return ("RETRY", None) if attempt == 0 else ("NOT BUILT", CAUSE)


def retry_levels(levels_um):
    """The retry's corner levels, halved (the mesher halves its near-edge growth)."""
    return [float(h) / 2.0 for h in levels_um]
