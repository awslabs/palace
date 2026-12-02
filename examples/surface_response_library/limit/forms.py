# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The limit forms of a library and the extrapolation to the sharp limit (spec S2.6, S2.7).

ONE stamped limit form per library, for 2D sections and 3D models alike (P10AE-R7); the
number of corner levels is the USER's choice after the rebuild's pilot, so every form is
buildable by this one code:
  NONE          one to three levels; the finest level's value, no tail (not the sharp limit
                that S2.6 asks for).
  FAMILY-TAIL   one to three levels; the finest level's value times (1 + the family's tail
                per type), the tail measured on one model of the family at that level and at
                its half (libcorner's way (a)).
  THEORY        two levels h, h / 2: entry by entry Q_(h/2) + (Q_(h/2) - Q_h) / (2^a - 1),
                a the type's rate from the profile (exponents.py).
  THEORY+CHECK  three levels h, h / 2, h / 4: the finer pair (h / 2, h / 4) is served; the
                (h, h / 2) limit is kept for the third-level check (check.py).
Levels are in um, from the coarsest, each the half of the one before. A type with no
singular point left (rate None) is served at the finest level under every form. Domain
matrices are not extrapolated: the finest level's is served. An entry stamped with another
form than its library's is refused at publish (cause STAMP: stamps.refuse_other_library).
"""

from dataclasses import dataclass

from .stamps import StampRefused

FORMS = ("NONE", "FAMILY-TAIL", "THEORY", "THEORY+CHECK")
LEVEL_COUNTS = {
    "NONE": (1, 2, 3),
    "FAMILY-TAIL": (1, 2, 3),
    "THEORY": (2,),
    "THEORY+CHECK": (3,),
}
HALF_TOLERANCE = 1e-9


def check_levels(form, levels_um):
    """The levels a form takes: their count, and each the half of the one before."""
    if form not in FORMS:
        raise StampRefused("LimitForm must be one of %s, got %r" % (FORMS, form))
    levels = [float(h) for h in levels_um]
    if len(levels) not in LEVEL_COUNTS[form]:
        raise ValueError(
            "the form %s takes %s levels, got %r" % (form, LEVEL_COUNTS[form], levels)
        )
    if not all(h > 0.0 for h in levels):
        raise ValueError("levels must be positive, got %r" % levels)
    for coarse, fine in zip(levels, levels[1:]):
        if abs(coarse - 2.0 * fine) > HALF_TOLERANCE * coarse:
            raise ValueError(
                "each level must be the half of the one before, got %r" % levels
            )
    return levels


def extrapolate(q_h, q_h2, a):
    """S2.6 entry by entry: Q_(h/2) + (Q_(h/2) - Q_h) / (2^a - 1) (arrays or numbers)."""
    return q_h2 + (q_h2 - q_h) / (2.0**a - 1.0)


@dataclass(frozen=True)
class FamilyTail:
    """The tail per type measured on one model of a family at level_um and its half."""

    level_um: float
    tails: dict


def family_tail(level_um, e_h, e_h2, rates):
    """The family's tail per type: limit(e_h, e_h2) / e_h - 1 (0 for a converged type)."""
    tails = {}
    for t, rate in rates.items():
        tails[t] = (
            0.0
            if rate is None
            else float(extrapolate(e_h[t], e_h2[t], rate) / e_h[t] - 1.0)
        )
    return FamilyTail(float(level_um), tails)


def serve(form, levels_um, q_by_level, rates, family=None):
    """{type: the served Q} of one entry under the library's form.

    q_by_level maps each level (um, as in levels_um) to {type: Q}; rates maps each type to
    its rate or None; family is the FamilyTail of the FAMILY-TAIL form."""
    levels = check_levels(form, levels_um)
    finest = q_by_level[levels[-1]]
    if form == "FAMILY-TAIL":
        if family is None or family.level_um != levels[-1]:
            raise StampRefused(
                "FAMILY-TAIL needs the family's tail at the served level %r um, got %r"
                % (levels[-1], None if family is None else family.level_um)
            )
    served = {}
    for t, rate in rates.items():
        if rate is None or form == "NONE":
            served[t] = finest[t]
        elif form == "FAMILY-TAIL":
            served[t] = finest[t] * (1.0 + family.tails[t])
        else:
            coarse, fine = levels[-2], levels[-1]
            served[t] = extrapolate(q_by_level[coarse][t], q_by_level[fine][t], rate)
    return served


# Palace's surface-response-matrix.csv: the row key and the Q columns that are extrapolated.
KEY_COLUMNS = ("interface", "edge", "R (m)", "basis_i", "basis_j")
Q_COLUMNS = (
    "Q_ij (J)",
    "Q_ij normal (J)",
    "Q_ij tangential (J)",
    "Q_total_ij (J)",
    "Q_total_ij normal (J)",
    "Q_total_ij tangential (J)",
)


def interface_types(config):
    """{interface index: type} of a Palace configuration's Dielectric postprocessing."""
    entries = config["Boundaries"]["Postprocessing"]["Dielectric"]
    return {int(e["Index"]): e["Type"] for e in entries}


def read_surface_csv(path):
    """(header fields, {row key: row fields}) of a surface-response-matrix.csv."""
    with open(path) as f:
        lines = f.read().splitlines()
    header = lines[0].split(",")
    names = [h.strip() for h in header]
    at = [names.index(k) for k in KEY_COLUMNS]
    rows = {}
    for line in lines[1:]:
        fields = line.split(",")
        key = tuple(round(float(fields[k]), 12) for k in at)
        if key in rows:
            raise ValueError("%s: the row key %r occurs twice" % (path, key))
        rows[key] = fields
    return header, rows


def extrapolate_surface_csv(coarse_path, fine_path, out_path, types, rates):
    """Write the limit of two levels' surface-response-matrix.csv files, row by row.

    types maps each interface index to its type (interface_types); every Q column of a row
    is extrapolated with its type's rate (a converged type keeps the fine value); the other
    fields, the row order and the layout are the fine file's. A Q column missing from the six
    Palace writes, or a Q_ column of another name, is refused by name (ValueError)."""
    hc, coarse = read_surface_csv(coarse_path)
    hf, fine = read_surface_csv(fine_path)
    if [h.strip() for h in hc] != [h.strip() for h in hf] or set(coarse) != set(fine):
        raise ValueError(
            "the two levels do not share their columns and rows (basis, edges, R)"
        )
    names = [h.strip() for h in hf]
    missing = [k for k in Q_COLUMNS if k not in names]
    unknown = [k for k in names if k.startswith("Q_") and k not in Q_COLUMNS]
    if missing or unknown:
        raise ValueError(
            "%s: the Q columns missing %s, unknown %s (Palace writes %s)"
            % (fine_path, missing, unknown, list(Q_COLUMNS))
        )
    q_at = [names.index(k) for k in Q_COLUMNS]
    out = [",".join(hf)]
    for key, fields in fine.items():
        rate = rates[types[int(key[0])]]
        fields = list(fields)
        if rate is not None:
            for j in q_at:
                q = extrapolate(float(coarse[key][j]), float(fields[j]), rate)
                fields[j] = ("%+.12e" % q).rjust(len(fields[j]))
        out.append(",".join(fields))
    with open(out_path, "w") as f:
        f.write("\n".join(out) + "\n")
    return len(fine)
