# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The stations of the plan (package P10a; rulings P10AE-R26, R27, R28).

The builder places no station: the identification's preflight writes them (package P3b's
typed station list, schema 'p3b-stations-1'); this module reads them, refuses an incomplete
or inconsistent record by name (never repairs one), makes each station's SMP and folds
byte-equal problems by sha before any distance. Until P3b's code lands, from_base13() reads
base 13's SR1 records into the same typed form under the schema 'base13-sr1', with the
fields base 13 holds only; the plan's record names the schema and the fields it read.
"""

import hashlib
import json
import os

import numpy as np

from . import smp as SM

SCHEMA_P3B = "p3b-stations-1"
SCHEMA_B13 = "base13-sr1"
QUANTUM_UM = SM.QUANTUM_UM  # a weight's unit (1 pm): integer sums are exact and order-free
SHEETS = ("own", "fac")
PER_STATION = {  # P3b 11.7: name -> (dtype, trailing shape); the one table of the file form
    "owner_stretch": ("int32", ()),
    "owner_claim": ("int32", ()),
    "owner_kind": ("uint8", ()),
    "chain": ("int32", ()),
    "s": ("float64", ()),
    "s_lo": ("float64", ()),
    "s_hi": ("float64", ()),
    "x": ("float64", (3,)),
    "u": ("float64", (3,)),
    "n_m": ("float64", (3,)),
    "n_z": ("float64", (3,)),
    "kap": ("float64", ()),
    "kR": ("float64", ()),
    "flags": ("uint8", ()),
    "s_ev0": ("float64", ()),
    "s_ev1": ("float64", ()),
    "ev0_kind": ("uint8", ()),
    "ev1_kind": ("uint8", ()),
    "v": ("float64", ()),
    "n_cells": ("int32", ()),
    "fac_h": (
        "float64",
        (),
    ),  # the facing sheet's height; NaN: none (its sign: the frame's)
}
RAGGED = {  # per row of a ragged field: name -> (dtype, trailing shape); offsets <part>_off
    "x": ("float64", (2,)),
    "cond": ("int32", ()),
    "rel": ("uint8", ()),  # 0 SAME (the own conductor), 1 OTHER
    "law": ("uint8", ()),  # 0 PEC, 1 LS sheet
    "rate": ("float64", (2,)),  # the signed rates dx/ds of the interval's two ends
}
DIEL = {
    "seg": ("float64", (4,)),
    "flag": ("uint8", ()),
    "side": ("int8", ()),  # the pocket's side of the segment, a sign along n_m (P3B-R20)
}  # (x0, h0, x1, h1); inside / outline
# diel_rate: the signed rates dx / ds of a dielectric row's two ends, as the metal rows'
# 'rate' (P10AE-R36): read where the file lists it, finite as every float of the file (a
# value not finite is refused by name); not listed: no rate, every step held WALL-NO-RATE
DIEL_RATE = ("float64", (2,))
DIEL_FIELDS = tuple(DIEL) + ("rate",)  # every field of a dielectric row
# THE STATION'S RECORD, written once by the product in its station file (P6's StationSMP;
# P6-R25, R28 (4), R31; P10AE-R32), never a field of P3b's list: all of it or none.
RECORD = {
    "substrate_side": (
        "int8",
        (),
    ),  # -1 | +1: the side (along n_z) of the own sheet's substrate
    "K": ("uint8", ()),  # the product's mode count for the station: 80 | 160
    "K_cause": ("uint8", ()),  # an index of K_CAUSES: NONE iff K = 80
    "K_grow": (
        "float64",
        (),
    ),  # um: the builder's largest wall move the sentence was grown by
}
K_CAUSES = ("NONE", "JUNCTION-GAP", "OTHER-PLANE-METAL", "BOTH", "UNDECIDED")
FLAG_WALL_INSIDE, FLAG_WALL_OUTLINE, FLAG_S_TAPER, FLAG_S_TAPER_NEAR, FLAG_ANCHOR = (
    1,
    2,
    4,
    8,
    16,
)
OWNER_T1, OWNER_3D = 0, 1
WALL_FLAGS = FLAG_WALL_INSIDE | FLAG_WALL_OUTLINE
# P3b 11.7 (e): du/ds = kap n_m, kap > 0 where the metal side is convex
KAP_SIGN = "metal-convex-positive"
B13_HELD = ("chain", "s", "s_lo", "s_hi", "flags", "status", "problem")
B13_NOT_HELD = tuple(
    k for k in PER_STATION if k not in ("chain", "s", "s_lo", "s_hi", "flags")
) + ("content", "rates", "diel")


class StationRefused(ValueError):
    """An incomplete or inconsistent station record, named by its field and station."""

    def __init__(self, field, station, why):
        super().__init__("STATIONS REFUSED %s station %s: %s" % (field, station, why))
        self.field, self.station = field, station


class Stations:
    """The typed station list in memory: schema, header, arrays (by the names of PER_STATION
    and of the ragged parts <part>_off, <part>_<name>) and, under 'base13-sr1', the folded
    problems the content indexes."""

    def __init__(self, schema, header, arrays, problems=None, shas=None):
        self.schema, self.header, self.a = schema, header, arrays
        self.problems, self.shas = problems, shas
        self.n = len(arrays["s"])
        self.bad, self.refused, self.refused_at = np.zeros(self.n, bool), {}, {}

    def weight_quanta(self):
        """each station's cell length in 1-pm quanta (int64)."""
        return np.rint((self.a["s_hi"] - self.a["s_lo"]) / QUANTUM_UM).astype(np.int64)


def array_sha(x):
    """the sha256 of an array's C-order bytes (independent of the .npy header's version)."""
    return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()


def full_set():
    """every array name of 'p3b-stations-1' with its dtype and trailing shape."""
    out = {k: v for k, v in PER_STATION.items()}
    for part in SHEETS:
        out[part + "_off"] = ("int64", ())
        out.update({"%s_%s" % (part, k): v for k, v in RAGGED.items()})
    out["diel_off"] = ("int64", ())
    out.update({"diel_" + k: v for k, v in DIEL.items()})
    return out


def read(path, R, t_R):
    """The preflight's station file (P3b 11.8): <path>/header.json and one .npy a field.
    Every field of the full set is required, with the header's dtype, shape and sha256; the
    schema, the units, R and t equal the builder's. Then check()."""
    with open(os.path.join(path, "header.json")) as f:
        head = json.load(f)
    if head.get("schema") != SCHEMA_P3B:
        raise StationRefused(
            "schema", "-", "%r is not %s" % (head.get("schema"), SCHEMA_P3B)
        )
    for key, want in (("units", "um"), ("R", R), ("t_R", t_R), ("kap_sign", KAP_SIGN)):
        if head.get(key) != want:
            raise StationRefused(
                key, "-", "header says %r, the builder %r" % (head.get(key), want)
            )
    arrays, listed = {}, head.get("arrays", {})
    held = [k for k in RECORD if k in listed]  # the station record: all its fields or none
    if held and len(held) < len(RECORD):
        miss = sorted(set(RECORD) - set(held))
        raise StationRefused(miss[0], "-", "a field of the station record is missing")
    if held and not isinstance(head.get("metal_definition"), str):
        raise StationRefused("metal_definition", "-", "the record's conductors not named")
    rate = [("diel_rate", DIEL_RATE)] if "diel_rate" in listed else []
    extra = [(k, RECORD[k]) for k in held] + rate
    for name, (dtype, tail) in list(full_set().items()) + extra:
        if name not in listed:
            raise StationRefused(name, "-", "a field of the full set is missing")
        x = np.load(os.path.join(path, name + ".npy"), allow_pickle=False)
        got = dict(dtype=str(x.dtype), shape=list(x.shape), sha256=array_sha(x))
        if str(x.dtype) != dtype or tuple(x.shape[1:]) != tail or got != listed[name]:
            raise StationRefused(name, "-", "file %s, header %s" % (got, listed[name]))
        arrays[name] = x
    st = Stations(SCHEMA_P3B, head, arrays)
    check(st, R, t_R)
    return st


TAU = 1e-9  # relative: a unit vector, an orthogonality, the rule's bound


def _row_station(st, name, rows):
    """the stations of a ragged field's rows (by its part's offsets), else the rows."""
    part, _, field = name.partition("_")
    if (part in SHEETS and field in RAGGED) or (part == "diel" and field in DIEL_FIELDS):
        return np.searchsorted(st.a[part + "_off"], rows, side="right") - 1
    return rows


def _require(st, name, bad, why):
    """refuse by name every station where bad holds (a ragged row: its station)."""
    if not np.size(bad):  # a ragged field with no row (no facing sheet in the file)
        return
    bad = np.asarray(bad).reshape(len(bad), -1).any(axis=1)
    if bad.any():
        refuse(st, name, np.unique(_row_station(st, name, np.flatnonzero(bad))), why)


def refuse(st, name, k, why):
    """stations k refused by the field name: no member; counted by field (a station once a
    field), the first named (R26 (2): nothing trusted silently, nothing repaired)."""
    st.bad[k] = True
    mask = st.refused_at.setdefault(name, np.zeros(st.n, bool))
    new = k[~mask[k]]
    mask[k] = True
    got = st.refused.setdefault(name, dict(why=why, stations=0, first=int(k.min())))
    got["stations"], got["first"] = got["stations"] + len(new), min(
        got["first"], int(k.min())
    )


def _check_cells(st):
    """finite values; s within its cell; a positive weight unless an anchor; the cells of a
    stretch share their ends bit for bit (one gap: a loop's wrap), else under 'base13-sr1'
    (no stretch id) the cells of a chain do not overlap."""
    for (
        name,
        x,
    ) in st.a.items():  # NaN means none in wall_rate (the adapter) and fac_h (R40)
        if x.dtype.kind == "f" and name not in ("wall_rate", "fac_h"):
            _require(st, name, ~np.isfinite(x), "a value not finite")
    if "fac_h" in st.a:
        _require(st, "fac_h", np.isinf(st.a["fac_h"]), "a value infinite")
    a = st.a
    anchor = (a["flags"] & FLAG_ANCHOR) > 0
    _require(st, "s", (a["s"] < a["s_lo"]) | (a["s"] > a["s_hi"]), "s outside its cell")
    _require(st, "s_hi", (a["s_hi"] <= a["s_lo"]) & ~anchor, "a cell of no length")
    key = a["owner_stretch"] if st.schema == SCHEMA_P3B else a["chain"]
    k = np.flatnonzero(~anchor)
    k = k[np.lexsort((a["s_lo"][k], key[k]))]
    if len(k) < 2:
        return
    same = key[k][1:] == key[k][:-1]
    hi, lo = a["s_hi"][k][:-1], a["s_lo"][k][1:]
    over = np.zeros(st.n, bool)
    over[k[1:]] = same & (lo < hi)
    _require(st, "s_lo", over, "cells overlap")
    if st.schema != SCHEMA_P3B:
        return
    gap = same & (lo != hi)
    first = np.r_[True, ~same]
    n_gap = np.add.reduceat(np.r_[gap, False].astype(np.int64), np.flatnonzero(first))
    torn = np.isin(key, key[k][np.flatnonzero(first)][n_gap > 1])
    _require(st, "s_lo", torn, "the cells of its stretch do not partition it")


def _check_content(st):
    """the content's ids resolve and the wall flags stand where a dielectric lies in the box
    (under 'base13-sr1': a READ station indexes a problem, a WALL one carries a wall flag).
    """
    a, wall = st.a, (st.a["flags"] & (FLAG_WALL_INSIDE | FLAG_WALL_OUTLINE)) > 0
    if st.schema != SCHEMA_P3B:
        read = a["status"] == 0
        p = a["problem"]
        _require(
            st, "problem", read & ((p < 0) | (p >= len(st.problems))), "no such problem"
        )
        _require(st, "problem", ~read & (p >= 0), "a problem on a station not READ")
        _require(
            st, "flags", (a["status"] == 1) & ~wall, "a WALL station with no wall flag"
        )
        return
    for part in SHEETS + ("diel",):
        off = a[part + "_off"]
        rows = len(a[part + ("_seg" if part == "diel" else "_x")])
        bad = (
            len(off) != st.n + 1
            or off[0] != 0
            or off[-1] != rows
            or (np.diff(off) < 0).any()
        )
        if bad:
            raise StationRefused(part + "_off", "-", "offsets do not index %d rows" % rows)
    if "diel_rate" in a and len(a["diel_rate"]) != len(a["diel_seg"]):
        raise StationRefused("diel_rate", "-", "not one rate pair a dielectric row")
    nc = int(st.header.get("n_conductors", -1))
    for part in SHEETS:
        c = a[part + "_cond"]
        _require(st, part + "_cond", (c < 0) | (c >= nc), "a conductor id beyond %d" % nc)
        _require(st, part + "_rel", a[part + "_rel"] > 1, "a relation not SAME / OTHER")
        _require(st, part + "_law", a[part + "_law"] > 1, "a metal law not PEC / LS")
    _require(
        st, "flags", (np.diff(a["diel_off"]) > 0) & ~wall, "a dielectric with no wall flag"
    )
    _require(st, "diel_side", np.abs(a["diel_side"]) != 1, "a pocket side not -1 / +1")
    R = float(st.header["R"])
    _require(
        st,
        "kR",
        np.abs(a["kR"] - a["kap"] * R) > TAU * np.maximum(1, np.abs(a["kR"])),
        "kR",
    )


def _check_frame_and_rule(st, t_R):
    """the full set only: the frame unit and orthogonal; the cell inside its events; the
    rule v (s_hi - s_lo) / 2 <= t / 8 (P3b 11.2) and every end's rate within v."""
    a, t8 = st.a, t_R * float(st.header["R"]) / 8
    for name in ("u", "n_m", "n_z"):
        _require(
            st,
            name,
            np.abs(np.linalg.norm(a[name], axis=1) - 1) > TAU,
            "not of unit length",
        )
    _require(
        st, "n_m", np.abs((a["u"] * a["n_m"]).sum(axis=1)) > TAU, "not orthogonal to u"
    )
    _require(st, "n_z", np.abs(np.cross(a["u"], a["n_m"]) - a["n_z"]) > TAU, "not u x n_m")
    out = (a["s_ev0"] > a["s_lo"]) | (a["s_hi"] > a["s_ev1"])
    _require(st, "s_ev0", out, "the cell is not between its events")
    _require(
        st, "v", a["v"] * (a["s_hi"] - a["s_lo"]) / 2 > t8 * (1 + TAU), "beyond the rule"
    )
    _require(st, "owner_kind", a["owner_kind"] > OWNER_3D, "an owner kind not T1 / 3D")
    _require(st, "n_cells", a["n_cells"] < 1, "no cell")
    for part in SHEETS:
        off, r = a[part + "_off"], np.abs(a[part + "_rate"]).max(axis=1, initial=0)
        vmax = np.zeros(st.n)
        np.maximum.at(vmax, np.repeat(np.arange(st.n), np.diff(off)), r)
        _require(st, part + "_rate", vmax > a["v"] * (1 + TAU), "a rate above v")


def check(st, R, t_R):
    """every held field as P3b 11.9 words it; the frame and the rule for the full set."""
    if float(st.header["R"]) != R:
        raise StationRefused("R", "-", "header %r, the builder %r" % (st.header["R"], R))
    _check_cells(st)
    _check_content(st)
    if st.schema == SCHEMA_P3B:
        _check_frame_and_rule(st, t_R)
    if "K" in st.a:
        _check_record(st)


def _check_record(st):
    """the station record's domain (the page's B and A rows): a side -1 or +1; K 80 or 160,
    160 exactly when its cause is not NONE; K_grow a finite length >= 0."""
    a = st.a
    _require(st, "substrate_side", np.abs(a["substrate_side"]) != 1, "a side not -1 / +1")
    k, c = a["K"].astype(np.int64), a["K_cause"].astype(np.int64)
    bad = ((k != 80) & (k != 160)) | (c >= len(K_CAUSES)) | ((k == 160) != (c != 0))
    _require(st, "K", bad, "K not 80 / 160, or 160 not exactly with a cause")
    g = a["K_grow"]
    _require(st, "K_grow", ~np.isfinite(g) | (g < 0), "K_grow not a finite length >= 0")


def record(st, k):
    """station k's record (P10AE-R32) as the store takes it, its source the file's schema;
    None where the file holds none (base 13's records hold none: P10AE-R28)."""
    if "K" not in st.a:
        return None
    a = st.a
    return dict(
        source=st.schema,
        substrate_side=int(a["substrate_side"][k]),
        K=int(a["K"][k]),
        K_cause=K_CAUSES[int(a["K_cause"][k])],
        K_grow=float(a["K_grow"][k]),
        metal_definition=st.header["metal_definition"],  # T2: the one definition of metal
    )


def file_sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def from_base13(json_path, npz_path, wall_rates=None):
    """THE ADAPTER (ruling P10AE-R28; it leaves at P3b's merge; the one place that knows
    base 13's layout): SR1's records (sr1_13's <chip>.json with its folded smp-1 problems,
    and its .stations.npz) in the typed form with the fields base 13 holds only; the header
    lists every field of the full set it does not hold. SR1's anchors weigh nothing and are
    not stations (P10AE-R27): they are counted in the header. The problems are straight
    (base 13 holds no curvature a station). wall_rates (P10AE-R36; base 13 holds no wall
    row): an npz of 'station' and 'rate' (n, 2), the smallest and largest signed dx_w / ds
    of a wall station's rims (the share table's reading), filled as wall_rate (NaN: none).
    """
    with open(json_path) as f:
        rec = json.load(f)
    z = np.load(npz_path, allow_pickle=False)
    s0, s1 = z["s0"], z["s1"]
    flags = z["wall_in"] * FLAG_WALL_INSIDE | z["wall_out"] * FLAG_WALL_OUTLINE
    arrays = dict(
        chain=z["g"].astype(np.int32),
        s_lo=s0,
        s_hi=s1,
        s=0.5 * (s0 + s1),  # SR1's station: the sub-stretch's midpoint
        flags=flags.astype(np.uint8),
        status=z["status"].astype(np.int8),  # 0 READ, 1 WALL, 2 NOT-SECTION, 3 ERROR
        problem=z["idx"].astype(np.int64),
    )
    header = dict(
        schema=SCHEMA_B13,
        units="um",
        R=float(rec["R"]),
        held=list(B13_HELD),
        not_held=list(B13_NOT_HELD),
        anchors_not_stations=int(len(z["anc_status"])),
        source=dict(json=json_path, json_sha256=file_sha(json_path), npz=npz_path),
    )
    header["source"]["npz_sha256"] = file_sha(npz_path)
    if wall_rates is not None:
        r = np.load(wall_rates, allow_pickle=False)
        k, rate = r["station"], r["rate"]
        out = k.size and (k.min() < 0 or k.max() >= len(s0))
        if rate.shape != (len(k), 2) or len(np.unique(k)) != len(k) or out:
            raise StationRefused("wall_rate", "-", "not one pair a station of SR1")
        arrays["wall_rate"] = np.full((len(s0), 2), np.nan)
        arrays["wall_rate"][k] = rate
        header["held"].append("wall_rate")
        header["source"].update(
            wall_rates=wall_rates, wall_rates_sha256=file_sha(wall_rates)
        )
    st = Stations(SCHEMA_B13, header, arrays, rec["problems"], rec["shas"])
    _require(st, "w_um", z["w_um"] != s1 - s0, "the weight is not s1 - s0")
    check(st, float(rec["R"]), None)
    return st


def _sheet(st, part, k):
    a = st.a
    lo, hi = int(a[part + "_off"][k]), int(a[part + "_off"][k + 1])
    x, c, rel = a[part + "_x"][lo:hi], a[part + "_cond"][lo:hi], a[part + "_rel"][lo:hi]
    return [[float(x0), float(x1), int(ci)] for (x0, x1), ci in zip(x, c)], c, rel


def canonical_heights(st, k):
    """THE ONE MIRROR (P10AE-R40, R41): station k's facing height (None: no facing sheet,
    fac_h NaN) and dielectric segments (x0, h0, x1, h1) in the canonical frame of a section
    problem, the own sheet's substrate at h < 0: a station whose record's substrate_side is
    +1 is read mirrored (h -> -h), -1 as it is. Refused by name: no record of the side
    (SHEET-SIDE: the lookup stage's field, never inferred here); a facing sheet that then
    lies in the own substrate's half or on the own sheet (FACING-IN-SUBSTRATE)."""
    a = st.a
    side = int(a["substrate_side"][k]) if "substrate_side" in a else None
    if side not in (-1, 1):
        raise StationRefused("substrate_side", k, "SHEET-SIDE: no own substrate side")
    sgn, h = float(-side), float(a["fac_h"][k])
    h_f = None if np.isnan(h) else sgn * h
    if h_f is not None and not h_f > 0.0:
        why = "FACING-IN-SUBSTRATE: the facing sheet at h = %g in the canonical frame" % h_f
        raise StationRefused("fac_h", k, why)
    lo, hi = int(a["diel_off"][k]), int(a["diel_off"][k + 1])
    segs = [(x0, sgn * h0, x1, sgn * h1) for x0, h0, x1, h1 in a["diel_seg"][lo:hi]]
    return h_f, segs


def walls_of(st, k):
    """station k's dielectric steps [[sheet, x_w, side, depth]] in the canonical frame
    (canonical_heights; W-P10a-28): each wall segment vertical to one quantum, one end on a
    sheet's plane, the other in that sheet's substrate, its side the field diel_side
    (P3B-R20, never inferred); None if a segment is no such step or there is none."""
    a, q = st.a, SM.QUANTUM_UM
    lo, hi = int(a["diel_off"][k]), int(a["diel_off"][k + 1])
    (h_f, segs), out = canonical_heights(st, k), []
    planes = [("own", 0.0, -1.0)] + ([("facing", h_f, 1.0)] if h_f is not None else [])
    for (x0, h0, x1, h1), side in zip(segs, a["diel_side"][lo:hi]):
        if abs(x1 - x0) > q:
            return None
        for sheet, y0, sgn in planes:
            near, far = sorted((float(h0), float(h1)), key=lambda h: abs(h - y0))
            if abs(near - y0) <= q and sgn * (far - y0) > q:
                out.append([sheet, float(x0 + x1) / 2, int(side), sgn * (far - y0)])
                break
        else:
            return None
    return out or None


def rates_of(st, k):
    """station k's rate pairs, one a step of walls_of (its dielectric rows in order;
    P10AE-R36): diel_rate's rows, a None each where the file lists none; under 'base13-sr1'
    (no row) one pair, the adapter's wall_rate, else None."""
    a = st.a
    if st.schema == SCHEMA_B13:
        return [a["wall_rate"][k].tolist() if "wall_rate" in a else None]
    lo, hi = int(a["diel_off"][k]), int(a["diel_off"][k + 1])
    if "diel_rate" not in a:
        return [None] * (hi - lo)
    return [r.tolist() for r in a["diel_rate"][lo:hi]]


def raw_reading(st, k, process):
    """the raw reading smp.canonical takes, from station k's content under 'p3b-stations-1':
    x along n_m from the own edge (metal of the own conductor on x > 0), the facing sheet at
    its height in the canonical frame (canonical_heights: the own substrate at h < 0;
    P10AE-R40), kappa = kap; no ground (P5-R2: every conductor but the own one is OTHER).
    The metal law is not a field of the SMP. process = {R, profile, layers, eps_sub}."""
    own, c, rel = _sheet(st, "own", k)
    at_edge = [ci for (x0, _, ci), r in zip(own, rel) if x0 == 0.0 and r == 0]
    if len(at_edge) != 1:
        raise StationRefused("own_x", k, "not one own-conductor interval at the own edge")
    for part in SHEETS:
        _, cp, rp = (own, c, rel) if part == "own" else _sheet(st, part, k)
        if ((cp == at_edge[0]) != (rp == 0)).any():
            raise StationRefused(part + "_rel", k, "SAME is not the own conductor")
    h_f, _ = canonical_heights(st, k)
    facing = None if h_f is None else dict(g=h_f, intervals=_sheet(st, "fac", k)[0])
    info = dict(station=int(k), chain=int(st.a["chain"][k]), s=float(st.a["s"][k]))
    info["substrate_side"] = int(st.a["substrate_side"][k])  # +1: read mirrored (R40)
    walls = walls_of(st, k) if st.a["flags"][k] & WALL_FLAGS else []
    if walls is None:
        raise StationRefused("diel_seg", k, "a dielectric that is no step (WALL-NOT-STEP)")
    return dict(
        process,
        own=own,
        own_label=at_edge[0],
        facing=facing,
        ground=[],
        kappa=float(st.a["kap"][k]),
        walls=walls,
        info=info,
    )


def _skip(st, k, wq):
    """why station k is not a member (None: it is): weight 0 (P10AE-R27), a wall (the
    geometry's cause where smp.walls_served is False: WALL, a step in the far ring or the
    switch off; WALL-FACING, WALL-FLOOR (P10AE-R37); else the rate's: WALL-NO-RATE,
    WALL-RATE above GAMMA_MAX (P10AE-R36); under
    'base13-sr1', which holds no problem of a wall station (W-P10a-29), the rate's or WALL;
    WALL-NOT-STEP: a dielectric that is no step), not a section or an error of the reading
    (base 13's status)."""
    if st.bad[k]:
        return "REFUSED"
    if wq[k] == 0:
        return "ANCHOR" if st.a["flags"][k] & FLAG_ANCHOR else "WEIGHT-0"
    if st.a["flags"][k] & WALL_FLAGS:
        if st.schema == SCHEMA_B13:
            rated = "wall_rate" in st.a
            return (SM.rate_cause(rates_of(st, k)) if rated else None) or "WALL"
        steps, rates, R = walls_of(st, k), rates_of(st, k), st.header["R"]
        a = SM.qz(SM.A_R * R)  # the station's box: smp.canonical's
        if steps is None:
            return "WALL-NOT-STEP"
        if not SM.walls_served(steps, R, a, rates):
            return SM.wall_cause(steps, R, a) or SM.rate_cause(rates)
    if st.schema == SCHEMA_B13 and st.a["status"][k] != 0:
        return ("READ", "WALL", "NOT-SECTION", "ERROR")[int(st.a["status"][k])]
    return None


FIELDS_READ = {
    SCHEMA_B13: ("chain", "s_lo", "s_hi", "flags", "status", "problem"),
    SCHEMA_P3B: (
        "owner_stretch",
        "owner_kind",
        "chain",
        "s",
        "s_lo",
        "s_hi",
        "kap",
        "flags",
    )
    + tuple("%s_%s" % (p, f) for p in SHEETS for f in ("off", "x", "cond", "rel"))
    + ("fac_h", "diel_off", "diel_seg", "diel_side"),
}


def _member(st, k, process, held):
    """station k's (SMP, sha); a content that does not make one is refused by name."""
    if st.schema == SCHEMA_P3B:
        m = SM.canonical(raw_reading(st, k, process))
        return m, SM.sha(m)
    p = int(st.a["problem"][k])
    if p not in held:
        held[p] = SM.sha(st.problems[p])
    if held[p] != st.shas[p]:
        raise StationRefused("problem", k, "its problem's sha is not base 13's")
    return st.problems[p], held[p]


RECORD_COMPARED = ("substrate_side", "K", "K_cause", "K_grow")  # a station's own fields


def _fold_record(record_of, j, r, tally):
    """P10AE-R38: station record r joins problem j's (j new: opened with r), counted by
    field where it differs from the problem's first station's; the problem takes the first
    record holding the largest K (with that K's cause and K_grow); its sides are gathered.
    """
    first, sides, differ = tally["first"], tally["sides"], tally["differ"]
    if j == len(record_of):
        record_of.append(r), first.append(r), sides.append(set())
    if r is None:
        return
    for f in RECORD_COMPARED:
        differ[f] += int(r[f] != first[j][f])
    sides[j].add(r["substrate_side"])
    if r["K"] > record_of[j]["K"]:
        record_of[j] = r


def fold(st, process=None):
    """Every member station's SMP, folded by sha before any distance: byte-equal problems
    are one problem with the sum of their weights (1-pm quanta). A station of weight 0 is
    not a member (P10AE-R27); nor a wall, a refused station or, under 'base13-sr1', one not
    READ: each counted by kind. Returns {schema, fields_read, not_held, shas, smps, weight,
    problem_of, skipped, refused, record_of: each problem's record (P10AE-R38: its first
    station's holding the largest K; both substrate sides held: the set [-1, 1]),
    record_differs: the member stations whose field differs from their problem's first
    station's, by field; k_rose, both_sides: the problems so changed; nothing refused}."""
    wq = st.weight_quanta()
    index, shas, smps, weight, record_of = {}, [], [], [], []
    tally = dict(first=[], sides=[], differ={f: 0 for f in RECORD_COMPARED})
    problem_of, skipped, held = np.full(st.n, -1, np.int64), {}, {}
    for k in range(st.n):
        try:  # a wall's frame (canonical_heights) is read by _skip, a member's by _member
            why = _skip(st, k, wq)
            if why is None:
                m, h = _member(st, k, process, held)
        except (StationRefused, SM.SMPError) as e:
            refuse(st, getattr(e, "field", "content"), np.array([k]), str(e))
            why = "REFUSED"
        if why is not None:
            got = skipped.setdefault(why, [0, 0])
            got[0], got[1] = got[0] + 1, got[1] + int(wq[k])
            continue
        j = index.get(h)
        if j is None:
            j = index[h] = len(shas)
            shas.append(h), smps.append(m), weight.append(0)
        _fold_record(record_of, j, record(st, k), tally)
        weight[j] += int(wq[k])
        problem_of[k] = j
    both = [j for j, s in enumerate(tally["sides"]) if len(s) > 1]
    for j in both:
        record_of[j] = dict(record_of[j], substrate_side=sorted(tally["sides"][j]))
    rose = [r is not None and r["K"] > f["K"] for r, f in zip(record_of, tally["first"])]
    return dict(
        schema=st.schema,
        fields_read=list(FIELDS_READ[st.schema])
        + [f for f in ("diel_rate", "wall_rate", "substrate_side") if f in st.a],
        not_held=list(st.header.get("not_held", [])),
        shas=shas,
        smps=smps,
        weight=np.array(weight, np.int64),
        problem_of=problem_of,
        skipped=skipped,
        refused=st.refused,
        record_of=record_of,
        record_differs=tally["differ"],
        k_rose=int(sum(rose)),
        both_sides=len(both),
    )
