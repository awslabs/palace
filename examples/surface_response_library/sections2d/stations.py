# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The stations of the plan (package P10a; rulings P10AE-R26, R27, R28, R41).

The builder places no station: the identification's preflight writes them (package P3b's
station file, schema 'p3b-stations-1': LIST StationList and LIST SubStretches of the P3b
note 12.9 with its errata E2, E5, E6, E7, as the producer writes them: header.json listing
every array, one <list>.<name>.npy a field); this module reads them, refuses an incomplete
or inconsistent record by name (never repairs one), makes each station's SMP and folds
byte-equal problems by sha before any distance. The station RECORD (the own sheet's
substrate side, K, K_cause, K_grow) is the lookup stage's and is read beside the station
file (read_record). Until P3b's code lands, from_base13() reads base 13's SR1 records
under the schema 'base13-sr1', with the fields base 13 holds only; the plan's record names
the schema and the fields it read.
"""

import hashlib
import json
import math
import os

import numpy as np

from . import smp as SM

SCHEMA_P3B = "p3b-stations-1"
SCHEMA_B13 = "base13-sr1"
QUANTUM_UM = SM.QUANTUM_UM  # a weight's unit (1 pm): integer sums are exact and order-free
STATION_LIST = (
    {  # LIST StationList (P3b note 12.9, errata E2, E6, E7): name -> (dtype, tail)
        "claim_kind": ("|u1", ()),  # 0 T1 (a section home's stretch), 1 3D
        "stretch": ("<i4", ()),  # claim_kind 0: its SectionHomes id; 1: its ClaimSet id
        "claim": ("<i4", ()),
        "chain": ("<i4", ()),
        "s": ("<f8", ()),
        "s_lo": ("<f8", ()),
        "s_hi": ("<f8", ()),
        "sub_stretch": ("<i4", ()),  # its row of LIST SubStretches
        "x": ("<f8", (3,)),
        "u": ("<f8", (3,)),
        "n_m": ("<f8", (3,)),
        "n_z": ("<f8", (3,)),
        "kap": ("<f8", ()),  # du/ds = kap n_m: kap > 0 where the metal side is convex
        "kR": ("<f8", ()),
        "m_off": (
            "<i8",
            (),
        ),  # CSR of the metal intervals on the normal line, own sheet first
        "m_sheet": ("|u1", ()),  # 0 own, 1 facing
        "m_x_lo": ("<f8", ()),  # the interval's ends along n_m from the own edge
        "m_x_hi": ("<f8", ()),
        "m_conductor": ("<i4", ()),
        "m_relation": ("|u1", ()),  # 1 SAME (the own conductor), 2 OTHER
        "m_law": ("|u1", ()),  # 0 PEC, 1 Ls sheet
        "h_facing": ("<f8", ()),  # the facing sheet's height along n_z; NaN: none
        "w_off": (
            "<i8",
            (),
        ),  # CSR of the dielectric traces in the box (E6: walls AND floors)
        "w_seg": ("<f8", (4,)),  # (x0, h0, x1, h1)
        "w_flags": ("|u1", ()),  # bit 0 inside, bit 1 on the outline
        "w_side": ("|i1", ()),  # E2: the vacuum's side along n_m: +1 / -1, 0 undecided
        "i_off": ("<i8", ()),  # CSR of the image entries on the normal line
        "i_x": ("<f8", ()),
        "i_h": ("<f8", ()),
        "i_parity": ("|i1", ()),  # -1 odd (a CONDUCTOR plane), +1 even (an OPEN one)
        "flags": ("|u1", ()),  # FLAG_* below; bit 5 WALL_CURVED (E7)
    }
)
SUB_STRETCHES = {  # LIST SubStretches (12.9, erratum E5): the content between two events
    "chain": ("<i4", ()),
    "claim_kind": ("|u1", ()),
    "stretch": ("<i4", ()),
    "s_ev0": ("<f8", ()),
    "s_ev1": ("<f8", ()),
    "ev_kind0": ("|u1", ()),  # 0 STRETCH-END, 1 KEPT-NODE, 2 METAL-NODE, 3 METAL-BOX, ...
    "ev_kind1": ("|u1", ()),
    "ev_node0": ("<i4", ()),  # E5: the kept node of a KEPT-NODE event, else -1
    "ev_node1": ("<i4", ()),
    "n_m": ("<f8", (3,)),
    "r_off": ("<i8", ()),  # CSR of the signed rates d(end)/ds of every content end:
    "rate": ("<f8", ()),  # m_x_lo, m_x_hi a metal interval, then x0, h0, x1, h1 a wall
    "v": ("<f8", ()),  # the largest rate magnitude
    "n_cells": ("<i4", ()),
    "wall": ("|u1", ()),
    "station0": ("<i8", ()),  # its stations: station0 .. station0 + n_cells - 1
}
LISTS = {"StationList": STATION_LIST, "SubStretches": SUB_STRETCHES}
ROW_FIELDS = {  # the ragged fields of each CSR
    "m_off": ("m_sheet", "m_x_lo", "m_x_hi", "m_conductor", "m_relation", "m_law"),
    "w_off": ("w_seg", "w_flags", "w_side"),
    "i_off": ("i_x", "i_h", "i_parity"),
}
UNITS_P3B = (
    "mesh units (um); kap 1 / mesh unit"  # the header's units as the producer writes
)
# THE STATION RECORD (the lookup stage's, P6 note 11.1; P6-R25, R28 (4), R31; P10AE-R41):
# LIST StationSMP's K, K_cause and the page's K_grow (SCHEMA B), a station a row, and the
# preflight's sheets (each sheet's z and SUBSTRATE SIDE), read by read_record beside it
STATION_SMP = {"K": ("|u1", ()), "K_cause": ("|u1", ()), "K_grow": ("<f8", ())}
RECORD_SCHEMA = "p6-station-record-1"
K_CAUSES = ("NONE", "JUNCTION-GAP", "OTHER-PLANE-METAL", "BOTH", "UNDECIDED")
FLAG_WALL_INSIDE, FLAG_WALL_OUTLINE, FLAG_S_TAPER, FLAG_TAPER_NB = 1, 2, 4, 8
FLAG_TRUNC_COND, FLAG_WALL_CURVED = 16, 32  # never served by a section (7.4); E7: raw
CLAIM_T1, CLAIM_3D = 0, 1
WALL_FLAGS = FLAG_WALL_INSIDE | FLAG_WALL_OUTLINE
RELATION_SAME, RELATION_OTHER = 1, 2
B13_HELD = ("chain", "s", "s_lo", "s_hi", "flags", "status", "problem")
B13_NOT_HELD = tuple(
    k for k in STATION_LIST if k not in ("chain", "s", "s_lo", "s_hi", "flags")
) + ("content", "rates", "walls")


class StationRefused(ValueError):
    """An incomplete or inconsistent station record, named by its field and station."""

    def __init__(self, field, station, why):
        super().__init__("STATIONS REFUSED %s station %s: %s" % (field, station, why))
        self.field, self.station = field, station


class Stations:
    """The station list in memory: schema, header, arrays a (LIST StationList's fields by
    their names, and the station record's once read_record has read it), sub (LIST
    SubStretches's) and, under 'base13-sr1', the folded problems the content indexes."""

    def __init__(self, schema, header, arrays, problems=None, shas=None, sub=None):
        self.schema, self.header, self.a, self.sub = schema, header, arrays, sub
        self.problems, self.shas = problems, shas
        self.n = len(arrays["s"])
        self.bad, self.refused, self.refused_at = np.zeros(self.n, bool), {}, {}

    def weight_quanta(self):
        """each station's cell length in 1-pm quanta (int64); 0 for a cell end not finite
        (refused by _skip: no cast of a value not finite, m2 of the a1 review)."""
        d = self.a["s_hi"] - self.a["s_lo"]
        fin = np.isfinite(self.a["s_hi"]) & np.isfinite(self.a["s_lo"])
        return np.rint(np.where(fin, d, 0.0) / QUANTUM_UM).astype(np.int64)


def array_sha(x):
    """the sha256 of an array's C-order bytes (independent of the .npy header's version)."""
    return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()


def _load_lists(path, head, lists):
    """every field of lists ({list: {name: (dtype, tail)}}) as the header lists it ({list,
    name, file, dtype, shape, sha256}, the file <list>.<name>.npy): each listed once, its
    dtype, trailing shape and sha256 exact. Returns {list: {name: array}}."""
    listed = {}
    for r in head.get("arrays", []):
        key = (r.get("list"), r.get("name"))
        if key in listed:
            raise StationRefused("%s.%s" % key, "-", "listed twice")
        listed[key] = r
    out = {lst: {} for lst in lists}
    for lst, table in lists.items():
        for name, (dtype, tail) in table.items():
            r, field = listed.get((lst, name)), "%s.%s" % (lst, name)
            if r is None or r.get("file") != field + ".npy":
                raise StationRefused(field, "-", "not listed, or not in its file")
            x = np.load(os.path.join(path, r["file"]), allow_pickle=False)
            got = dict(dtype=x.dtype.str, shape=list(x.shape), sha256=array_sha(x))
            want = {k: r.get(k) for k in got}
            if x.dtype.str != dtype or tuple(x.shape[1:]) != tail or got != want:
                raise StationRefused(field, "-", "file %s, header %s" % (got, want))
            out[lst][name] = x
    return out


def read(path, R, t_R):
    """The preflight's station file (P3b note 11.8, 12.9): <path>/header.json and one
    <list>.<name>.npy a field of LIST StationList and LIST SubStretches (_load_lists); the
    schema and the units as the producer writes them, R, t and the box a = 3 R the
    builder's (R and t equal to the rounding of their making, TAU), the counts the lists'.
    Then check(). The station record is read beside it (read_record)."""
    with open(os.path.join(path, "header.json")) as f:
        head = json.load(f)
    for key, want in (("schema", SCHEMA_P3B), ("units", UNITS_P3B)):
        if head.get(key) != want:
            raise StationRefused(
                key, "-", "header %r, the builder %r" % (head.get(key), want)
            )
    for key, want in (("R", R), ("t_R", t_R), ("a_R", SM.A_R)):
        got = head.get(key)
        if not isinstance(got, (int, float)) or abs(got - want) > TAU * abs(want):
            raise StationRefused(key, "-", "header %r, the builder %r" % (got, want))
    for r in head.get("arrays", []):
        if r.get("list") in LISTS and r.get("name") not in LISTS[r["list"]]:
            raise StationRefused("%s.%s" % (r["list"], r.get("name")), "-", "not of 12.9")
    got = _load_lists(path, head, LISTS)
    st = Stations(SCHEMA_P3B, head, got["StationList"], sub=got["SubStretches"])
    st.header_sha256 = file_sha(os.path.join(path, "header.json"))
    for key, n in (("n_stations", st.n), ("n_sub", len(st.sub["v"]))):
        if head.get(key) != n:
            raise StationRefused(key, "-", "header %r, the lists %d" % (head.get(key), n))
    check(st, R, t_R)
    return st


def read_record(st, path):
    """THE STATION RECORD beside the station file (P10AE-R41 (c), in the lookup note's form,
    P6 11.1): <path>/header.json {schema RECORD_SCHEMA, stations_header_sha256 (the sha256
    of the station file's header.json: the file it belongs to), n_stations,
    metal_definition, sheets [{z, substrate_side -1 | +1 | null}]} and LIST StationSMP's
    fields (STATION_SMP) listed as the station file lists its own. A station's substrate
    side is its own sheet's, the sheet on whose z its point x lies (within a quantum); on
    no sheet, or on a sheet whose side is null, it is 0 and the station is refused
    SHEET-SIDE (_check_record)."""
    with open(os.path.join(path, "header.json")) as f:
        head = json.load(f)
    for key, want in (("schema", RECORD_SCHEMA), ("n_stations", st.n)):
        if head.get(key) != want:
            raise StationRefused(
                key, "-", "record %r, the stations %r" % (head.get(key), want)
            )
    if head.get("stations_header_sha256") != getattr(st, "header_sha256", None):
        raise StationRefused(
            "stations_header_sha256", "-", "a record of another station file"
        )
    if not isinstance(head.get("metal_definition"), str):
        raise StationRefused("metal_definition", "-", "the record's conductors not named")
    got = _load_lists(path, head, {"StationSMP": STATION_SMP})["StationSMP"]
    zs = np.sort([float(s["z"]) for s in head.get("sheets", [])])
    if any(len(x) != st.n for x in got.values()) or (np.diff(zs) <= QUANTUM_UM).any():
        raise StationRefused("StationSMP", "-", "not a row a station, or a sheet twice")
    st.a.update(got)
    side, z = np.zeros(st.n, np.int8), st.a["x"][:, 2]
    for sheet in head.get("sheets", []):
        on = np.abs(z - float(sheet["z"])) <= QUANTUM_UM
        if sheet.get("substrate_side") in (-1, 1):
            side[on] = sheet["substrate_side"]
    st.a["substrate_side"], st.record_header = side, head
    _check_record(st)
    return st


TAU = 1e-9  # relative: a unit vector, an orthogonality, the rule's bound


def _row_station(st, name, rows):
    """the stations of a ragged field's rows (by its CSR's offsets), else the rows."""
    for off, fields in ROW_FIELDS.items():
        if name in fields:
            return np.searchsorted(st.a[off], rows, side="right") - 1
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


def not_section(st):
    """erratum E12 (b): the stations whose P2 reading is not SECTION, kap = kR = NaN (such a
    station has no section problem: skipped NOT-SECTION; its kap and kR exempt from 'every
    value finite'). Under 'base13-sr1' none (base 13's status names them)."""
    if st.schema != SCHEMA_P3B:
        return np.zeros(st.n, bool)
    return np.isnan(st.a["kap"]) & np.isnan(st.a["kR"])


def _check_cells(st):
    """finite values (h_facing NaN: no facing sheet; kap = kR = NaN: not SECTION, E12 (b));
    s within its cell; a positive weight
    (12.9; under 'base13-sr1' a cell of no length is refused alike); the cells of a stretch
    (claim_kind, stretch) share their ends bit for bit (one gap: a loop's wrap), else under
    'base13-sr1' (no stretch id) the cells of a chain do not overlap."""
    exempt = not_section(st)
    for name, x in st.a.items():  # NaN means none in wall_rate (the adapter) and h_facing
        if x.dtype.kind == "f" and name not in ("wall_rate", "h_facing"):
            bad = ~np.isfinite(x)
            if name in ("kap", "kR"):
                bad &= ~exempt
            _require(st, name, bad, "a value not finite")
    if "h_facing" in st.a:
        _require(st, "h_facing", np.isinf(st.a["h_facing"]), "a value infinite")
    a = st.a
    _require(st, "s", (a["s"] < a["s_lo"]) | (a["s"] > a["s_hi"]), "s outside its cell")
    _require(st, "s_hi", a["s_hi"] <= a["s_lo"], "a cell of no length")
    if st.schema == SCHEMA_P3B:
        key = a["claim_kind"].astype(np.int64) << 32 | a["stretch"].astype(np.int64)
    else:
        key = a["chain"]
    k = np.lexsort((a["s_lo"], key))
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
    for off, fields in ROW_FIELDS.items():
        o, rows = a[off], len(a[fields[0]])
        torn = len(o) != st.n + 1 or o[0] != 0 or o[-1] != rows or (np.diff(o) < 0).any()
        if torn or any(len(a[f]) != rows for f in fields):
            raise StationRefused(off, "-", "offsets do not index %d rows" % rows)
    nc, row_st = int(st.header.get("n_conductors", -1)), np.repeat(
        np.arange(st.n), np.diff(a["m_off"])
    )
    c, sheet = a["m_conductor"], a["m_sheet"]
    _require(st, "m_conductor", (c < 0) | (c >= nc), "a conductor id beyond %d" % nc)
    _require(st, "m_sheet", sheet > 1, "a sheet not 0 own / 1 facing")
    back = np.r_[False, (sheet[1:] < sheet[:-1]) & (row_st[1:] == row_st[:-1])]
    _require(st, "m_sheet", back, "not the own sheet first")
    rel = a["m_relation"]
    _require(st, "m_relation", (rel < 1) | (rel > 2), "a relation not 1 SAME / 2 OTHER")
    _require(st, "m_law", a["m_law"] > 1, "a metal law not 0 PEC / 1 Ls")
    nw = np.diff(a["w_off"])
    _require(st, "flags", (nw > 0) & ~wall, "a dielectric with no wall flag")
    _require(st, "w_side", np.abs(a["w_side"]) > 1, "a vacuum side not -1 / 0 / +1")
    _require(st, "i_parity", np.abs(a["i_parity"]) != 1, "a parity not -1 / +1")
    R = float(st.header["R"])
    _require(
        st,
        "kR",
        np.abs(a["kR"] - a["kap"] * R) > TAU * np.maximum(1, np.abs(a["kR"])),
        "kR",
    )


def frame_tests(a):
    """check()'s tests of a station's frame, in its order, as (field, why, the stations
    failing): u, n_m, n_z of unit length, n_m orthogonal to u, n_z = u x n_m (a left-handed
    frame fails it), each within TAU; then n_z +e_z or -e_z (componentwise within TAU;
    erratum E1 makes it -e_z on a chain walked metal-right), else FRAME-NZ (P6-R87:
    canonical_heights reads the section by the side times the sign of n_z). The run's twin
    (identificationv2stationsmp.cpp) tests the same, in this order."""
    ez = np.array([0.0, 0.0, 1.0])
    up = (np.abs(a["n_z"] - ez) <= TAU).all(axis=1)
    down = (np.abs(a["n_z"] + ez) <= TAU).all(axis=1)
    unit = [
        (n, "not of unit length", np.abs(np.linalg.norm(a[n], axis=1) - 1) > TAU)
        for n in ("u", "n_m", "n_z")
    ]
    cross = np.abs(np.cross(a["u"], a["n_m"]) - a["n_z"]) > TAU
    return unit + [
        ("n_m", "not orthogonal to u", np.abs((a["u"] * a["n_m"]).sum(axis=1)) > TAU),
        ("n_z", "not u x n_m", cross.any(axis=1)),
        ("n_z", "FRAME-NZ: n_z is neither +e_z nor -e_z", ~(up | down)),
    ]


def _check_frame_and_rule(st, t_R):
    """the P3b file only: the frame (frame_tests: n_z +e_z or -e_z, else FRAME-NZ); each
    station a cell of its sub-stretch (station0 .. station0 + n_cells - 1) on the same
    chain, kind and stretch, inside its events; the rule v (s_hi - s_lo) / 2 <= t / 8 (P3b
    11.2); one rate an end of the content (2 a metal interval, 4 a wall trace: 12.9's
    order), each within v."""
    a, t8 = st.a, t_R * float(st.header["R"]) / 8
    for name, why, bad in frame_tests(a):
        _require(st, name, bad, why)
    _require(st, "claim_kind", a["claim_kind"] > CLAIM_3D, "a claim kind not 0 T1 / 1 3D")
    b, j = st.sub, a["sub_stretch"].astype(np.int64)
    ro = b["r_off"]
    if (
        len(ro) != len(b["v"]) + 1
        or ro[0] != 0
        or ro[-1] != len(b["rate"])
        or (np.diff(ro) < 0).any()
    ):
        raise StationRefused("SubStretches.r_off", "-", "offsets do not index the rates")
    if (j < 0).any() or (j >= len(b["v"])).any():
        raise StationRefused(
            "sub_stretch",
            int(np.flatnonzero((j < 0) | (j >= len(b["v"])))[0]),
            "no such sub-stretch",
        )
    k = np.arange(st.n) - b["station0"][j]
    _require(
        st,
        "sub_stretch",
        (k < 0) | (k >= b["n_cells"][j]),
        "not one of its sub-stretch's cells",
    )
    for name in ("chain", "claim_kind", "stretch"):
        _require(st, "SubStretches." + name, b[name][j] != a[name], "not the station's")
    for name in ("s_ev0", "s_ev1", "n_m", "v"):
        bad = ~np.isfinite(b[name]).reshape(len(b[name]), -1).all(axis=1)
        _require(st, "SubStretches." + name, bad[j], "a value not finite")
    out = (b["s_ev0"][j] > a["s_lo"]) | (a["s_hi"] > b["s_ev1"][j])
    _require(st, "SubStretches.s_ev0", out, "the cell is not between its events")
    # the rule on the cell as stored: its two ends each carry the rounding of a float64 at
    # |s| (the producer's own check, 11.9: 4 ulp), so a cell of a few pm is not over-read
    v, ulp4 = b["v"][j], 4.0 * np.finfo(float).eps * np.maximum(1.0, np.abs(a["s"]))
    over = v * (a["s_hi"] - a["s_lo"] - ulp4) / 2 > t8 * (1 + TAU)
    _require(st, "SubStretches.v", over, "beyond the rule")
    _require(st, "SubStretches.n_cells", b["n_cells"][j] < 1, "no cell")
    want = 2 * np.diff(a["m_off"]) + 4 * np.diff(a["w_off"])
    _require(
        st,
        "SubStretches.r_off",
        ro[j + 1] - ro[j] != want,
        "not one rate an end of its content",
    )
    r = np.abs(b["rate"])
    vmax = np.maximum.reduceat(np.r_[r, 0.0], ro[:-1]) if len(r) else np.zeros(len(b["v"]))
    vmax = np.where(np.diff(ro) > 0, vmax, 0.0)
    _require(
        st,
        "SubStretches.rate",
        ~np.isfinite(vmax[j]) | (vmax[j] > v * (1 + TAU)),
        "a rate above v",
    )


def check(st, R, t_R):
    """every held field as P3b 11.9 words it; the frame and the rule for the full set."""
    if abs(float(st.header["R"]) - R) > TAU * R:
        raise StationRefused("R", "-", "header %r, the builder %r" % (st.header["R"], R))
    _check_cells(st)
    _check_content(st)
    if st.schema == SCHEMA_P3B:
        _check_frame_and_rule(st, t_R)
    if "K" in st.a:
        _check_record(st)


def _check_record(st):
    """the station record's domain (the page's B and A rows): a side -1 or +1 (none: SHEET-
    SIDE); K 80 or 160, 160 exactly when its cause is not NONE; K_grow a finite length >= 0.
    """
    a = st.a
    no_side = np.abs(a["substrate_side"]) != 1
    _require(st, "substrate_side", no_side, "SHEET-SIDE: its sheet has no substrate side")
    k, c = a["K"].astype(np.int64), a["K_cause"].astype(np.int64)
    bad = ((k != 80) & (k != 160)) | (c >= len(K_CAUSES)) | ((k == 160) != (c != 0))
    _require(st, "K", bad, "K not 80 / 160, or 160 not exactly with a cause")
    g = a["K_grow"]
    _require(st, "K_grow", ~np.isfinite(g) | (g < 0), "K_grow not a finite length >= 0")


def record(st, k):
    """station k's record (P10AE-R32) as the store takes it, its source the station file's
    schema; None where none was read (read_record; base 13's records hold none: P10AE-R28).
    """
    if "K" not in st.a:
        return None
    a = st.a
    return dict(
        source=st.schema,
        substrate_side=int(a["substrate_side"][k]),
        K=int(a["K"][k]),
        K_cause=K_CAUSES[int(a["K_cause"][k])],
        K_grow=float(a["K_grow"][k]),
        metal_definition=st.record_header["metal_definition"],  # T2: the one definition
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


def _sheet(st, sheet, k):
    """station k's metal intervals on one sheet (0 own, 1 facing): [[x_lo, x_hi, cond]],
    their conductors and whether each is SAME (m_relation 1)."""
    a = st.a
    lo, hi = int(a["m_off"][k]), int(a["m_off"][k + 1])
    on = a["m_sheet"][lo:hi] == sheet
    x0, x1, c = a["m_x_lo"][lo:hi][on], a["m_x_hi"][lo:hi][on], a["m_conductor"][lo:hi][on]
    same = a["m_relation"][lo:hi][on] == RELATION_SAME
    return [[float(p), float(q), int(ci)] for p, q, ci in zip(x0, x1, c)], c, same


def effective_side(st, k):
    """THE FRAME'S SIGN (P6-R87): the own substrate's side along station k's n_z, the record's
    substrate_side times the sign of n_z . e_z (n_z is +e_z or -e_z: frame_tests); +1 is
    read mirrored. None: no record of the side."""
    side = int(st.a["substrate_side"][k]) if "substrate_side" in st.a else None
    if side not in (-1, 1):
        return None
    return side if st.a["n_z"][k][2] > 0.0 else -side


def canonical_heights(st, k):
    """THE ONE MIRROR (P10AE-R40, R41; P6-R87): station k's facing height (None: no facing
    sheet, h_facing NaN) and dielectric traces (x0, h0, x1, h1) in the canonical frame of a
    section problem, the own sheet's substrate at h < 0: heights are measured along n_z, and
    a station whose effective side (the record's substrate_side times the sign of n_z) is +1
    is read mirrored (h -> -h), -1 as it is. Refused by name: no record of the side
    (SHEET-SIDE: the lookup stage's field, never inferred here); a facing sheet that then
    lies in the own substrate's half or on the own sheet (FACING-IN-SUBSTRATE)."""
    a = st.a
    side = effective_side(st, k)
    if side is None:
        raise StationRefused("substrate_side", k, "SHEET-SIDE: no own substrate side")
    sgn, h = float(-side), float(a["h_facing"][k])
    h_f = None if np.isnan(h) else sgn * h
    if h_f is not None and not h_f > 0.0:
        why = "FACING-IN-SUBSTRATE: the facing sheet at h = %g in the canonical frame" % h_f
        raise StationRefused("h_facing", k, why)
    lo, hi = int(a["w_off"][k]), int(a["w_off"][k + 1])
    segs = [(x0, sgn * h0, x1, sgn * h1) for x0, h0, x1, h1 in a["w_seg"][lo:hi].tolist()]
    return h_f, segs


def _steps(st, k):
    """station k's dielectric steps ([sheet, x_w, side, depth], their traces' rows) in the
    canonical frame (canonical_heights; E6: the traces of walls AND floors). A RIM: a trace
    vertical to one quantum from a sheet's plane into that sheet's substrate, its side
    w_side (the vacuum's, E2, never inferred), its foot inside the box only with its FLOOR:
    a trace level to one quantum from the foot to the box's side on the rim's side. None if
    a trace is neither (a bent or sloped trace is its pieces), a foot inside the box has no
    floor, or a floor no rim; None too where there is no trace. walls_of and rates_of read
    it."""
    a, q = st.a, SM.QUANTUM_UM
    box, lo, hi = SM.A_R * float(st.header["R"]), int(a["w_off"][k]), int(a["w_off"][k + 1])
    (h_f, segs), rims, floors = canonical_heights(st, k), [], []
    planes = [("own", 0.0, -1.0)] + ([("facing", h_f, 1.0)] if h_f is not None else [])
    for i, ((x0, h0, x1, h1), side) in enumerate(zip(segs, a["w_side"][lo:hi].tolist())):
        if abs(h1 - h0) <= q:
            floors.append(((h0 + h1) / 2, min(x0, x1), max(x0, x1), i))
            continue
        rim = [
            p
            for p in planes
            if abs(x1 - x0) <= q and min(abs(h0 - p[1]), abs(h1 - p[1])) <= q
        ]
        far = [h for h in (h0, h1) if rim and rim[0][2] * (h - rim[0][1]) > q]
        if len(rim) != 1 or len(far) != 1:
            return None
        sheet, y0, sgn = rim[0]
        rims.append(([sheet, (x0 + x1) / 2, side, sgn * (far[0] - y0)], far[0], [i]))
    for r in rims:  # a foot inside the box (not on its bottom or top side) has one floor
        (_, x_w, side, _), foot, rows = r
        ends = (x_w, box) if side > 0 else (-box, x_w)
        fl = [
            f
            for f in floors
            if max(abs(f[0] - foot), abs(f[1] - ends[0]), abs(f[2] - ends[1])) <= q
        ]
        if len(fl) != (abs(foot) < box - q):
            return None
        rows += [f[3] for f in fl]
        floors = [f for f in floors if f not in fl]
    return None if floors or not rims else [(w, rows) for w, _, rows in rims]


def walls_of(st, k):
    """station k's dielectric steps [[sheet, x_w, side, depth]] (_steps), None if a trace is
    no step or there is none."""
    steps = _steps(st, k)
    return None if steps is None else [w for w, _ in steps]


def rates_of(st, k):
    """station k's rates, one list a step of walls_of: the signed rates d(end)/ds of every
    end of its traces, x0, h0, x1, h1 of the rim and of its floor (SubStretches.rate in
    12.9's order; P10AE-R36: nothing in the box moves faster than the bound); under
    'base13-sr1' (no trace) one pair, the adapter's wall_rate, else None."""
    a = st.a
    if st.schema == SCHEMA_B13:
        return [a["wall_rate"][k].tolist() if "wall_rate" in a else None]
    j, rate = int(a["sub_stretch"][k]), st.sub["rate"]
    base = int(st.sub["r_off"][j]) + 2 * int(a["m_off"][k + 1] - a["m_off"][k])
    steps = _steps(st, k) or []
    return [
        [float(r) for i in rows for r in rate[base + 4 * i : base + 4 * i + 4]]
        for _, rows in steps
    ]


def raw_reading(st, k, process):
    """the raw reading smp.canonical takes, from station k's content under 'p3b-stations-1':
    x along n_m from the own edge (metal of the own conductor on x > 0), the facing sheet at
    its height in the canonical frame (canonical_heights: the own substrate at h < 0;
    P10AE-R40), kappa = kap; no ground (P5-R2: every conductor but the own one is OTHER).
    The metal law is not a field of the SMP. process = {R, profile, layers, eps_sub}."""
    own, c, same = _sheet(st, 0, k)
    at_edge = [ci for (x0, _, ci), s in zip(own, same) if x0 == 0.0 and s]
    if len(at_edge) != 1:
        raise StationRefused("m_x_lo", k, "not one own-conductor interval at the own edge")
    for sheet in (0, 1):
        _, cp, sp = (own, c, same) if sheet == 0 else _sheet(st, 1, k)
        if ((cp == at_edge[0]) != sp).any():
            raise StationRefused("m_relation", k, "SAME is not the own conductor")
    h_f, _ = canonical_heights(st, k)
    facing = None if h_f is None else dict(g=h_f, intervals=_sheet(st, 1, k)[0])
    info = dict(station=int(k), chain=int(st.a["chain"][k]), s=float(st.a["s"][k]))
    info["substrate_side"] = effective_side(st, k)  # +1: read mirrored (R40; P6-R87)
    walls = walls_of(st, k) if st.a["flags"][k] & WALL_FLAGS else []
    if walls is None:
        raise StationRefused("w_seg", k, "a dielectric that is no step (WALL-NOT-STEP)")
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
    WALL-NOT-STEP: a dielectric that is no step; WALL-SIDE: a trace whose vacuum side is
    undecided, E2), not a section or an error of the reading (base 13's status); under
    'p3b-stations-1' first NOT-SECTION (kap = kR = NaN: P2 does not read SECTION, E12 (b)),
    then TRUNC-COND (flags bit 4: never a section, 7.4) and WALL-CURVED (bit 5, E7: raw).
    A cell end not finite is REFUSED by its field (s_lo, then s_hi) before every other
    word but check()'s refusals (m2 of the a1 review: no cast of it)."""
    a = st.a
    if st.bad[k]:
        return "REFUSED"
    for name in ("s_lo", "s_hi"):  # one word before any cast (m2 of the a1 review)
        if not math.isfinite(a[name][k]):
            raise StationRefused(name, k, "a cell end not finite")
    if st.schema == SCHEMA_P3B and math.isnan(a["kap"][k]) and math.isnan(a["kR"][k]):
        return "NOT-SECTION"
    if wq[k] == 0:
        return "WEIGHT-0"
    if st.schema == SCHEMA_P3B and a["flags"][k] & (FLAG_TRUNC_COND | FLAG_WALL_CURVED):
        return "TRUNC-COND" if a["flags"][k] & FLAG_TRUNC_COND else "WALL-CURVED"
    if (
        st.schema == SCHEMA_P3B
        and (a["w_side"][a["w_off"][k] : a["w_off"][k + 1]] == 0).any()
    ):
        return "WALL-SIDE"
    if a["flags"][k] & WALL_FLAGS:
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
    SCHEMA_P3B: (  # LIST StationList's, then LIST SubStretches's (named so)
        "claim_kind",
        "stretch",
        "chain",
        "s",
        "s_lo",
        "s_hi",
        "sub_stretch",
        "kap",
        "flags",
        "m_off",
        "m_sheet",
        "m_x_lo",
        "m_x_hi",
        "m_conductor",
        "m_relation",
        "h_facing",
        "w_off",
        "w_seg",
        "w_side",
        "SubStretches.r_off",
        "SubStretches.rate",
    ),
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
    not a member (P10AE-R27); nor a wall, a refused station, one P2 does not read SECTION
    (NOT-SECTION, E12 (b)) or, under 'base13-sr1', one not
    READ: each counted by kind. Returns {schema, fields_read, not_held, shas, smps, weight,
    problem_of, skipped, refused, record_of: each problem's record (P10AE-R38: its first
    station's holding the largest K, its substrate side that station's: P10AE-R45, the page
    has no field for a set of sides), record_differs: the member stations whose field
    differs from their problem's first station's, by field; k_rose, both_sides: the
    problems so changed (both sides held: a count, the reader mirrors); nothing refused}."""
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
    rose = [r is not None and r["K"] > f["K"] for r, f in zip(record_of, tally["first"])]
    return dict(
        schema=st.schema,
        fields_read=list(FIELDS_READ[st.schema])
        + [f for f in ("wall_rate",) + RECORD_COMPARED if f in st.a],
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
