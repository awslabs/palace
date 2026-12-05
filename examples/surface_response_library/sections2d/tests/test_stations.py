# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

import json
import os
import tempfile
import unittest

import numpy as np

from sections2d import smp as SM
from sections2d import stations as ST

PROCESS = {"R": SM.R_UM, "profile": SM.PROFILE, "layers": SM.LAYERS, "eps_sub": SM.EPS_SUB}
A = 3 * SM.R_UM
SAME, OTHER = ST.RELATION_SAME, ST.RELATION_OTHER
# stretch, chain, s_lo, s_hi, flags, own [(x0, x1, cond, relation)], facing h, facing ivs
ROWS = [
    (0, 0, 0.0, 0.2, 0, [(0.0, A, 0, SAME)], np.nan, []),
    (0, 0, 0.2, 0.4, 0, [(0.0, A, 0, SAME)], np.nan, []),
    (0, 0, 0.4, 0.6, 0, [(0.0, A, 0, SAME)], np.nan, []),
    (
        1,
        1,
        1.0,
        1.3,
        0,
        [(-A, -2.0, 1, OTHER), (0.0, 2.6, 0, SAME), (4.0, A, 1, OTHER)],
        4.8,
        [(-A, A, 1, OTHER)],
    ),
    (
        1,
        1,
        1.3,
        1.5,
        0,
        [(-A, -2.0, 1, OTHER), (0.0, 2.6, 0, SAME), (4.0, A, 1, OTHER)],
        4.8,
        [(-A, A, 1, OTHER)],
    ),
    (2, 2, 2.0, 2.1, ST.FLAG_WALL_INSIDE, [(0.0, A, 0, SAME)], np.nan, []),
]
WALLS = {5: [(1.0, -A, 1.0, 0.0)]}  # station 5: a pocket rim within D, plane to box bottom
MD = {"metal_definition": "p3b-conductors planted"}  # the record's definition of metal (T2)


def ragged(rows, n_cols):
    off = np.r_[0, np.cumsum([len(r) for r in rows])].astype(np.int64)
    flat = [v for r in rows for v in r]
    return off, np.array(flat, float).reshape(-1, n_cols)


def synth(rows=ROWS, walls=WALLS, z=0.0):
    """LIST StationList and LIST SubStretches (12.9) of rows: a straight own edge along x on
    the sheet at z, one sub-stretch a stretch (its content constant: every rate 0, v 0),
    every trace's vacuum at x > x_w (w_side +1). Returns {list: {name: array}}."""
    n, col = len(rows), (lambda i, dt: np.array([r[i] for r in rows], dt))
    s_lo, s_hi, stretch = col(2, float), col(3, float), col(0, np.int32)
    m_off, m = ragged(
        [[(0,) + v for v in r[5]] + [(1,) + v for v in r[7]] for r in rows], 5
    )
    w_off, w = ragged([walls.get(k, []) for k in range(n)], 4)
    k0 = np.array([np.flatnonzero(stretch == k)[0] for k in sorted(set(stretch.tolist()))])
    sub = (np.searchsorted(k0, np.arange(n), side="right") - 1).astype(np.int32)
    tile = lambda v: np.tile(np.array(v, float), (n, 1))  # noqa: E731
    S = dict(claim_kind=np.zeros(n, np.uint8), stretch=stretch, claim=stretch.copy())
    S.update(chain=col(1, np.int32), s=0.5 * (s_lo + s_hi), s_lo=s_lo, s_hi=s_hi)
    S.update(
        sub_stretch=sub, x=tile([0.0, 0.0, z]), u=tile([1.0, 0, 0]), n_m=tile([0, 1.0, 0])
    )
    S.update(n_z=tile([0, 0, 1.0]), kap=np.zeros(n), kR=np.zeros(n), m_off=m_off)
    S.update(m_sheet=m[:, 0].astype(np.uint8), m_x_lo=m[:, 1].copy(), m_x_hi=m[:, 2].copy())
    S.update(m_conductor=m[:, 3].astype(np.int32), m_relation=m[:, 4].astype(np.uint8))
    S.update(m_law=np.zeros(len(m), np.uint8), h_facing=col(6, float), w_off=w_off, w_seg=w)
    S.update(w_flags=np.ones(len(w), np.uint8), w_side=np.ones(len(w), np.int8))
    S.update(i_off=np.zeros(n + 1, np.int64), i_x=np.zeros(0), i_h=np.zeros(0))
    S.update(i_parity=np.zeros(0, np.int8), flags=col(4, np.uint8))
    nr = 2 * np.diff(m_off)[k0] + 4 * np.diff(w_off)[k0]
    B = dict(
        chain=S["chain"][k0], claim_kind=np.zeros(len(k0), np.uint8), stretch=stretch[k0]
    )
    B.update(s_ev0=np.array([s_lo[sub == i].min() for i in range(len(k0))]))
    B.update(s_ev1=np.array([s_hi[sub == i].max() for i in range(len(k0))]))
    B.update({k: np.zeros(len(k0), np.uint8) for k in ("ev_kind0", "ev_kind1")})
    B.update({k: np.full(len(k0), -1, np.int32) for k in ("ev_node0", "ev_node1")})
    B.update(
        n_m=np.tile([0, 1.0, 0], (len(k0), 1)),
        r_off=np.r_[0, np.cumsum(nr)].astype(np.int64),
    )
    B.update(
        rate=np.zeros(int(nr.sum())),
        v=np.zeros(len(k0)),
        n_cells=np.diff(np.r_[k0, n]).astype(np.int32),
    )
    B.update(wall=S["flags"][k0] & ST.WALL_FLAGS, station0=k0.astype(np.int64))
    return {"StationList": S, "SubStretches": B}


def save_list(path, lst, arrays, listed):
    for name, x in arrays.items():
        f = "%s.%s.npy" % (lst, name)
        np.save(os.path.join(path, f), x)
        listed.append(
            dict(
                list=lst,
                name=name,
                file=f,
                dtype=x.dtype.str,
                shape=list(x.shape),
                sha256=ST.array_sha(x),
            )
        )


def write(path, lists, **head):
    """the producer's file form (12.9, the recorder's header): header.json listing every
    array {list, name, file, dtype, shape, sha256}, one <list>.<name>.npy a field."""
    os.makedirs(path, exist_ok=True)
    listed, S = [], lists["StationList"]
    for lst, arrays in lists.items():
        save_list(path, lst, arrays, listed)
    h = dict(schema=ST.SCHEMA_P3B, units=ST.UNITS_P3B, R=SM.R_UM, t_R=0.02, a_R=3.0)
    h.update(n_stations=len(S["s"]), n_sub=len(lists["SubStretches"]["v"]), n_conductors=2)
    h.update(arrays=listed, **head)
    with open(os.path.join(path, "header.json"), "w") as f:
        json.dump(h, f)
    return path


def write_record(path, stations, sides=((0.0, -1),), head=MD, **fields):
    """the station record beside a station file (stations.read_record's form): the sheets'
    sides, and K 80, K_cause NONE, K_grow 0 a station unless fields give them."""
    with open(os.path.join(stations, "header.json")) as f:
        n = json.load(f)["n_stations"]
    a = dict(K=np.full(n, 80, np.uint8), K_cause=np.zeros(n, np.uint8), K_grow=np.zeros(n))
    a.update(fields)
    os.makedirs(path, exist_ok=True)
    listed = []
    save_list(path, "StationSMP", a, listed)
    h = dict(
        schema=ST.RECORD_SCHEMA,
        stations_header_sha256=ST.file_sha(os.path.join(stations, "header.json")),
    )
    h.update(
        n_stations=n, sheets=[dict(z=z, substrate_side=s) for z, s in sides], arrays=listed
    )
    h.update(head)
    with open(os.path.join(path, "header.json"), "w") as f:
        json.dump(h, f)
    return path


def stations(tmp, lists=None, sides=((0.0, -1),), head=MD, record=True, **fields):
    """the station file of lists (default synth()) read whole, its record read beside it."""
    p = write(os.path.join(tmp, "st"), lists or synth())
    st = ST.read(p, SM.R_UM, 0.02)
    if record:
        ST.read_record(st, write_record(os.path.join(tmp, "rec"), p, sides, head, **fields))
    return st


def b13(path, rows=ROWS):
    """the same stations as base 13's SR1 records (sr1_13's json and .stations.npz): the
    SMPs of the READ ones folded into problems; a wall WALL; one anchor (no station)."""
    full = stations(path, synth(rows))
    order, probs, idx, status = {}, [], [], []
    for k, r in enumerate(rows):
        status.append(1 if r[4] & ST.FLAG_WALL_INSIDE else 0)
        if status[-1]:
            idx.append(-1)
            continue
        m = SM.canonical(ST.raw_reading(full, k, PROCESS))
        idx.append(order.setdefault(SM.sha(m), len(order)))
        probs += [m] if idx[-1] == len(probs) else []
    js, nz = os.path.join(path, "sr1.json"), os.path.join(path, "sr1.stations.npz")
    with open(js, "w") as f:
        json.dump(dict(R=SM.R_UM, shas=list(order), problems=probs), f)
    a = full.a
    np.savez(
        nz,
        g=a["chain"].astype(np.int64),
        s0=a["s_lo"],
        s1=a["s_hi"],
        w_um=a["s_hi"] - a["s_lo"],
        wall_in=np.array(status) == 1,
        wall_out=np.zeros(len(rows), bool),
        status=np.array(status, np.int8),
        idx=np.array(idx, np.int64),
        anc_status=np.zeros(1, np.int8),
    )
    return js, nz, list(range(len(rows)))


class TestStations(unittest.TestCase):
    def test_the_producers_lists_read_and_fold(self):
        """the producer's file form (12.9) read whole with its record beside it, folded."""
        with tempfile.TemporaryDirectory() as tmp:
            f = ST.fold(stations(tmp), PROCESS)
        self.assertEqual(f["weight"].tolist(), [600000, 500000])
        self.assertEqual(f["problem_of"].tolist(), [0, 0, 0, 1, 1, -1])
        self.assertEqual(f["skipped"], {"WALL": [1, 100000]})  # a rim within D
        self.assertEqual(
            (f["refused"], f["schema"], f["not_held"]), ({}, ST.SCHEMA_P3B, [])
        )
        self.assertEqual(f["smps"][1]["facing"]["g"], 4.8)
        self.assertEqual(
            sorted(g["kind"] for g in f["smps"][1]["groups"]), ["OTHER", "OWN"]
        )
        self.assertEqual(f["fields_read"][-4:], list(ST.RECORD_COMPARED))

    def test_same_stations_under_each_schema_fold_alike(self):
        """ruling P10AE-R28's test (the fold's half; the cover's half is plan.py's)."""
        with tempfile.TemporaryDirectory() as tmp:
            full = ST.fold(stations(tmp), PROCESS)
            js, nz, keep = b13(tmp + "/b")
            st = ST.from_base13(js, nz)
        f = ST.fold(st)
        self.assertEqual(f["schema"], ST.SCHEMA_B13)
        self.assertIn("rates", f["not_held"])
        for j, k in enumerate(keep):
            a, b = full["problem_of"][k], f["problem_of"][j]
            self.assertEqual(a < 0, b < 0)
            if a >= 0:
                self.assertEqual(full["shas"][a], f["shas"][b])
        self.assertEqual(sorted(full["weight"].tolist()), sorted(f["weight"].tolist()))
        self.assertEqual(f["skipped"], {"WALL": [1, 100000]})

    def test_the_adapter_names_a_wall_station_by_its_rims_rate(self):
        """P10AE-R36: base 13 holds no wall row: the share table's reading fills one rate
        pair a wall station: above GAMMA_MAX WALL-RATE, NaN WALL-NO-RATE, within it WALL
        (base 13 holds no problem of a wall station); a reading not one pair a station is
        refused by name."""
        got = {}
        with tempfile.TemporaryDirectory() as tmp:
            js, nz, keep = b13(tmp)
            j = [i for i, k in enumerate(keep) if ROWS[k][4] & ST.FLAG_WALL_INSIDE]
            p = os.path.join(tmp, "rates.npz")
            for rate, cause in (
                (0.2, "WALL-RATE"),
                (np.nan, "WALL-NO-RATE"),
                (0.01, "WALL"),
            ):
                np.savez(p, station=np.array(j), rate=np.array([[-0.01, rate]]))
                f = ST.fold(ST.from_base13(js, nz, p))
                got[cause] = (f["skipped"], f["fields_read"][-1])
            np.savez(p, station=np.array(j + j), rate=np.zeros((2, 2)))
            with self.assertRaises(ST.StationRefused) as cm:
                ST.from_base13(js, nz, p)
        for cause, (skipped, last) in got.items():
            self.assertEqual((skipped, last), ({cause: [1, 100000]}, "wall_rate"))
        self.assertEqual(cm.exception.field, "wall_rate")

    def test_adapter_refused_by_name(self):
        """base 13's records: a weight that is not its cell's length, a WALL with no flag, a
        problem whose sha is not base 13's, an index that resolves to nothing."""

        def planted(change, field):
            with tempfile.TemporaryDirectory() as tmp:
                js, nz, _ = b13(tmp)
                z, rec = dict(np.load(nz)), json.load(open(js))
                change(z, rec)
                np.savez(nz, **z)
                json.dump(rec, open(js, "w"))
                st = ST.from_base13(js, nz)
            f = ST.fold(st)
            self.assertIn(field, f["refused"], f["refused"])
            self.assertEqual(f["refused"][field]["stations"], 1)
            self.assertEqual(f["skipped"]["REFUSED"][0], 1)

        planted(lambda z, r: z["w_um"].__setitem__(0, 0.25), "w_um")
        planted(lambda z, r: z["wall_in"].__setitem__(5, False), "flags")
        planted(lambda z, r: z["idx"].__setitem__(3, 7), "problem")
        planted(lambda z, r: z["s0"].__setitem__(1, 0.15), "s_lo")

        def other_sha(z, r):
            r["shas"][1] = "0" * 64
            z["idx"][4] = 0  # station 4 keeps problem 1 alone: one station refused

        planted(other_sha, "problem")

    def refused_file(self, field, head=None, change=None):
        """the whole file refused by field: a header key planted, or its listing changed."""
        with tempfile.TemporaryDirectory() as tmp:
            path = write(tmp, synth(), **(head or {}))
            if change is not None:
                with open(os.path.join(path, "header.json")) as f:
                    h = json.load(f)
                change(path, h)
                with open(os.path.join(path, "header.json"), "w") as f:
                    json.dump(h, f)
            with self.assertRaises(ST.StationRefused) as e:
                ST.read(path, SM.R_UM, 0.02)
        self.assertEqual(e.exception.field, field)

    def test_file_refused_by_name(self):
        """a file that is not the producer's lists as 12.9 words them is refused whole."""
        for field, head in (
            ("schema", dict(schema="p3b-stations-0")),
            ("units", dict(units="um")),
            ("R", dict(R=2.0)),
            ("t_R", dict(t_R=0.01)),
            ("a_R", dict(a_R=2.0)),
            ("n_stations", dict(n_stations=7)),
            ("n_sub", dict(n_sub=2)),
        ):
            self.refused_file(field, head)
        ok = dict(R=SM.R_UM * (1 + 1e-15))  # R as the producer's float makes it (1 ulp off)
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(ST.read(write(tmp, synth(), **ok), SM.R_UM, 0.02).n, 6)

        def drop(name):
            return lambda p, h: h.update(
                arrays=[r for r in h["arrays"] if r["name"] != name]
            )

        def edit(name, **kv):
            return lambda p, h: [r.update(kv) for r in h["arrays"] if r["name"] == name]

        self.refused_file("StationList.kap", change=drop("kap"))
        self.refused_file("StationList.kap", change=edit("kap", file="kap.npy"))
        self.refused_file("StationList.kap", change=edit("kap", sha256="0" * 64))
        self.refused_file("SubStretches.rate", change=edit("rate", dtype="<f4"))
        twice = lambda p, h: h["arrays"].append(dict(h["arrays"][0]))  # noqa: E731
        self.refused_file("StationList.claim_kind", change=twice)
        extra = lambda p, h: h["arrays"].append(
            dict(h["arrays"][0], name="owner_kind")
        )  # noqa: E731
        self.refused_file("StationList.owner_kind", change=extra)

    def plant(self, field, change, lists=None):
        """one planted fault: the stations refused by that field, counted."""
        lists = lists or synth()
        change(lists["StationList"], lists["SubStretches"])
        with tempfile.TemporaryDirectory() as tmp:
            f = ST.fold(stations(tmp, lists), PROCESS)
        self.assertIn(field, f["refused"], f["refused"])
        self.assertGreater(f["skipped"].get("REFUSED", [0])[0], 0)
        return f

    def test_station_refused_by_name(self):
        def at(name, k, value, sub=False):
            return lambda S, B: (B if sub else S)[name].__setitem__(k, value)

        def both(*fs):
            return lambda S, B: [f(S, B) for f in fs]

        self.plant("u", at("u", 1, [1.0, 1e-3, 0.0]))
        self.plant("n_z", at("n_z", 1, [0.0, 0.0, -1.0]))
        self.plant("s_lo", at("s_lo", 2, 0.3))  # overlaps the cell before it
        gaps = (at("s_lo", 1, 0.25), at("s", 1, 0.3), at("s_lo", 2, 0.45), at("s", 2, 0.5))
        self.plant("s_lo", both(*gaps))  # two gaps in one stretch (one is a loop's wrap)
        self.plant("s_hi", both(at("s_hi", 2, 0.4), at("s", 2, 0.4)))  # a cell of no length
        self.plant("s", at("s", 4, 2.0))
        self.plant("m_conductor", at("m_conductor", 0, 2))
        self.plant("m_relation", at("m_relation", 0, 0))
        self.plant("m_law", at("m_law", 0, 2))
        self.plant("m_sheet", at("m_sheet", 3, 1))  # a facing row before an own one
        self.plant("flags", at("flags", 5, 0))  # a dielectric in the box, no wall flag
        self.plant("w_side", at("w_side", 0, 2))
        self.plant("kR", at("kR", 0, 0.1))
        self.plant("h_facing", at("h_facing", 4, np.inf))  # NaN is none, infinite refused
        self.plant("claim_kind", at("claim_kind", 5, 2))
        self.plant("x", at("x", 0, [np.nan, 0.0, 0.0]))
        self.plant("sub_stretch", at("sub_stretch", 2, 1))  # a cell of another sub-stretch
        self.plant("SubStretches.v", at("v", 0, 1.0, True))  # v (s_hi - s_lo) / 2 > t / 8
        self.plant("SubStretches.rate", at("rate", 0, 1e-3, True))  # above v = 0
        self.plant("SubStretches.s_ev0", at("s_ev0", 1, 1.4, True))
        self.plant("SubStretches.stretch", at("stretch", 2, 0, True))
        f = self.plant(
            "m_relation", at("m_relation", 7, SAME)
        )  # OTHER called SAME: the fold
        self.assertEqual(f["refused"]["m_relation"]["first"], 4)
        f = self.plant("m_x_lo", at("m_x_lo", 1, 0.1))  # no own interval at the own edge
        self.assertEqual(f["weight"].tolist(), [400000, 500000])

    def test_a_station_p2_does_not_read_section_is_skipped_not_section(self):
        """erratum E12 (b): kap = kR = NaN marks a station whose P2 reading is not SECTION
        (no section problem): skipped NOT-SECTION, counted with its length, not refused; kap
        or kR alone NaN, or a NaN in another field, stays refused 'a value not finite'."""
        lists = synth()
        S = lists["StationList"]
        S["kap"][[0, 3]] = S["kR"][[0, 3]] = np.nan
        with tempfile.TemporaryDirectory() as tmp:
            f = ST.fold(stations(tmp, lists), PROCESS)
        self.assertEqual(f["refused"], {})
        self.assertEqual(f["skipped"], {"NOT-SECTION": [2, 500000], "WALL": [1, 100000]})
        self.assertEqual(f["problem_of"].tolist(), [-1, 0, 0, -1, 1, -1])
        self.assertEqual(f["weight"].tolist(), [400000, 200000])
        for field in ("kap", "kR", "m_x_hi", "s_hi"):
            f = self.plant(field, lambda S, B, n=field: S[n].__setitem__(1, np.nan))
            self.assertEqual(f["refused"][field]["why"], "a value not finite")
            self.assertNotIn("NOT-SECTION", f["skipped"])

    def test_a_frame_whose_n_z_is_down_is_read_by_the_frame_s_sign(self):
        """12.9 measures h along n_z = u x n_m, which erratum E1 makes -e_z on a chain
        walked metal-right: the section is read by the effective side (the record's side
        times the sign of n_z, P6-R87), so a station walked the other way (u reversed, every
        height negated) folds as it does walked the right way; a right-handed
        frame whose n_z is not vertical is refused by name (FRAME-NZ, counted)."""
        lists = synth()
        with tempfile.TemporaryDirectory() as tmp:
            f0 = ST.fold(stations(tmp, lists), PROCESS)
        S = lists["StationList"]
        for k in (3, 5):  # a member facing a sheet at 4.8, a wall station with one trace
            for name in ("u", "n_z", "h_facing"):
                S[name][k] = -S[name][k]
            S["w_seg"][S["w_off"][k] : S["w_off"][k + 1], 1::2] *= -1.0
        with tempfile.TemporaryDirectory() as tmp:
            f1 = ST.fold(stations(tmp, lists), PROCESS)
        self.assertEqual(f1["refused"], {})
        self.assertGreaterEqual(f0["problem_of"][3], 0)
        self.assertEqual(f1["problem_of"].tolist(), f0["problem_of"].tolist())
        self.assertEqual((f1["shas"], f1["skipped"]), (f0["shas"], f0["skipped"]))

        def tilted(S, B):  # turned by 1e-3 about u: right-handed, n_z not vertical
            c, s = np.cos(1e-3), np.sin(1e-3)
            S["n_m"][1], S["n_z"][1] = [0.0, c, s], [0.0, -s, c]

        f = self.plant("n_z", tilted)
        self.assertEqual(f["refused"]["n_z"]["stations"], 1)
        self.assertTrue(f["refused"]["n_z"]["why"].startswith("FRAME-NZ"))
        self.assertEqual(f["skipped"]["REFUSED"][0], 1)

    def test_the_rule_check_takes_off_the_stored_ends_rounding(self):
        """G4 (the producer's own check, 11.9): a cell of 8 ulp at s = 2 um is read at a v
        whose v (s_hi - s_lo) / 2 is 1.5 t / 8 (4 ulp of |s| off: 0.75 t / 8); 3 t / 8:
        refused."""
        s_hi, t8 = 2.0 + 16 * np.finfo(float).eps, 0.02 * SM.R_UM / 8

        def tiny(x):  # station 5, alone in sub-stretch 2: its cell [2, s_hi]
            def change(S, B):
                S["s_hi"][5], S["s"][5] = s_hi, 0.5 * (2.0 + s_hi)
                B["s_ev1"][2], B["v"][2] = s_hi, 2 * x * t8 / (s_hi - 2.0)

            return change

        self.plant("SubStretches.v", tiny(3.0))
        lists = synth()
        tiny(1.5)(lists["StationList"], lists["SubStretches"])
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(ST.fold(stations(tmp, lists), PROCESS)["refused"], {})

    def test_one_gap_is_a_loop_wrap(self):
        """a stretch's cells with one gap (a loop's start inside the stretch) stand."""
        lists = synth()
        lists["StationList"]["s_lo"][2], lists["StationList"]["s"][2] = 0.45, 0.5
        with tempfile.TemporaryDirectory() as tmp:
            f = ST.fold(stations(tmp, lists), PROCESS)
        self.assertEqual((f["refused"], f["weight"].tolist()), ({}, [550000, 500000]))

    def test_a_file_with_no_facing_sheet_and_no_dielectric_reads(self):
        """a ragged field with no row at all (no station faces a sheet, none holds a
        dielectric) is read, not a crash of the checks."""
        with tempfile.TemporaryDirectory() as tmp:
            f = ST.fold(stations(tmp, synth(ROWS[:3], {})), PROCESS)
        self.assertEqual((f["refused"], f["weight"].tolist()), ({}, [600000]))

    def test_the_station_record_is_read_beside_the_file(self):
        """P10AE-R41 (c): the record file (the lookup note's form) gives each station its
        sheet's side, K, K_cause and K_grow; a station on a sheet with no side, with no
        record at all, or 0.5 um off every recorded sheet (a sheet is matched within one
        quantum), is refused SHEET-SIDE; a record of another file, of another length,
        with no definition of metal or out of its domain is refused by name."""
        with tempfile.TemporaryDirectory() as tmp:
            st = stations(tmp, K_grow=np.full(6, 0.25))
            rec = ST.record(st, 0)
            none = ST.fold(stations(tmp + "/n", sides=((0.0, None),)), PROCESS)
            bare = ST.fold(stations(tmp + "/b", record=False), PROCESS)
            lists = synth()
            lists["StationList"]["x"][2, 2] = 0.5  # 0.5 um off both recorded sheets
            off = ST.fold(stations(tmp + "/o", lists, ((0.0, -1), (4.8, 1))), PROCESS)
            no_record = ST.record(ST.read(write(tmp + "/r", synth()), SM.R_UM, 0.02), 0)
        want = dict(
            source=ST.SCHEMA_P3B, substrate_side=-1, K=80, K_cause="NONE", K_grow=0.25
        )
        self.assertEqual(rec, dict(want, **MD))
        for f, n in ((none, 6), (bare, 6), (off, 1)):
            self.assertEqual(f["refused"]["substrate_side"]["stations"], n)
            self.assertIn("SHEET-SIDE", f["refused"]["substrate_side"]["why"])
        self.assertEqual(off["refused"]["substrate_side"]["first"], 2)
        self.assertIsNone(no_record)
        for field, kw in (
            ("schema", dict(head=dict(MD, schema="p6-station-record-0"))),
            ("stations_header_sha256", dict(head=dict(MD, stations_header_sha256="0"))),
            ("n_stations", dict(head=dict(MD, n_stations=7))),
            ("metal_definition", dict(head={"metal_definition": None})),
            ("StationSMP", dict(K_grow=np.zeros(5))),
            ("StationSMP", dict(sides=((0.0, -1), (0.0, 1)))),
        ):
            with tempfile.TemporaryDirectory() as tmp, self.assertRaises(
                ST.StationRefused
            ) as e:
                stations(tmp, **kw)
            self.assertEqual(e.exception.field, field)
        K, cause = np.full(6, 80, np.uint8), np.zeros(6, np.uint8)
        K[1], cause[2] = 100, 1  # K not 80 / 160; a cause at K 80
        with tempfile.TemporaryDirectory() as tmp:
            f = ST.fold(
                stations(tmp, K=K, K_cause=cause, K_grow=np.r_[np.zeros(5), -1.0]), PROCESS
            )
        got = {k: v["stations"] for k, v in f["refused"].items()}
        self.assertEqual(got, {"K": 2, "K_grow": 1})

    def test_the_fold_counts_records_that_differ(self):
        """P10AE-R38: a K-160 JUNCTION-GAP station behind a K-80 one: the problem takes K
        160 with its cause, counted by field; a problem whose stations hold both substrate
        sides keeps its representative's (P10AE-R45), counted; nothing refused."""
        lists = synth()
        S = lists["StationList"]
        S["h_facing"][4], S["x"][4, 2] = (
            -4.8,
            4.8,
        )  # station 4 on the top chip (R40: mirrored)
        K, cause = np.array([80, 160, 80, 80, 80, 80], np.uint8), np.array(
            [0, 1, 0, 0, 0, 0], np.uint8
        )
        with tempfile.TemporaryDirectory() as tmp:
            st = stations(
                tmp,
                lists,
                ((0.0, -1), (4.8, 1)),
                K=K,
                K_cause=cause,
                K_grow=np.full(6, 0.25),
            )
            f = ST.fold(st, PROCESS)
        got = [(p["K"], p["K_cause"], p["substrate_side"]) for p in f["record_of"]]
        self.assertEqual(got, [(160, "JUNCTION-GAP", -1), (80, "NONE", -1)])
        want = dict(substrate_side=1, K=1, K_cause=1, K_grow=0)
        self.assertEqual(f["record_differs"], want)
        self.assertEqual((f["k_rose"], f["both_sides"], f["refused"]), (1, 1, {}))

    def test_a_top_chip_station_is_read_mirrored(self):
        """P10AE-R40, R41: the canonical frame has the own substrate at h < 0: a top-chip
        station (its sheet's side +1: facing sheet at h = -4.8, its rim going up) and its
        bottom-chip mirror image give ONE problem key (one build serves both), the record
        the representative's side, both counted (P10AE-R45); a facing sheet in the own
        substrate's half, and a station on a
        sheet of no side (SHEET-SIDE), are refused by name."""
        fl, own, fac = ST.FLAG_WALL_INSIDE, [(0.0, 2.6, 0, SAME)], [(-A, A, 1, OTHER)]
        rows = [(0, 0, 0.0, 0.2, fl, own, 4.8, fac), (1, 1, 0.0, 0.2, fl, own, -4.8, fac)]
        walls = {0: [(5.0, 0.0, 5.0, -A)], 1: [(5.0, 0.0, 5.0, A)]}
        out = {}
        for name, sides in (("pair", (-1, 1)), ("in", (1, -1)), ("none", (-1, None))):
            lists = synth(rows, walls)
            lists["StationList"]["x"][1, 2] = 4.8
            with tempfile.TemporaryDirectory() as tmp:
                out[name] = ST.fold(
                    stations(tmp, lists, ((0.0, sides[0]), (4.8, sides[1]))), PROCESS
                )
        f = out["pair"]
        self.assertEqual((len(f["shas"]), f["problem_of"].tolist()), (1, [0, 0]))
        self.assertEqual(f["smps"][0]["facing"]["g"], 4.8)
        self.assertEqual(f["smps"][0]["walls"], [["own", 5.0, 1, 5.7]])
        self.assertEqual((f["record_of"][0]["substrate_side"], f["both_sides"]), (-1, 1))
        got = {n: {k: v["stations"] for k, v in out[n]["refused"].items()} for n in out}
        want = {"pair": {}, "in": {"h_facing": 2}, "none": {"substrate_side": 1}}
        self.assertEqual(got, want)

    def test_walls_are_read_from_the_traces(self):
        """E6: the producer's traces of walls AND floors: a rim vertical to a quantum from
        the own plane to the box's bottom is a step (served in the near ring); a foot inside
        the box needs its floor (then WALL-FLOOR, held: P10AE-R37); a foot with no floor, a
        floor with no rim and a bent rim are WALL-NOT-STEP; so is a rim with its floor that
        rises from the own plane into the vacuum, or hangs from the facing plane toward the
        own sheet (a rim goes INTO its sheet's substrate); a rim on the facing sheet
        WALL-FACING; an undecided vacuum side WALL-SIDE (E2); a rate above GAMMA_MAX at ANY
        end, x or h, WALL-RATE (P10AE-R36); flags bit 4 TRUNC-COND, bit 5 WALL-CURVED."""
        fl, own, fac = ST.FLAG_WALL_INSIDE, [(0.0, 2.6, 0, SAME)], [(-A, A, 1, OTHER)]
        cases = [
            ("member", [(5.0, 0.0, 5.0, -A)], 0),
            ("WALL-FLOOR", [(5.0, 0.0, 5.0, -2.0), (5.0, -2.0, A, -2.0)], 0),
            ("WALL-NOT-STEP", [(5.0, 0.0, 5.0, -2.0)], 0),
            ("WALL-NOT-STEP", [(5.0, 0.0, 5.0, -A), (4.0, -2.0, A, -2.0)], 0),
            ("WALL-NOT-STEP", [(5.0, 0.0, 5.01, -2.0), (5.01, -2.0, 5.01, -A)], 0),
            ("WALL-FACING", [(5.0, 4.8, 5.0, A)], 0),
            ("WALL-SIDE", [(5.0, 0.0, 5.0, -A)], 0),
            ("WALL-RATE", [(5.0, 0.0, 5.0, -A)], 0),
            ("member", [(5.0, 0.0, 5.0, -A)], 0),
            ("TRUNC-COND", [], ST.FLAG_TRUNC_COND),
            ("WALL-CURVED", [(5.0, 0.0, 5.0, -A)], ST.FLAG_WALL_CURVED),
            ("WALL-NOT-STEP", [(5.0, 0.0, 5.0, 2.0), (5.0, 2.0, A, 2.0)], 0),
            ("WALL-NOT-STEP", [(5.0, 4.8, 5.0, 2.0), (5.0, 2.0, A, 2.0)], 0),
        ]
        rows = [
            (k, k, 0.0, 0.02, (fl if w else 0) | b, own, 4.8, fac)
            for k, (_, w, b) in enumerate(cases)
        ]
        lists = synth(rows, {k: w for k, (_, w, _) in enumerate(cases)})
        S, B = lists["StationList"], lists["SubStretches"]
        S["w_side"][S["w_off"][6]] = 0
        B["v"][7:9] = 0.2
        B["rate"][B["r_off"][7] + 4 + 1] = 0.2  # the rim's h0 end moves at 0.2 > GAMMA_MAX
        B["rate"][B["r_off"][8] + 4 + 0] = 0.05  # its x0 end at 0.05: within the bound
        with tempfile.TemporaryDirectory() as tmp:
            f = ST.fold(stations(tmp, lists), PROCESS)
        got = {}
        for k, (word, _, _) in enumerate(cases):
            got.setdefault(word, 0)
            got[word] += 1
        self.assertEqual(f["refused"], {})
        self.assertEqual(
            {k: v[0] for k, v in f["skipped"].items()},
            {w: n for w, n in got.items() if w != "member"},
        )
        self.assertEqual(f["problem_of"][[0, 8]].tolist(), [0, 0])
        self.assertEqual(f["smps"][0]["walls"], [["own", 5.0, 1, 5.7]])

    def test_fields_read_are_held(self):
        """the plan reads under 'base13-sr1' only the fields the adapter holds (R28), under
        'p3b-stations-1' fields of the producer's lists (12.9)."""
        self.assertTrue(set(ST.FIELDS_READ[ST.SCHEMA_B13]) <= set(ST.B13_HELD))
        names = set(ST.STATION_LIST) | {"SubStretches." + k for k in ST.SUB_STRETCHES}
        self.assertTrue(set(ST.FIELDS_READ[ST.SCHEMA_P3B]) <= names)
        self.assertEqual(set(ST.B13_NOT_HELD) & set(ST.B13_HELD), set())


if __name__ == "__main__":
    unittest.main()
