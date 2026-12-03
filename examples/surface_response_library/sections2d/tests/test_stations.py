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
# stretch, chain, s_lo, s_hi, flags, own [(x0, x1, cond, rel)], facing h, facing intervals
ROWS = [
    (0, 0, 0.0, 0.2, 0, [(0.0, A, 0, 0)], np.nan, []),
    (0, 0, 0.2, 0.4, 0, [(0.0, A, 0, 0)], np.nan, []),
    (0, 0, 0.4, 0.6, 0, [(0.0, A, 0, 0)], np.nan, []),
    (0, 0, 0.1, 0.1, ST.FLAG_ANCHOR, [(0.0, A, 0, 0)], np.nan, []),
    (
        1,
        1,
        1.0,
        1.3,
        0,
        [(-A, -2.0, 1, 1), (0.0, 2.6, 0, 0), (4.0, A, 1, 1)],
        4.8,
        [(-A, A, 1, 1)],
    ),
    (
        1,
        1,
        1.3,
        1.5,
        0,
        [(-A, -2.0, 1, 1), (0.0, 2.6, 0, 0), (4.0, A, 1, 1)],
        4.8,
        [(-A, A, 1, 1)],
    ),
    (2, 2, 2.0, 2.1, ST.FLAG_WALL_INSIDE, [(0.0, A, 0, 0)], np.nan, []),
]
DIEL_ROWS = {6: [(1.0, -0.5, 1.0, 0.0)]}  # station 6: a pocket rim in its box


def ragged(rows, n_cols):
    off = np.r_[0, np.cumsum([len(r) for r in rows])].astype(np.int64)
    flat = [v for r in rows for v in r]
    return off, np.array(flat, float).reshape(-1, n_cols)


def synth(rows=ROWS, diel=DIEL_ROWS, record=True):
    """the full set of 'p3b-stations-1' for rows: a straight own edge along x, its stretches
    between two events, no rate (v = 0); with the station's record (the own substrate at
    -n_z: substrate_side -1, K 80, no cause, K_grow 0) unless record is False."""
    n = len(rows)
    col = lambda i, dt: np.array([r[i] for r in rows], dt)  # noqa: E731
    s_lo, s_hi = col(2, float), col(3, float)
    ends = {
        k: (s_lo[col(0, int) == k].min(), s_hi[col(0, int) == k].max())
        for k in set(col(0, int))
    }
    a = dict(
        owner_stretch=col(0, np.int32),
        owner_claim=col(0, np.int32),
        owner_kind=np.zeros(n, np.uint8),
        chain=col(1, np.int32),
        s=0.5 * (s_lo + s_hi),
        s_lo=s_lo,
        s_hi=s_hi,
        x=np.zeros((n, 3)),
        u=np.tile([1.0, 0, 0], (n, 1)),
        n_m=np.tile([0, 1.0, 0], (n, 1)),
        n_z=np.tile([0, 0, 1.0], (n, 1)),
        kap=np.zeros(n),
        kR=np.zeros(n),
        flags=col(4, np.uint8),
        s_ev0=np.array([ends[r[0]][0] for r in rows]),
        s_ev1=np.array([ends[r[0]][1] for r in rows]),
        ev0_kind=np.zeros(n, np.uint8),
        ev1_kind=np.zeros(n, np.uint8),
        v=np.zeros(n),
        n_cells=np.ones(n, np.int32),
        fac_h=col(6, float),
    )
    for part, i in (("own", 5), ("fac", 7)):
        off, iv = ragged([r[i] for r in rows], 4)
        a[part + "_off"], a[part + "_x"] = off, iv[:, :2].copy()
        a[part + "_cond"], a[part + "_rel"] = iv[:, 2].astype(np.int32), iv[:, 3].astype(
            np.uint8
        )
        a[part + "_law"], a[part + "_rate"] = np.zeros(len(iv), np.uint8), np.zeros(
            (len(iv), 2)
        )
    a["diel_off"], a["diel_seg"] = ragged([diel.get(k, []) for k in range(n)], 4)
    a["diel_flag"] = np.ones(len(a["diel_seg"]), np.uint8)
    a["diel_side"] = np.ones(len(a["diel_seg"]), np.int8)  # the pocket at x > x_w (P3B-R20)
    if record:
        a.update(substrate_side=np.full(n, -1, np.int8), K=np.full(n, 80, np.uint8))
        a.update(K_cause=np.zeros(n, np.uint8), K_grow=np.zeros(n))
    return a


def write(path, arrays, **head):
    """the preflight's file form: header.json and one .npy a field."""
    os.makedirs(path, exist_ok=True)
    listed = {}
    for name, x in arrays.items():
        np.save(os.path.join(path, name + ".npy"), x)
        listed[name] = dict(dtype=str(x.dtype), shape=list(x.shape), sha256=ST.array_sha(x))
    h = dict(
        schema=ST.SCHEMA_P3B,
        units="um",
        R=SM.R_UM,
        t_R=0.02,
        kap_sign=ST.KAP_SIGN,
        n_conductors=2,
        arrays=listed,
    )
    if (
        "K" in arrays
    ):  # the record's one definition of metal (T2), unless the test names one
        h["metal_definition"] = "p3b-conductors planted"
    h.update(head)
    with open(os.path.join(path, "header.json"), "w") as f:
        json.dump(h, f)
    return path


def b13(path, rows=ROWS):
    """the same stations as base 13's SR1 records (sr1_13's json and .stations.npz): the
    SMPs of the READ ones folded into problems; the anchor is no station there; a wall WALL.
    """
    full = ST.Stations(ST.SCHEMA_P3B, {"R": SM.R_UM}, synth(rows))
    order, probs, keep, idx, status = {}, [], [], [], []
    for k, r in enumerate(rows):
        if r[4] & ST.FLAG_ANCHOR:
            continue
        keep.append(k)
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
        g=a["chain"][keep].astype(np.int64),
        s0=a["s_lo"][keep],
        s1=a["s_hi"][keep],
        w_um=a["s_hi"][keep] - a["s_lo"][keep],
        wall_in=np.array(status) == 1,
        wall_out=np.zeros(len(keep), bool),
        status=np.array(status, np.int8),
        idx=np.array(idx, np.int64),
        anc_status=np.zeros(1, np.int8),
    )
    return js, nz, keep


MD = {
    "metal_definition": "p3b-conductors planted"
}  # the record's one definition of metal (T2)


class TestStations(unittest.TestCase):
    def test_full_set_read_and_fold(self):
        with tempfile.TemporaryDirectory() as tmp:
            st = ST.read(write(tmp, synth()), SM.R_UM, 0.02)
        f = ST.fold(st, PROCESS)
        self.assertEqual(f["weight"].tolist(), [600000, 500000])
        self.assertEqual(f["problem_of"].tolist(), [0, 0, 0, -1, 1, 1, -1])
        self.assertEqual(f["skipped"], {"ANCHOR": [1, 0], "WALL": [1, 100000]})
        self.assertEqual(
            (f["refused"], f["schema"], f["not_held"]), ({}, ST.SCHEMA_P3B, [])
        )
        self.assertEqual(f["smps"][1]["facing"]["g"], 4.8)
        self.assertEqual(
            sorted(g["kind"] for g in f["smps"][1]["groups"]), ["OTHER", "OWN"]
        )

    def test_same_stations_under_each_schema_fold_alike(self):
        """ruling P10AE-R28's test (the fold's half; the cover's half is plan.py's)."""
        with tempfile.TemporaryDirectory() as tmp:
            full = ST.fold(ST.read(write(tmp, synth()), SM.R_UM, 0.02), PROCESS)
            js, nz, keep = b13(tmp)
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

    def test_file_refused_by_name(self):
        """a file that is not the full set of its schema is refused whole, by the field."""
        cases = [
            ("schema", dict(schema="p3b-stations-0")),
            ("R", dict(R=2.0)),
            ("t_R", dict(t_R=0.01)),
            ("kap_sign", dict(kap_sign="metal-concave-positive")),
        ]
        for field, head in cases:
            with tempfile.TemporaryDirectory() as tmp, self.assertRaises(
                ST.StationRefused
            ) as e:
                ST.read(write(tmp, synth(), **head), SM.R_UM, 0.02)
            self.assertEqual(e.exception.field, field)
        for field in ("own_rate", "kap"):
            with tempfile.TemporaryDirectory() as tmp:
                a = synth()
                path = write(tmp, a)
                if field == "own_rate":
                    os.remove(os.path.join(path, "own_rate.npy"))
                    h = json.load(open(os.path.join(path, "header.json")))
                    del h["arrays"]["own_rate"]
                    json.dump(h, open(os.path.join(path, "header.json"), "w"))
                else:
                    np.save(
                        os.path.join(path, "kap.npy"), a["kap"] + 1e-3
                    )  # not the header's sha
                with self.assertRaises(ST.StationRefused) as e:
                    ST.read(path, SM.R_UM, 0.02)
                self.assertEqual(e.exception.field, field)
        for rows, field in ((2, "diel_rate"), (1, None)):  # P10AE-R36: one pair a row
            with tempfile.TemporaryDirectory() as tmp:
                path = write(tmp, dict(synth(), diel_rate=np.zeros((rows, 2))))
                if field is None:
                    self.assertIn("diel_rate", ST.read(path, SM.R_UM, 0.02).a)
                    continue
                with self.assertRaises(ST.StationRefused) as e:
                    ST.read(path, SM.R_UM, 0.02)
                self.assertEqual(e.exception.field, field)

    def plant(self, field, change):
        """one planted fault: the stations refused by that field, counted."""
        a = synth()
        change(a)
        with tempfile.TemporaryDirectory() as tmp:
            st = ST.read(write(tmp, a), SM.R_UM, 0.02)
        f = ST.fold(st, PROCESS)
        self.assertIn(field, f["refused"], f["refused"])
        self.assertGreater(f["skipped"].get("REFUSED", [0])[0], 0)
        return f

    def test_station_refused_by_name(self):
        def at(name, k, value):
            return lambda a: a[name].__setitem__(k, value)

        def both(*fs):
            return lambda a: [f(a) for f in fs]

        self.plant("u", at("u", 1, [1.0, 1e-3, 0.0]))
        self.plant("n_z", at("n_z", 1, [0.0, 0.0, -1.0]))
        self.plant("s_lo", at("s_lo", 2, 0.3))  # overlaps the cell before it
        gaps = (at("s_lo", 1, 0.25), at("s", 1, 0.3), at("s_lo", 2, 0.45), at("s", 2, 0.5))
        self.plant("s_lo", both(*gaps))  # two gaps in one stretch (one is a loop's wrap)
        self.plant(
            "s_hi", both(at("s_hi", 2, 0.4), at("s", 2, 0.4))
        )  # no length, no anchor flag
        self.plant("s", at("s", 4, 2.0))
        self.plant("own_cond", at("own_cond", 0, 2))
        self.plant("own_rel", at("own_rel", 0, 2))
        self.plant("flags", at("flags", 6, 0))  # a dielectric in the box, no wall flag
        self.plant("kR", at("kR", 0, 0.1))
        self.plant(
            "fac_h", at("fac_h", 4, np.inf)
        )  # NaN is none, an infinite height refused
        self.plant("v", at("v", 0, 1.0))  # v (s_hi - s_lo) / 2 = 0.1 > t / 8
        self.plant("own_rate", at("own_rate", 0, [0.0, 1e-3]))  # above v = 0
        self.plant("s_ev0", at("s_ev0", 5, 1.4))
        self.plant("owner_kind", at("owner_kind", 5, 2))
        self.plant("x", at("x", 0, [np.nan, 0.0, 0.0]))
        f = self.plant(
            "own_rel", at("own_rel", 4, 0)
        )  # OTHER called SAME: found at the fold
        self.assertEqual(f["refused"]["own_rel"]["first"], 4)
        f = self.plant("own_x", at("own_x", 1, [0.1, A]))  # no own interval at the own edge
        self.assertEqual(f["weight"].tolist(), [400000, 500000])

    def test_one_gap_is_a_loop_wrap(self):
        """a stretch's cells with one gap (a loop's start inside the stretch) stand."""
        a = synth()
        a["s_lo"][2], a["s"][2] = 0.45, 0.5
        with tempfile.TemporaryDirectory() as tmp:
            f = ST.fold(ST.read(write(tmp, a), SM.R_UM, 0.02), PROCESS)
        self.assertEqual((f["refused"], f["weight"].tolist()), ({}, [550000, 500000]))

    def test_a_file_with_no_facing_sheet_and_no_dielectric_reads(self):
        """a ragged field with no row at all (no station faces a sheet, none holds a
        dielectric) is read, not a crash of the checks."""
        with tempfile.TemporaryDirectory() as tmp:
            f = ST.fold(ST.read(write(tmp, synth(ROWS[:3], {})), SM.R_UM, 0.02), PROCESS)
        self.assertEqual((f["refused"], f["weight"].tolist()), ({}, [600000]))

    def test_the_station_record_read_with_the_stations(self):
        """P10AE-R32: the product's record of each station (substrate side, K, K_cause,
        K_grow) read all or none, checked by field; each problem keeps its first station's
        where they are equal (P10AE-R38).
        """
        recs = lambda: dict(  # noqa: E731
            substrate_side=np.full(len(ROWS), -1, np.int8),
            K=np.full(len(ROWS), 80, np.uint8),
            K_cause=np.zeros(len(ROWS), np.uint8),
            K_grow=np.full(len(ROWS), 0.25),
        )
        rd = lambda p, a, **h: ST.read(write(p, a, **h), SM.R_UM, 0.02)  # noqa: E731
        with tempfile.TemporaryDirectory() as tmp:
            f = ST.fold(rd(tmp, dict(synth(), **recs()), **MD), PROCESS)
            g = ST.fold(rd(tmp + "/b", synth(record=False)), PROCESS)
            r = recs()
            del r["K_grow"]
            with self.assertRaises(ST.StationRefused) as cm:
                rd(tmp + "/c", dict(synth(record=False), **r), **MD)
            with self.assertRaises(ST.StationRefused) as cm2:
                rd(tmp + "/d", dict(synth(), **recs()), metal_definition=None)
        want = dict(source=ST.SCHEMA_P3B, substrate_side=-1, K=80, K_cause="NONE")
        want.update(K_grow=0.25, metal_definition=MD["metal_definition"])
        self.assertEqual((f["record_of"], f["refused"]), ([want, want], {}))
        # P10AE-R41: no record of the side: every station whose frame is read is refused
        self.assertEqual(
            (g["record_of"], g["refused"]["substrate_side"]["stations"]), ([], 6)
        )
        self.assertEqual(
            (cm.exception.field, cm2.exception.field), ("K_grow", "metal_definition")
        )
        for name, k, v in (
            ("substrate_side", 0, 0),
            ("substrate_side", 3, 0),  # on the anchor, whose frame is never read (R40)
            ("K", 1, 160),
            ("K_grow", 2, np.nan),
            ("K_grow", 2, -0.25),  # P10AE-R39: a negative wall move
        ):
            r = recs()
            r[name][k] = v
            with tempfile.TemporaryDirectory() as tmp:
                h = ST.fold(rd(tmp, dict(synth(), **r), **MD), PROCESS)
            self.assertEqual(h["refused"][name]["stations"], 1, name)

    def test_the_fold_counts_records_that_differ(self):
        """P10AE-R38: a K-160 JUNCTION-GAP station behind a K-80 one: the problem takes K
        160 with its cause, counted by field; a problem whose stations hold both substrate
        sides records the set, counted; nothing refused."""
        r = dict(
            substrate_side=np.array([-1, -1, -1, -1, -1, 1, -1], np.int8),
            K=np.array([80, 160, 80, 80, 80, 80, 80], np.uint8),
            K_cause=np.array([0, 1, 0, 0, 0, 0, 0], np.uint8),
            K_grow=np.full(len(ROWS), 0.25),
        )
        with tempfile.TemporaryDirectory() as tmp:
            a = dict(synth(), **r)
            a["fac_h"][5] = -4.8  # the top chip's form of station 4 (P10AE-R40: mirrored)
            f = ST.fold(ST.read(write(tmp, a, **MD), SM.R_UM, 0.02), PROCESS)
        got = [(p["K"], p["K_cause"], p["substrate_side"]) for p in f["record_of"]]
        self.assertEqual(got, [(160, "JUNCTION-GAP", -1), (80, "NONE", [-1, 1])])
        want = dict(substrate_side=1, K=1, K_cause=1, K_grow=0)
        self.assertEqual(f["record_differs"], want)
        self.assertEqual((f["k_rose"], f["both_sides"], f["refused"]), (1, 1, {}))

    def test_a_top_chip_station_is_read_mirrored(self):
        """P10AE-R40, R41: the canonical frame has the own substrate at h < 0: a top-chip
        station (substrate_side +1: facing sheet at h = -4.8, its step going up) and its
        bottom-chip mirror image give ONE problem key (one build serves both), the record
        holding both sides; a facing sheet in the own substrate's half, and a station with
        no record of the side (SHEET-SIDE), are refused by name."""
        fl, own, fac = ST.FLAG_WALL_INSIDE, [(0.0, 2.6, 0, 0)], [(-A, A, 1, 1)]
        rows = [(0, 0, 0.0, 0.2, fl, own, 4.8, fac), (1, 1, 0.0, 0.2, fl, own, -4.8, fac)]
        diel = {0: [(5.0, 0.0, 5.0, -A)], 1: [(5.0, 0.0, 5.0, A)]}
        out = {}
        for name, sides in (("pair", [-1, 1]), ("in", [1, -1]), ("none", None)):
            a = dict(synth(rows, diel), diel_rate=np.zeros((2, 2)))
            if sides is None:
                a = {k: v for k, v in a.items() if k not in ST.RECORD}
            else:
                a["substrate_side"] = np.array(sides, np.int8)
            with tempfile.TemporaryDirectory() as tmp:
                out[name] = ST.fold(ST.read(write(tmp, a), SM.R_UM, 0.02), PROCESS)
        f = out["pair"]
        self.assertEqual((len(f["shas"]), f["problem_of"].tolist()), (1, [0, 0]))
        self.assertEqual(f["smps"][0]["facing"]["g"], 4.8)
        self.assertEqual(f["smps"][0]["walls"], [["own", 5.0, 1, 5.7]])
        self.assertEqual(
            (f["record_of"][0]["substrate_side"], f["both_sides"]), ([-1, 1], 1)
        )
        got = {n: {k: v["stations"] for k, v in out[n]["refused"].items()} for n in out}
        self.assertEqual(
            got, {"pair": {}, "in": {"fac_h": 2}, "none": {"substrate_side": 2}}
        )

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

    def test_fields_read_are_held(self):
        """the plan reads under 'base13-sr1' only the fields the adapter holds (R28)."""
        self.assertTrue(set(ST.FIELDS_READ[ST.SCHEMA_B13]) <= set(ST.B13_HELD))
        full = ST.full_set()
        self.assertTrue(set(ST.FIELDS_READ[ST.SCHEMA_P3B]) <= set(full))
        self.assertEqual(set(ST.B13_NOT_HELD) & set(ST.B13_HELD), set())


if __name__ == "__main__":
    unittest.main()
