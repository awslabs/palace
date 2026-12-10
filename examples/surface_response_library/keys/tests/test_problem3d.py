# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""keys/problem3d.py: the preflight form read back as written, every refusal by name, the
names (key digest, tie key) and the builder's inputs read by the tool of record
(devcut.entrycheck, devcut.entry). Synthetic owners only (keys/tests/synthetic3d.py)."""

import copy
import json
import math
import os
import random
import tempfile
import unittest

import numpy as np

from devcut import entry as DE
from devcut import entrycheck as EC
from keys import pairs as PR
from keys import pairset as PS
from keys import problem3d as P3
from keys.tests import synthetic3d as SY


def owners3():
    """Three owners: two corners (one turned by 90 deg in the device) and a window."""
    a = SY.place(PS.plain3d(), 4, O=(100.0, 50.0))
    b = SY.place(
        PS.plain3d(dz=2.5),
        7,
        K=160,
        cause="OTHER-PLANE-METAL",
        O=(-30.0, 8.0),
        M=(0.0, 1.0, -1.0, 0.0),
    )
    w = SY.place(PS.plain3d(), 2, family="window", weight=123456, O=(0.5, 0.25))
    w["kind"] = PR.KINDS.index("window-plain")
    return [a, b, w]


class TestPreflightForm(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.d = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, problems=None, meta=None, tier=None):
        problems = owners3() if problems is None else problems
        P3.write_preflight(
            self.d, meta or SY.meta(), problems, tier or SY.tiers(problems, 9)
        )
        return problems

    def test_read_back_in_owner_order(self):
        problems = self.write(random.Random(5).sample(owners3(), 3))
        got = P3.read_preflight(self.d)
        self.assertEqual([P["owner"] for P in got["problems"]], [2, 4, 7])
        want = {P["owner"]: P for P in problems}
        for P in got["problems"]:
            Q = want[P["owner"]]
            for k in (
                "kind",
                "lab",
                "cond",
                "own",
                "K",
                "K_cause",
                "family",
                "weight",
                "box",
            ):
                self.assertEqual(P[k], Q[k], k)
            self.assertEqual(repr(P["dz"]), repr(Q["dz"]))
            self.assertEqual(
                P["readings"][0]["a"], [tuple(q) for q in Q["readings"][0]["a"]]
            )
            self.assertEqual(P["A"], [tuple(q) for q in Q["A"]])
            self.assertEqual(P["S"], [[tuple(q) for q in s] for s in Q["S"]])
        self.assertEqual(got["n_owners"], 9)
        self.assertEqual(
            sorted(got["sha256"]), ["owners.npz", "preflight.json", "problems3d.npz"]
        )

    def refused(self, code, change_arrays=None, meta=None, problems=None):
        self.write(problems=problems, meta=meta)
        if change_arrays:
            path = os.path.join(self.d, "problems3d.npz")
            with np.load(path) as f:
                z = {k: f[k] for k in f.files}
            change_arrays(z)
            with open(path, "wb") as f:
                np.savez(f, **z)
        with self.assertRaises(P3.PreflightRefused) as c:
            P3.read_preflight(self.d)
        self.assertEqual(c.exception.code, code)

    def test_refusals_of_the_arrays(self):
        self.refused("ARRAYS", lambda z: z.update(p_phi=np.zeros(3)))
        self.refused("ARRAYS", lambda z: z.pop("p_box_w"))
        self.refused("DTYPE", lambda z: z.update(p_weight=z["p_weight"].astype(np.float64)))
        self.refused("CSR", lambda z: z.update(o_off=z["o_off"][::-1].copy()))
        self.refused("SHAPE", lambda z: z.update(p_box=z["p_box"][:, :3].copy()))

    def test_refusals_of_the_records(self):
        def k160_none(z):
            z["p_K"][0] = 160

        def owner_twice(z):
            z["p_owner"][1] = z["p_owner"][0]

        def window_as_corner(z):
            z["p_family"][:] = 0

        def box_turned_off(z):
            z["p_box_M"][0] = [1.0, 0.0, 0.0, 1.0 + 1e-9]

        def other_profile(z):
            z["p_profile"][0, 0] = 0.2

        self.refused("K-RECORD", k160_none, problems=[SY.place(PS.plain3d(), 0)])
        self.refused("OWNER", owner_twice)
        self.refused("OWNER", window_as_corner)
        self.refused("K-RECORD", box_turned_off)
        self.refused("PROFILE", other_profile)

    def refused_meta(self, code, edit):
        """preflight.json edited after the writer (its counts are the problems' own)."""
        self.write()
        path = os.path.join(self.d, "preflight.json")
        with open(path) as f:
            m = json.load(f)
        edit(m)
        P3.write_json(path, m)
        with self.assertRaises(P3.PreflightRefused) as c:
            P3.read_preflight(self.d)
        self.assertEqual(c.exception.code, code)

    def test_refusals_of_the_form_at_the_read(self):  # review MINOR-2: each by its name
        self.assertEqual(P3.RULE_VERSION, DE.RULE_VERSION)  # the builder's class statement
        self.refused("RULE-VERSION", meta=SY.meta(rule_version="10b"))
        self.assertEqual(P3.RULE_VERSION, "10a-19i")  # ruling RV-R1: round 19i's rules
        self.refused("RULE-VERSION", meta=SY.meta(rule_version="10a"))  # the rules before them
        self.refused("FIELD", meta=SY.meta(mesh_sha256="x"))
        self.refused_meta("COUNTS", lambda m: m.update(counts={}))
        self.refused_meta("COUNTS", lambda m: m.update(counts=dict(corners=99, windows=99)))
        self.refused("K-SOURCE", meta=SY.meta(k_source="ONE-COUNT"))  # K 80 NONE
        undecided = lambda z: (z["p_K"].fill(160), z["p_K_cause"].fill(4))  # noqa: E731
        self.refused("K-SOURCE", undecided)  # UNDECIDED under K-ON-REACH
        self.write(meta=SY.meta(k_source="ONE-COUNT"))
        path = os.path.join(self.d, "problems3d.npz")
        with np.load(path) as f:
            z = {k: f[k] for k in f.files}
        undecided(z)
        np.savez(path, **z)
        self.assertEqual(len(P3.read_preflight(self.d)["problems"]), 3)  # the one count
        port, single = P3.PORT_KIND, PR.KINDS.index("corner-single-vertex")
        window = lambda z: int(np.flatnonzero(z["p_family"] == 1)[0])  # noqa: E731
        self.refused("KIND", lambda z: z["p_kind"].__setitem__(window(z), port))
        self.refused("KIND", lambda z: z["p_kind"].__setitem__(0, 99))
        self.refused("FAMILY", lambda z: z["p_kind"].__setitem__(window(z), single))
        sheets = [dict(z=0.0, substrate_side=0), dict(z=4.8, substrate_side=1)]
        self.refused("SHEET-SIDE", meta=SY.meta(sheets=sheets))
        self.refused("SHEETS", lambda z: z["p_z0"].fill(np.nan))
        self.refused("SHEETS", lambda z: z["p_zf"].fill(4.8))  # a one-sheet problem's zf
        self.refused("FRAME", lambda z: z.update(r_M=2.0 * z["r_M"]))
        rows = SY.place(PS.plain3d(), 0)
        rows["rows"] = [[0, 1, 2, 3] + [math.nan] * 7]
        self.refused("ROWS", problems=[rows])
        bare = SY.place(PS.plain3d(), 0)
        bare["owned"] = []
        self.refused("OWNED", problems=[bare])

    def test_an_owned_row_has_one_form_its_role_code_1_signature(self):  # P10BC-R166, P6-R121
        """THE PRODUCT'S FORM (a corner's run: Group 1, Conductor 1, Slot 0, Role 1, R, X0, Y0, z0, X1, Y1, z0; um) is
        read and kept in the problem file as four ints; a row of role 0 (Boundary), group 2, slot 1, or a conductor below
        1 or not whole is refused ROWS with the row."""
        self.assertEqual(P3.OWNED_ROLE_CODES, {1: "Signature", 0: "Boundary"})
        self.assertEqual(P3.OWNED_ROLE_CODES[P3.OWNED_ROW_ROLE], "Signature")
        good = [1, 1, 0, 1, 1.9, 0.5, 0.0, 0.0, 1.0, 0.0, 0.0]
        for k, v in ((3, 0), (0, 2), (2, 1), (1, 0), (1, 1.5)):
            with self.subTest(field=k, value=v):
                p = SY.place(PS.plain3d(), 0)
                p["rows"] = [good, good[:k] + [v] + good[k + 1 :]]
                self.refused("ROWS", problems=[p])
        p = SY.place(PS.plain3d(), 0)
        p["rows"] = [good, good[:5] + [1.0, 0.0, 0.0, 1.5, 0.0, 0.0]]
        self.write(problems=[p])
        got = P3.read_preflight(self.d)
        (Q,) = got["problems"]
        self.assertEqual(Q["rows"][0], [float(v) for v in good])
        owned = P3.problem_file(Q, got["meta"], [])["owned"]
        self.assertEqual([r[:4] for r in owned], [[1, 1, 0, 1]] * 2)
        self.assertTrue(all(type(v) is int for r in owned for v in r[:4]))

    def test_refusals_of_the_meta(self):
        self.refused("FIELD", meta=dict(SY.meta(), extra=1))
        self.refused("VERSION", meta=SY.meta(preflight_version=2))
        self.refused("FIELD", meta=SY.meta(k_source="BUILDER"))
        self.refused("FIELD", meta=SY.meta(R_um=2))
        one = [SY.place(PS.plain3d(), 0), SY.place(PS.plain3d(), 1, K=160, cause="BOTH")]
        self.refused("K-SOURCE", meta=SY.meta(k_source="ONE-COUNT"), problems=one)

    def test_a_problem_the_distance_refuses_is_listed(self):
        bad = SY.place(PS.plain3d(), 3)
        bad["readings"][0]["a"][0] = (
            2.0**-120,
            -1.0,
        )  # outside the exact predicates' domain (P6-R42)
        self.write([SY.place(PS.plain3d(), 1), bad])
        got = P3.read_preflight(self.d)
        self.assertEqual([P["owner"] for P in got["problems"]], [1])
        self.assertEqual(got["refused"], [(3, "domain")])


class TestNames(unittest.TestCase):
    def test_the_digest_names_exact_bytes_the_tie_key_one_pm(self):
        A = SY.place(PS.plain3d(), 0)
        B = SY.place(PS.plain3d(), 1)
        B["readings"][0]["a"][1] = (math.nextafter(-2.0, 0.0), 0.0)
        self.assertEqual(
            P3.key_digest(A), EC.canon_digest(P3.problem_record(A)["readings"])
        )
        self.assertNotEqual(P3.key_digest(A), P3.key_digest(B))
        self.assertEqual(P3.tie_key(A, SY.R_UM), P3.tie_key(B, SY.R_UM))
        B["readings"][0]["a"][1] = (-2.0 + 1e-6, 0.0)  # 1.9 pm
        self.assertNotEqual(P3.tie_key(A, SY.R_UM), P3.tie_key(B, SY.R_UM))

    def test_the_tie_key_is_free_of_numbers_and_orders(self):
        A = PS.add_piece(PS.plain3d(), (-3.0, 1.0), (3.0, 1.0), PR.OTHER, 9, 2.0)
        B = PS.add_piece(PS.plain3d(), (-3.0, 1.0), (3.0, 1.0), PR.OTHER, 4, 2.0)
        B["cond"], B["own"] = [7, 7, 4], [7]  # the own conductor renumbered
        for P in (B,):
            r = P["readings"][0]
            for k in ("a", "b"):
                r[k] = r[k][::-1]
            P["lab"], P["cond"], P["maxdepth"] = (
                P["lab"][::-1],
                P["cond"][::-1],
                P["maxdepth"][::-1],
            )
        self.assertEqual(P3.tie_key(A, SY.R_UM), P3.tie_key(B, SY.R_UM))
        C = PS.add_piece(
            PS.plain3d(), (-3.0, 1.0), (3.0, 1.0), PR.OTHER, 1, 2.0
        )  # the own conductor: a partition
        self.assertNotEqual(P3.tie_key(A, SY.R_UM), P3.tie_key(C, SY.R_UM))

    def test_ground_is_merged_in_the_record(self):
        A = PS.add_piece(PS.plain3d(), (-3.0, 1.0), (3.0, 1.0), PR.OTHER, 5, 2.0)
        B = PS.add_piece(
            PS.plain3d(), (-3.0, 1.0), (3.0, 1.0), 2, 5, 2.0
        )  # the reference's GROUND label
        self.assertEqual(P3.key_digest(A), P3.key_digest(B))


class TestBuilderInputs(unittest.TestCase):
    def test_the_key_digest_is_the_records_readings_in_their_order(self):  # review R8
        P = SY.place(PS.plain3d(dz=2.5), 7)
        r1 = copy.deepcopy(P["readings"][0])  # a second reading, distinct from the first
        r0 = P["readings"][0]
        r1["dn"] = [x - 1.0 for x in r0["dn"]]
        r1["M"] = [-r0["M"][0], -r0["M"][1], r0["M"][2], r0["M"][3]]
        P["readings"].append(r1)
        recs = P3.problem_record(P)["readings"]
        self.assertNotEqual(recs[0], recs[1])
        self.assertEqual(P3.key_digest(P), EC.canon_digest(recs))
        doc = P3.problem_file(P, SY.meta(), [("7", P["owned"][0])])
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "p.problem.json")
            P3.write_json(path, doc)
            self.assertEqual(DE.read_problem(path)["key"], EC.canon_digest(recs))

    def test_problem_file_read_back_by_the_tool_of_record(self):
        P = SY.place(
            PS.plain3d(dz=2.5),
            7,
            K=160,
            cause="OTHER-PLANE-METAL",
            O=(-30.0, 8.0),
            M=(0.0, 1.0, -1.0, 0.0),
        )
        doc = P3.problem_file(
            P, SY.meta(), [("7", P["owned"][0]), ("9", [(0.0, 0.0), (1.0, 0.0)])]
        )
        EC.problem_file(doc)
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "%s.problem.json" % doc["key_digest"])
            P3.write_json(path, doc)
            got = DE.read_problem(path)
        self.assertEqual(
            (got["key"], got["kind"], got["K"], got["K_cause"], got["substrate_side"]),
            (P3.key_digest(P), "corner-single-vertex", 160, "OTHER-PLANE-METAL", -1),
        )
        self.assertEqual(doc["chord"], [[0.0, 1.0], [-1.0, 0.0]])
        rec = P3.problem_record(P, 1)  # version 1 by the argument (P10BC-R142)
        EC.problem_record(rec)
        DE.plan_record(dict(rank=3, box_of=None, problem=rec), got)
        rec2 = P3.problem_record(P)  # the default, devcut.recipe.ENTRY_VERSION 2: the K record's box too
        EC.problem_record(rec2, box=True)
        DE.plan_record(dict(rank=3, box_of=None, problem=rec2), got, box=True)

    def test_refused_problem_files(self):
        P = SY.place(PS.plain3d(), 0)
        P["kind"] = P3.PORT_KIND
        with self.assertRaises(P3.PreflightRefused) as c:
            P3.problem_file(P, SY.meta(), [])
        self.assertEqual(c.exception.code, "KIND")
        P = SY.place(PS.plain3d(), 0)
        undecided = SY.meta(sheets=[dict(z=0.0, substrate_side=0)])
        with self.assertRaises(P3.PreflightRefused) as c:
            P3.problem_file(P, undecided, [])
        self.assertEqual(c.exception.code, "SHEET-SIDE")

    def test_frames_on_the_page_form(self):
        c, s = math.cos(0.3), math.sin(0.3)
        P = SY.place(PS.plain3d(), 0, O=(10.0, -4.0), M=(c, s, -s, c))
        self.assertEqual(
            P3.frames_record(P), [dict(O=[0.0, 0.0], M=[[1.0, 0.0], [0.0, 1.0]])]
        )
        P["box"]["M"], P["box"]["O"] = [0.0, 1.0, -1.0, 0.0], [
            10.0,
            -4.0,
        ]  # F1 turned by 90 deg
        fr = P3.frames_record(P)[0]
        self.assertTrue(EC.frame_form_ok(fr["O"], fr["M"]))
        x = SY.to_device((1.0, 2.0), P["readings"][0]["O"], P["readings"][0]["M"])
        F, OF = P["box"]["M"], P["box"]["O"]
        y = (SY.R_UM * 1.0, SY.R_UM * 2.0)
        yb = (
            fr["O"][0] + y[0] * fr["M"][0][0] + y[1] * fr["M"][1][0],
            fr["O"][1] + y[0] * fr["M"][0][1] + y[1] * fr["M"][1][1],
        )
        back = (OF[0] + yb[0] * F[0] + yb[1] * F[2], OF[1] + yb[0] * F[1] + yb[1] * F[3])
        self.assertAlmostEqual(back[0], x[0], places=12)
        self.assertAlmostEqual(back[1], x[1], places=12)

    def test_a_reading_a_hair_off_a_half_turn_of_the_k_frame_is_on_the_page_form(self):
        """MINORS-OWED 178 (lane builders-fix): the rebuild's plan row of rank 262: a reading turned by pi - 1.0977e-6 rad
        against the K record's frame; C3 alone set the cosine to -1 and kept the sine (|M M^T - I| 1.2e-12 > 1e-12)."""
        a, b = 0.7, 0.7 + math.pi - 1.0976909385550612e-06
        P = SY.place(PS.plain3d(), 0, O=(10.0, -4.0), M=(math.cos(b), math.sin(b), -math.sin(b), math.cos(b)))
        P["box"]["M"] = [math.cos(a), math.sin(a), -math.sin(a), math.cos(a)]
        fr = P3.frames_record(P)[0]
        self.assertEqual(fr["M"], [[-1.0, 0.0], [0.0, -1.0]])
        self.assertTrue(EC.frame_form_ok(fr["O"], fr["M"]))


class TestStore(unittest.TestCase):
    def test_built_seeds_in_rank_others_listed(self):
        A = SY.place(PS.plain3d(), 0)
        B = SY.place(PS.plain3d(dz=2.5), 1, K=160, cause="BOTH")
        C = PS.add_piece(
            SY.place(PS.plain3d(), 2), (-3.0, 1.0), (3.0, 1.0), PR.OTHER, 9, 2.0
        )
        with tempfile.TemporaryDirectory() as d:
            path = SY.write_store(
                d, [(A, 5, "BUILT", True), (B, 2, "BUILT", True), (C, 1, "NOT-BUILT", True)]
            )
            got = P3.read_store(path)
            self.assertEqual([s["rank"] for s in got["seeds"]], [2, 5])
            self.assertEqual(
                [(o["rank"], o["state"]) for o in got["other"]], [(1, "NOT-BUILT")]
            )
            Q = got["seeds"][0]["P"]
            self.assertEqual((Q["K"], Q["K_cause"]), (160, "BOTH"))
            self.assertEqual(P3.readings_record(Q), P3.readings_record(B))
            self.assertEqual(PR.within3d(Q, 0, B, 0, 1e-9), (True, 0))
            with open(path) as f:
                idx = json.load(f)
            idx["Entries3D"][0]["entry_json_sha256"] = "0" * 64
            with open(path, "w") as f:
                json.dump(idx, f)
            with self.assertRaises(P3.PreflightRefused) as c:
                P3.read_store(path)
            self.assertEqual(c.exception.code, "STORE")


if __name__ == "__main__":
    unittest.main()
