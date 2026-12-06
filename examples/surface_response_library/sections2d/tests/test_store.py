# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

import gzip
import importlib.util
import io
import json
import os
import shutil
import sys
import tempfile
import time
import unittest
from unittest import mock

import numpy as np

from devcut.entry import RULE_VERSION
from limit import convergence as LC
from sections2d import build as B
from sections2d import drive as DV
from sections2d import smp as S
from sections2d import stations as STN
from sections2d import store as ST
from sections2d.tests.test_build import FAKE, LEVELS, chip
from sections2d.tests.test_mesh2d import needs_gmsh
from sections2d.tests.test_smp import as_raw

FIXTURES = os.path.join(os.path.dirname(__file__), "fixtures")
# The schema page's REFERENCE writer and reader: THE TOOL OF RECORD of page 7f (7e with the rule
# version 10a-19i, ruling RV-R2: the schema lane's tools/schema2-r13.py = round 12's tool with it,
# byte for byte but for the neutral design labels: REF_SHA256; the page's sha256 is store.PAGE_SHA256; ruling P10AE-R17):
# read_library reads back every build, write_index is the stand-in.
REF_SHA256 = "9e98e61e6709352d27d64fbd4b3f04215803be0ad04d5607fc2a5536c30207c6"
_spec = importlib.util.spec_from_file_location(
    "schema2_reference", os.path.join(FIXTURES, "schema2_reference.py")
)
REF = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(REF)
LIBRARY = ST.Library("THEORY", LEVELS, RULE_VERSION, entry_version=1)  # version 1 (P10BC-R142: the default is 2; these mean 1)
# A PLANTED station record (P10AE-R32): the product writes it in its station file; here the
# tests state it, of the product's form, for the test chips' K of 80.
REC = dict(source=STN.SCHEMA_P3B, substrate_side=-1, K=80, K_cause="NONE", K_grow=0.0)
REC["metal_definition"] = "planted 1"
CURVED = ("curved", "concave")  # the trace proof's curved sections: kappa of either sign


def index_writer(store, rows):
    """THE STAND-IN of the job driver's one index writer (tests only): the reference's
    new_index as a PRODUCT library (Test false) with the first entry's stamps, the rows
    added to Sections in rank order, written by the reference's write_index (which lists
    again a stored build no row names and marks each key's served build: SCH-R22)."""
    path = os.path.join(store, "process-library.json")
    if os.path.exists(path):
        with open(path) as f:
            idx = json.load(f)
    else:
        with open(os.path.join(store, rows[0]["name"], "entry.json")) as f:
            e = json.load(f)
        st = e["stamps"]
        idx = REF.new_index(
            st["interface_layers"], st["substrate_permittivity"], st["profile"]
        )
        idx.update(Test=False, MatchingRadius=st["R_um"], MatchingTolerance=st["t_R"])
        idx.update(RuleVersion=st["rule_version"])
        idx["LimitForm"] = {k: e["limit"][k] for k in ("form", "exponents")}
    idx["Sections"] = sorted(idx["Sections"] + rows, key=lambda r: (r["rank"], r["name"]))
    REF.write_index(store, idx)
    return "INDEX WRITTEN"


def make_work(root, name, smp, env=None):
    """A build's work directory made on the planted Palace (fake_palace.py)."""
    palace = B.Palace("planted", (sys.executable, "-B", FAKE), None, 1, 60.0)
    with mock.patch.dict(os.environ, env or {}):
        B.build(smp, os.path.join(root, name), B.Recipe(levels_um=LEVELS, entry_version=1), palace)
    return os.path.join(root, name)


def read_back(store):
    """The reference reader on the store as a product library: {name: word}."""
    return REF.read_library(store, developer=False)[1]


def reference_word(store, row, A, e, scratch):
    """The reference reader's word on a PLANTED copy of the published build ROW: its
    entry.npz re-written with the arrays A (numpy.savez, as the writer), entry.json's
    npz_sha256 and the index row's entry_json_sha256 made consistent (the plant alone
    differs), the copy read as a product library; an index refusal is its name."""
    copy = os.path.join(scratch, "planted-%d" % len(os.listdir(scratch)))
    shutil.copytree(store, copy)
    d = os.path.join(copy, row["name"])
    np.savez(os.path.join(d, "entry.npz"), **A)
    with open(os.path.join(d, "entry.npz"), "rb") as f:
        e = dict(e, npz_sha256=ST.sha256_of(f.read()))
    with open(os.path.join(d, "entry.json"), "wb") as f:
        f.write(ST.dumps(e))
    idx = index_of(copy)
    for r in idx["Sections"]:
        if r["name"] == row["name"]:
            r["entry_json_sha256"] = ST.sha256_of(ST.dumps(e))
    REF.write_index(copy, idx)
    try:
        return read_back(copy)[row["name"]]
    except REF.Refused as r:
        return "REFUSED " + r.name


def index_of(store):
    with open(os.path.join(store, "process-library.json")) as f:
        return json.load(f)


def plant_not_built(root, built):
    """PLANTED: a copy of the built work directory whose record says NOT BUILT by
    CONVERGENCE (the same key: a re-make that failed)."""
    work = os.path.join(root, "nb-planted")
    if not os.path.exists(work):
        shutil.copytree(built, work)
        with open(os.path.join(work, "build-record.json")) as f:
            rec = json.load(f)
        with open(os.path.join(work, "build-record.json"), "w") as f:
            json.dump(dict(rec, status="NOT BUILT", causes=["CONVERGENCE"]), f)
    return work


def _records(d):
    """{record name: its uncompressed bytes} of the build d, each read by the reference's
    read_record through records/manifest.json (the page's I2)."""
    with open(os.path.join(d, "records", "manifest.json")) as f:
        man = json.load(f)
    return {r["name"]: REF.read_record(d, r["name"], man) for r in man["records"]}


@needs_gmsh
class StoreTest(unittest.TestCase):
    """Every build the store writes is read back by the reference reader with no refusal."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="sections2d-store-")
        cls.built = make_work(cls.tmp, "built", chip())
        cls.conv = make_work(
            cls.tmp, "conv", chip(own=[[0.0, 2.6, "sig"]]), {"FAKE_PALACE_Q": "0.9"}
        )
        cls.prof = make_work(
            cls.tmp, "prof", chip(profile={"angle_deg": 2.0})
        )  # does not fit

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def store(self):
        d = tempfile.mkdtemp(dir=self.tmp)
        return os.path.join(d, "store")

    def test_the_page_pin_and_the_reference_are_of_the_page_of_record(self):
        """Decision 2514 / SCH-R50, ruling RV-R2: the store pins the page of record (7f) by its sha256, and
        the fixture is that page's tool of record (tools/schema2.py) byte for byte but for
        the neutral design labels."""
        import hashlib

        page = "1a66a769baff782d00dcf16645ed09d6b9f909a3b549e58900e23a8d1fe950dd"
        self.assertEqual(ST.PAGE_SHA256, page)
        with open(os.path.join(FIXTURES, "schema2_reference.py"), "rb") as f:
            self.assertEqual(hashlib.sha256(f.read()).hexdigest(), REF_SHA256)

    def test_a_built_section_is_stored_in_the_page_layout_and_read_back(self):
        store = self.store()
        line, row = ST.write_build(store, self.built, LIBRARY, rank=0, station=REC)
        self.assertTrue(line.startswith("ENTRY STORED sections/"), line)
        self.assertEqual(ST.publish_batch(store, [row], index_writer), "INDEX WRITTEN")
        self.assertEqual(set(read_back(store).values()), {"READ"})
        d = os.path.join(store, row["name"])
        with open(os.path.join(d, "entry.json")) as f:
            e = json.load(f)
        A, arr = np.load(os.path.join(d, "entry.npz")), np.load(
            os.path.join(self.built, "build.npz")
        )
        checks = ["%s_s0_%s" % (a, t) for a in ("QC", "QX") for t in ST.TYPES] + ["C"]
        self.assertEqual(
            list(A.keys()),
            ["xy", "s", "group", "L", "Z", "w", "Q_s0_SA", "Q_s0_MS", "Q_s0_MA"] + checks,
        )
        # groups: 0 the ground (the reference), 1 the strip; one lift, then the 160 modes (the one count)
        self.assertEqual([g["kind"] for g in e["groups"]], ["GROUND", "OWN"])
        np.testing.assert_array_equal(A["L"], arr["L"].T)
        np.testing.assert_array_equal(A["Q_s0_SA"], arr["SA@served"])
        np.testing.assert_array_equal(A["C"], DV.check_weights(1, 160))  # F4 (SCH-R49)
        self.assertEqual(A["QX_s0_SA"].shape, (2, 161))
        self.assertEqual(e["name"].split("/")[2], ST.RECIPE_VERSION)
        self.assertEqual(ST.RECIPE_VERSION, "p10a-2.1.0")   # F6 pinned; 2.1.0: the one mode count (P10BC-R85 (3))
        self.assertEqual(
            e["limit"],
            {
                "form": "THEORY",
                "levels_um": list(LEVELS),
                "exponents": e["limit"]["exponents"],
            },
        )
        self.assertEqual(e["convergence"]["types"]["MA"]["graded"], False)
        self.assertEqual(e["recorded"]["image"]["GitTag"], "planted-fake")  # MINOR-2
        # B5, B6, B7: the image stamp, the CPU part and the launch form beside the binary
        self.assertEqual(
            sorted(e["recorded"]["image"]), ["GitTag", "binary", "cpu_part", "image", "launcher", "sha256"]
        )
        self.assertNotEqual(e["recorded"]["platform"], "")
        self.assertEqual(e["name"].split("/")[-1], "b0001")
        self.assertEqual(e["name"].split("/")[3], REF.profile_stamp(e["stamps"]["profile"]))
        records = _records(d)
        self.assertIn("legs/0.004/thick-4nm-p5/surface-response-matrix.csv", records)
        with open(
            os.path.join(self.built, "post-thick-4nm-p5", "surface-response-matrix.csv"),
            "rb",
        ) as f:
            self.assertEqual(
                records["legs/0.004/thick-4nm-p5/surface-response-matrix.csv"], f.read()
            )
        stored = os.path.join(
            d, "records", "legs/0.004/thick-4nm-p5/surface-response-matrix.csv.gz"
        )
        with open(stored, "rb") as f:
            self.assertEqual(
                f.read(10)[:8], bytes.fromhex("1f8b080000000000")
            )  # time 0, no name

    def test_the_page_7b_fields_come_from_the_station_record(self):
        """P10AE-R31, R32: substrate_side and smp's K, K_cause, K_grow from the station's
        record, box_of null, rank an integer, the key the SMP's sha without the K fields;
        records/build.json holds the K_check; READ by the tool of record of draft 7b."""
        store = self.store()
        rec = dict(REC, substrate_side=1, K_grow=0.125)
        line, row = ST.write_build(store, self.built, LIBRARY, rank=3, station=rec)
        self.assertTrue(line.startswith("ENTRY STORED sections/"), line)
        self.assertEqual(ST.publish_batch(store, [row], index_writer), "INDEX WRITTEN")
        self.assertEqual(set(read_back(store).values()), {"READ"})
        d = os.path.join(store, row["name"])
        with open(os.path.join(d, "entry.json")) as f:
            e = json.load(f)
        kf = {k: e["smp"][k] for k in ("K", "K_cause", "K_grow")}
        self.assertEqual((e["substrate_side"], e["box_of"], e["rank"]), (1, None, 3))
        self.assertEqual(kf, {"K": 80, "K_cause": "NONE", "K_grow": 0.125})
        bare = {k: v for k, v in e["smp"].items() if k not in kf}
        self.assertEqual(
            (e["key"], e["recorded"]["metal_definition"]), (S.sha(bare), "planted 1")
        )
        check = json.loads(_records(d)["build.json"])["K_check"]   # the record's 80 under the one count: DISAGREE
        self.assertEqual(check, {"product": {"K": 80, "K_cause": "NONE"}, "builder": {"K": 160, "K_cause": "UNDECIDED"},
                                 "word": "DISAGREE"})
        self.assertEqual((e["K"], e["K_cause"]), (160, "UNDECIDED"))

    def test_a_write_without_its_station_record_is_refused_by_the_page_names(self):
        """P10AE-R31, R32: no record, a side not -1 / +1 (SHEET-SIDE; the fold's set of both
        sides too, P10AE-R38); a record short of K_grow, a K_grow not finite or below 0
        (P10AE-R39), a K 160 with no cause, a record of base 13's adapter in a product
        library, a stored K below the record's (K-RECORD); a box entry (BOX); a boolean rank
        (RANK): nothing stored. The adapter's record in a TEST library: refused alike
        (P10AE-R33).
        """
        short = {k: v for k, v in REC.items() if k != "K_grow"}
        for station, rank, box, word in (
            (None, 0, None, "SHEET-SIDE"),
            (dict(REC, substrate_side=0), 0, None, "SHEET-SIDE"),
            (dict(REC, substrate_side=[-1, 1]), 0, None, "SHEET-SIDE"),
            (short, 0, None, "K-RECORD"),
            (dict(REC, K_grow=-0.25), 0, None, "K-RECORD"),
            (dict(REC, K_grow=float("inf")), 0, None, "K-RECORD"),
            (dict(REC, K_grow=float("nan")), 0, None, "K-RECORD"),
            (dict(REC, K=160), 0, None, "K-RECORD"),
            (dict(REC, source="base13-sr1"), 0, None, "K-RECORD"),
            (REC, 0, {"cut": "ALONG"}, "BOX"),
            (REC, True, None, "RANK"),
        ):
            store = self.store()
            line, row = ST.write_build(store, self.built, LIBRARY, rank, station, box)
            self.assertTrue(
                line.startswith("ENTRY REFUSED-INPUT") and "(%s" % word in line, line
            )
            made = os.path.exists(store) and os.listdir(store)  # nothing stored
            self.assertEqual((row, made), (None, False), line)
        store = (
            self.store()
        )  # a TEST library's store (the reference's new index: Test true)
        os.makedirs(store)
        REF.write_index(store, REF.new_index({}, 11.45, REF.PROFILE_OF_RECORD))
        adapter = dict(REC, source="base13-sr1")
        line, row = ST.write_build(store, self.built, LIBRARY, 0, adapter)
        self.assertTrue(
            line.startswith("ENTRY REFUSED-INPUT") and "(K-RECORD" in line, line
        )
        self.assertEqual((row, "sections" in os.listdir(store)), (None, False))

    def test_a_build_off_the_one_count_is_refused_k_count(self):   # P10BC-R97 (3), MINOR-3
        work = os.path.join(self.tmp, "k80")
        shutil.copytree(self.built, work)
        p = os.path.join(work, "build-record.json")
        with open(p) as f:
            rec = json.load(f)
        with open(p, "w") as f:
            json.dump(dict(rec, K=80), f)                # a recipe's explicit 80: no entry's count any more
        store = self.store()
        line, row = ST.write_build(store, work, LIBRARY, 0, REC)
        self.assertTrue(line.startswith("ENTRY REFUSED-INPUT") and "(K-COUNT" in line, line)
        self.assertEqual((row, os.path.exists(store) and os.listdir(store)), (None, False))

    def test_a_record_K_at_the_one_count_is_built_and_checked_AGREE(self):
        """P10BC-R42 for sections (P10AE-R32) under the one count (P10BC-R85 (3)): a record's
        K 160 (UNDECIDED) = the builder's own: built with 160, stored K 160 UNDECIDED, K_check
        AGREE (a record above the builder's own cannot arise: the builder holds the one
        count; the case of a record above a built 80 left with the K sentence)."""
        station = dict(REC, K=160, K_cause="UNDECIDED")
        palace = B.Palace("planted", (sys.executable, "-B", FAKE), None, 1, 60.0)
        work = os.path.join(self.tmp, "k160")
        B.build(chip(), work, B.Recipe(levels_um=LEVELS, entry_version=1), palace, station)
        store = self.store()
        line, row = ST.write_build(store, work, LIBRARY, rank=0, station=station)
        self.assertTrue(line.startswith("ENTRY STORED"), line)
        ST.publish_batch(store, [row], index_writer)
        self.assertEqual(set(read_back(store).values()), {"READ"})
        with open(os.path.join(store, row["name"], "entry.json")) as f:
            e = json.load(f)
        check = json.loads(_records(os.path.join(store, row["name"]))["build.json"])
        self.assertEqual(
            (e["K"], e["K_cause"], check["K_check"]["word"]), (160, "UNDECIDED", "AGREE")
        )
        self.assertEqual(check["K_check"]["builder"], {"K": 160, "K_cause": "UNDECIDED"})

    def test_not_built_builds_are_stored_with_their_basis_only(self):
        # one profile a library (S2.8): the 80-degree problem goes to a library of its own
        for work, cause, members in (
            (self.conv, "CONVERGENCE", 6),
            (self.prof, "PROFILE", 0),
        ):
            store = self.store()
            line, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
            self.assertTrue(line.startswith("ENTRY NOT-BUILT "), line)
            with open(os.path.join(store, row["name"], "entry.json")) as f:
                e = json.load(f)
            self.assertEqual((e["state"], e["not_built"]["cause"]), ("NOT-BUILT", cause))
            npz = os.path.join(store, row["name"], "entry.npz")
            self.assertEqual(
                len(np.load(npz).keys()) if os.path.exists(npz) else 0, members
            )
            ST.publish_batch(store, [row], index_writer)
            self.assertEqual(set(read_back(store).values()), {"READ"})

    def test_more_rows_than_the_checks_hold_is_stored_not_built_conductors(self):
        """F4's precondition (SCH-R47): G - 1 + K above 256 rows is refused before any leg,
        stored NOT-BUILT, cause CONDUCTORS, chain word drive:CHECK-ROWS, no entry.npz."""
        work = os.path.join(self.tmp, "rows")
        palace = B.Palace("planted", (sys.executable, "-B", FAKE), None, 1, 60.0)
        rec = B.build(chip(), work, B.Recipe(levels_um=LEVELS, K=256, entry_version=1), palace)
        self.assertEqual((rec["causes"], "attempts" in rec), (["CHECK-ROWS"], False))
        store = self.store()
        line, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
        self.assertTrue(line.startswith("ENTRY NOT-BUILT "), line)
        with open(os.path.join(store, row["name"], "entry.json")) as f:
            nb = json.load(f)["not_built"]
        self.assertEqual((nb["cause"], nb["chain"]), ("CONDUCTORS", ["drive:CHECK-ROWS"]))
        self.assertFalse(os.path.exists(os.path.join(store, row["name"], "entry.npz")))
        ST.publish_batch(store, [row], index_writer)
        self.assertEqual(set(read_back(store).values()), {"READ"})

    def test_a_remake_is_a_new_serial_that_supersedes_and_nothing_is_replaced(self):
        store = self.store()
        _, first = ST.write_build(store, self.built, LIBRARY, rank=0, station=REC)
        _, second = ST.write_build(store, self.built, LIBRARY, rank=0, station=REC)
        self.assertEqual([first["name"][-5:], second["name"][-5:]], ["b0001", "b0002"])
        with open(os.path.join(store, second["name"], "entry.json")) as f:
            self.assertEqual(json.load(f)["supersedes"], first["name"])
        self.assertEqual((first["served"], second["served"]), (False, False))  # SCH-R22
        ST.publish_batch(store, [first, second], index_writer)
        served = [r["name"][-5:] for r in index_of(store)["Sections"] if r["served"]]
        self.assertEqual(served, ["b0002"])  # the newest BUILT
        self.assertEqual(set(read_back(store).values()), {"READ"})

    def test_the_served_build_is_the_newest_built_and_each_change_is_one_row(self):
        # SCH-R22, the reference's sequence (i): NOT-BUILT, BUILT, NOT-BUILT, BUILT of a key
        nb, store = plant_not_built(self.tmp, self.built), self.store()
        for work, want in (
            (nb, "b0001"),
            (self.built, "b0002"),
            (nb, "b0002"),
            (self.built, "b0004"),
        ):
            _, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
            ST.publish_batch(store, [row], index_writer)
            idx = index_of(store)
            served = [r["name"][-5:] for r in idx["Sections"] if r["served"]]
            self.assertEqual(served, [want])
        moves = [(c["from"][-5:], c["to"][-5:], c["why"]) for c in idx["Changes"]]
        want = [("b0001", "b0002", "newest BUILT"), ("b0002", "b0004", "newest BUILT")]
        self.assertEqual(moves, want)
        self.assertEqual(set(read_back(store).values()), {"READ"})

    def test_a_stored_build_no_row_names_is_listed_again_from_its_entry_json(self):
        # sequence (iii): a writer stopped between the store and the index
        store = self.store()
        _, lost = ST.write_build(store, self.built, LIBRARY, rank=0, station=REC)
        _, row = ST.write_build(store, self.built, LIBRARY, rank=0, station=REC)
        mine = ST.index_row(os.path.join(store, lost["name"]))
        self.assertEqual(mine, REF.index_row(store, lost["name"]))
        ST.publish_batch(store, [row], index_writer)
        rows = sorted((r["name"][-5:], r["served"]) for r in index_of(store)["Sections"])
        self.assertEqual(rows, [("b0001", False), ("b0002", True)])
        self.assertEqual(set(read_back(store).values()), {"READ"})

    def test_the_trace_tool_remakes_the_build_traces_byte_for_byte(self):
        store = self.store()
        _, row = ST.write_build(store, self.built, LIBRARY, rank=0, station=REC)
        out = os.path.join(store, "remade")
        self.assertEqual(ST.make_traces(os.path.join(store, row["name"]), out), "TRACES-OK")
        made = sorted(f for f in os.listdir(out) if f.endswith(".csv"))
        built = os.path.join(self.built, "traces")
        self.assertEqual(made, sorted(f for f in os.listdir(built) if f.endswith(".csv")))
        for f in made + [DV.TRACE_MANIFEST]:  # B4: the manifest too, byte for byte
            with open(os.path.join(out, f), "rb") as a, open(
                os.path.join(built, f), "rb"
            ) as b:
                self.assertEqual(a.read(), b.read(), f)

    def test_a_built_section_holding_a_wall_is_stored_as_the_state_wall(self):
        work = os.path.join(self.tmp, "wall-planted")
        shutil.copytree(self.built, work)
        # PLANTED: the built model's problem given a wall (the wall model itself is drawn by
        # wall.py): the store maps a BUILT section with a dielectric step to the state WALL.
        with open(os.path.join(work, "smp.json")) as f:
            smp = json.load(f)
        smp = S.canonical(dict(as_raw(smp), walls=[["own", 5.3, 1, 20.0]]))
        with open(os.path.join(work, "smp.json"), "w") as f:
            json.dump(smp, f)
        with open(os.path.join(work, "build-record.json")) as f:
            rec = json.load(f)
        with open(os.path.join(work, "build-record.json"), "w") as f:
            json.dump(dict(rec, sha=S.sha(smp)), f)
        store = self.store()
        line, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
        self.assertEqual((line.split()[1], row["state"]), ("STORED", "WALL"))
        with np.load(os.path.join(store, row["name"], "entry.npz")) as A:
            self.assertEqual(sorted(A.files), sorted(ST.member_names("WALL")))  # X4: no Q
        ST.publish_batch(store, [row], index_writer)
        self.assertEqual(set(read_back(store).values()), {"READ"})
        shutil.rmtree(work)

    def test_a_rounded_section_is_stored_built_in_a_product_library(self):
        # ruling P10AE-R22 (the hold of R21 lifted): a rounded profile planted on a copy of
        # the built work directory is stored and read; its profile stamp names the radius
        work = os.path.join(self.tmp, "r22-rounded")
        shutil.copytree(self.built, work)
        with open(os.path.join(work, "smp.json")) as f:
            raw = as_raw(json.load(f))
        prof = dict(raw["profile"], angle_deg=80.0, r_top=0.01, r_bot=0.01)
        smp = S.canonical(dict(raw, profile=prof))
        with open(os.path.join(work, "smp.json"), "w") as f:
            json.dump(smp, f)
        with open(os.path.join(work, "build-record.json")) as f:
            rec = json.load(f)
        with open(os.path.join(work, "build-record.json"), "w") as f:
            json.dump(dict(rec, sha=S.sha(smp)), f)
        store = self.store()
        line, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
        self.assertEqual((line.split()[1], row["state"]), ("STORED", "BUILT"), line)
        sharp = S.canonical(dict(raw, profile=dict(prof, r_top=0.0, r_bot=0.0)))
        # the stamp names the radius: not the sharp profile's at the same angle
        self.assertNotEqual(ST.profile_stamp(smp), ST.profile_stamp(sharp))
        ST.publish_batch(store, [row], index_writer)
        self.assertEqual(set(read_back(store).values()), {"READ"})
        shutil.rmtree(work)

    def test_a_curved_section_is_stored_and_a_clipped_one_refused_by_name(self):
        # commit A6, rulings P10AE-R23, R25: an unclipped curved section is stored BUILT and
        # read; one whose box reaches its curvature axis (1 / |kappa| < a = 5.7 um) is
        # refused by name and nothing is stored: the boundary |kappa| a 0.999997 | 1.000002
        for kappa, stored in (
            (0.05, True),
            (0.175438, True),
            (-0.175439, False),
            (-0.3, False),
        ):
            work = os.path.join(self.tmp, "a6-%g" % kappa)
            shutil.copytree(self.built, work)
            with open(os.path.join(work, "smp.json")) as f:
                smp = S.canonical(dict(as_raw(json.load(f)), kappa=kappa))
            with open(os.path.join(work, "smp.json"), "w") as f:
                json.dump(smp, f)
            with open(os.path.join(work, "build-record.json")) as f:
                rec = json.load(f)
            with open(os.path.join(work, "build-record.json"), "w") as f:
                json.dump(dict(rec, sha=S.sha(smp), states=S.states(smp)), f)
            store = self.store()
            line, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
            if stored:
                self.assertEqual((line.split()[1], row["state"]), ("STORED", "BUILT"), line)
                ST.publish_batch(store, [row], index_writer)
                self.assertEqual(set(read_back(store).values()), {"READ"})
            else:
                self.assertIsNone(row)
                self.assertIn(
                    "REFUSED-INPUT - - (CLIPPED-BOX: the box (a 5.7 um) reaches", line
                )
                self.assertFalse(os.path.exists(os.path.join(store, "sections")))
            shutil.rmtree(work)

    def test_a_mode_count_off_the_rule_is_refused_input(self):
        """K 81: above the record's 80 (K-RECORD passes) and off the one count: refused
        K-COUNT (P10BC-R97 (3), MINOR-3; before it the page's rule, 80 or 160), nothing
        stored (a K below the record's is K-RECORD: tested above)."""
        work = os.path.join(self.tmp, "k81")
        palace = B.Palace("planted", (sys.executable, "-B", FAKE), None, 1, 60.0)
        B.build(chip(), work, B.Recipe(levels_um=LEVELS, K=81, entry_version=1), palace)
        store = self.store()
        line, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
        self.assertTrue(line.startswith("ENTRY REFUSED-INPUT"), line)
        self.assertIn("(K-COUNT: the build's K 81 is not the one count 160)", line)
        self.assertIsNone(row)
        self.assertFalse(os.path.exists(os.path.join(store, "sections")))

    def test_a_wall_refused_before_any_model_is_stored_as_wall_without_an_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            work, store = os.path.join(tmp, "w"), os.path.join(tmp, "store")
            B.build(chip(walls=[["own", 5.3, 1, 20.0]]), work, B.Recipe(entry_version=1), None)
            line, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
            self.assertEqual((line.split()[1], line.split()[3]), ("STORED", "-"), line)
            with open(os.path.join(store, row["name"], "entry.json")) as f:
                e = json.load(f)
            self.assertEqual(
                (e["state"], e["not_built"], e["npz_sha256"]), ("WALL",) + (None,) * 2
            )
            self.assertFalse(os.path.exists(os.path.join(store, row["name"], "entry.npz")))
            ST.publish_batch(store, [row], index_writer)
            self.assertEqual(set(read_back(store).values()), {"READ"})  # X4, SCH-R23

    def test_each_build_cause_is_stored_under_the_pages_cause(self):
        # review MINOR-1: X2's map, one planted NOT-BUILT record a cause (WALL is a state)
        page = {"MESHER": "MESH-GATE", "GATE-G7": "MESH-GATE", "SOLVE": "LEG"}
        page.update({"SIGNAL-TWICE": "LEG", "LIMIT": "LEG", "CONVERGENCE": "CONVERGENCE"})
        page.update(PROFILE="PROFILE", **{"CHECK-ROWS": "CONDUCTORS"})
        work = os.path.join(self.tmp, "nb-causes")
        shutil.copytree(self.built, work)
        with open(os.path.join(work, "build-record.json")) as f:
            rec = json.load(f)
        for cause, want in page.items():
            with self.subTest(cause=cause):
                with open(os.path.join(work, "build-record.json"), "w") as f:
                    json.dump(dict(rec, status="NOT BUILT", causes=[cause]), f)
                store = self.store()
                _, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
                with open(os.path.join(store, row["name"], "entry.json")) as f:
                    self.assertEqual(json.load(f)["not_built"]["cause"], want)
        shutil.rmtree(work)

    def test_a_failed_solve_keeps_its_configuration_and_logs(self):
        # review MINOR-3: a solve ended by a signal twice (SIGNAL-TWICE), stored NOT-BUILT
        work = make_work(self.tmp, "signal", chip(), {"FAKE_PALACE_END": "signal"})
        store = self.store()
        line, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
        self.assertTrue(line.startswith("ENTRY NOT-BUILT "), line)
        rec = _records(os.path.join(store, row["name"]))
        names = sorted(n for n in rec if n.startswith("legs/"))
        top = names[0].rsplit("/", 1)[0]
        tag = top.split("/")[-1]
        want = ["%s/%s%s" % (top, tag, x) for x in (".json", ".log", ".signal.log")]
        self.assertEqual(names, want)
        shutil.rmtree(work)

    def test_the_writer_refuses_planted_faults_by_name(self):
        """each plant refused by the product's writer AND by the reference reader (the
        tool of record of 7c3) on a published copy, by the same name (page P2, R)."""
        store, scratch = self.store(), tempfile.mkdtemp(dir=self.tmp)
        _, row = ST.write_build(store, self.built, LIBRARY, rank=0, station=REC)
        self.assertEqual(ST.publish_batch(store, [row], index_writer), "INDEX WRITTEN")
        d = os.path.join(store, row["name"])
        with open(os.path.join(d, "entry.json")) as f:
            e = json.load(f)
        good = dict(np.load(os.path.join(d, "entry.npz")))
        self.assertIsNone(ST.check_arrays(good, e))
        self.assertEqual(reference_word(store, row, good, e, scratch), "READ")
        both = lambda A, name: (
            self.assertEqual(ST.check_arrays(A, e), name),
            self.assertEqual(reference_word(store, row, A, e, scratch), "REFUSED " + name),
        )
        faults = {
            "ZERO": lambda A: A["xy"].__setitem__((0, 1), -0.0)
            or A["xy"].__setitem__((0, 0), -0.0),
            "INDEX": lambda A: A["group"].__setitem__(0, 7),
            "NORMAL-INWARD": lambda A: A.update(xy=A["xy"][::-1].copy()),
            "BASIS": lambda A: A["L"].__setitem__(
                (0, int(np.flatnonzero(A["group"] == 0)[0])), 0.1
            ),
            "ORTHONORMAL": lambda A: A["Z"].__setitem__(
                (0, int(np.flatnonzero(A["group"] < 0)[0])), 1.0
            ),
            "SYMMETRY": lambda A: A["Q_s0_MS"].__setitem__(
                (0, 1), A["Q_s0_MS"][0, 1] * 1.01
            ),
        }
        for name, plant in faults.items():
            with self.subTest(fault=name):
                A = {k: v.copy() for k, v in good.items()}
                plant(A)
                both(A, name)
        n = good["Q_s0_SA"].shape[0]   # the basis rows (1 lift + the one count)
        swap = [0, 2, 1] + list(range(3, n))  # P10BC-R62 (4): a row's trace swapped

        def rows_swapped(
            A,
        ):  # on a response whose rows differ (the planted Palace's do not)
            s = np.arange(1.0, n + 1.0) / n
            for t in ST.TYPES:
                Q = A["Q_s0_" + t] * np.outer(s, s)
                A.update({"Q_s0_" + t: Q, "QX_s0_" + t: A["C"] @ Q})
                A["QC_s0_" + t] = np.array([c @ Q @ c for c in A["C"]])
            self.assertIsNone(ST.check_arrays(A, e))
            A["Q_s0_SA"] = A["Q_s0_SA"][np.ix_(swap, swap)].copy()

        def c_moved(A):  # only C's own bit-for-bit check can see it: QC, QX agree with it
            A["C"][0, 3] += 1.0 / 1024.0
            for t in ST.TYPES:
                Q = A["Q_s0_" + t]
                A["QX_s0_" + t] = A["C"] @ Q
                A["QC_s0_" + t] = np.array([c @ Q @ c for c in A["C"]])

        checks = {  # R9 CHECK (F4 as SCH-R49 rules it), each planted alone
            "one rows-rows entry 1e-6 relative": lambda A: A["Q_s0_SA"].__setitem__(
                (3, 3), A["Q_s0_SA"][3, 3] * (1 + 1e-6)
            ),
            "two rows swapped": rows_swapped,
            "a cross term": lambda A: A["QX_s0_MA"].__setitem__(
                (1, 5), A["QX_s0_MA"][1, 5] * 1.001
            ),
            "a check's energy": lambda A: A["QC_s0_MS"].__setitem__(
                0, A["QC_s0_MS"][0] * (1 + 1e-6)
            ),
            "C not the weights": lambda A: A["C"].__setitem__((0, 0), 0.5),
            "C off by 1/1024, QC and QX made from it": c_moved,
            "a cross term 1e-8 of its bar's scale": lambda A: A["QX_s0_MA"].__setitem__(
                (1, 5),
                A["QX_s0_MA"][1, 5]
                + 1e-8 * np.sqrt(abs(A["QC_s0_MA"][1]) * abs(A["Q_s0_MA"][5, 5])),
            ),
        }
        for name, plant in checks.items():
            with self.subTest(fault=name):
                A = {k: v.copy() for k, v in good.items()}
                plant(A)
                both(A, "CHECK")
        A = dict(good, QX_s0_SA=np.full_like(good["QX_s0_SA"], np.nan))
        both(A, "NONFINITE")

    def test_the_writer_check_refuses_more_rows_than_the_checks_hold(self):
        """R9's precondition at write (F4: the mode sequences have period 256): 257 rows
        refused CHECK even where C, QC and QX agree; 256 rows read."""
        for K, want in ((DV.CHECK_ROWS_MAX, "CHECK"), (DV.CHECK_ROWS_MAX - 1, None)):
            A = {"L": np.zeros((1, 3)), "Z": np.zeros((K, 3)), "C": DV.check_weights(1, K)}
            for t in ST.TYPES:
                Q = np.eye(K + 1)
                A.update({"Q_s0_" + t: Q, "QX_s0_" + t: A["C"] @ Q})
                A["QC_s0_" + t] = np.array([c @ Q @ c for c in A["C"]])
            self.assertEqual(ST.check_rows(A), want)

    def test_levels_and_the_not_built_pairing_are_checked_by_the_writer(self):
        # SCH-R24, R25: planted on copies of the built work directory's record
        for name, levels in (
            ("up", [1e-3, 2e-3]),
            ("equal", [2e-3] * 2),
            ("zero", [2e-3, 0.0]),
        ):
            with self.subTest(levels=name):
                work, store = os.path.join(self.tmp, "lv-" + name), self.store()
                shutil.copytree(self.built, work)
                with open(os.path.join(work, "build-record.json")) as f:
                    rec = json.load(f)
                with open(os.path.join(work, "build-record.json"), "w") as f:
                    json.dump(dict(rec, levels_um=levels), f)
                line, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
                self.assertEqual(
                    (line.split()[1], line.split()[-1], row),
                    ("REFUSED-INPUT", "(LEVELS)", None),
                )
                target = os.path.join(store, line.split()[2])
                self.assertFalse(
                    os.path.exists(target) or os.path.exists(target + ".partial")
                )
                shutil.rmtree(work)
        for state, nb in (("NOT-BUILT", None), ("BUILT", {"cause": "LEG"})):
            with mock.patch.object(ST, "state_of", return_value=(state, nb)):
                line, _ = ST.write_build(
                    self.store(), self.built, LIBRARY, rank=0, station=REC
                )
            self.assertEqual(line.split()[-1], "(FIELD-TYPE)", line)
        store = self.store()
        _, row = ST.write_build(store, self.built, LIBRARY, rank=0, station=REC)
        d = os.path.join(store, row["name"])
        with open(os.path.join(d, "entry.json")) as f:
            e = json.load(f)
        e["limit"]["levels_um"].reverse()  # the trace tool reads LEVELS as well
        with open(os.path.join(d, "entry.json"), "w") as f:
            json.dump(e, f)
        out = os.path.join(self.tmp, "traces-levels")
        self.assertEqual(ST.make_traces(d, out), "REFUSED-INPUT LEVELS")

    def test_records_are_read_by_their_uncompressed_identity(self):
        with tempfile.TemporaryDirectory() as rdir:
            raw = b"interface,basis_i,basis_j,Q\n" * 500
            man = ST.write_records(rdir, [("legs/x/s.csv", raw), ("build.json", b"{}")])
            self.assertEqual(
                sorted(os.listdir(rdir)), ["build.json", "legs", "manifest.json"]
            )
            self.assertEqual(ST.read_record(rdir, "legs/x/s.csv", man), raw)
            path = os.path.join(rdir, "legs/x/s.csv.gz")
            with open(path, "rb") as f:
                good = f.read()
            level9 = gzip.compress(
                raw, compresslevel=9, mtime=0
            )  # another deflate's bytes: READ
            row = [r for r in man["records"] if r["name"] == "legs/x/s.csv"][0]
            buf = io.BytesIO()  # review MINOR-1: a gzip member whose header names a file
            with gzip.GzipFile(filename="x", mode="wb", fileobj=buf, mtime=0) as gz:
                gz.write(raw)
            for data, want in (
                (good[:20] + bytes([good[20] ^ 1]) + good[21:], "RECORD-SHA"),
                (good[:4] + b"\x01\x00\x00\x00" + good[8:], "RECORD-FORM"),
                (buf.getvalue(), "RECORD-FORM"),
                (level9, None),
            ):
                with open(path, "wb") as f:
                    f.write(data)
                row.update(stored_bytes=len(data), stored_sha256=ST.sha256_of(data))
                if want is None:
                    self.assertEqual(ST.read_record(rdir, "legs/x/s.csv", man), raw)
                    continue
                if want == "RECORD-SHA":
                    row.update(
                        stored_sha256=ST.sha256_of(good)
                    )  # the listed copy is the good one
                with self.assertRaises(ST.RecordRefused) as cm:
                    ST.read_record(rdir, "legs/x/s.csv", man)
                self.assertEqual(cm.exception.name, want)

    def test_a_record_that_does_not_read_back_refuses_the_build(self):
        store = self.store()
        bad = (
            lambda raw, compresslevel, mtime: b"\x1f\x8b\x08\x00"
            + bytes(6)
            + b"not deflate"
        )
        with mock.patch.object(ST.gzip, "compress", bad):
            line, row = ST.write_build(store, self.built, LIBRARY, rank=0, station=REC)
        self.assertTrue(
            line.startswith("ENTRY REFUSED-INPUT") and "RECORD-FORM" in line, line
        )
        self.assertIsNone(row)
        self.assertEqual(
            ST.next_serial(store, ST.parent_of(chip(), LIBRARY))[0], 1
        )  # nothing stored

    def test_a_drive_with_no_geometric_tail_is_stored_with_its_infinities_null(self):
        work = os.path.join(self.store() + "-work")
        shutil.copytree(self.built, work)
        path = os.path.join(work, "build-record.json")
        with open(path) as f:
            rec = json.load(f)
        rec["attempts"][-1]["convergence"]["types"]["SA"]["per_drive"]["b_conv"][0] = np.inf
        with open(path, "w") as f:
            json.dump(rec, f)  # Infinity, as a real build writes r >= 1 (P10AE-R18)
        store = self.store()
        line, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
        self.assertTrue(line.startswith("ENTRY STORED"), line)
        ST.publish_batch(store, [row], index_writer)
        self.assertEqual(set(read_back(store).values()), {"READ"})
        rdir = os.path.join(store, row["name"], "records")
        man = json.load(open(os.path.join(rdir, "manifest.json")))
        for name in ("build.json", "convergence.json"):
            js = json.loads(ST.read_record(rdir, name, man))
            self.assertEqual(js["non_finite_to_null"], 1, name)
        self.assertIsNone(js["types"]["SA"]["per_drive"]["b_conv"][0])

    def test_a_writer_that_fails_leaves_no_partial_and_says_refused_input(self):
        store = self.store()
        with mock.patch.object(ST, "record_files", side_effect=RuntimeError("planted")):
            line, row = ST.write_build(store, self.built, LIBRARY, rank=0, station=REC)
        self.assertEqual(
            (line.split()[:2], line[-23:], row),
            (["ENTRY", "REFUSED-INPUT"], "(RuntimeError: planted)", None),
        )
        left = [d for _, ds, _ in os.walk(store) for d in ds if d.endswith(".partial")]
        self.assertEqual(
            (left, ST.next_serial(store, ST.parent_of(chip(), LIBRARY))[0]), ([], 1)
        )

    def test_a_claim_is_tested_again_once_locked_and_an_ownerless_lock_goes_stale(self):
        # review MINOR-4 (a): a build published and released between the test and the mkdir
        store, smp = self.store(), chip()
        lock = os.path.join(store, ".lock", S.sha(smp))
        with mock.patch.object(ST, "next_serial", side_effect=[(1, None), (2, "b0001")]):
            self.assertFalse(ST.claim(store, smp, LIBRARY))
        self.assertFalse(os.path.exists(lock))  # released
        # (b) a lock with no owner file: held while young, reclaimed once 60 s old
        os.makedirs(lock)
        self.assertFalse(ST.claim(store, smp, LIBRARY))
        old = time.time() - ST.OWNERLESS_STALE_S - 1.0
        os.utime(lock, (old, old))
        self.assertTrue(ST.claim(store, smp, LIBRARY))
        ST.release(store, smp)

    def test_one_build_per_sha_and_a_stopped_build_leaves_the_index_unchanged(self):
        store, smp = self.store(), chip()
        self.assertTrue(ST.claim(store, smp, LIBRARY))
        self.assertFalse(ST.claim(store, smp, LIBRARY))  # a live owner holds it
        ST.release(store, smp)
        lock = os.path.join(store, ".lock", S.sha(smp))
        os.makedirs(lock)
        with open(os.path.join(lock, "owner.json"), "w") as f:
            json.dump(
                {"host": ST.socket.gethostname(), "pid": 2**22 + 12345, "start": 0.0}, f
            )
        self.assertTrue(ST.claim(store, smp, LIBRARY))  # its owner is gone: reclaimed
        _, row = ST.write_build(store, self.built, LIBRARY, rank=0, station=REC)
        ST.release(store, smp)
        ST.publish_batch(store, [row], index_writer)
        self.assertFalse(ST.claim(store, smp, LIBRARY))  # published: never built again
        with open(os.path.join(store, "process-library.json"), "rb") as f:
            before = f.read()
        stopped = os.path.join(store, os.path.dirname(row["name"]), "b0002.partial")
        os.makedirs(os.path.join(stopped, "records"))  # a build stopped mid-way
        with open(os.path.join(store, "process-library.json"), "rb") as f:
            self.assertEqual(f.read(), before)
        self.assertEqual(set(read_back(store).values()), {"READ"})
        _, again = ST.write_build(store, self.built, LIBRARY, rank=0, station=REC)
        self.assertEqual((again["name"][-5:], os.path.exists(stopped)), ("b0002", False))


@needs_gmsh
class TraceProofTest(unittest.TestCase):
    """B4, THE PROOF OF A SECTION: the build's trace manifest is carried in the entry's proof and
    the trace tool (python -m sections2d.store traces) makes every trace again byte for byte, a
    curved section placed as the build places it (before: 0 of 162 curved traces equal)."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="sections2d-proof-")
        cls.smps = {
            "curved": S.canonical(dict(as_raw(chip()), kappa=0.05)),
            "concave": S.canonical(dict(as_raw(chip()), kappa=-0.05)),  # the review's X6
            "straight": chip(own=[[0.0, 5.7, "sig"]]),
            "narrow": chip(),
        }
        cls.works = {k: make_work(cls.tmp, k, m) for k, m in cls.smps.items()}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_every_trace_is_made_again_byte_for_byte_curved_straight_and_narrow(self):
        from keys import pairs as KP
        from sections2d import plan as PL

        store = os.path.join(self.tmp, "store")
        for k, (kind, work) in enumerate(sorted(self.works.items())):
            with self.subTest(kind=kind):
                smp = self.smps[kind]
                widths = KP.narrow_widths(PL.section(smp))
                self.assertEqual((B.AX.curved(smp), widths != (None, None)), (kind in CURVED, kind != "straight"))
                line, row = ST.write_build(store, work, LIBRARY, rank=k, station=REC)
                self.assertEqual(line.split()[1], "STORED", line)
                entry, out = os.path.join(store, row["name"]), os.path.join(self.tmp, "remade-" + kind)
                with mock.patch("sys.stdout", new_callable=io.StringIO) as said:
                    self.assertEqual(ST.main(["traces", entry, out]), 0)
                self.assertEqual(said.getvalue(), "TRACES-OK\n")
                traces = os.path.join(work, "traces")
                built = sorted(f for f in os.listdir(traces) if f.endswith(".csv"))
                self.assertEqual(sorted(f for f in os.listdir(out) if f.endswith(".csv")), built)
                self.assertEqual(len(built), 2 + 1 + 160)  # CHECK, CHECK2, one lift, the one count
                for f in built + [DV.TRACE_MANIFEST]:
                    with open(os.path.join(out, f), "rb") as a, open(os.path.join(traces, f), "rb") as b:
                        self.assertEqual(a.read(), b.read(), f)
                with open(os.path.join(entry, "entry.json")) as f:
                    self.assertEqual(json.load(f)["proof"]["trace_manifest"], DV.read_trace_manifest(out))
                with open(os.path.join(out, "check.csv")) as f:  # the curved one placed in (r, z)
                    x0 = float(f.read().split("\n")[1].split(",")[0])
                self.assertEqual(x0 > 5.7, kind in CURVED)

    def test_a_trace_that_is_not_its_manifest_s_refuses_the_write(self):
        work = os.path.join(self.tmp, "tampered")
        shutil.copytree(self.works["curved"], work)
        with open(os.path.join(work, "traces", "mode007.csv"), "a") as f:
            f.write("0.0,0.0,0.0,0.0\n")
        line, row = ST.write_build(os.path.join(self.tmp, "store-t"), work, LIBRARY, rank=0, station=REC)
        self.assertEqual((line, row), ("ENTRY REFUSED-INPUT - - (TRACE-MANIFEST: mode007.csv does not hold its sha256)", None))

    def test_the_trace_tool_refuses_a_damaged_entry_npz_by_name(self):  # review MINOR-4
        line, row = ST.write_build(os.path.join(self.tmp, "store-d"), self.works["straight"], LIBRARY, rank=0, station=REC)
        entry = os.path.join(self.tmp, "store-d", row["name"])
        with open(os.path.join(entry, "entry.npz"), "rb") as f:
            good = f.read()
        A = dict(np.load(io.BytesIO(good)))
        A["Z"][0, 0] += 1e-3
        moved = io.BytesIO()
        np.savez(moved, **A)
        with open(os.path.join(entry, "entry.json")) as f:
            e = json.load(f)
        cases = [(good[: len(good) // 2], e, "REFUSED-INPUT (NPZ-SHA: "), (moved.getvalue(), e, "REFUSED-INPUT (NPZ-SHA: "),
                 (good[: len(good) // 2], dict(e, npz_sha256=ST.sha256_of(good[: len(good) // 2])), "REFUSED-INPUT (BadZipFile: ")]
        for k, (data, ej, want) in enumerate(cases):
            with self.subTest(want=want, case=k):
                with open(os.path.join(entry, "entry.npz"), "wb") as f:
                    f.write(data)
                with open(os.path.join(entry, "entry.json"), "wb") as f:
                    f.write(ST.dumps(ej))
                with mock.patch("sys.stdout", new_callable=io.StringIO) as said:
                    rc = ST.main(["traces", entry, os.path.join(self.tmp, "damaged-%d" % k)])
                self.assertEqual((rc, said.getvalue()[: len(want)]), (2, want), said.getvalue())


class CheckFloorTest(unittest.TestCase):
    """P10S-R2: an R9 failure the written digits cannot decide reads CHECK-FLOOR; one they can, CHECK."""

    def arrays(self, Q):
        K = len(Q)
        A = {"L": np.zeros((0, 3)), "Z": np.zeros((K, 3)), "C": DV.check_weights(0, K)}
        for t in ST.TYPES:
            A.update({"Q_s0_" + t: Q, "QX_s0_" + t: A["C"] @ Q})
            A["QC_s0_" + t] = np.array([c @ Q @ c for c in A["C"]])
        return A

    def test_a_cancelling_drive_at_the_floor_and_the_same_damage_on_a_plain_one(self):
        K = 8
        c1 = DV.check_weights(0, K)[1]
        u = np.arange(1.0, K + 1) - (np.arange(1.0, K + 1) @ c1) / (c1 @ c1) * c1  # u . c1 = 0
        cancelling = 1e-12 * np.outer(u, u) + 1e-19 * np.eye(K)  # CHECK2's energy 1e-7 of its terms'
        plain = 1e-19 * (np.eye(K) + 0.1)
        for Q, want in ((cancelling, "CHECK-FLOOR"), (plain, "CHECK")):
            with self.subTest(want=want):  # one level served as written (weight 1): its bound at 13 digits
                A = self.arrays(Q)
                fl = {t: tuple(ST.written_half_unit(A["%s_s0_%s" % (a, t)], 13) for a in ("Q", "QC", "QX")) for t in ST.TYPES}
                self.assertIsNone(ST.check_rows(A, fl.get))
                A["QC_s0_MS"] = A["QC_s0_MS"] * np.array([1.0, 1.0 + 5e-9])  # CHECK2 off by 5 x the bar
                self.assertEqual(ST.check_rows(A, fl.get), want)
                A = self.arrays(Q)
                A["QX_s0_SA"][1, 3] += 5e-9 * np.sqrt(abs(A["QC_s0_SA"][1]) * Q[3, 3])  # a cross term 5 x its bar
                self.assertEqual(ST.check_rows(A, fl.get), want)
        h = float(ST.written_half_unit(3.035013853660e-20, 13))  # 13 digits: half a unit of 1e-32
        self.assertLessEqual(abs(h - 0.5e-32), 1e-12 * 0.5e-32)


class LayoutTest(unittest.TestCase):
    """G2's numbering and F2's rows where the group ids are not the page's order."""

    def smp(self):
        own = [[-5.7, -2.0, "gnd"], [0.0, 2.6, "sig"], [4.0, 5.7, "q2"]]
        return chip(own=own, facing={"g": 4.8, "intervals": [[-5.7, -3.0, "q3"]]})

    def test_the_groups_are_numbered_by_their_smallest_metal_vertex(self):
        smp = self.smp()  # ids: gnd 0, sig 1, q2 2, q3 3 (the facing sheet's, at x = -a)
        self.assertEqual(DV.group_order(smp), [0, 3, 1, 2])
        kinds = [g["kind"] for g in ST.groups_field(smp, DV.group_order(smp))]
        self.assertEqual(kinds, ["GROUND", "OTHER", "OWN", "OTHER"])
        served = [g["served"] for g in ST.groups_field(smp, DV.group_order(smp))]
        self.assertEqual(served, [False, False, True, False])  # the own conductor's only

    def test_the_lifts_and_q_are_stored_in_the_page_order(self):
        smp, n, K = self.smp(), 6, 2
        L = np.array([[g] * n for g in (1, 2, 3)], float).T  # the build's columns, by id
        arr = {
            "xy": np.zeros((n, 2)),
            "s": np.arange(n, dtype=float),
            "group": -np.ones(n, int),
        }
        arr.update(L=L, Z=np.zeros((n, K)), w=np.ones(K))
        Q = np.diag([1.0, 2.0, 3.0, 10.0, 11.0])  # lifts of ids 1, 2, 3, then the modes
        X = np.array([[7.0, 0.5, 21.0, 22.0, 23.0, 24.0, 25.0], [0.5, 8.0] + [0.0] * 5])
        arr.update({"%s@served" % t: Q for t in ST.TYPES})
        arr.update({"%s#check@served" % t: X for t in ST.TYPES})  # CHECK, CHECK2's rows
        A = ST.entry_arrays(arr, smp, DV.group_order(smp), 3, True)
        self.assertEqual(
            A["L"][:, 0].tolist(), [3.0, 1.0, 2.0]
        )  # groups 1, 2, 3 = ids 3, 1, 2
        self.assertEqual(np.diag(A["Q_s0_MS"]).tolist(), [3.0, 1.0, 2.0, 10.0, 11.0])
        self.assertEqual(A["QC_s0_SA"].tolist(), [7.0, 8.0])  # F4: Palace's (1, 1), (2, 2)
        self.assertEqual(A["QX_s0_SA"][0].tolist(), [23.0, 21.0, 22.0, 24.0, 25.0])
        self.assertEqual(A["C"].tolist(), DV.check_weights(3, 2).tolist())


class ConvergenceFieldTest(unittest.TestCase):
    def test_verdicts_pass_refused_and_not_converged(self):
        slow = [[1.0], [1.9], [2.7], [1.9]]  # r = 0.89: refused where graded
        fast = [[1.0], [1.001], [1.0011], [1.001]]
        rec = LC.model_record({"SA": slow, "MS": fast, "MA": slow}, 4, 0.001, 0.002)
        types = ST.convergence_field(rec)["types"]
        verdicts = {t: (types[t]["graded"], types[t]["verdict"]) for t in ST.TYPES}
        want = {
            "SA": (True, "REFUSED"),
            "MS": (True, "PASS"),
            "MA": (False, "NOT-CONVERGED"),
        }
        self.assertEqual(verdicts, want)


class BuilderSourceTest(unittest.TestCase):
    def test_the_builder_source_hash_lists_limit(self):
        # review MINOR-7: limit/ makes the served Q: a change of a limit file changes it
        here = os.path.dirname(os.path.abspath(ST.__file__))
        skip = shutil.ignore_patterns("tests", "__pycache__")
        with tempfile.TemporaryDirectory() as tmp:
            for pkg in ("sections2d", "limit"):
                src = os.path.join(os.path.dirname(here), pkg)
                shutil.copytree(src, os.path.join(tmp, pkg), ignore=skip)
            before = ST.tree_sha(os.path.join(tmp, "sections2d"))
            with open(os.path.join(tmp, "limit", "forms.py"), "a") as f:
                f.write("\n")
            after = ST.tree_sha(os.path.join(tmp, "sections2d"))
        self.assertEqual(before, ST.tree_sha(here))
        self.assertNotEqual(after, before)


PALACE = os.environ.get(
    "SECTIONS2D_PALACE"
)  # a Palace executable of the main (T-M); else skipped


@needs_gmsh
@unittest.skipUnless(PALACE, "T-M needs SECTIONS2D_PALACE (and SECTIONS2D_LAUNCHER, _LIB)")
class TodaysReaderTest(unittest.TestCase):
    """T-M: the main's Palace stops on a Version-4 library by name (P10AE-R3)."""

    def test_the_mains_binary_refuses_a_version_4_library_by_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            palace = B.Palace("planted", (sys.executable, "-B", FAKE), None, 1, 60.0)
            work = os.path.join(tmp, "work")
            B.build(chip(), work, B.Recipe(levels_um=LEVELS, keep_mesh=True, entry_version=1), palace)
            store = os.path.join(tmp, "store")
            _, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
            ST.publish_batch(store, [row], index_writer)
            index = os.path.join(store, "process-library.json")
            with open(os.path.join(work, "thick-8nm.json")) as f:
                cfg = json.load(f)
            es = cfg["Solver"]["Electrostatic"]
            es["ResponseCorrection"] = {"Library": index, "TargetInterfaces": [1, 2, 3]}
            with open(os.path.join(work, "tm.json"), "w") as f:
                json.dump(cfg, f)
            launcher = tuple(os.environ.get("SECTIONS2D_LAUNCHER", "mpirun -n").split())
            real = B.Palace(PALACE, launcher, os.environ.get("SECTIONS2D_LIB"), 1, 600.0)
            rc, _, _, _ = B.run_once(os.path.join(work, "tm.json"), real, "tm.log")
            with open(os.path.join(work, "tm.log")) as f:
                log = f.read()
        self.assertNotEqual(rc, 0)
        self.assertIn(
            'Fabrication-process response library "%s" has unsupported version!' % index,
            log,
        )


@needs_gmsh
@unittest.skipUnless(
    PALACE, "a real build needs SECTIONS2D_PALACE (and _LAUNCHER, _LIB, _NP)"
)
class RealBuildStoreTest(unittest.TestCase):
    """P10AE-R18: a REAL build (key010-F: three drives with no geometric tail) is stored
    with its records' infinities null and read back by the reference reader."""

    def test_a_real_build_with_infinite_per_drive_tails_is_stored_and_read(self):
        with open(
            os.path.join(os.path.dirname(__file__), "fixtures", "smp_key010F.json")
        ) as f:
            smp = S.read(json.load(f))
        launcher = tuple(os.environ.get("SECTIONS2D_LAUNCHER", "mpirun -n").split())
        nproc = int(os.environ.get("SECTIONS2D_NP", "4"))
        real = B.Palace(PALACE, launcher, os.environ.get("SECTIONS2D_LIB"), nproc)
        with tempfile.TemporaryDirectory() as tmp:
            work, store = os.path.join(tmp, "work"), os.path.join(tmp, "store")
            self.assertEqual(B.build(smp, work, B.Recipe(entry_version=1), real)["status"], "BUILT")
            line, row = ST.write_build(store, work, LIBRARY, rank=0, station=REC)
            self.assertTrue(line.startswith("ENTRY STORED"), line)
            ST.publish_batch(store, [row], index_writer)
            self.assertEqual(set(read_back(store).values()), {"READ"})
            rdir = os.path.join(store, row["name"], "records")
            man = json.load(open(os.path.join(rdir, "manifest.json")))
            nulled = json.loads(ST.read_record(rdir, "build.json", man))[
                "non_finite_to_null"
            ]
        self.assertGreater(nulled, 0)


if __name__ == "__main__":
    unittest.main()
