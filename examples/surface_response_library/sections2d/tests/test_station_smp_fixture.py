# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE SHARED STATION FIXTURE, the builders' side (package P6, lane P6a; rulings P6-R76 Q1, P6-R83, P6-R87):
test/data/identificationv2/stationsmp/ (a planted station list in the station file's form and, per
station, the fold's word and the SMP's bytes) is re-made byte for byte from this package's own
stations.py and smp.py by its recorder (test/identificationv2/stations/record_station_smps.py), and
holds every word of the fold and every adjacent pair of its order, every word and member also walked
the other way (n_z = -e_z: the same word and bytes, P6-R87). The product's C++ twin
(identificationv2stationsmp.cpp) reads the same files in the C++ default stream."""
import importlib.util
import json
import os
import unittest

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), *[os.pardir] * 4))
RECORDER = os.path.join(ROOT, "test", "identificationv2", "stations", "record_station_smps.py")
DATA = os.path.join(ROOT, "test", "data", "identificationv2", "stationsmp")
# The fold's words in its order (CONTRACT 6 of lane P6a; REFUSED:w_seg is unreachable: not planted).
ORDER = ["STATION-CHECK", "FRAME-NZ", "REFUSED:s_lo", "REFUSED:s_hi", "NOT-SECTION", "WEIGHT-0", "TRUNC-COND",
         "WALL-CURVED", "WALL-SIDE",
         "REFUSED:substrate_side", "REFUSED:h_facing", "WALL-NOT-STEP", "WALL", "WALL-FACING", "WALL-FLOOR",
         "WALL-NO-RATE", "WALL-RATE", "REFUSED:m_x_lo", "REFUSED:m_relation", "REFUSED:content"]
# THE THRESHOLDS (P6-R89 F2): each planted station's word ('' a member) on its side of the bound.
THRESHOLDS = {"T-ring-at-2.7R": "WALL", "T-ring-below-2.7R": "", "T-rate-at-GAMMA_MAX": "",
              "T-rate-above-GAMMA_MAX": "WALL-RATE", "T-floor-at-q": "WALL-FLOOR", "T-far-end-at-q": "WALL-NOT-STEP",
              "T-interval-of-one-quantum": "", "T-facing-at-a": "", "T-facing-below-a": "",
              "T-facing-on-the-own-sheet": "REFUSED:h_facing", "T-cell-lo-not-finite": "REFUSED:s_lo",
              "T-cell-hi-not-finite": "REFUSED:s_hi", "T-cell-both-not-finite": "REFUSED:s_lo",
              "T-cell-lo-not-finite-NOT-SECTION": "REFUSED:s_lo"}


def _recorder():
    spec = importlib.util.spec_from_file_location("record_station_smps", RECORDER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class TestStationSmpFixture(unittest.TestCase):
    def test_the_files_are_remade_byte_for_byte(self):
        for name, data in _recorder().files().items():
            with open(os.path.join(DATA, name), "rb") as f:
                self.assertEqual(f.read(), data, name)

    def test_every_word_and_every_adjacent_pair(self):
        with open(os.path.join(DATA, "expected.json")) as f:
            rows = json.load(f)["stations"]
        words = {r["cause"] for r in rows}
        self.assertEqual(sorted(words - {""}), sorted(ORDER))
        self.assertGreaterEqual(sum(not r["cause"] for r in rows), 8)  # the members of every SMP form
        self.assertTrue(all(len(r["bytes"]) > 0 and len(r["sha256"]) == 64 for r in rows if not r["cause"]))
        pairs = {r["name"]: r["cause"] for r in rows if r["name"].startswith("pair-")}
        self.assertEqual(len(pairs), 19)
        for name, cause in pairs.items():  # the first word of each pair wins
            first = name[len("pair-"):]
            self.assertTrue(first.startswith(cause.replace("REFUSED:", "")), (name, cause))

    def test_walked_the_other_way_the_same_word_and_bytes(self):
        """P6-R87: a station walked the other way (u reversed, n_z = -e_z, every height negated) is read by
        the side times the sign of n_z: its word and bytes are those of the station as planted; a member's
        effective side is the opposite one."""
        with open(os.path.join(DATA, "expected.json")) as f:
            rows = {r["name"]: r for r in json.load(f)["stations"]}
        down = [n for n in rows if n.startswith("down:")]
        self.assertEqual(len(down), 28)
        for n in down:
            a, b = rows[n], rows[n[len("down:"):]]
            self.assertEqual((a["cause"], a["bytes"], a["weight_pm"]), (b["cause"], b["bytes"], b["weight_pm"]), n)
            self.assertEqual(a["effective_side"], -b["effective_side"], n)
        self.assertEqual(sum(not rows[n]["cause"] for n in down), 8)

    def test_the_thresholds(self):
        """P6-R89 F2: on each side of a bound its word; the facing sheet at g + oe = a is dropped (beyond) and
        one quantum below it kept: two SMPs; a cell end not finite weighs 0 (no cast)."""
        with open(os.path.join(DATA, "expected.json")) as f:
            rows = {r["name"]: r for r in json.load(f)["stations"]}
        self.assertEqual({n: rows[n]["cause"] for n in THRESHOLDS}, THRESHOLDS)
        self.assertNotEqual(rows["T-facing-at-a"]["bytes"], rows["T-facing-below-a"]["bytes"])
        self.assertIn('"facing":null', rows["T-facing-at-a"]["bytes"])
        self.assertEqual([rows[n]["weight_pm"] for n in THRESHOLDS if "cell" in n], [0, 0, 0, 0])


if __name__ == "__main__":
    unittest.main()
