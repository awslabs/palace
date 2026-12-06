# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE SECTION'S ESTIMATE est_s (sections2d.buildlist.EST_S; ruling P10BC-R164 (a)): by kind, the 99th percentile of the
node command's wall of the sections rehearsal's 485 stored version-2 sections (lane sec-rehearsal readings/jobs/*/
builds.tsv wall_s, by the kinds of readings/phases-s.jsonl; the per-kind summary copied here as numbers), rounded up to 10 s:
an upper estimate on 481 of 485 (99.2 %), the mean estimate / wall 1.53, the worst 0.780 (one straight section) and 2.217
(IN SAMPLE). Main's 550 / 460 / 510 s was below the wall on 266 of them. A list row carries its kind's estimate
(test_buildlist's kind test reads it from EST_S)."""
import math
import unittest

from sections2d import buildlist as BL

# kind: (sections, the 99th percentile of the wall s, sections above the new estimate, sum of estimate / wall)
MEASURED = {"CURVED": (361, 878.32, 3, 577.0487), "STRAIGHT": (99, 657.15, 1, 135.4605), "NARROW": (25, 612.50, 0, 28.3723)}


class EstS(unittest.TestCase):
    def test_each_kinds_estimate_is_its_99th_percentile_rounded_up_to_10_s(self):
        self.assertEqual(BL.EST_S_P99, {k: 10 * math.ceil(v[1] / 10.0) for k, v in MEASURED.items()})

    def test_the_provisional_estimate_with_the_legs_key_is_half_of_it(self):
        """P10BC-R168 (2): with SaveLocalEdgeEnergy false a section's wall is 0.454 / 0.413 / 0.414 / 0.423 of before (lane
        sec-leg-speed, the desktop, one build at a time): PROVISIONAL x 0.50, above the largest ratio; re-fit on the first
        real slice set."""
        self.assertEqual(BL.EST_S, {"CURVED": 440, "STRAIGHT": 330, "NARROW": 310})
        self.assertGreater(BL.EST_S_KEY_FACTOR, max(0.454, 0.413, 0.414, 0.423))

    def test_an_upper_estimate_on_99_percent_and_its_mean_ratio_named(self):
        n = sum(v[0] for v in MEASURED.values())
        above = sum(v[2] for v in MEASURED.values())
        self.assertEqual((n, above), (485, 4))
        self.assertGreaterEqual(1.0 - above / n, 0.99)
        self.assertAlmostEqual(sum(v[3] for v in MEASURED.values()) / n, 1.528, places=3)


if __name__ == "__main__":
    unittest.main()
