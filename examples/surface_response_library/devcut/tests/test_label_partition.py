# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""RULINGS P10BC-R32 / R33 (devcut.cut.label_partition): A CONDUCTOR'S IDENTITY IS THE METAL, ITS NUMBER IS A NAME. The
problem's labels are compared with the device's conductors as partitions of the cut's edges, on planted edges
(lab, cond, [device conductors under the edge]); lab 0 and 1 are the own pieces, 2 and 6 other edges."""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import cut  # noqa: E402

# a ground (device 0, label 0) and an island (device 52, label 55: base 12's other numbering), the island's pieces own
RENUMBERED = [(2, 0, [0]), (2, 0, [0]), (6, 0, [0]), (1, 55, [52]), (1, 55, [52]), (0, 55, [52])]


class LabelPartition(unittest.TestCase):
    def test_the_same_partition_builds_and_records_the_map(self):
        self.assertEqual(cut.label_partition(RENUMBERED), ({52}, {55: 52}, {}, None))
        same = [(lb, 52 if cb == 55 else cb, g) for lb, cb, g in RENUMBERED]
        self.assertEqual(cut.label_partition(same), ({52}, {}, {}, None))  # the identity: no map

    def test_a_split_on_own_pieces_builds_with_two_own_conductors(self):  # R33: designk m28716, m28722's form
        e = [(2, 0, [0]), (6, 0, [0]), (2, 36, [36]), (1, 0, [0]), (1, 0, [36]), (0, 0, [36])]
        self.assertEqual(cut.label_partition(e), ({0, 36}, {}, {0: [0, 36]}, None))

    def test_a_split_off_the_own_pieces_is_refused(self):
        e = RENUMBERED + [(2, 0, [52])]  # an OTHER edge named ground lies on the island
        self.assertRegex(cut.label_partition(e)[3], r"^LABEL-SPLIT: \{0: \[0, 52\]\}")

    def test_two_labels_on_one_conductor_are_refused(self):
        e = RENUMBERED + [(2, 9, [0])]
        self.assertRegex(cut.label_partition(e)[3], r"^LABEL-MERGED: ")

    def test_pieces_on_no_metal_or_on_two_are_refused(self):
        self.assertRegex(cut.label_partition(RENUMBERED + [(1, 55, [])])[3], r"^PIECE-NO-METAL: 1 of 7 edges")
        self.assertRegex(cut.label_partition(RENUMBERED + [(2, 0, [0, 52])])[3], r"^PIECE-TWO-METALS: 1 of 7 edges")

    def test_three_own_conductors_or_none_are_refused(self):
        e = RENUMBERED + [(2, 7, [7]), (2, 8, [8]), (1, 7, [7]), (1, 8, [8])]
        self.assertRegex(cut.label_partition(e)[3], r"^OWN-COUNT: \[7, 8, 52\]")
        self.assertRegex(cut.label_partition([x for x in RENUMBERED if x[0] not in (0, 1)])[3], r"^OWN-COUNT: \[\]")


if __name__ == "__main__":
    unittest.main()
