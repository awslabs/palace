# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R60, THE PAGE'S S1: THE OWNED SLOT SPLIT AT ITS MEMBERS' ENDS (devcut.configure.problem_owned, sub_slots; the
configure step build_library.owned_sub_slots): a corner serving two members of different extents gets a sub-slot per owner
set; each member's sub-slots are exactly its own stretch; the slots still partition the claim plane's edges."""
import json
import os
import tempfile
import unittest

import numpy as np

from devcut import build_library, configure

SQUARE = {"Planes": [{"SurfaceZ": 0.0, "Polygons": [{"Outer": [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
                                                       "Holes": []}]}]}
O, M, T_UM = [3.0, -2.0], [[0.0, 1.0], [-1.0, 0.0]], 0.038       # the device -> build frame (a turn), t = 0.02 R


def dev(p):
    """build-frame plan points -> the device frame (x_dev = x_local M + O)."""
    return (np.asarray(p, float) @ np.asarray(M, float) + np.asarray(O, float)).tolist()


def problem(members):
    """a corner's problem: slot 0 = the two arms (0, 10) -> (0, 0) -> (10, 0) of the build frame as ownership rows (groups 1-3,
    and a slot-1 row), the members' stretches given in the build frame and written in the device frame."""
    arms = [((0.0, 10.0), (0.0, 0.0)), ((0.0, 0.0), (10.0, 0.0))]
    rows = [[g, 1, 0, "Signature", 1.9] + dev(a) + [0.0] + dev(b) + [0.0] for g in (1, 2, 3) for a, b in arms]
    rows += [[1, 1, 1, "Signature", 1.9] + dev((10.0, 0.0)) + [0.0] + dev((10.0, 10.0)) + [0.0]]
    return {"owned": rows, "members": [{"member": u, "stretch": dev(s)} for u, s in members.items()], "t_R": 0.02, "R": 1.9}


def length(slots, ids):
    return sum(np.hypot(s[3] - s[0], s[4] - s[1]) for i in ids for s in slots[i])


class SubSlots(unittest.TestCase):
    def split(self, members):
        pieces, mem = configure.problem_owned(problem(members), O, M, 0.0)
        return pieces, configure.sub_slots(pieces, mem, T_UM)

    def test_two_members_of_different_extents_get_their_own_sub_slots(self):
        pieces, (slots, owner) = self.split({"rep": [[0.0, 10.0], [0.0, 0.0], [10.0, 0.0]],
                                             "m2": [[0.0, 4.0], [0.0, 0.0], [6.0, 0.0]]})
        self.assertEqual(pieces, [[0.0, 10.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 10.0, 0.0, 0.0]])  # mapped, one copy a row
        self.assertEqual(len(slots), 2)
        self.assertEqual(owner, {"m2": [1], "rep": [0, 1]})
        self.assertEqual(slots[1], [[0.0, 4.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 6.0, 0.0, 0.0]])  # m2's own stretch
        self.assertAlmostEqual(length(slots, owner["m2"]), 10.0, places=12)
        self.assertAlmostEqual(length(slots, owner["rep"]), 20.0, places=12)

    def test_a_member_within_t_of_the_stretch_splits_it_alike_and_ends_closer_than_t_are_one(self):
        off = 0.6 * T_UM
        _, (slots, owner) = self.split({"rep": [[0.0, 10.0], [0.0, 0.0], [10.0, 0.0]],
                                        "m2": [[off, 4.0], [off, off], [6.0, off]], "m3": [[0.0, 4.0 - 0.5 * T_UM], [0.0, 0.0]]})
        self.assertEqual((len(slots), owner["m2"], owner["m3"]), (3, [1, 2], [1]))   # m3 ends 0.5 t from m2's end: one break
        self.assertEqual(slots[1][0][1], 4.0)

    def test_two_abutting_members_whose_ends_are_half_t_apart_give_two_sub_slots_and_no_sliver(self):
        """P10BC-R73 (the review's MINOR-1): A ends at 4.0, B starts at 4.0 + 0.5 t on a 10-um piece: one break, no sliver."""
        mem = {"A": np.array([[0.0, 0.0], [4.0, 0.0]]), "B": np.array([[4.0 + 0.5 * T_UM, 0.0], [10.0, 0.0]])}
        slots, owner = configure.sub_slots([[0.0, 0.0, 0.0, 10.0, 0.0, 0.0]], mem, T_UM)
        self.assertEqual((len(slots), owner), (2, {"A": [0], "B": [1]}))
        self.assertEqual(slots, [[[0.0, 0.0, 0.0, 4.0, 0.0, 0.0]], [[4.0, 0.0, 0.0, 10.0, 0.0, 0.0]]])
        self.assertEqual((length(slots, [0]), length(slots, [1])), (4.0, 6.0))

    def test_no_member_and_no_owned_rows(self):
        pieces, (slots, owner) = self.split({})
        self.assertEqual((slots, owner), ([pieces], {}))
        self.assertEqual(configure.problem_owned({"owned": [], "members": []}, O, M, 0.0), (None, {}))

    def test_the_slots_partition_the_edges_on_every_sub_slot_through_write_legs(self):
        P = problem({"rep": [[0.0, 10.0], [0.0, 0.0], [10.0, 0.0]], "m2": [[0.0, 4.0], [0.0, 0.0], [6.0, 0.0]]})
        with tempfile.TemporaryDirectory() as m:
            w = os.path.join(m, "mesh", "w0000")
            os.makedirs(w)
            claim = [[0.0, 10.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 10.0, 0.0, 0.0]]
            for path, obj in ((os.path.join(m, "row.json"), {"windows": [{"z": 0.0, "claim_segments": claim}]}),
                              (os.path.join(m, "frame.json"), {"O": O, "M": M}),
                              (os.path.join(w, "facts.json"), {"box": [-2.0, -2.0, 12.0, 12.0]}),
                              (os.path.join(w, "pset-thick.json"), SQUARE)):
                with open(path, "w") as f:
                    json.dump(obj, f)
            owned, members = build_library.owned_sub_slots(m, P)
            rec = configure.write_legs(m, {}, [], {}, os.path.join(m, "lib"), 1.9, owned, members)
            self.assertEqual((rec["slots"], rec["owned_slots"], rec["members"]), ([2, 2, 2], 2, {"m2": [1], "rep": [0, 1]}))
            with open(os.path.join(m, "lib", "ownership.csv")) as f:
                rows = [r.split(",") for r in f.read().split()[1:]]
            other = [[float(v) for v in r[5:]] for r in rows if r[0] == "1" and r[2] == "2"]
            self.assertAlmostEqual(sum(np.hypot(s[3] - s[0], s[4] - s[1]) for s in other), 20.0, places=6)  # the other two sides
            configure.check_partition(SQUARE, 0.0, owned, other)          # every sub-slot on the edges, none under the last


if __name__ == "__main__":
    unittest.main()
