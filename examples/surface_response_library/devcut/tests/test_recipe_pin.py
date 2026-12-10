# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE RECIPE'S NUMBERS PINNED (decision 2511's merge block: the vertex zone's size was held by no unit test; lane
idv2-p10f item 8): the recipe record every build prints (devcut.recipe.constants) and the numbers of the cut and the window
builder that shape a mesh (the cut's setback among them, named OPEN by ME-R23 (b)) are written out here. A changed number
fails this test: the pin, the recipe's version and the CHANGELOG move with it, never silently."""
import os
import sys
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from devcut import cut, frame, recipe, vzone, window  # noqa: E402

RECORD = {
    "recipe_version": "p10b-recipe-11",   # P10BC-R183: the builders' batch with BS2-R3's FGMRES (recipe 9: rule F1 exact)
    "profile": {"MetalThickness": 0.1, "OveretchDepth": 0.05, "SidewallAngle": 90.0, "TopRoundingRadius": 0.0,
                "BottomRoundingRadius": 0.0},
    "recipes": {"base": [0.01, 0.25, 0.25, 0.5], "half": [0.005, 0.125, 0.125, 0.25], "gapgrade": [0.01, 0.25, 0.25, 0.5],
                "vzone": [0.01, 0.25, 0.25, 0.5], "capwidth": [0.01, 0.25, 0.25, 0.5]},
    "retry_on": ["G4", "G7"], "retry_tag": "half", "gap_stations_tags": ["gapgrade"], "jgap_retry_tag": "gapgrade",
    "mode_count": 160, "mode_count_cause": "UNDECIDED", "jgap_departure": "D-jgap-1", "vzone_retry_tag": "vzone", "vzone_size_R": 0.85, "vzone_half_R": 2.0,
    "vzone_min_turn_deg": 10.0, "capwidth_retry_tag": "capwidth", "levels": {"cr2": 2.0, "cr4": 4.0},
    "vertex_column_z_ratio": 16.0, "b4_thin_divisor": 3.0, "row_law": "nested", "row_law_jgap": "today",
    "vertex_ladder": "held at the passing attempt's r", "jgap_gap_field": "fixed", "jgap_gap_stations": True,
    "gap_check": {"tag": "gapcheck", "divisor": 2.0, "bars": {"SA": 0.005, "MS": 0.005}, "words": "an indicator, not a bound"},
    "jgap_ma_uncertainty": 0.07, "jgap_cap_level": "cr4",
    "depth_ladder_R": [3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0],   # P10BC-R85 (1)
    "sweep_depth_refusal": "would end on a box face", "wall_dz_max_R": 1.0,
    "wall_cap_ladder": {"k": [1, 2, 3], "c_k": "2^(-k/2)", "basis": "SEARCH"},   # P10BC-R100
    "count_check": {"K": 320, "cause": "COUNT-CHECK", "words": "information, no bar"},   # P10BC-R87
    "ksp_type_3d": "FGMRES",   # BS2-R3
    "block_solve_size_3d": 54,   # AC-R2
    "linear_tol_3d": 1e-12}   # MINORS-OWED 219
WINDOW = {"B10_NEIGHBOUR": 10.0, "B10_RAMP": 0.05, "B10_STEP": 0.01, "B10_TURN_TOL": 30.0, "B2_STEP": 0.1, "B2_STEPS": 19,
          "B8_CELL": 0.5, "B8_DIVISOR": 4.0, "B8_GAP": 1.0, "B8_MARGIN": 0.25, "CORNER_DEG": 30.0, "CORNER_FACTOR": 5.0,
          "DIE_AREA_TOL": 1e-06, "DIE_SLICE_UM": 0.5, "DIE_SLOPE_UM": 0.001, "DIE_SNAP_UM": 2e-06, "FILM": 0.1,
          "MAX_RAYS": 40, "OVERETCH": 0.05, "POCKET_SEARCH_UM": 100.0, "POCKET_SLICE_UM": 0.06, "RAY_FACTOR": 1.5,
          "SLIVER_MIN_LENGTH": 0.5, "SLIVER_WIDTH": 0.05, "SNAP_UM": 1e-06, "UNION_GRID_UM": 1e-09,
          "UNION_REL_TOL": 1e-10}
CUT = {"CLAIM_STEP_UM": 0.1, "MOVE_TOL": 0.001, "OWN_PROBE_R": 0.001, "PAD_UM": 2.68, "WALL_MOVES_UM": 1.9}
VZONE = {"WALL_TOL_UM": 1e-06}
# rule F1's numbers (frame.py, FRAME-F1X; the frame review's m8) and its input domain (um)
FRAME = {"DESC_Q_R": 0.001, "DOMINANT_SHARE_INV": 5.0, "MEAN_HALF": 7, "N_BINS": 8192, "PEAK_HALF": 1, "SHARE_HALF": 8}
FRAME_DOMAIN_UM = (1e-100, 1e100)


def numbers(mod):
    """a module's numeric constants (its upper-case names bound to an int or a float)."""
    return {k: getattr(mod, k) for k in dir(mod) if k.isupper() and type(getattr(mod, k)) in (int, float)}


class RecipePin(unittest.TestCase):
    def test_the_recipe_record_is_pinned(self):
        self.assertEqual(recipe.constants(), RECORD)

    def test_the_cut_and_window_numbers_are_pinned(self):
        self.assertEqual((numbers(window), numbers(cut), numbers(vzone)), (WINDOW, CUT, VZONE))
        self.assertEqual((numbers(frame), frame.DOMAIN_UM), (FRAME, FRAME_DOMAIN_UM))
        self.assertAlmostEqual(cut.model_cut_um(1.9), 3.0 * 1.9 + 2.68, places=12)  # the setback (OPEN: ME-R23 (b))

    def test_a_changed_number_moves_the_record(self):
        """the vertex zone's size at 25 R (the number decision 2511 found unpinned), a level's divisor, a recipe's r."""
        for name, value in (("VZONE_SIZE_R", 25.0), ("LEVELS", {"cr2": 2.0, "cr4": 5.0}),
                            ("RECIPES", dict(recipe.RECIPES, base=(0.02, 0.25, 0.25, 0.5))), ("KSP_TYPE_3D", "CG"),
                            ("BLOCK_SOLVE_SIZE_3D", 16), ("LINEAR_TOL_3D", 1e-10)):
            with mock.patch.object(recipe, name, value):
                self.assertNotEqual(recipe.constants(), RECORD, name)

    def test_the_setback_is_named_open_in_the_recipes_text(self):
        self.assertIn("THE WINDOW SETBACK IS OPEN", " ".join(recipe.__doc__.split()))


if __name__ == "__main__":
    unittest.main()
