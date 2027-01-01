# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE MESH RECIPE OF RECORD AS CONSTANTS (design note P10b+c 4.1 and C6; from the builders' tools/v3/batch.py l.31-35 and
mesh_model.py): every number is a named constant here, printed in every build record, and NO ENVIRONMENT VARIABLE CHANGES
IT (bld-cut's recipe of record was reachable only through E6_G7_BAR and BLDCUT_VCZ_RATIO: review MINOR-2). The numbers are
microns tied to the stamped process of the profile of record (S2.8): a problem of another profile is refused by name (C3);
another profile's recipe is P10e's. The gates' bars are devcut.gates' constants (G7 1.12 R, G8 5.2 M). P10c (5.3): the
junction-gap class (devcut.jgap) retries at 'gapgrade' = the base numbers + rule B11 where its bounded trigger holds and
carries the named departure D-jgap-1; its K is the one mode count of every model (MODE_COUNT, P10BC-R85 (3)). THE WINDOW SETBACK IS OPEN (ME-R23 (b)): the cut's box keeps its
walls at least 3.41 R from every owned cell (devcut.cut.model_cut_um: 3 R + 2.68 um); that setback missed its 1 % on both
clusters tried (up to +1.34 % against 5 R), no value of record uses it yet, and it is ruled after a thick truth leg exists:
its numbers are pinned unchanged (tests/test_recipe_pin.py), not ruled."""

RECIPE_VERSION = "p10b-recipe-11"  # 2 (P10BC-R62, draft 7c2's F6): F4's dense CHECK drives; 3 (NL-R7): the row law
# and SCH-R49's check drives: the page of record 7c3 (decision 2514) names p10b-recipe-3 in its I1 as this form;
# 4 (NL-R12, R13, R15; P10BC-R72 (1)): the junction-gap class's fixed gap and its gap check leg (the page's form unchanged);
# in the same version (ONE RAISE A MERGE: the version names main's recipes and part 1 of the builders' second follow-up is
# one merge): the clip of a cut that leaves the device (P10BC-R43) and the legs' EstimatorTol 1.0 (P10BC-R76: a setting
# of the legs' configuration, measured to move no owned energy beyond 9.2e-13: named in the same version); 5 (the builders'
# second follow-up, part 2; one raise for its merge): the gap check leg on a sample of the class (P10BC-R80 (2)) and the
# legs' EstimatorMG false (P10BC-R80 (3)); 6 (part 2's item B3, P10BC-R85; one raise for its merge): the depth with its
# ladder, the wall bound, the one mode count (and the count check, P10BC-R87, in the same raise); 7 (P10BC-R98, R100: the
# mesh bytes move): the wall bound for both extents of every wall triangle, its cap ladder and the gate WALL-EXTENT;
# 9 (P6-R78; lane P6a's FRAME-F1X.md): rule F1 made exact in both twins (frame.py: the cut's frame moves); 11 (P10BC-R183:
# the builders' batch before the rebuild, ONE move; 10 is 9's version-2 name): the join's second way after two SIGSEGV deaths
# (P10BC-R181: a model the first way cannot join is joined by the front; every other mesh as before), a check sample's order
# record and third-level pair limits stored, a forced check sample that cannot run passed to the next of its kind, the
# rule version in build.json's stamps, each leg's iterations and solves recorded; and (BS2-R3) the 3D legs' Krylov wrapper
# KSP_TYPE_3D (FGMRES; was CG): the legs' configurations move.
ENTRY_VERSION = 2   # the page's F6: THE ONE DEFAULT entry_version of a build, read by both families (P10BC-R142: page 7e's F8,
# the cell arrays); version 1 only by a command's explicit --entry-version 1 (a test's, a fixture's)
RECIPE_VERSION_V2 = "p10b-recipe-12"  # I1: a version-2 build's recipe (p10b-recipe-11 + the legs' CellMatrix key and F8's arrays)
# THE FAR RECIPE: p10b-recipe-11 with (A) THE CUT'S CURE (a column boundary of the own plane's thick mesh at each end of
# every owned stretch, but none for an end whose column would fold the band's first row at its curve's end point: that
# end is recorded unmatched, far_law.jl cure_cuts) and (B) THE FAR FORMS (the far-mesh law, the faced sheet alone coarsened, today's far mesh: one a
# cut, far_form by FAR_FORM_TABLE). Only a plan that names it builds it (samples.json "recipe": recipe_of_plan); -11 /
# -12 stay the default and re-make every stored model to the byte.
RECIPE_VERSION_FAR = "p10b-recipe-13"
RECIPE_VERSION_FAR_V2 = "p10b-recipe-14"   # its version-2 name, as -12 is -11's
RECIPE_VERSIONS = {RECIPE_VERSION: RECIPE_VERSION_V2, RECIPE_VERSION_FAR: RECIPE_VERSION_FAR_V2}
FAR_LAW, FAR_FACED_SHEET, FAR_TODAY = "law", "faced-sheet", "today"   # the far forms: the law's sentences (1)-(3); the
# faced sheet alone coarsened; today's far mesh (the net's). The cure is in all three.
FAR_SLOPE = 0.5   # the law's slope kappa: MEASURED (12 models, 3 slopes: half the largest slope that held)
FAR_BIN_RATIO = 2.0 ** 0.5   # AN IMPLEMENTATION NUMBER, NOT VARIED: the step of the band-top region's start sizes (no basis)
FAR_SUB_STEP_UM = 0.05   # AN IMPLEMENTATION NUMBER, NOT VARIED: the law's largest sub-step along a curve (a fifth of t)
FAR_FORMS = (FAR_LAW, FAR_FACED_SHEET, FAR_TODAY)   # devcut/mesher.jl FAR_FORMS (the 17th job token)
# THE FAR CHECK: on the plan's check sample, a model built in its far form (not by the net) takes one more mesh in its second
# build: the passing attempt's numbers by today's far mesh with the cure (FAR_CHECK_TAG); its entry reads the change of
# level r's wall trace and of each lift against it, bar GAP_CHECK_BARS (the recipe's existing one). A miss is that model's
# post-solve net: the plan's optional FAR_NET_FILE names the ranks the prepare builds again by today's far mesh with the cure.
FAR_CHECK_TAG, FAR_NET_FILE = "farcheck", "far-net.json"
# THE FAR FORM OF A CUT: ONE FUNCTION of data read before the base attempt: the cut's junction-gap class
# (devcut.jgap.junction_gap_class) and whether it holds a facing sheet (a faced plane with an edge in the box, meshed on
# its own plan mesh: devcut.split_planes.plane_sets), by THE ONE TABLE FAR_FORM_TABLE: its forms in the order of
# FAR_FORM_KEYS (the class, holds a facing sheet); devcut/tests/test_far_form_tables.py names it among the tables measured.
# ONE TABLE A RECIPE VERSION: p10b-recipe-13 / -14 mean the table this line holds when the first such model is stored (its
# build.json recipe.far.table, far_table_record; the entry writer refuses a build of another table: devcut.entry
# recipe_version_of); a later change of the table takes the next version names.
FAR_FORM_KEYS = ((True, True), (True, False), (False, True), (False, False))
FAR_FORM_TABLE = dict(zip(FAR_FORM_KEYS, (FAR_FACED_SHEET, FAR_FACED_SHEET, FAR_FACED_SHEET, FAR_LAW)))


def far_table_record(table=None):
    """the class switch's table as build.json recipe.far.table records it: [[[the class, holds a facing sheet], form], ...]
    in the order of FAR_FORM_KEYS (TABLE: another table, the tests' only)."""
    t = FAR_FORM_TABLE if table is None else table
    return [[list(k), t[k]] for k in FAR_FORM_KEYS]


def far_form(junction_gap_class, holds_facing_sheet, table=None):
    """the far form of a cut by FAR_FORM_TABLE (TABLE: another table, the tests' only); FAR_TODAY is the net's, never a
    table's."""
    return (FAR_FORM_TABLE if table is None else table)[(bool(junction_gap_class), bool(holds_facing_sheet))]
CELL_GROUP = 1      # the ownership group the legs' CellMatrix key reads (groups 1-3 hold the same Signature rows: write_ownership)
CELL_KEY_LEVELS = "all"   # P10BC-R96: the corner levels whose leg carries the key: "all" (the proof's) or "finest" (E11's one leg)
# P10BC-R106 (1), AM-R5: THE 3D LEGS' LINEAR SOLVER: THE DEFAULT of the configure step's --solver (P10BC-R146 (4): a
# property of the build; the plan step reads it from the legs; sections stay on MUMPS: no setting
# there). "MUMPS": the configurations as before, byte for byte; "STRUMPACK": Type STRUMPACK with the explicit ColumnOrdering
# PTScotch (an image without that support stops at its first factorisation) and the node table devcut.buildlist.NODE_TABLES
# holds for it. The recipe version does not move with it (AM-R5: the stored answers agree to 4e-12): each leg's record names
# its solver (lib/legs.json 'solver'), and the entry's records keep each leg's resolved configuration (palace_config_resolved.json).
LINEAR_SOLVER_3D = "MUMPS"
LINEAR_SOLVERS_3D = ("MUMPS", "STRUMPACK")
# BS2-R3: THE 3D LEGS' KRYLOV WRAPPER, the KSPType of every 3D leg's Solver.Linear block under both solvers (the levels, the
# element-order legs, the count check, the gap check; the sections keep their own block). The factorisation is exact, so as
# the preconditioner it converges in one application: CG applies it three times a source (B r0, B b, B r1), FGMRES once.
# Measured on three real legs of the final plan on the build image (base CG then FGMRES on the same nodes; STRUMPACK): Palace
# Total -21.0 % (4.30 M unknowns, 48 ranks), -23.4 % (9.74 M, 192 ranks), -16.1 % (20.1 M, 384 ranks); every stored matrix
# within 1.6e-14, 2.7e-14, 6.9e-15 of its largest entry (the bar 1e-8); every source one iteration, residual below 1e-13.
# Where an application does not converge (a factorisation that is not exact), FGMRES then iterates to Tol 1e-10 on the l2
# residual (recurrence estimate) relative to ||b||_2, CG on the B-norm; with an inexact preconditioner both give the same
# accuracy order on a desktop test (STRUMPACK-MP 7.0e-10 vs 5.8e-10, BoomerAMG 3.8e-9 vs 4.0e-9). THE MEMORY TERM: FGMRES
# keeps 16 B an unknown an iteration up to MaxSize = MaxIts = 1000 (about 580 GB at 36 M unknowns) where a leg iterates
# many times; the entry records each leg's TotalIts against its TotalSolves (legread.solver_counts, the flag).
KSP_TYPE_3D = "FGMRES"
# AC-R2 (lane build-accel): THE 3D LEGS' BLOCK SOLVE, Solver.Electrostatic.BlockSolveSize of every 3D leg (the same legs as
# KSP_TYPE_3D; the sections have none): after the first source, the right-hand sides of 54 sources at a time are solved by ONE
# application of the factorisation, and each solution is the initial guess of that source's own FGMRES solve (0 iterations
# when it holds). Measured at real size on five legs (lane build-speed2, session 3): a further 9 to 12 % of a leg on top of
# FGMRES; the stored numbers within 3.8e-14 of their largest entry (the bar 1e-9); 9 to 15 % more memory. The size is
# written into MUMPS legs too; its gain and memory were measured on STRUMPACK legs only. The recipe
# version does not move (no stored number moves beyond the floor). AN IMAGE WITHOUT THE KEY REFUSES SUCH A LEG AT LOAD (the
# schema): the key needs an image of main with it.
BLOCK_SOLVE_SIZE_3D = 54
# MINORS-OWED 219 (decision 2595): THE 3D LEGS' LINEAR-SOLVER TOLERANCE, Solver.Linear.Tol of every 3D leg (the same legs as
# KSP_TYPE_3D; the sections keep their own 1e-12). At 1e-10 the entry writer's check rows (R9, bar 1e-9 of the check energy)
# compare two solves of one state at the legs' own accuracy: they refused 1 of 2,075 models (the factorisation of that
# leg's earlier form left 1.9e-11 after one application and FGMRES accepted it). Measured on the build image (the third
# speed study): Tol 1e-12 costs nothing where one application reaches it (S, W and that model's leg in the
# current form: every stored table EQUAL TO THE BYTE to Tol 1e-10, the same iterations and seconds; the check 3.5 orders
# inside its bar); elsewhere it buys one more application of the source. The recipe version does not move: a stored number
# moves only on a leg where one application leaves a residual above 1e-12, and there by the 1e-10 solve's error (within
# 1e-9 of the table's largest entry: 5.0e-10 measured on the leg that tripped); entries of both forms sit in one library.
LINEAR_TOL_3D = 1e-12
# S2.8's five profile parameters of the library of record: MetalThickness, OveretchDepth (um), SidewallAngle (deg),
# TopRoundingRadius, BottomRoundingRadius (um)
PROFILE_NAMES = ("MetalThickness", "OveretchDepth", "SidewallAngle", "TopRoundingRadius", "BottomRoundingRadius")
PROFILE_OF_RECORD = (0.1, 0.05, 90.0, 0.0, 0.0)
# (r, t, lc_fine, lc_far) in um: the thick mesh's radial first row and tangential size; the thin mesh's fine and far sizes;
# gapgrade (P10c, 5.3) = the base numbers + rule B11 in the thick mesh (the band's stations graded from the B8 zones)
RECIPES = {"base": (0.01, 0.25, 0.25, 0.5), "half": (0.005, 0.125, 0.125, 0.25), "gapgrade": (0.01, 0.25, 0.25, 0.5),
           "vzone": (0.01, 0.25, 0.25, 0.5), "capwidth": (0.01, 0.25, 0.25, 0.5)}
GAP_STATIONS_TAGS = frozenset({"gapgrade"})  # rule B11 (the mesher's keyword gap_stations) on in these attempts
RETRY_ON = frozenset({"G4", "G7"})  # THE ONE RETRY is made only when every failed gate is one of these (4.4)
RETRY_TAG = "half"  # never for NO-MESH, JOIN, a thin-only G6, or any other failure
JGAP_RETRY_TAG = "gapgrade"  # in place of the half where the class-bounded trigger holds (devcut.jgap; 5.4, P10BC-R4)
# P10b-3 rule VERTEX-ZONE (devcut.vzone; lane idv2-p10b3 FIX-NOTE s.4): in place of the half where G7 alone failed, on the
# thick mesh alone, and the cut has a vertex the rule zones: 'vzone' = the base numbers + the zones in the thick sets; the
# same retry at a corner level. Size 0.85 R (the bar 1.12 R over the mesher's measured 12 % overshoot of a zone's size,
# 15 % under it), half-width 2 R SET BY MEASUREMENT (the geometric estimate, the farthest high target 1.08 R from the
# vertex + one realised edge 0.95 R, is 2.03 R): at r on DESIGN-L m609 and DESIGN-K m309 a half-width of 1 R fails G7 (1.196 R) and
# 4 R passes (0.783 R, +2.5 % tets); 2 R passes on the 11 models of the rule's AFTER and the review's 3 fresh failures), turn
# 10 deg (below it the wedge's arc at R, R x turn < 0.17 R, is under the region's own triangles there)
VZONE_RETRY_TAG = "vzone"
VZONE_SIZE_R, VZONE_HALF_R, VZONE_MIN_TURN_DEG = 0.85, 2.0, 10.0
# P10b-3 rule CAPPED-CELL-WIDTH (devcut.capwidth; lane idv2-p10b3 FIX-NOTE s.10b): where G1 alone failed, on the thick mesh
# alone: 'capwidth' = the base numbers + the thick mesher's keyword capped_cell_width (rule F3's capped pair measured by its
# row height alone, at F3's own ratio); the same retry at a corner level; a capwidth attempt's levels keep it
CAPWIDTH_RETRY_TAG = "capwidth"
# P10BC-R85 (3), ME-R41 (3), ME-R43 (1), decision 2535: ONE MODE COUNT for every stored model, 3D and sections (the wall
# modes K of every drive set; sections2d reads this constant): the K sentence of S1.60 (160 for the junction-gap class or
# other-plane metal in the box, else 80) decides nothing. Basis: the model-error lane's sessions 12-13 (the model of the
# ruled depth and wall bound at 160 modes: truncation 0.20 / 0.22 / 0.19 %, every family within 0.22 %; 0.3 % bar).
MODE_COUNT = 160
MODE_COUNT_CAUSE = "UNDECIDED"   # P6-R54 (A): the one count's K_cause until the page's install round (then ONE-COUNT)
MODE_COUNT_CAUSE_V2 = "ONE-COUNT"   # page 7e's B (P6-R54 (B)): the only K_cause of a version-2 entry and of its record
JGAP_DEPARTURE = "D-jgap-1"  # the named departure (JG-R1; 5.7) in the record of every model of the class that builds
LEVELS = {"cr2": 2.0, "cr4": 4.0}  # a corner level: the passing recipe's r divided; every other number equal (4.5)
# P10BC-R157 B: THE LIBRARY'S CORNER LEVELS AND LIMIT FORM (decision 2496: two levels, r and cr2; the check sample adds cr4 by
# its word; THEORY the form of record, one form a library), read by build_library prepare and index-template alike; not in
# constants(): the build record and the entry carry their levels and form as before (no stamp moves)
CORNER_LEVELS = ("cr2",)
LIMIT_FORM = "THEORY"
VERTEX_COLUMN_Z_RATIO = 16.0  # rule F3 in every thick mesh (the measured sliver law; bld-cut RESULT l.54-67)
B4_THIN_DIVISOR = 3.0  # rule B4: the thin near-edge size <= the narrowest gap or metal width / this
# NL-R7 THE ROW LAW OF THE REBUILD (the nested-levels lane): NESTED ROWS (the band's row ends at r 2^(k-1), so a level r/2
# holds every row end of level r plus one row at the edge) WITH THE VERTEX LADDER HELD AT THE BASE LEVEL (the thick
# mesher's vertex_ladder_um = the passing attempt's r at every level), in every attempt and level of every kind but the
# junction-gap class, which keeps today's rows (r (2^k - 1)): NL-R12 (the held finest level does not mesh on it).
ROW_LAW, ROW_LAW_JGAP = "nested", "today"
# NL-R12 THE JUNCTION-GAP CLASS'S ONE RECIPE, AS P10BC-R78 AMENDS IT: TODAY'S ROWS WITH RULE B11 ON AT EVERY LEVEL (the band's
# stations graded from the B8 zones: without B11 the B8 boxes' sizes do not bind inside the structured band, whose stations
# are then not graded from the gap zones (P10BC-R78); the junction-gap builder's recipe
# of decision 2447 was base + B11) and THE GAP'S SIZE gap / 4 (the cut's) at EVERY corner level (the mesher's gap field
# 'fixed'): the gap is meshed AT MOST at gap / 4 at every level (binding at r; at a finer level the band may already be
# finer: the gap's measured floor edge is recorded at each level, jgap.gap_counts); a box whose size falls below the level's
# radial r is NOT-BUILT, MESH-GATE, chain word GAP-BAND, before any mesh (JG-R18). NL-R13 THE GAP CHECK LEG (planned on a sample of the class:
# P10BC-R80 (2), devcut.buildlist.gap_check_sample; the check mesh made for every class model): one more
# thick mesh at the BASE level, B11 on, with the B8 sizes halved (gap / 8: the mesher's divisor field GAP_CHECK_DIVISOR, the GAP-BAND
# refusal alike), solved once like the base leg; per Type the relative change v(gap / 8) / v(gap / 4) - 1 in the entry's
# convergence record; beyond SA's or MS's bar the entry is NOT-BUILT, cause CONVERGENCE; MA's recorded, failing no entry.
# It is an indicator, not a bound. NL-R14: MA of the class carries a named uncertainty of about 7 %. NL-R15: the class's
# sampled third level (cr4) failing the cell cap G8 alone is not built: recorded null, reason CAP (the two levels stored).
JGAP_GAP_FIELD = "fixed"
JGAP_GAP_STATIONS = True   # P10BC-R78: rule B11 on in every attempt, level and the check leg of the class
GAP_CHECK_TAG, GAP_CHECK_DIVISOR = "gapcheck", 2.0
GAP_CHECK_BARS = {"SA": 5e-3, "MS": 5e-3}   # the Types' convergence bars (3D); MA: recorded only (NL-R8)
GAP_CHECK_WORDS = "an indicator, not a bound"
JGAP_MA_UNCERTAINTY = 0.07
JGAP_CAP_LEVEL = "cr4"
# P10BC-R85 (1), ME-R41 (1), decision 2535: THE DEPTH OF A 3D MODEL: every plane a model holds keeps, beyond it, the model's
# lateral cut (devcut.window's rule B1' with Z_KEEP 3 R in place of 10 R: 3 R + the pad = 4.41 R at R = 1.9 um; basis: the
# model-error lane's session 12, its shallow bounded model). Where the graded sweep refuses that depth (its box-face refusal,
# SWEEP_DEPTH_REFUSAL in a thick mesh's error), the model is meshed again from its window at the next rung of this FIXED
# LADDER that it accepts (steps of 0.5 R up to today's 10 R: the ruling's numbers; basis of the step NONE); the depth kept
# and the refused rungs are recorded in the build record (devcut.build), never a hand choice.
DEPTH_LADDER_R = tuple(3.0 + 0.5 * k for k in range(15))
SWEEP_DEPTH_REFUSAL = "would end on a box face"   # graded_sweep.jl: a row range reaching the box face
# P10BC-R85 (2), ME-R41 (2) (ME-R38 (1): measured, the study's form): THE WALL BOUND: in every thick mesh the master z levels
# are subdivided so that no interval exceeds WALL_DZ_MAX_R R (every column; the mesher's keyword z_interval_max_um, given in
# um as WALL_DZ_MAX_R x R by the builder: one constant in R, never in mesh units). Basis: the model-error lane's session 12
# (with the depth above: vertical wall edges at most 0.97 R, any wall edge at most 1.40 R on its model). P10BC-R91: THE
# RULED THING IS THE OUTCOME (no wall triangle edge along z above the bound): the same keyword caps the graded sweep's
# wall columns (window mesher), and the mesh gate WALL-EXTENT (devcut.gates) reads it from every thick mesh.
WALL_DZ_MAX_R = 1.0
# P10BC-R98, R100: THE CAP LADDER. The one wall bound holds for BOTH extents of every wall triangle (along z: the z levels
# above; in the wall's plane: here; the mesh gate WALL-EXTENT reads both). The region's plan size max of every thick mesh is
# min(the mesher's REGION_MESH_SIZE_MAX_UM, c_k x WALL_DZ_MAX_R x R) with c_k = 2^(-k/2), k in WALL_CAP_LADDER_K (0.707,
# 0.5, 0.354 of the bound); a build starts at the first rung (at the bound itself every measured model failed: Gmsh's sizes
# overshoot the cap x1.17-1.29 on the top / bottom faces, lane-side reading R98 (a)) and goes to the next ONLY when the gate's
# in-plane reading (axis_xy) fails; every rung refused: NOT-BUILT by the mesh gate, cause WALL-EXTENT. Basis SEARCH: the
# ladder's ratio and start change no answer (the gate decides). It nests inside the depth ladder. None: no cap (today's bytes).
WALL_CAP_LADDER_K = (1, 2, 3)


def wall_cap_um(k, R):
    """P10BC-R100: the cap ladder's rung K in um: 2^(-k/2) x WALL_DZ_MAX_R x R."""
    return 2.0 ** (-k / 2.0) * WALL_DZ_MAX_R * R


# P10BC-R85 (4), R87, ME-R41 (4) as amended by ME-R43 (2): THE COUNT CHECK (3D models only: a section takes the one count
# and no count check, P10BC-R87 (a)). A sampled model (devcut.buildlist.count_check_sample) is solved once more on level r's
# mesh with a second drive set of COUNT_CHECK_K modes (twice the count; its own check drives); its record (convergence.json
# count_check) holds per Type the share of that leg's response-form trace in the modes from MODE_COUNT on and the check
# drives served at both counts: INFORMATION, NO BAR (basis NONE: one model cannot calibrate a bar).
COUNT_CHECK_K = 2 * MODE_COUNT
COUNT_CHECK_CAUSE = "COUNT-CHECK"   # the K_cause of the count check's drive set (its drive.json); never a stored entry's
COUNT_CHECK_WORDS = "information, no bar"


class ProfileRefused(ValueError):
    """C3: the recipe's micron numbers hold for the profile of record only."""


def check_profile(profile):
    """C3 (M10): a problem whose five profile parameters are not the recipe's is refused by name."""
    p = tuple(float(x) for x in profile)
    if p != PROFILE_OF_RECORD:
        raise ProfileRefused("PROFILE %s is not the recipe's %s (%s): another profile is P10e's" % (
            list(p), list(PROFILE_OF_RECORD), ", ".join(PROFILE_NAMES)))


def numbers(facts, tag):
    """the attempt's (r, t, lc_fine, lc_far) in um: RECIPES[tag] with rule B4 on the thin fine size (the facts' narrowest
    gap and metal width of every plane); the arithmetic is the builders' to the bit."""
    r, t, lcf, lcfar = RECIPES[tag]
    ws = [v["width"] for p in facts["planes"] for v in (p["narrowest"]["gap"], p["narrowest"]["metal"]) if v]
    if ws:
        lcf = min(lcf, (lcf / RECIPES["base"][2]) * min(ws) / B4_THIN_DIVISOR)
    return r, t, lcf, lcfar


def retry_tag(failed, junction_gap_rays=False, vertex_zones=False, capped_cell_width=False):
    """THE ONE RETRY (4.4): 'gapgrade' where the class-bounded trigger holds (JUNCTION_GAP_RAYS: devcut.jgap.
    gapgrade_trigger, which requires every failed gate to be G4), 'vzone' where VERTEX-ZONE's trigger holds
    (VERTEX_ZONES: devcut.vzone.thick_only_g7 and a zoned vertex in the cut), 'capwidth' where CAPPED-CELL-WIDTH's holds
    (CAPPED_CELL_WIDTH: devcut.capwidth.thick_only_g1), else the half recipe when every failed gate
    is G4 or G7; None otherwise (NO-MESH, JOIN, TIMEOUT, GATE-ERROR, CUT-DOMAIN, a thin-only G6, ...: never retried)."""
    failed = set(failed)
    if junction_gap_rays and failed == {"G4"}:
        return JGAP_RETRY_TAG
    if vertex_zones and failed == {"G7"}:
        return VZONE_RETRY_TAG
    if capped_cell_width and failed == {"G1"}:
        return CAPWIDTH_RETRY_TAG
    return RETRY_TAG if failed and failed <= RETRY_ON else None


def level_numbers(passing, tag):
    """a corner level (4.5): the passing attempt's recorded numbers with r divided by LEVELS[tag]."""
    r, t, lcf, lcfar = passing
    return r / LEVELS[tag], t, lcf, lcfar


def constants(recipe_version=RECIPE_VERSION):
    """every number of the recipe, for the build record (C6); the far recipe's adds its "far" numbers (today's dict unchanged)."""
    if recipe_version not in (RECIPE_VERSION, RECIPE_VERSION_FAR):
        raise ValueError("RECIPE: %r is not a recipe of this builder (%s)" % (recipe_version, ", ".join(RECIPE_VERSIONS)))
    return dict({"recipe_version": recipe_version, "profile": dict(zip(PROFILE_NAMES, PROFILE_OF_RECORD)),
            "recipes": {k: list(v) for k, v in RECIPES.items()}, "retry_on": sorted(RETRY_ON), "retry_tag": RETRY_TAG,
            "gap_stations_tags": sorted(GAP_STATIONS_TAGS), "jgap_retry_tag": JGAP_RETRY_TAG,
            "mode_count": MODE_COUNT, "mode_count_cause": MODE_COUNT_CAUSE,
            "jgap_departure": JGAP_DEPARTURE, "vzone_retry_tag": VZONE_RETRY_TAG, "vzone_size_R": VZONE_SIZE_R,
            "vzone_half_R": VZONE_HALF_R, "vzone_min_turn_deg": VZONE_MIN_TURN_DEG, "capwidth_retry_tag": CAPWIDTH_RETRY_TAG,
            "levels": dict(LEVELS), "vertex_column_z_ratio": VERTEX_COLUMN_Z_RATIO, "b4_thin_divisor": B4_THIN_DIVISOR,
            "row_law": ROW_LAW, "row_law_jgap": ROW_LAW_JGAP, "vertex_ladder": "held at the passing attempt's r",
            "jgap_gap_field": JGAP_GAP_FIELD, "jgap_gap_stations": JGAP_GAP_STATIONS,
            "gap_check": {"tag": GAP_CHECK_TAG, "divisor": GAP_CHECK_DIVISOR,
                                                             "bars": dict(GAP_CHECK_BARS), "words": GAP_CHECK_WORDS},
            "jgap_ma_uncertainty": JGAP_MA_UNCERTAINTY, "jgap_cap_level": JGAP_CAP_LEVEL,
            "depth_ladder_R": list(DEPTH_LADDER_R), "sweep_depth_refusal": SWEEP_DEPTH_REFUSAL, "wall_dz_max_R": WALL_DZ_MAX_R,
            "wall_cap_ladder": None if WALL_CAP_LADDER_K is None else {"k": list(WALL_CAP_LADDER_K), "c_k": "2^(-k/2)",
                                                                       "basis": "SEARCH"},
            "count_check": {"K": COUNT_CHECK_K, "cause": COUNT_CHECK_CAUSE, "words": COUNT_CHECK_WORDS},
            "ksp_type_3d": KSP_TYPE_3D, "block_solve_size_3d": BLOCK_SOLVE_SIZE_3D, "linear_tol_3d": LINEAR_TOL_3D},
                **({"far": {"forms": [FAR_LAW, FAR_FACED_SHEET, FAR_TODAY], "slope": FAR_SLOPE, "bin_ratio": FAR_BIN_RATIO,
                            "sub_step_um": FAR_SUB_STEP_UM, "cure": "a column boundary at each owned stretch's end",
                            "table": far_table_record()}}   # the class switch's
                   if recipe_version == RECIPE_VERSION_FAR else {}))


def recipe_of_plan(samples_doc):
    """the recipe a plan builds (its samples.json "recipe"; absent: today's RECIPE_VERSION); a name of no recipe is refused."""
    name = samples_doc.get("recipe", RECIPE_VERSION)
    if name not in (RECIPE_VERSION, RECIPE_VERSION_FAR):
        raise ValueError("RECIPE: the plan names %r, not a recipe of this builder (%s or %s)" % (name, RECIPE_VERSION,
                                                                                             RECIPE_VERSION_FAR))
    return name


def gap_boxes(local_sizes, r, divisor=1.0):
    """the B8 boxes (the polygon set's LocalSizes) at a mesh of radial r with their sizes divided by DIVISOR (1: the class's
    fixed gap; GAP_CHECK_DIVISOR: the gap check leg): [{plane, gap_um, size_um, ratio = size / r}]."""
    return [{"plane": z["Plane"], "gap_um": z["Gap"], "size_um": z["Size"] / divisor, "ratio": z["Size"] / divisor / r}
            for z in local_sizes]


def gap_band(local_sizes, r, divisor=1.0):
    """JG-R18: the B8 boxes whose size (divided by DIVISOR) falls below the band's radial r (gap_boxes' rows)."""
    return [z for z in gap_boxes(local_sizes, r, divisor) if z["size_um"] < r]


def row_law(junction_gap_class):
    """NL-R7: the row law of a cut's every attempt and level (ROW_LAW; the junction-gap class: ROW_LAW_JGAP, NL-R12)."""
    return ROW_LAW_JGAP if junction_gap_class else ROW_LAW
