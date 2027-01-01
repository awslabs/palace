# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE BUILD LIST FOR THE JOB DRIVER (design note P10b+c 8.2 (a), (I2); the harness's README 'Builds' and 'Packs'): one
row a THICK LEG of a configured model, in the pack list's columns (name, config, layout, limit_min, peak_gb, expected_gb,
largest_gb, expect, fetch, est_min, model, level) + the build list's (kind, basis, problem, entry, supersedes) + COLUMN 18,
the leg's H1 UNKNOWNS at its Order (T16-R4 (3): the run harness's class plan reads it to give the leg its instance class and
replaces the layout by it; the layout here stays as computed); COLUMN 21 the legs' linear solver (P10BC-R146 (4): the
configure step's --solver, read from lib/legs.json; 19 the forced class, 20 the sample word). The legs of a
model are one MODEL UNIT (I1), coarse level first (level 0, 1, ...). THE ESTIMATE (I2): NODES BY THE NODE TABLE (S-R6 (2),
S-R8) from the leg's H1 unknowns at its Order (its thick mesh's counts, devcut.gates.mesh_counts), the peak a node from the
same table; minutes from the device-cut lane's
measured leg (ctx m38 thick-r: 1,879 s on one node, 1,507,538 tetrahedra, 83 sources), scaled by tetrahedra x sources /
nodes; the limit three times that, at least 30 minutes. The driver submits, watches, stores, proves and releases
(P10BC-R14): nothing here calls the cluster."""
import json
import math
import os

COLUMNS = ("name", "config", "layout", "limit_min", "peak_gb", "expected_gb", "largest_gb", "expect", "fetch", "est_min",
           "model", "level", "kind", "basis", "problem", "entry", "supersedes", "unknowns")
INSTANCE, RANKS = "r8g.48xlarge", 192   # the legs' node (the offline lanes' layout r8g.48xlarge:1:192)
# THE NODE TABLE, A SETTING OF THE PLAN STEP (S-R6 (2) with S-R8, solver-study 2026-12-03; this is its documented default):
# m(n) = the bytes an unknown of a leg on n nodes (kB = 1,000 B; the largest measured, rounded up); a leg of N unknowns runs
# on the smallest n with N m(n) / n <= 3/4 of a node (r8g.48xlarge, 1,594.7 GB; the watch stops at 0.85): one node to
# 16,383,904 unknowns, two to 32,767,808, three to 39,000,815; above, a MEASUREMENT-LEG alone on 4 nodes, a second one of
# the build REFUSED-TABLE until a ruling extends the table. THIS DEFAULT IS A COPY of the run harness's table and rule
# (sprrun.build.leg_nodes), TO BE guarded against drift by the harness's own test (MINORS-OWED rows 19, 41: tools round 16;
# that test does not import this module yet); the plan step's --node-table FILE (this dict's form) replaces it, and the rebuild's
# plan passes the harness's table there.
NODE_TABLE = {"bytes_per_unknown": [73000, 73000, 92000], "node_bytes": 1594700000000, "share": [3, 4],
              "measurement_nodes": 4}
# P10BC-R106 (1), AM-R5 (4): THE SECOND TABLE, for legs on STRUMPACK with PT-Scotch. DECISION 2595 (the third speed study's
# CLASS-TABLE.md: 28 legs of 12 models; the largest typical level at the top of each class x 1.10): 42.0 kB an unknown on
# one node (to 28.48 M), 48.5 kB on two (to 49.3 M); was 68 / 66 kB (to 17.59 / 36.2 M). Three nodes at MUMPS's 92 kB (to
# 39.0 M, so never chosen below two nodes' 49.3 M; NOT MEASURED in this form): a leg above 49.3 M is a MEASUREMENT-LEG.
# THESE LIMITS HOLD FOR A LEG BUILT ON AN IMAGE OF THIS CODE OR LATER, which holds all three: Palace's linear solver
# released after the electrostatic source loop (decision 2595), the Cholesky fronts of STRUMPACK chosen by the problem type
# (decision 2598) and the block solve (recipe.BLOCK_SOLVE_SIZE_3D): on an older image the spike after the solves sets the
# peak (a leg of 9.74 M on 48 ranks:
# 0.93 of the node). A leg that still exceeds its class is stopped by the run harness's memory watch and re-made once, one
# class up (read live at real size by the study). Chosen by the legs' recorded solver (lib/legs.json 'solver'; a leg
# recorded before the setting is MUMPS's).
NODE_TABLE_STRUMPACK = dict(NODE_TABLE, bytes_per_unknown=[42000, 48500, 92000])
NODE_TABLES = {"MUMPS": NODE_TABLE, "STRUMPACK": NODE_TABLE_STRUMPACK}
# AM-R5 (4): the two small classes under STRUMPACK (bytes an unknown, to the unknowns at 3/4 of the class's memory; the same
# basis and condition as above: 32.5 kB on 48 ranks to 9.19 M, 37.5 kB on 96 ranks to 15.94 M; was 42 / 54 kB, 7.1 / 11.1 M),
# the run harness's to apply by its class plan (its second class table); this builder plans r8g.48xlarge nodes only
# (the harness replaces the layout from column 18): recorded here as the setting's values, read by no step of this builder.
SMALL_CLASSES_STRUMPACK = {"r8g.12xlarge:1:48": (32500, 9.19e6), "r8g.24xlarge:1:96": (37500, 15.94e6)}
# THE PLAN'S UPPER LAW OF A LEG'S WALL, THE BASIS OF ITS LIMIT (column 4) AND THE LIST'S est_min (column 10; FILL_LAW's below
# only under the plan's --fill); THE ADMISSION OF THE RUN HARNESS COUNTS THE LIMIT. THE LEG LAW (rebuild-price PRICE-TABLE
# version 3.1, METHOD VERSION 3 V3.1; the legs of today's images IR and IM2): on one r8g.48xlarge at 192 ranks t = F + S q (s),
# F = F0 + F1 N, q = q0 + q1 N (N the leg's unknowns in millions, S its sources), least squares a solver (MUMPS 11 legs, worst
# residual 6.4 %; STRUMPACK 8, 17.7 %)
LEG_LAW = {"MUMPS": (40.0, 28.66, 0.1482, 0.1369), "STRUMPACK": (25.4, 26.79, 0.0598, 0.0820)}   # F0, F1, q0, q1
# AN UPPER ESTIMATE ON THE CLASS A LEG RUNS ON (lane idv2-p10i session BO; the run harness's class plan multiplies est_min by
# its class factor, sprrun.classes: the driver's limits come from that product): the law x LEG_LAW_UPPER of the solver, the
# smallest multiple of 0.05 that holds every measured leg of the solver (MUMPS 25 legs: 1.10, the largest measured / law of
# its one-node legs, unchanged; STRUMPACK 24 legs (the price table's 9 and the rehearsal's 15, IR): 1.45, held by the
# rehearsal's corner d13012 r / 2 on r8g.24xlarge (wall 2.09 x the 192-rank law against the harness's 1.45); IN SAMPLE)
LEG_LAW_UPPER = {"MUMPS": 1.10, "STRUMPACK": 1.45}
# a leg on two nodes: the one-node estimate x TWO_NODE_FACTOR of its solver (the wall on its nodes). MUMPS 1.35 (its
# four two-node legs: measured / estimate 0.945 to 1.337, rounded up); STRUMPACK 0.40 (the rehearsal's two two-node legs,
# 24.9 and 31.9 M unknowns on IR: wall 0.484 / 0.526 of the one-node law, over 1.45, rounded up to 0.05: TWO NODES ONLY).
# On three and four nodes MORE_NODE_FACTOR (P10BC-R165 (3) m2): the factor of before (1.35 both) until a leg is measured
# there (none is: PRICE-TABLE V3.1 prices three nodes at 1.5 x the two-node node-h): PROVISIONAL
TWO_NODE_FACTOR = {"MUMPS": 1.35, "STRUMPACK": 0.40}
MORE_NODE_FACTOR = {"MUMPS": 1.35, "STRUMPACK": 1.35}
# THE FILL ESTIMATE (the list's est_min, column 10, under the plan's --fill: the minutes by which the run harness FILLS a job):
# the legs' own median, not an upper bound; the limit (column 4) stays the upper law's above. t = k_s N^p seconds at 192 ranks
# a node, N the leg's unknowns in millions (devcut.leglaw.fit on the 4,371 legs of the ended library build: STRUMPACK, recipe
# p10b-recipe-14, r8g.48xlarge at 192 ranks with the harness's classes and their ratios, one image): p by least squares over
# its one-node Order-4 legs of about 162 sources, each wall over its class's ratio; k_s the power's k x the median of
# measured / (law x the harness's class ratio) over all 4,371 legs. A term for the sources, a second node and Order 3 / 5 was
# fitted and bought nothing in or out of sample, so the law has none: measured / fill p10 / p50 / p90 0.854 / 1.000 / 1.263
# in sample; log rms 0.171 and 0.224 with one chip's legs fitted and the other's predicted (both ways), 0.173 half the
# models to the other half. Re-planned by the harness's own rule on those legs' measured walls: 466 jobs, none past its
# limit. MUMPS: no leg measured: no row. A row names what the list knows of its legs when it is written and the fill
# needs (fill_rows): the solver (the key), the recipe and the node class (the layout's instance and ranks a node); the
# image is not known to the list (the harness names it at submit): a slower image makes every leg longer than its fill.
FILL_LAW = {"STRUMPACK": {"k_s": 11.76, "p": 1.1353, "recipe": "p10b-recipe-14", "node_class": "r8g.48xlarge:192"}}
LIMIT_FACTOR, LIMIT_FLOOR_MIN = 3.0, 30
EXPECTED_GB, LARGEST_GB, FETCH = 0.3, 0.15, "tables"
KIND = "3d"                  # the tool set of BUILD.json's tools this builder's models use (trace tool, entry writer)


def unknowns(counts, order):
    """a leg's H1 unknowns at Order p from its thick mesh's counts (devcut.gates.mesh_counts):
    V + (p-1) E + (p-1)(p-2)/2 F + (p-1)(p-2)(p-3)/6 T."""
    p = int(order)
    return (counts["V"] + (p - 1) * counts["E"] + (p - 1) * (p - 2) // 2 * counts["F"]
            + (p - 1) * (p - 2) * (p - 3) // 6 * counts["T"])


def leg_nodes(n, table=None, measured_before=0):
    """S-R6 (2), S-R8: (nodes, word) of a leg of N unknowns by the node TABLE (default NODE_TABLE): TABLE (the smallest n
    of the table); above it MEASUREMENT-LEG on the table's measurement nodes or, with MEASURED_BEFORE such legs of the
    build already, (None, REFUSED-TABLE). The watch's re-make (one node more) is the job driver's, not the plan's."""
    t = table or NODE_TABLE
    k = next((k for k, m in enumerate(t["bytes_per_unknown"], 1) if n * m * t["share"][1] <= k * t["node_bytes"] * t["share"][0]),
             None)
    if k is not None:
        return k, "TABLE"
    return (None, "REFUSED-TABLE") if measured_before else (int(t["measurement_nodes"]), "MEASUREMENT-LEG")


def leg_minutes(solver, sources, n_unknowns, nodes):
    """THE PLAN'S UPPER ESTIMATE (the basis of the leg's limit) of a leg's wall in minutes on NODES r8g.48xlarge at 192 ranks
    a node: the LEG_LAW of its SOLVER at
    N_UNKNOWNS and SOURCES x LEG_LAW_UPPER, x TWO_NODE_FACTOR on two nodes, x MORE_NODE_FACTOR on three or more (upper on
    today's measured legs; the factor of before where none is measured)."""
    f0, f1, q0, q1 = LEG_LAW[solver]
    n = n_unknowns / 1e6
    many = TWO_NODE_FACTOR[solver] if nodes == 2 else MORE_NODE_FACTOR[solver] if nodes >= 3 else 1.0
    return (f0 + f1 * n + sources * (q0 + q1 * n)) * LEG_LAW_UPPER[solver] * many / 60.0


def fill_minutes(solver, n_unknowns):
    """THE FILL ESTIMATE of a leg's wall in minutes (the list's est_min) at 192 ranks a node: FILL_LAW of its SOLVER at
    N_UNKNOWNS (its median on the measured legs; a solver with a FILL_LAW row only)."""
    f = FILL_LAW[solver]
    return f["k_s"] * (n_unknowns / 1e6) ** f["p"] / 60.0


def fill_rows(rows, asked):
    """THE LIST'S est_min, ONE WORD A MODEL: (ROWS as planned, est_min the upper minutes, 'UPPER: <why>'), or, ASKED (the
    plan's --fill) and every row's solver, recipe (its entry's: 3d/<key>/<recipe>/...) and node class (its layout's
    instance and ranks a node) those of FILL_LAW's row, (the rows with est_min the fill to 0.01 min, 'FILL: <why>')."""
    if not asked:
        return rows, "UPPER: the fill not asked (--fill)"
    said = "UPPER: no rows"
    for r in rows:
        f, lay = FILL_LAW.get(r["solver"]), r["layout"].split(":")
        if f is None:
            return rows, "UPPER: no fill law for %s" % r["solver"]
        have = {"recipe": (r["entry"].split("/")[2:3] or [""])[0], "node_class": "%s:%s" % (lay[0], lay[-1])}
        miss = [k for k in ("recipe", "node_class") if have[k] != f[k]]
        if miss:
            return rows, "UPPER: the %s %s of %s, the fill's %s" % (miss[0].replace("_", " "), have[miss[0]], r["name"],
                                                                  f[miss[0]])
        said = "FILL: %s, recipe %s, node class %s: those it was measured on" % (r["solver"], f["recipe"], f["node_class"])
    return [dict(r, est_min=round(fill_minutes(r["solver"], int(r["unknowns"])), 2)) for r in rows], said


def estimate(solver, sources, n_unknowns, table=None, measured_before=0):
    """(nodes, the word of leg_nodes, peak GB a node (N m(n) / n; a measurement leg at the table's last m), minutes
    (leg_minutes of SOLVER), limit minutes) of one thick leg; a leg the table refuses: ValueError REFUSED-TABLE."""
    t = table or NODE_TABLE
    nodes, word = leg_nodes(n_unknowns, t, measured_before)
    if nodes is None:
        raise ValueError("REFUSED-TABLE: a second leg above the node table (%d unknowns): a ruling extends it" % n_unknowns)
    m = t["bytes_per_unknown"][min(nodes, len(t["bytes_per_unknown"])) - 1]
    minutes = leg_minutes(solver, sources, n_unknowns, nodes)
    return (nodes, word, round(n_unknowns * m / nodes / 1e9, 1), round(minutes, 1),
            max(LIMIT_FLOOR_MIN, math.ceil(LIMIT_FACTOR * minutes)))


def model_rows(mdir, prefix, problem, entry_parent, supersedes=None, node_table=None, solver=None):
    """the rows of the model MDIR (its lib/legs.json and build.json): leg names PREFIX-<leg>, the configurations
    MDIR/lib/<leg>/config.json, the basis MDIR/drive/basis.npz, the entry's parent ENTRY_PARENT (I1, without b<NNNN>); a
    model of the junction-gap class holds its gap check leg last (NL-R13; the class's recipe is ruled, NL-R12). The nodes
    of a leg by NODE_TABLE (S-R6 (2)) or the NODE_TABLE given, from its thick mesh's counts at its Order (configure.ORDER; an
    element-order leg of the check sample at its own, by its own row: order_leg_estimate). THE SOLVER is the legs' (the
    configure step's --solver, P10BC-R146 (4)): every row names it (column 21); SOLVER given (the plan step's --solver, a
    check) and the legs' differ: SOLVER."""
    from .configure import ORDER
    with open(os.path.join(mdir, "lib", "legs.json")) as f:
        legs = json.load(f)["legs"]
    solvers = {leg.get("solver", "MUMPS") for leg in legs} or {"MUMPS"}   # P10BC-R106 (1): before the setting, MUMPS
    if len(solvers) != 1 or not solvers <= set(NODE_TABLES):
        raise ValueError("SOLVER-TABLE: the legs' solvers %s, not one of %s" % (sorted(solvers), sorted(NODE_TABLES)))
    legs_solver = solvers.pop()
    if solver is not None and solver != legs_solver:   # P10BC-R146 (4): the plan's word, a check of the configure's
        raise ValueError("SOLVER: the plan asks %s, the legs of %s were configured for %s (configure --solver)"
                         % (solver, mdir, legs_solver))
    solver = legs_solver
    if node_table is not None and node_table.get("solver", "MUMPS") != solver:   # a table without the word: MUMPS's
        raise ValueError("SOLVER-TABLE: the node table given is %s's, the legs run %s" % (node_table.get("solver", "MUMPS"),
                                                                                         solver))
    node_table = node_table or NODE_TABLES[solver]
    with open(os.path.join(mdir, "build.json")) as f:
        b = json.load(f)
    sizes = (b.get("sizes") or []) + [g["readings"] for g in [b.get("far_check")] if g and g.get("readings")]   # the far
    tets = {s["tag"]: s["thick_tets"] for s in sizes}   # check's mesh by its own readings (devcut.build: beside the sizes)
    counts = {s["tag"]: s.get("thick_counts") for s in sizes}
    # P10BC-R117 MAJOR-1 (R104 (3)): a check sample's third level (a second build's thick-r4) by the node table alone, as
    # the order legs: SIZE above it (not made), never a measurement leg
    by_table = set(ORDER_LEGS) | ({THIRD_LEVEL_LEG} if b.get("check_sample") else set())
    rows, model, measured = [], prefix, 0
    for level, leg in enumerate(legs):
        if leg["tag"] not in tets or not tets[leg["tag"]] or not counts.get(leg["tag"]):
            raise ValueError("leg %s: no thick tetrahedra or mesh counts recorded for its mesh %s" % (leg["name"], leg["tag"]))
        order = int(leg.get("order", ORDER))                # P10BC-R104 (3): an order leg at its own Order (lib/legs.json)
        n_unk = unknowns(counts[leg["tag"]], order)
        cc = leg["name"] == COUNT_CHECK_LEG                  # P10BC-R87 (c): the count check leg by its own row, one node
        if leg["name"] in by_table:                         # its own row or the table; SIZE: no node count holds it (dropped)
            nodes, word, peak, minutes, limit = order_leg_estimate(solver, leg["sources"], n_unk, order, node_table)
        else:
            nodes, word, peak, minutes, limit = (count_check_estimate if cc else estimate)(
                solver, leg["sources"], n_unk, node_table, *(() if cc else (measured,)))
        measured += word == "MEASUREMENT-LEG"
        rows.append({"name": "%s-%s" % (prefix, leg["name"]), "config": os.path.join(mdir, "lib", leg["name"], "config.json"),
                     "sample": sample_word(leg["name"]),   # column 20 (P10BC-R102)
                     "layout": "%s:%d:%d" % (INSTANCE, nodes, RANKS) if nodes else "", "limit_min": limit, "peak_gb": peak,
                     "expected_gb": EXPECTED_GB, "largest_gb": LARGEST_GB, "expect": "", "fetch": FETCH, "est_min": minutes,
                     "model": model, "level": level, "kind": KIND, "basis": os.path.join(mdir, "drive", "basis.npz"),
                     "problem": problem, "entry": entry_parent, "supersedes": supersedes or "", "unknowns": n_unk,
                     "solver": solver, "node_word": word})   # node_word: the plan's record (not a column of the driver's list)
        if cc:
            rows[-1]["class"] = COUNT_CHECK_CLASS            # column 19: the class the harness must not change
    return rows


def write(path, rows):
    """the build list as the driver reads it (tab-separated, no header, the columns above; COLUMN 19 the forced instance
    class, the run harness's 'class', on a count check leg's row only (P10BC-R87 (c), one node), empty on the others;
    COLUMN 20 the row's 'sample' word, P10BC-R102: sample_word; COLUMN 21 the legs' linear solver, P10BC-R146 (4): the run
    harness's list readers read a 21-column list as the 20 columns, lane idv2-p10i bn/harness-21col.json)."""
    with open(path, "w") as f:
        f.write("".join("\t".join([str(r[c]) for c in COLUMNS] + [r.get("class", ""), r["sample"], r["solver"]]) + "\n"
                        for r in rows))


# P10BC-R80 (2): THE GAP CHECK LEG ON A SAMPLE of the junction-gap class (the recipe, B11 with gap / 4 at every level and the
# check mesh at gap / 8, stays): the leg is planned for the narrowest-gap class model of each chip and every eighth class
# model in build order; the others carry the record with the cause NOT SAMPLED (entry.gap_check_not_sampled).
GAP_SAMPLE_EVERY = 8
GAP_SAMPLE_RULE = "P10BC-R80 (2): the narrowest-gap class model of the chip and every eighth class model in build order"


def gap_check_sample(gaps):
    """the positions (in build order) of ONE chip's class models whose gap check leg is planned, from GAPS (each model's
    narrowest gap, um, in build order): 0, 8, 16, ... (the first, the ninth, ...) and the narrowest gap's first model."""
    if not gaps:
        return set()
    narrow = min(range(len(gaps)), key=lambda k: (gaps[k], k))
    return set(range(0, len(gaps), GAP_SAMPLE_EVERY)) | {narrow}


# P10BC-R87 (b): THE COUNT CHECK'S SAMPLE of ONE chip (3D models only), deterministic in build order as the gap check's: the
# first model of each kind and every 64th model (positions 0, 64, 128, ...) of the chip's models the mesh step built; the
# others carry the record with the cause NOT SAMPLED (entry.count_check_unplanned).
COUNT_SAMPLE_EVERY = 64
COUNT_SAMPLE_RULE = ("P10BC-R87 (b): the first model of each kind and every 64th model in build order (the models built), "
                     "solved also at twice the count")
# P10BC-R87 (c): THE COUNT CHECK LEG'S OWN ROW of the node table (a leg at twice the count holds more than the table's
# bytes an unknown): ONE NODE ONLY (the table's node and share); basis ONE leg, PROVISIONAL: the model-error lane's K-320 leg
# (run 15124656, Order 4, 8,132,362 H1 unknowns, 322 sources) peaked at 0.4041 of the node's 1,557,276,460 KiB = 644.3 GB
# (600.1 GiB) = 79,229 B an unknown, rounded up to the next 1,000 B. A sampled model whose leg does not fit is not built at
# twice the count: cause SIZE (no substitute).
COUNT_CHECK_ROW = {"bytes_per_unknown": 80000, "nodes": 1, "provisional": True,
                   "basis": "model-error K-320 leg 15124656: 644.3 GB / 8,132,362 unknowns = 79,229 B, rounded up"}
COUNT_CHECK_CLASS = "%s:1:%d" % (INSTANCE, RANKS)   # the leg's forced class (the run harness's 19th column): one node
COUNT_CHECK_LEG = "thick-countcheck"   # the leg (lib/<leg>/config.json) on level r's mesh at twice the count
COUNT_CHECK_DRIVE, COUNT_CHECK_TRACES = "drive-countcheck", "traces-countcheck"   # its drive set and traces in a model folder
GAP_CHECK_LEG = "thick-gapcheck"       # NL-R13: the junction-gap class's gap check leg (no level; devcut.build_library's)
FAR_CHECK_LEG = "thick-farcheck"       # the far recipe's far check leg (no level; a check sample's second build alone)
THIRD_LEVEL_LEG = "thick-r4"          # the leg of the third corner level cr4 (built on a sample or for a sampled class model)
THIRD_LEVEL = "cr4"                   # P10BC-R104 (3): the check sample's third corner level (the mesh step's check level)
# P10BC-R102, R104 (1): THE BUILD LIST'S 20th COLUMN 'sample', one word a leg row, read by the run harness (a model with any
# row whose word is not '-' keeps its full records whole): 'count' (the count check's leg), 'gap' (the gap check's leg),
# 'level3' (every row of the third corner level's leg), 'order' (an element-order leg: the check sample's legs at Order p - 1
# and p + 1, ORDER_LEGS; a 3D build outside the check sample holds none, P10BC-R38), '-' (any other row: the corner levels r and
# r / 2 of the stored limit).
SAMPLE_WORDS = {COUNT_CHECK_LEG: "count", GAP_CHECK_LEG: "gap", THIRD_LEVEL_LEG: "level3", FAR_CHECK_LEG: "far"}   # 'far':
# the far check's leg, made only under the far recipe (today's plans hold none: their words are today's)
# P10BC-R104 (3): THE CHECK SAMPLE'S ELEMENT-ORDER LEGS, at configure.ORDER - 1 and + 1 (a test holds them to it) on level r's
# mesh with the r leg's drive set and traces (a trace is projected by Palace at any Order), no cut-cell key
ORDER_LEGS = {"thick-order3": 3, "thick-order5": 5}
SAMPLE_WORDS.update({leg: "order" for leg in ORDER_LEGS})


def sample_word(leg):
    """P10BC-R102, R104 (1): the 20th column's word of the leg named LEG (lib/<leg>)."""
    return SAMPLE_WORDS.get(leg, "-")


def count_check_sample(kinds):
    """the positions (in build order) of ONE chip's built models whose count check leg is planned, from KINDS (each model's
    page kind, in build order): 0, 64, 128, ... and the first model of each kind."""
    first = {}
    for k, kind in enumerate(kinds):
        first.setdefault(kind, k)
    return set(range(0, len(kinds), COUNT_SAMPLE_EVERY)) | set(first.values())


def count_check_fits(n_unknowns, table=None):
    """P10BC-R87 (c): a count check leg of N_UNKNOWNS fits ONE node of the table (its node bytes and share) by COUNT_CHECK_ROW."""
    t = table or NODE_TABLE
    return n_unknowns * COUNT_CHECK_ROW["bytes_per_unknown"] * t["share"][1] <= t["node_bytes"] * t["share"][0]


def count_check_estimate(solver, sources, n_unknowns, table=None):
    """P10BC-R87 (c): (1, COUNT-CHECK-ROW, peak GB a node by COUNT_CHECK_ROW, minutes (leg_minutes of SOLVER on one node),
    limit minutes) of a count check leg; ValueError SIZE where it does not fit one node (the sample step drops such a model
    before its leg is configured)."""
    if not count_check_fits(n_unknowns, table):
        raise ValueError("SIZE: a count check leg of %d unknowns does not fit one node by its row" % n_unknowns)
    minutes = leg_minutes(solver, sources, n_unknowns, 1)
    return (1, "COUNT-CHECK-ROW", round(n_unknowns * COUNT_CHECK_ROW["bytes_per_unknown"] / 1e9, 1), round(minutes, 1),
            max(LIMIT_FLOOR_MIN, math.ceil(LIMIT_FACTOR * minutes)))


# P10BC-R104 (3): THE ORDER LEGS' ROWS (PROVISIONAL; the lane's REPORT step 145, G4-G6). Order 3: the node table of the leg's
# solver (basis: four Order-3 legs of lane jgap-limit at 56,379 to 62,810 B an unknown on one node, under its 73,000). Order 5:
# bytes an unknown by node count, the largest measured rounded up to the next 1,000 B: 1 node 73,000 (P10BC-R130, MINORS-OWED
# 129: one leg, 9,513,466 unknowns on one r8g.48xlarge, MUMPS, 192 ranks: 72,303 B by the memory watch, 44 % of the node;
# Palace's estimate 68,934), 2 nodes 81,000 (three legs at r, MUMPS, 192 ranks: 76,010 / 77,168 / 80,877 B), 3 nodes 87,000
# (two at r / 2: 86,229 / 86,264 B); under STRUMPACK the same (no Order-5 STRUMPACK leg measured; at Order 4 its 68 / 66 kB are
# below MUMPS's 73). The time: leg_minutes at the leg's own unknowns x ORDER_TIME_FACTOR (measured / leg_minutes on model m978's
# legs of the table, rounded up to 0.05: Order 5 1.109; the third level at Order 4 1.124 (96 ranks, with the harness's class
# factor 1.33); Order 3 0.643 (48 ranks, 1.79): 1.0). Above the table: SIZE.
ORDER5_BYTES_PER_UNKNOWN, ORDER5_MIN_NODES = [73000, 81000, 87000], 1
# P10BC-R117 MINOR-6: no Order-5 leg above the largest a measured leg held on its node count (one node 9,513,466: P10BC-R130;
# window A r 24,460,933 on 2 nodes, window C r / 2 31,871,244 on 3): the next node count above, SIZE above three
ORDER5_MEASURED_UNKNOWNS = {1: 9513466, 2: 24460933, 3: 31871244}
ORDER_TIME_FACTOR = {3: 1.0, 4: 1.15, 5: 1.15}   # 4: a check sample's third level (P10BC-R117 MAJOR-1)


def order_leg_nodes(n_unknowns, order, table):
    """P10BC-R104 (3): the fewest nodes of TABLE that hold an element-order leg of N_UNKNOWNS at ORDER (3 or 5), or a check
    sample's third level at Order 4 (Order 5: ORDER5_BYTES_PER_UNKNOWN on at least ORDER5_MIN_NODES nodes, to
    ORDER5_MEASURED_UNKNOWNS); None: SIZE, no node count holds it (the one rule of order_leg_estimate and check_legs_unfit)."""
    t = dict(table, bytes_per_unknown=ORDER5_BYTES_PER_UNKNOWN) if order == 5 else table
    n = next((k for k, m in enumerate(t["bytes_per_unknown"], 1)
              if n_unknowns * m * t["share"][1] <= k * t["node_bytes"] * t["share"][0]), None)
    if n is not None and order == 5:   # MINOR-6: the fewest nodes at least ORDER5_MIN_NODES whose measured size holds it
        n = next((k for k in sorted(ORDER5_MEASURED_UNKNOWNS) if k >= max(n, ORDER5_MIN_NODES)
                  and n_unknowns <= ORDER5_MEASURED_UNKNOWNS[k]), None)
    return n


def order_leg_estimate(solver, sources, n_unknowns, order, table):
    """P10BC-R104 (3): (nodes, word, peak GB a node, minutes, limit minutes) of an element-order leg at ORDER (3 or 5), or of
    a check sample's third level at Order 4 (P10BC-R117 MAJOR-1), on the node TABLE of its solver (order_leg_nodes): word
    TABLE, or (None, SIZE, ...) where no node count of the table holds it: the leg is not made (no measurement leg)."""
    t = dict(table, bytes_per_unknown=ORDER5_BYTES_PER_UNKNOWN) if order == 5 else table
    n = order_leg_nodes(n_unknowns, order, table)
    if n is None:
        return None, "SIZE", None, None, None
    minutes = leg_minutes(solver, sources, n_unknowns, n) * ORDER_TIME_FACTOR[order]
    return (n, "TABLE", round(n_unknowns * t["bytes_per_unknown"][n - 1] / n / 1e9, 1), round(minutes, 1),
            max(LIMIT_FLOOR_MIN, math.ceil(LIMIT_FACTOR * minutes)))


# P10BC-R104 (3), R106 (2): THE CHECK SAMPLE OF THE REBUILD (the lane's CONTRACT-B5): a third corner level and two element-order
# legs on CHECK_SAMPLE_SIZE built 3D models pooled over the chips; recorded, no bar.
CHECK_SAMPLE_SIZE = 32          # decisions 2496 and 2544 (1)
CHECK_SAMPLE_SEED = 20261205    # basis: NONE (any fixed value; numpy's frozen RandomState stream; recorded in the sample)
CHECK_SAMPLE_RULE = ("P10BC-R104 (3): the first built model of each kind (pooled over the chips), the rest over (chip, kind) "
                     "in proportion by largest remainder (ties: the stratum's first appearance), each stratum's share by a "
                     "seeded permutation; the set is a function of the whole list's order (P10BC-R117): the rebuild draws "
                     "once from the pooled list as written, the first chip's models then the second's, each in build order")


def check_sample(strata, size=CHECK_SAMPLE_SIZE, seed=CHECK_SAMPLE_SEED):
    """(picked, forced): the positions of STRATA ([(chip, kind)] of the BUILT models in the list's order) the check sample
    holds, and the forced ones (the first of each kind). The rest up to SIZE over the strata in proportion to their models
    not forced (integer quotas, the largest remainders first, ties by the stratum's first appearance in the list, its forced
    model included: CONTRACT-B5 3 (b), P10BC-R117), each stratum's share the first of a RandomState(SEED).permutation of its
    models (one stream, the strata in order of their first model not forced). The set depends on the whole list's order."""
    import numpy as np
    first = {}
    for k, (_, kind) in enumerate(strata):
        first.setdefault(kind, k)
    forced = set(first.values())
    if len(forced) > size:
        raise ValueError("CHECK-SAMPLE: %d kinds, more than the sample's %d models" % (len(forced), size))
    if len(strata) <= size:
        return set(range(len(strata))), forced
    groups, first_any = {}, {}
    for k, s in enumerate(strata):
        first_any.setdefault(tuple(s), k)
        if k not in forced:
            groups.setdefault(tuple(s), []).append(k)
    left, total = size - len(forced), sum(len(v) for v in groups.values())
    take = {s: len(v) * left // total for s, v in groups.items()}
    order = sorted(groups, key=lambda s: (-(len(groups[s]) * left % total), first_any[s]))
    for s in order[:left - sum(take.values())]:
        take[s] += 1
    rng, picked = np.random.RandomState(seed), set(forced)
    for s in sorted(groups, key=lambda s: groups[s][0]):
        picked |= {groups[s][j] for j in rng.permutation(len(groups[s]))[:take[s]]}
    return picked, forced


def check_legs_unfit(b, table, count=False):
    """P10BC-R183 (3), MINORS-OWED 160: {leg: CAP | SIZE} of the extra legs of a check sample that the model of build record
    B (its build with THIRD_LEVEL as the check level, devcut.build) cannot run, by the rules that decide them at its prepare:
    the third level over the cell cap (devcut.build.level_state's CAP) or held by no node count of TABLE at configure's
    Order (order_leg_nodes); each element-order leg on level r's mesh (the base's final tag) held by none (order_leg_nodes);
    with COUNT (a model of the count sample) its count check leg fitting no one node (count_check_fits). Empty: every extra
    leg fits. A build not built: ValueError NOT-BUILT (its cause; no leg of it runs)."""
    from .configure import ORDER
    if not b.get("built"):
        raise ValueError("NOT-BUILT: %s" % b.get("cause"))
    counts = {s["tag"]: s.get("thick_counts") for s in b.get("sizes") or []}
    base = counts[b["base"]["final_tag"]]
    out = {leg: "SIZE" for leg, p in sorted(ORDER_LEGS.items()) if order_leg_nodes(unknowns(base, p), p, table) is None}
    L = next((x for x in b.get("levels") or [] if x["tag"] == THIRD_LEVEL), None)
    if L is not None and L.get("cap"):
        out[THIRD_LEVEL_LEG] = "CAP"
    elif L is not None and L["gates"]["pass"] and order_leg_nodes(unknowns(counts[THIRD_LEVEL], ORDER), ORDER, table) is None:
        out[THIRD_LEVEL_LEG] = "SIZE"
    if count and not count_check_fits(unknowns(base, ORDER), table):
        out[COUNT_CHECK_LEG] = "SIZE"
    return out
