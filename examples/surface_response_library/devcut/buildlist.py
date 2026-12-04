# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE BUILD LIST FOR THE JOB DRIVER (design note P10b+c 8.2 (a), (I2); the harness's README 'Builds' and 'Packs'): one
row a THICK LEG of a configured model, in the pack list's columns (name, config, layout, limit_min, peak_gb, expected_gb,
largest_gb, expect, fetch, est_min, model, level) + the build list's (kind, basis, problem, entry, supersedes) + COLUMN 18,
the leg's H1 UNKNOWNS at its Order (T16-R4 (3): the run harness's class plan reads it to give the leg its instance class and
replaces the layout by it; the layout here stays as computed). The legs of a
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
MIN_PER_MTET_SOURCE = 1879.0 / 60.0 / 1.507538 / 83.0    # one node; the measured leg above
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


def estimate(tets, sources, n_unknowns, table=None, measured_before=0):
    """(nodes, the word of leg_nodes, peak GB a node (N m(n) / n; a measurement leg at the table's last m), minutes,
    limit minutes) of one thick leg; a leg the table refuses: ValueError REFUSED-TABLE."""
    t = table or NODE_TABLE
    nodes, word = leg_nodes(n_unknowns, t, measured_before)
    if nodes is None:
        raise ValueError("REFUSED-TABLE: a second leg above the node table (%d unknowns): a ruling extends it" % n_unknowns)
    m = t["bytes_per_unknown"][min(nodes, len(t["bytes_per_unknown"])) - 1]
    minutes = MIN_PER_MTET_SOURCE * tets / 1e6 * sources / nodes
    return (nodes, word, round(n_unknowns * m / nodes / 1e9, 1), round(minutes, 1),
            max(LIMIT_FLOOR_MIN, math.ceil(LIMIT_FACTOR * minutes)))


def model_rows(mdir, prefix, problem, entry_parent, supersedes=None, node_table=None):
    """the rows of the model MDIR (its lib/legs.json and build.json): leg names PREFIX-<leg>, the configurations
    MDIR/lib/<leg>/config.json, the basis MDIR/drive/basis.npz, the entry's parent ENTRY_PARENT (I1, without b<NNNN>); a
    model of the junction-gap class holds its gap check leg last (NL-R13; the class's recipe is ruled, NL-R12). The nodes
    of a leg by NODE_TABLE (S-R6 (2)) or the NODE_TABLE given, from its thick mesh's counts at configure.ORDER."""
    from .configure import ORDER
    with open(os.path.join(mdir, "lib", "legs.json")) as f:
        legs = json.load(f)["legs"]
    with open(os.path.join(mdir, "build.json")) as f:
        b = json.load(f)
    tets = {s["tag"]: s["thick_tets"] for s in b.get("sizes") or []}
    counts = {s["tag"]: s.get("thick_counts") for s in b.get("sizes") or []}
    rows, model, measured = [], prefix, 0
    for level, leg in enumerate(legs):
        if leg["tag"] not in tets or not tets[leg["tag"]] or not counts.get(leg["tag"]):
            raise ValueError("leg %s: no thick tetrahedra or mesh counts recorded for its mesh %s" % (leg["name"], leg["tag"]))
        n_unk = unknowns(counts[leg["tag"]], ORDER)
        nodes, word, peak, minutes, limit = estimate(tets[leg["tag"]], leg["sources"], n_unk, node_table, measured)
        measured += word == "MEASUREMENT-LEG"
        rows.append({"name": "%s-%s" % (prefix, leg["name"]), "config": os.path.join(mdir, "lib", leg["name"], "config.json"),
                     "layout": "%s:%d:%d" % (INSTANCE, nodes, RANKS), "limit_min": limit, "peak_gb": peak,
                     "expected_gb": EXPECTED_GB, "largest_gb": LARGEST_GB, "expect": "", "fetch": FETCH, "est_min": minutes,
                     "model": model, "level": level, "kind": KIND, "basis": os.path.join(mdir, "drive", "basis.npz"),
                     "problem": problem, "entry": entry_parent, "supersedes": supersedes or "", "unknowns": n_unk,
                     "node_word": word})   # node_word: the plan's record (not a column of the driver's list)
    return rows


def write(path, rows):
    """the build list as the driver reads it (tab-separated, no header, the columns above)."""
    with open(path, "w") as f:
        f.write("".join("\t".join(str(r[c]) for c in COLUMNS) + "\n" for r in rows))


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
