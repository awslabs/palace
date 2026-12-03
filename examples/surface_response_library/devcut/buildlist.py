# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE BUILD LIST FOR THE JOB DRIVER (design note P10b+c 8.2 (a), (I2); the harness's README 'Builds' and 'Packs'): one
row a THICK LEG of a configured model, in the pack list's columns (name, config, layout, limit_min, peak_gb, expected_gb,
largest_gb, expect, fetch, est_min, model, level) + the build list's (kind, basis, problem, entry, supersedes). The legs of a
model are one MODEL UNIT (I1), coarse level first (level 0, 1, ...). THE ESTIMATE (I2) from the leg's thick tetrahedra and
sources: nodes from about 0.57 TB per M tetrahedra within the harness's memory bar; minutes from the device-cut lane's
measured leg (ctx m38 thick-r: 1,879 s on one node, 1,507,538 tetrahedra, 83 sources), scaled by tetrahedra x sources /
nodes; the limit three times that, at least 30 minutes. The driver submits, watches, stores, proves and releases
(P10BC-R14): nothing here calls the cluster."""
import json
import math
import os

from . import recipe

COLUMNS = ("name", "config", "layout", "limit_min", "peak_gb", "expected_gb", "largest_gb", "expect", "fetch", "est_min",
           "model", "level", "kind", "basis", "problem", "entry", "supersedes")
INSTANCE, RANKS, NODE_GB = "r8g.48xlarge", 192, 1536.0   # the legs' node (the offline lanes' layout r8g.48xlarge:1:192)
GB_PER_MTET = 570.0          # (I2) about 0.57 TB of peak memory per M thick tetrahedra
MEMORY_BAR = 0.85            # the harness's eligibility: a run's peak at most 0.85 of the node's memory
MIN_PER_MTET_SOURCE = 1879.0 / 60.0 / 1.507538 / 83.0    # one node; the measured leg above
LIMIT_FACTOR, LIMIT_FLOOR_MIN = 3.0, 30
EXPECTED_GB, LARGEST_GB, FETCH = 0.3, 0.15, "tables"
KIND = "3d"                  # the tool set of BUILD.json's tools this builder's models use (trace tool, entry writer)


def estimate(tets, sources):
    """(nodes, peak GB a node, minutes, limit minutes) of one thick leg."""
    mt = tets / 1e6
    nodes = max(1, math.ceil(mt * GB_PER_MTET / (MEMORY_BAR * NODE_GB)))
    minutes = MIN_PER_MTET_SOURCE * mt * sources / nodes
    return nodes, round(mt * GB_PER_MTET / nodes, 1), round(minutes, 1), max(LIMIT_FLOOR_MIN, math.ceil(LIMIT_FACTOR * minutes))


class OpenClassRefused(ValueError):
    """NL-R9: a build list of record holding a model of the junction-gap class while its recipe is open (JGAP-OPEN)."""


def model_rows(mdir, prefix, problem, entry_parent, supersedes=None, of_record=True):
    """the rows of the model MDIR (its lib/legs.json and build.json): leg names PREFIX-<leg>, the configurations
    MDIR/lib/<leg>/config.json, the basis MDIR/drive/basis.npz, the entry's parent ENTRY_PARENT (I1, without b<NNNN>). A
    list OF_RECORD (not a test library's) of a model of the junction-gap class is refused JGAP-OPEN while
    devcut.recipe.JGAP_CLASS_OPEN (the supervisor's ruling on the class's recipe flips it)."""
    with open(os.path.join(mdir, "lib", "legs.json")) as f:
        legs = json.load(f)["legs"]
    with open(os.path.join(mdir, "build.json")) as f:
        b = json.load(f)
    if of_record and recipe.JGAP_CLASS_OPEN and ((b.get("base") or {}).get("junction_gap") or {}).get("class"):
        raise OpenClassRefused("JGAP-OPEN: %s is of the junction-gap class, whose recipe is open (NL-R9): no build list of "
                               "record holds it" % mdir)
    tets = {s["tag"]: s["thick_tets"] for s in b.get("sizes") or []}
    rows, model = [], prefix
    for level, leg in enumerate(legs):
        if leg["tag"] not in tets or not tets[leg["tag"]]:
            raise ValueError("leg %s: no thick tetrahedra recorded for its mesh %s" % (leg["name"], leg["tag"]))
        nodes, peak, minutes, limit = estimate(tets[leg["tag"]], leg["sources"])
        rows.append({"name": "%s-%s" % (prefix, leg["name"]), "config": os.path.join(mdir, "lib", leg["name"], "config.json"),
                     "layout": "%s:%d:%d" % (INSTANCE, nodes, RANKS), "limit_min": limit, "peak_gb": peak,
                     "expected_gb": EXPECTED_GB, "largest_gb": LARGEST_GB, "expect": "", "fetch": FETCH, "est_min": minutes,
                     "model": model, "level": level, "kind": KIND, "basis": os.path.join(mdir, "drive", "basis.npz"),
                     "problem": problem, "entry": entry_parent, "supersedes": supersedes or ""})
    return rows


def write(path, rows):
    """the build list as the driver reads it (tab-separated, no header, the columns above)."""
    with open(path, "w") as f:
        f.write("".join("\t".join(str(r[c]) for c in COLUMNS) + "\n" for r in rows))
