# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE SECTIONS' BUILD LIST (design sec-scale 3 B1; SS-R5 (2)): one row a plan representative
to build, in plan rank order, TAB-separated under a header of COLUMNS:

model (the plan rank), smp_sha256, smp (its canonical SMP, written beside the list as
smp/<sha>.smp.json: the path relative to the list's directory), kind ('section'), curved
(0 | 1), G (the SMP's groups), K (the build's K: build.build_K of the station record),
station_source, substrate_side, K_record, K_cause, K_grow, metal_definition (the
representative's station record, P10AE-R32), est_s (s at 4 ranks on r8g, 48 side by side:
EST_S by kind, re-measured: P10BC-R164 (a)), entry (the store parent the build is written under),
supersedes ('-': the section plan names no entry; the writer finds an older serial itself),
sample ('-' on every row: a section's p - 1, p + 1 and thin legs are its standard recipe).

The problems are the station file's (stations.read, read_record, fold under the builder's
process); PLAN.json is the section plan's result (plan.plan) as JSON: its 'reps' [{sha, rank,
seed}] are read (a seed is built: no row). The list is written as <out>.partial and renamed;
equal inputs give equal bytes: its sha256 is what the run harness's plan records as the
list's list_sha256; the OK line names the plan file read by its sha256 (plan_sha256: the one
sections2d.planfile printed). A representative the fold does not hold, or one with no station record,
refuses the list (REFUSED-INPUT): nothing is written.

usage: python -m sections2d.buildlist --stations DIR --record DIR --plan PLAN.json --out SECTIONS.tsv
       [--entry-version 1|2]  (the entry column's version; default devcut.recipe.ENTRY_VERSION, 2)
   or: python -m sections2d.buildlist --set LABEL STATIONS RECORD [--set ...] --plan PLAN.json ...
       (a pooled plan's sets, as sections2d.planfile was given them: P10BC-R142 (2); fold_sets)
"""

import argparse
import hashlib
import json
import os
import time

import numpy as np

from devcut import recipe as DR
from devcut.entry import RULE_VERSION
from keys import pairs as KP
from keys import poolpreflight as KPP
from keys import stepend
from keys.plan3d import MATCHING_TOLERANCE_R

from . import axisym as AX
from . import build as B
from . import plan as PL
from . import smp as S
from . import stations as STN
from . import store as ST

COLUMNS = ("model", "smp_sha256", "smp", "kind", "curved", "G", "K", "station_source", "substrate_side", "K_record",
           "K_cause", "K_grow", "metal_definition", "est_s", "entry", "supersedes", "sample")
# THE SECTION'S ESTIMATE (s at 4 ranks, 48 side by side on r8g.48xlarge; the run harness admits and slices section jobs by it):
# ruling P10BC-R164 (a): by kind, the 99th percentile of the node command's wall (claim to store write) of the sections
# rehearsal's 485 stored version-2 sections (IM2, MUMPS, both chips), rounded up to 10 s: an upper estimate on 99.2 % of
# them, mean estimate / wall 1.53 (IN SAMPLE). Before: 550 / 460 / 510 (sec-scale B1), upper on 45 % only. The finest
# leg's unknowns drive the cost (231.7 + 486.8 N s, N its M unknowns, upper on all 485), but no mesh exists at the list.
EST_S_P99 = {"CURVED": 880, "STRAIGHT": 660, "NARROW": 620}   # the 99th percentiles above, before the legs' key
# PROVISIONAL (ruling P10BC-R168 (2)): with the legs' key SaveLocalEdgeEnergy false (decision 2568) a section's whole wall is
# 0.454 / 0.413 / 0.414 / 0.423 of before (straight one group, straight two groups, curved convex, curved concave; lane
# sec-leg-speed: the DESKTOP at 4 ranks, one build at a time; NOT measured on a cluster node; narrow not measured): the
# estimate is the 99th percentiles x 0.50, one factor above the largest ratio with a margin for 48 builds side by side. To be
# re-fit on the first real slice set of the section batch: its slice jobs' builds.tsv wall_s (the node command's claim to
# store write, the record the 485 above were read from: sec-rehearsal readings/jobs/*/builds.tsv), by kind.
EST_S_KEY_FACTOR = 0.50
EST_S = {k: int(v * EST_S_KEY_FACTOR) for k, v in EST_S_P99.items()}   # CURVED 440, STRAIGHT 330, NARROW 310 s
PROCESS = dict(R=S.R_UM, profile=S.PROFILE, layers=S.LAYERS, eps_sub=S.EPS_SUB)  # the builder's process of record


def library(entry_version=None):
    """The library every listed section is stored under (the node command's): the limit form
    THEORY, the levels of record, the identification rule's version and ENTRY_VERSION (None:
    the recipe's one default, devcut.recipe.ENTRY_VERSION; 1 only by a command's option)."""
    version = DR.ENTRY_VERSION if entry_version is None else entry_version
    if version not in (1, 2):
        raise ValueError("ENTRY-VERSION: %r, not 1 or 2 (the page's F6)" % (version,))
    return ST.Library("THEORY", B.LEVELS_UM, RULE_VERSION, entry_version=version)


def kind_of(smp):
    """CURVED (kappa != 0), else NARROW (keys.pairs.narrow_widths finds a gap or a strip), else STRAIGHT."""
    if AX.curved(smp):
        return "CURVED"
    gap, strip = KP.narrow_widths(PL.section(smp))
    return "NARROW" if (gap is not None or strip is not None) else "STRAIGHT"


def row_of(rank, smp, station, lib):
    """One row (column: its text) of a representative of plan rank RANK."""
    sha = S.sha(smp)
    if station is None:
        raise ValueError("K-RECORD: representative %s has no station record" % sha)
    kind = kind_of(smp)
    vals = dict(model=int(rank), smp_sha256=sha, smp="smp/%s.smp.json" % sha, kind="section")
    vals.update(curved=int(AX.curved(smp)), G=len(smp["groups"]), K=B.build_K(station))
    vals.update(station_source=station["source"], substrate_side=int(station["substrate_side"]))
    vals.update(K_record=int(station["K"]), K_cause=station["K_cause"], K_grow=repr(float(station["K_grow"])))
    vals.update(metal_definition=station["metal_definition"], est_s=EST_S[kind], entry=ST.parent_of(smp, lib))
    vals.update(supersedes="-", sample="-")
    row = {c: str(vals[c]) for c in COLUMNS}
    if any(ch in v for v in row.values() for ch in "\t\n\r") or not all(row.values()):
        raise ValueError("FIELD: a value of representative %s is empty or holds a tab or a line end" % sha)
    return row


def write_smp(out_dir, smp):
    """smp/<sha>.smp.json beside the list: the canonical bytes (their sha256 is the SMP's sha)."""
    data, sha = S.dumps(smp).encode(), S.sha(smp)
    path = os.path.join(out_dir, "smp", "%s.smp.json" % sha)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if not os.path.exists(path):
        with open(path + ".partial", "wb") as f:
            f.write(data)
        os.replace(path + ".partial", path)
    with open(path, "rb") as f:
        if f.read() != data:
            raise ValueError("SMP: %s holds other bytes" % path)


def section_weights(st, fold):
    """Per problem of FOLD the weight (1-pm quanta, int64) of the SECTION stations of ST that hold it (claim kind T1:
    the plan of record's weights, P10BC-R80 (4)); a problem only 3D stations hold weighs 0."""
    po = fold["problem_of"]
    on = (st.a["claim_kind"] == STN.CLAIM_T1) & (po >= 0)
    return np.bincount(po[on], weights=st.weight_quanta()[on], minlength=len(fold["shas"])).astype(np.int64)


def fold_sets(sets):
    """THE STATION SETS FOLDED AS ONE (P10BC-R142 (2)): SETS [(label, stations dir, record dir)] in the order of their
    labels (sorted; one set may have the label None); each read at t and folded under PROCESS (stations.read,
    read_record, fold); a problem (its SMP sha) is ONE problem at its first place in that order, with per set its
    section weight, and the first record holding the largest K in that order (P10AE-R38 over the sets' stations).
    Returns {shas, smps, record_of, weight: {label: int64 a problem}, problems: {label: the set's problems}}."""
    out, at, per = dict(shas=[], smps=[], record_of=[], weight={}, problems={}), {}, []
    for label, st_dir, rec_dir in sorted(sets, key=lambda s: s[0] or ""):
        st = STN.read(st_dir, S.R_UM, MATCHING_TOLERANCE_R)
        STN.read_record(st, rec_dir)
        fold = STN.fold(st, PROCESS)
        idx = []
        for j, sha in enumerate(fold["shas"]):
            i = at.setdefault(sha, len(out["shas"]))
            r = fold["record_of"][j]
            if i == len(out["shas"]):
                out["shas"].append(sha), out["smps"].append(fold["smps"][j]), out["record_of"].append(r)
            elif r is not None and (out["record_of"][i] is None or r["K"] > out["record_of"][i]["K"]):
                out["record_of"][i] = r
            idx.append(i)
        per.append((label, np.array(idx, np.int64), section_weights(st, fold)))
        out["problems"][label] = len(fold["shas"])
    for label, idx, w in per:  # a set's problems are distinct: one place each
        out["weight"][label] = np.zeros(len(out["shas"]), np.int64)
        out["weight"][label][idx] = w
    return out


def rows(stations_dir, record_dir, plan_json, lib=None):
    """The list's rows and the representatives' SMPs [(row, smp)] in plan rank order (one station set)."""
    return rows_of_sets([(None, stations_dir, record_dir)], plan_json, lib)


def rows_of_sets(sets, plan_json, lib=None):
    """The list's rows [(row, smp)] in plan rank order of a plan of SETS (fold_sets; the plan's 'sets' labels, none for
    one set, must be the sets given: else SETS); a pooled plan's rows are those of one plan (P10BC-R142 (2))."""
    lib = lib or library()
    fold = fold_sets(sets)
    at = {sha: j for j, sha in enumerate(fold["shas"])}
    with open(plan_json) as f:
        doc = json.load(f)
    named, given = [s["label"] for s in doc.get("sets", [])], sorted(s[0] for s in sets) if len(sets) > 1 else []
    if named != given:
        raise ValueError("SETS: the plan is of the sets %s, the list is given %s" % (named or "(one)", given or "(one)"))
    for e in doc.get("sets", []):    # P10BC-R163 (m1): each set given is the plan's set of that label (sets swapped: SETS)
        mine = dict(label=e["label"], problems=fold["problems"][e["label"]], weight=int(fold["weight"][e["label"]].sum()),
                    problems_section=int((fold["weight"][e["label"]] > 0).sum()))
        if mine != e:
            raise ValueError("SETS: the set %s given is not the plan's: %s against the plan's %s" % (e["label"], mine, e))
    for r in doc["reps"] if doc.get("sets") else []:   # and each representative's own problem lies in sets it serves
        j = at.get(r["sha"])
        held = {L for L, w in fold["weight"].items() if j is not None and w[j] > 0}
        if not held <= set(r.get("serves") or {}):
            raise ValueError("SETS: the representative %s is a problem of the sets %s given, it serves %s in the plan" % (
                r["sha"][:16], sorted(held), sorted(r.get("serves") or {})))
    reps = [r for r in doc["reps"] if not r["seed"]]
    ranks = [r["rank"] for r in reps]
    if any(type(k) is not int for k in ranks) or len(set(ranks)) != len(ranks):
        raise ValueError("PLAN: the representatives' ranks are not distinct integers")
    out = []
    for r in sorted(reps, key=lambda r: r["rank"]):
        if r["sha"] not in at:
            raise ValueError("REP-NOT-FOLDED: representative %s is no problem of the station file" % r["sha"])
        j = at[r["sha"]]
        smp = S.read(S.identity(fold["smps"][j]))
        if S.sha(smp) != r["sha"]:
            raise ValueError("REP-NOT-FOLDED: the fold's SMP of %s has another sha" % r["sha"])
        out.append((row_of(r["rank"], smp, fold["record_of"][j], lib), smp))
    return out


def write(out, listed):
    """SECTIONS.tsv (header + one line a row) as <out>.partial, renamed; the SMPs beside it.
    Returns the list's sha256."""
    out_dir = os.path.dirname(os.path.abspath(out))
    for _, smp in listed:
        write_smp(out_dir, smp)
    text = "\t".join(COLUMNS) + "\n" + "".join("\t".join(r[c] for c in COLUMNS) + "\n" for r, _ in listed)
    data = text.encode()
    with open(out + ".partial", "wb") as f:
        f.write(data)
    os.replace(out + ".partial", out)
    return hashlib.sha256(data).hexdigest()


def read(path):
    """The rows of a build list: [{column: text}] (the header must be COLUMNS)."""
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        if tuple(head) != COLUMNS:
            raise ValueError("not a sections build list: header %r" % head)
        return [dict(zip(COLUMNS, line.rstrip("\n").split("\t"))) for line in f if line.strip()]


def add_set_arguments(ap):
    """The station sets of a command: --stations DIR --record DIR (one set), or --set LABEL STATIONS RECORD once a set
    (P10BC-R142 (2); LABEL the caller's, by keys.poolpreflight's rule: the 3D pool's option and label alike)."""
    ap.add_argument("--stations", help="the station file's directory (stations.read): one set")
    ap.add_argument("--record", help="the station record's directory (stations.read_record): one set")
    ap.add_argument("--set", nargs=3, action="append", metavar=("LABEL", "STATIONS", "RECORD"),
                    help="a station set and its label (%s); once a set, in any order" % KPP.LABEL_RULE)


def sets_of(a):
    """[(label, stations dir, record dir)] of the options (label None: the one set of --stations), else ValueError."""
    if a.set and (a.stations or a.record) or not a.set and not (a.stations and a.record):
        raise ValueError("SET: --stations with --record (one set), or --set LABEL STATIONS RECORD (one or more)")
    if not a.set:
        return [(None, a.stations, a.record)]
    why = KPP.labels_refused([s[0] for s in a.set])
    dirs = [os.path.realpath(s[1]) for s in a.set]
    if why or len(set(dirs)) != len(dirs):
        raise ValueError(why or "SET: a station file is given twice")
    return [tuple(s) for s in a.set]


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m sections2d.buildlist", description=__doc__.split("\n\n")[0])
    add_set_arguments(ap)
    ap.add_argument("--plan", required=True, help="the section plan's result as JSON ('reps')")
    ap.add_argument("--out", required=True, help="SECTIONS.tsv")
    ap.add_argument("--entry-version", type=int, choices=(1, 2), default=DR.ENTRY_VERSION,
                    help="the entry version the rows name (their entry column; default the recipe's, P10BC-R142)")
    a = ap.parse_args(argv)
    t0, out = time.time(), {"rc": 1, "done": 0}
    try:
        out["rc"] = _main(a, out)
        return out["rc"]
    finally:  # the step's last line, for a harness: rc 0 only with SECTIONS.tsv written whole
        stepend.print_end("buildlist", out["rc"], out["done"], out["done"], t0)


def _main(a, out):
    """the command's work on the arguments A; OUT['done']: the rows listed once written."""
    try:
        listed = rows_of_sets(sets_of(a), a.plan, library(a.entry_version))
    except (ValueError, STN.StationRefused) as err:
        print("BUILDLIST REFUSED-INPUT (%s)" % err)
        return 2
    sha = write(a.out, listed)
    out["done"] = len(listed)
    with open(a.plan, "rb") as f:  # the plan file read, by its sha256 (P10S-R3: sections2d.planfile prints it)
        plan_sha = hashlib.sha256(f.read()).hexdigest()
    print("BUILDLIST OK %s rows=%d list_sha256=%s plan_sha256=%s" % (a.out, len(listed), sha, plan_sha))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
