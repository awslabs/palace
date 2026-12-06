#!/usr/bin/env python3
# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P7 (lane p7-4d): THE TEST STORES of the store reader's unit cases (test-identificationv2field.cpp,
test-identificationv2placement.cpp), in the form of the shared schema page of record (v1/lanes/idv2-schema/SCHEMA.md, draft 7c2,
sha256 91629d9c54c420ef...). EVERY BUILD IS WRITTEN BY THE SCHEMA LANE'S REFERENCE TOOL OF RECORD of that page with the rule
version 10a-19i, tools/schema2-r9b-19i.py.txt (r9b with its two literals moved, ruling RV-R2; sha256 4dd4aed66df3af4e...,
checked here; its functions called unchanged, never edited); the three section builds' converted_from.lane_path are then
set to the committed aliases by lane rule-version's one scripted step bin/p7alias.py (RV-R2 decision 2: the tool holds
the lane-side folder name as a literal):
  store/          a TEST library (Test true; every build converted from an offline entry, served false; read only with
                  "Developer": true): round 6's O4 win/w0003 (a window), O4 cut/w0001 (two owned sub-slots), S7 win/w0017 (three
                  groups), bld-section rep002-F BUILT, WALL and NOT-BUILT (the basis only; not_built LEG).
  store-product/  a PRODUCT library (Test false) by the tool's writer (publish, its own read before the rename) and its index
                  writer (write_index: the one order, the served marks), in the form of the tool's round-7c2 cases
                  (tools/cases_r7c2.py library(), O4 win/w0003 in place of bld-cut m1618, to keep the files small): REP = O4
                  win/w0003 as a product representative (a STAND-IN problem record of two readings, the second a reflection;
                  rank 11), BOX = an entry built for a box under REP (I4; rank null), SEC = rep002-F as a product section (its
                  station record's K; rank its own), SBOX = an OBLIQUE section entry built for a box under SEC (stand-in
                  moments M0, M1). Stand-in values are not physics: the cases read words, arrays and frames only.
  store-arrays.json   per build of both stores, the reference reader's sha256 of every array it returns (read_build).
  MANIFEST.tsv        the tool's sha256, python and numpy, then every file's bytes and sha256.
usage: make_store.py TOOL OUT     (TOOL: a byte copy of tools/schema2-r9b-19i.py.txt named *.py; OUT must not exist)"""
import copy
import hashlib
import importlib.util
import os
import platform
import sys

import numpy as np

TOOL_SHA256 = "4dd4aed66df3af4eac7945baa446831aaaa29198a428cdbc9783ffae70d30675"  # r9b-19i (RV-R2; before: r9b 39eb6424)
LEG = {"cause": "LEG", "chain": ["r:LIMIT"], "end_words": {"r": "LIMIT"}, "node_h": 0.0}
CONV = {"eps_conv": 0.01, "r_bar": 0.8,
        "types": {t: {"graded": t != "MA", "delta": 0.0, "r": 0.0, "b_conv": 0.0, "verdict": "PASS"} for t in ("SA", "MS", "MA")}}
NOT_MADE = {"state": "NOT-MADE", "reason": "no order legs (p - 1, p + 1) in this build (P10BC-R38)", "evidence": {}}
METAL = "p3b-metal 1 (stand-in)"
DECLARED = {"declared": "a stand-in Region (device frame)"}


def tool(path):
    """the reference tool of record, its sha256 checked."""
    with open(path, "rb") as f:
        if hashlib.sha256(f.read()).hexdigest() != TOOL_SHA256:
            raise SystemExit("REFUSED: %s is not the tool of record (sha256 %s...)" % (path, TOOL_SHA256[:16]))
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    spec = importlib.util.spec_from_file_location("schema2", path)
    S = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(S)
    return S


def layers(S):
    return {t: {"Thickness": 0.002, "Permittivity": p} for t, p in zip(S.TYPES, (4.0, 11.45, 10.0))}


def test_store(S, store):
    """the TEST library: the six converted builds, listed and ordered by the tool's index writer."""
    os.makedirs(store)
    idx = S.new_index(layers(S), 11.45, S.PROFILE_OF_RECORD)
    S.build_r6(store, idx, "O4", "win", 3)
    S.build_r6(store, idx, "O4", "cut", 1)
    S.build_r6(store, idx, "S7", "win", 17)
    S.build_section(store, idx)
    S.build_section(store, idx, state="WALL")
    S.build_section(store, idx, state="NOT-BUILT", not_built=LEG)
    S.write_index(store, idx)
    return idx


def stand_in(e, tag):
    """B's problem record as a STAND-IN (tools/cases_r7c2.py stand_in): two readings, the frames (the build frame's, then a
    reflection), the product's K."""
    rd = [{"tag": tag, "S": [[0.0, 0.0], [1.0, 0.0]]}, {"tag": tag, "S": [[0.0, 0.0], [0.0, 1.0]]}]
    fr = [{"O": e["frame"]["O"], "M": e["frame"]["M"]}, {"O": e["frame"]["O"], "M": [[0.0, 1.0], [1.0, 0.0]]}]
    return {"readings": rd, "frames": fr, "K": e["K"], "K_cause": e["K_cause"], "K_grow": 0.0}


def load(S, store, name):
    d = os.path.join(store, name)
    e = S.load_json(os.path.join(d, "entry.json"))
    return e, S.read_npz(os.path.join(d, "entry.npz"), e)


def make(S, prod, idx, e0, A, key, rank, records, **upd):
    """a PRODUCT build of e0's arrays (tools/cases_r7c2.py make): converted_from null, recorded.metal_definition set, F4's C
    with QC, QX re-made from its Q (noconv), published by the tool's writer, its row added to idx."""
    e, top = copy.deepcopy(e0), "3d" if e0["family"] == "3D" else "sections"
    e.update(converted_from=None, key=key, rank=rank,
             name="%s/%s/p10-test-8/%s/NONE/b0001" % (top, key, S.profile_stamp(e["stamps"]["profile"])))
    e["recorded"]["metal_definition"] = METAL
    S.noconv(e, A)
    e.update(upd)
    item = S.publish(prod, idx, e, A, records)
    idx["Entries3D" if "kind" in item else "Sections"].append(item)
    return item["name"]


def product_store(S, base, base_idx, prod):
    """the PRODUCT library REP, BOX, SEC, SBOX (tools/cases_r7c2.py library(), REP on O4 win/w0003)."""
    window = next(it["name"] for it in base_idx["Entries3D"] if it["kind"] == "window-plain" and "O4" in
                  S.load_json(os.path.join(base, it["name"], "entry.json"))["converted_from"]["lane_path"])
    section = next(it["name"] for it in base_idx["Sections"] if it["state"] == "BUILT")
    idx = dict(S.new_index(layers(S), 11.45, S.PROFILE_OF_RECORD), Test=False)
    e, A = load(S, base, window)
    p = stand_in(e, "rep11")
    chk = {"K_check": {"problem": {"K": p["K"], "K_cause": p["K_cause"]}, "builder": {"K": e["K"], "K_cause": e["K_cause"]},
                       "word": "AGREE"}}
    rep = make(S, prod, idx, e, A, S.canon_digest(p["readings"]), 11, {"build.json": chk, "convergence.json": NOT_MADE},
               problem=p)
    S.write_index(prod, idx)                                     # SCH-R36 m1: the parent served first
    lo, hi = e["box"]["lo"], e["box"]["hi"]
    b = {"parent": rep, "region": {"lo": lo, "hi": [0.5 * (lo[0] + hi[0])] + hi[1:], "M": [[1.0, 0.0], [0.0, 1.0]]},
         "region_sha256": S.canon_digest(DECLARED), "declared": DECLARED}
    po = stand_in(e, "owner")
    kb = S.canon_digest({"parent": b["parent"], "region_sha256": b["region_sha256"], "readings": po["readings"]})
    make(S, prod, idx, e, A, kb, None, {"convergence.json": NOT_MADE}, problem=po, box_of=b)
    e3, A3 = load(S, base, section)
    smp = dict(e3["smp"], K=e3["K"], K_cause=e3["K_cause"], K_grow=0.0)   # the station record's K (P6-R28 (4))
    sec = make(S, prod, idx, e3, A3, e3["key"], e3["rank"], {}, convergence=CONV, smp=smp)
    S.write_index(prod, idx)                                     # SEC served before its box entry
    x0, x1 = e3["box"]["lo"][0], e3["box"]["hi"][0]
    bs = {"parent": sec, "region": {"cut": "OBLIQUE", "interval": [x0 + 0.25 * (x1 - x0), x0 + 0.5 * (x1 - x0)], "inside": 1,
                                    "z": None}, "region_sha256": b["region_sha256"], "declared": DECLARED}
    so = dict(smp, stand_in_owner="sbox")
    A4 = dict(A3, **{"M%d_s0_%s" % (j, t): A3["Q_s0_" + t] * (0.5 / (j + 1)) for j in (0, 1) for t in S.TYPES})
    ks = S.canon_digest({"parent": bs["parent"], "region_sha256": bs["region_sha256"], "smp": so})
    make(S, prod, idx, e3, A4, ks, None, {}, convergence=CONV, smp=so, box_of=bs)
    S.write_index(prod, idx)


def arrays(S, store):
    """per listed build, the reference reader's sha256 of every array it returns (read_build: every check of R)."""
    idx, out = S.load_json(os.path.join(store, "process-library.json")), {}
    for fam, lst in (("3D", "Entries3D"), ("SECTION", "Sections")):
        for it in idx[lst]:
            A = S.read_build(store, it, idx, fam)[1]
            out[it["name"]] = {k: hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest() for k, a in sorted(A.items())}
    return out


def main(tool_path, out):
    if os.path.exists(out):
        raise SystemExit("REFUSED-EXISTS " + out)
    S = tool(tool_path)
    base_idx = test_store(S, os.path.join(out, "store"))
    product_store(S, os.path.join(out, "store"), base_idx, os.path.join(out, "store-product"))
    words = {s: S.read_library(os.path.join(out, s), developer=(s == "store"))[1] for s in ("store", "store-product")}
    if any(w != "READ" for v in words.values() for w in v.values()):
        raise SystemExit("REFUSED: the reference reader does not read every build: %s" % words)
    digests = {s: arrays(S, os.path.join(out, s)) for s in ("store", "store-product")}
    with open(os.path.join(out, "store-arrays.json"), "w") as f:
        f.write(S.dumps(digests) + "\n")
    rows = []
    for d, _, files in sorted(os.walk(out)):
        for name in sorted(files):
            p = os.path.join(d, name)
            rows.append("%s\t%d\t%s" % (os.path.relpath(p, out), os.path.getsize(p), S.sha256(p)))
    head = ["# Identification v2, package P7 (lane p7-4d): the test stores of test/identificationv2/p7store/make_store.py,",
            "# written by the schema lane's reference tool of record tools/schema2.py, sha256 %s," % TOOL_SHA256,
            "# python %s, numpy %s. file\tbytes\tsha256" % (platform.python_version(), np.__version__)]
    with open(os.path.join(out, "MANIFEST.tsv"), "w") as f:
        f.write("\n".join(head + rows) + "\n")
    print("%d files, %d bytes" % (len(rows), sum(int(r.split("\t")[1]) for r in rows)))


if __name__ == "__main__":
    main(*sys.argv[1:3])
