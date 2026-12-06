# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE NODE COMMAND OF ONE SECTION (design sec-scale 3 B2, B7; SS-R5 (2)): one row of the build
list (buildlist) claimed, built, written to the store and released, safe with many side by
side on one store (store.claim: one build a sha; two shas never meet).

ROW.json is one row of SECTIONS.tsv as a JSON object {column: its text}; its smp path is read
relative to ROW.json's directory (or as given when absolute) and must hold the row's
smp_sha256; the row's K, G, curved and entry must be what the builder makes of its SMP and
station record. --launcher is the launch form the run harness passes, argv up to the rank
count (B7: within a slot, paladin's form: env -u LD_LIBRARY_PATH -u PYTHONPATH apptainer exec
--bind /data,/scratch SIF /opt/view/bin/mpirun --prefix /opt/view --bind-to none -x
GLIBC_TUNABLES=glibc.malloc.hugetlb=1 -x OMP_NUM_THREADS=1 -n); every PBS_* variable is unset
first, as paladin does; the form and --image NAME:SHA256 are recorded in the build record
beside the binary (B5). The work directory W must be new or empty; it is removed after STORED
or NOT-BUILT and KEPT after REFUSED-* or NOT-RUN (for reading). The last line printed is

    ENTRY <STORED|NOT-BUILT|REFUSED-EXISTS|REFUSED-INPUT|NOT-RUN> <name|-> <npz sha256|-> [(why)]

(a claim not taken: '(CLAIM: stored)' after the stored build's name, or '(CLAIM: <sha> held by
host:pid)'; a store this node cannot write: REFUSED-INPUT '(STORE: ..)')
and the return code 0 STORED, 1 NOT-BUILT, 2 REFUSED-EXISTS or REFUSED-INPUT, 3 NOT-RUN (Palace
did not run: the cause LAUNCH; nothing stored; the harness makes it again). A builder error
(an exception) is REFUSED-INPUT (BUILD-ERROR: ...), its work kept, never stored.

usage: python -m sections2d.node_build ROW.json --store S --work W --launcher L --palace P
       --image NAME:SHA256 --np 4 [--palace-lib DIR] [--timeout S] [--entry-version 1|2]
(the entry version: default devcut.recipe.ENTRY_VERSION, 2; a row whose entry column names the other version is
REFUSED-INPUT (ENTRY-VERSION: ..), P10BC-R142)
"""

import argparse
import hashlib
import json
import os
import shutil
import traceback

from devcut import recipe as DR

from . import axisym as AX
from . import build as B
from . import buildlist as BL
from . import smp as S
from . import store as ST

RC = {"STORED": 0, "NOT-BUILT": 1, "REFUSED-EXISTS": 2, "REFUSED-INPUT": 2, "NOT-RUN": 3}


class RowRefused(ValueError):
    pass


def read_row(path, lib):
    """(the row, its SMP, its station record) of ROW.json, each checked against the builder."""
    with open(path) as f:
        row = json.load(f)
    if not isinstance(row, dict) or tuple(sorted(row)) != tuple(sorted(BL.COLUMNS)):
        raise RowRefused("ROW: the columns are not the build list's")
    if row["kind"] != "section" or row["sample"] != "-":
        raise RowRefused("ROW: kind %r, sample %r (a section, '-')" % (row["kind"], row["sample"]))
    smp_path = os.path.join(os.path.dirname(os.path.abspath(path)), row["smp"])
    with open(smp_path, "rb") as f:
        data = f.read()
    smp = S.read(json.loads(data))
    if hashlib.sha256(data).hexdigest() != row["smp_sha256"] or S.sha(smp) != row["smp_sha256"]:
        raise RowRefused("SMP: %s does not hold smp_sha256 %s" % (smp_path, row["smp_sha256"]))
    named = row["entry"].split("/")[2:3]   # P10BC-R142: the version the list was made for, against this command's
    listed = {ST.RECIPE_VERSION: 1, ST.RECIPE_VERSION_V2: 2}.get(named[0] if named else None)
    if listed is not None and listed != lib.entry_version:
        raise RowRefused("ENTRY-VERSION: the list's entry %s is a version-%d entry; this command builds version %d "
                         "(--entry-version)" % (row["entry"], listed, lib.entry_version))
    try:
        station = dict(source=row["station_source"], substrate_side=int(row["substrate_side"]))
        station.update(K=int(row["K_record"]), K_cause=row["K_cause"], K_grow=float(row["K_grow"]))
        station["metal_definition"] = row["metal_definition"]
        made = dict(K=B.build_K(station), G=len(smp["groups"]), curved=int(AX.curved(smp)))
        made["entry"] = ST.parent_of(smp, lib)
    except (TypeError, ValueError) as err:
        raise RowRefused("ROW: %s" % err)
    for k, v in made.items():
        if row[k] != str(v):
            raise RowRefused("ROW: %s %r, the builder makes %r" % (k, row[k], str(v)))
    return row, smp, station


def claim_refused(store, smp, lib):
    """The last line of a claim not taken: the stored build's name, or the lock's holder."""
    older = ST.next_serial(store, ST.parent_of(smp, lib))[1]
    if older is not None:
        return "ENTRY REFUSED-EXISTS %s - (CLAIM: stored)" % older
    try:
        with open(os.path.join(store, ".lock", S.sha(smp), "owner.json")) as f:
            owner = json.load(f)
        who = "held by %s:%s" % (owner["host"], owner["pid"])
    except (OSError, ValueError, KeyError, TypeError):
        who = "held (no owner readable)"
    return "ENTRY REFUSED-EXISTS - - (CLAIM: %s %s)" % (S.sha(smp), who)


def node_build(row_json, store, work, palace, entry_version=None):
    """claim -> build -> write_build -> release (ENTRY_VERSION: buildlist.library's). Returns the last line."""
    lib = BL.library(entry_version)
    try:
        row, smp, station = read_row(row_json, lib)
    except (OSError, ValueError) as err:
        return "ENTRY REFUSED-INPUT - - (%s)" % err
    if os.path.exists(work) and (not os.path.isdir(work) or os.listdir(work)):
        return "ENTRY REFUSED-INPUT - - (WORK: %s is not a new or empty directory)" % work
    try:
        taken = ST.claim(store, smp, lib)
    except OSError as err:  # a store this node cannot write: named, never a traceback (review MINOR-3)
        return "ENTRY REFUSED-INPUT - - (STORE: %s)" % err
    if not taken:
        return claim_refused(store, smp, lib)
    try:
        recipe = B.Recipe(lib.limit_form, lib.levels_um, entry_version=lib.entry_version)
        rec = B.build(smp, work, recipe, palace, station)
        if rec["status"] == B.NOT_RUN:
            why = [sv.get("launch") for a in rec["attempts"] for lg in a["legs"] for sv in lg.get("solves", [])]
            return "ENTRY NOT-RUN - - (LAUNCH: %s)" % ([w for w in why if w] or ["-"])[-1]
        line, _ = ST.write_build(store, work, lib, rank=int(row["model"]), station=station)
    except Exception as err:  # a builder error: refused for the builders to read, work kept
        os.makedirs(work, exist_ok=True)
        with open(os.path.join(work, "node-build-error.txt"), "w") as f:
            f.write(traceback.format_exc())
        return "ENTRY REFUSED-INPUT - - (BUILD-ERROR: %s: %s)" % (type(err).__name__, str(err)[:200])
    finally:
        ST.release(store, smp)
    if line.split()[1] in ("STORED", "NOT-BUILT"):
        shutil.rmtree(work, ignore_errors=True)
    return line


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m sections2d.node_build", description=__doc__.split("\n\n")[0])
    ap.add_argument("row_json", help="one row of the build list as JSON")
    ap.add_argument("--store", required=True, help="the store the entry is written to")
    ap.add_argument("--work", required=True, help="the build's work directory (new or empty)")
    ap.add_argument("--launcher", required=True, help="the launch form: argv up to the rank count (B7)")
    ap.add_argument("--palace", required=True, help="the Palace executable (in the image: its path there)")
    ap.add_argument("--image", required=True, help="NAME:SHA256 of the image the binary runs from (B5)")
    ap.add_argument("--np", type=int, default=4)
    ap.add_argument("--palace-lib", default=None, help="put first on LD_LIBRARY_PATH (a bundled binary)")
    ap.add_argument("--timeout", type=float, default=3600.0, help="the time cap of one run, s (LIMIT)")
    ap.add_argument("--entry-version", type=int, choices=(1, 2), default=DR.ENTRY_VERSION,
                    help="the entry version built (default the recipe's, P10BC-R142); the row's entry must name it")
    a = ap.parse_args(argv)
    for k in [k for k in os.environ if k.startswith("PBS_")]:  # B7: as paladin does before its mpirun
        del os.environ[k]
    try:
        B.image_stamp(a.image)
        palace = B.Palace(a.palace, tuple(a.launcher.split()), a.palace_lib, a.np, a.timeout, a.image)
        line = node_build(a.row_json, a.store, os.path.abspath(a.work), palace, a.entry_version)
    except ValueError as err:
        line = "ENTRY REFUSED-INPUT - - (%s)" % err
    print(line, flush=True)
    return RC[line.split()[1]]


if __name__ == "__main__":
    raise SystemExit(main())
