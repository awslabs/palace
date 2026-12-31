# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE POOLED PREFLIGHT OF SEVERAL CHIPS (ruling P10BC-R146 (3); decision 2544 (9): one library holds both chips): one
preflight directory that keys.plan3d plans as ONE plan, so that a problem common to the chips is one model (the cover's
own fold: its members' weights summed, exact integers) and the ranks are unique. Each set is a product preflight
(problem3d.read_preflight, the reader of record) with a LABEL that is the caller's (LABEL_RULE: no path, no design name).

THE ORDER RULE: the sets are taken in the order of their labels (Python's string order), whatever the order of the --set
options: set k's owners move to OFFSET_k + owner, OFFSET_k the owners of the sets before it; the problems follow in that
order (owner order within a set); owners.npz's tiers are the sets' own, concatenated. Equal sets give equal bytes.
THE SHEETS ARE THE DEVICE'S (ruling P10BC-R147 (a): read from each mesh as it is, 4.799999999999999 on one chip and
4.799999999999997 on the other): not compared; the sets' sheets are appended in label order and every problem's sheet
index moves by its set's sheet offset (p_sheet is int8: a pool of more than 127 sheets is REFUSED-INPUT (SHEETS)); a
problem keeps its z0 and zf bit for bit. keys reads a sheet for its substrate side alone (problem3d _form, problem_file).
THE RULE FIELDS (every other field plan3d and the builders stamp from preflight.json) must be equal in every set,
compared by their JSON text (a float by its shortest repr: 1.9 and 1.9000000000000001 differ): preflight_version, R_um,
t_R, rule_version, k_source, profile; else REFUSED-INPUT (MISMATCH: field). A set whose reader refuses problems
(read_preflight's 'refused') is refused (REFUSED-PROBLEMS): a pooled preflight holds no refused problem to be dropped.
preflight.json's mesh_sha256 and config_sha256 of a pool: the sha256 of the sets' own (hex, concatenated in label order):
the problem files of a pooled plan name that device; POOL.json names each set's: per set the label, its owners, offset,
problems, sheets and sheet offset, the sha256 of its three files and its preflight.json's mesh_sha256 and config_sha256
as read (preflight.json carries no writer and no product commit: the tie is by the files' digests, P10BC-R147 (b));
'owners' [label, owner] for every pooled owner, in pooled order.
ONE SET ALONE: its three files copied byte for byte (plan3d plans it byte-equal to the source) and POOL.json beside them.

usage: python -m keys.poolpreflight --set LABEL DIR [--set LABEL DIR ...] --out DST
prints POOLPREFLIGHT OK <dst> sets=N owners=M problems=P (rc 0), or POOLPREFLIGHT REFUSED-INPUT (why) (rc 2).
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import time

import numpy as np

from . import problem3d as P3
from . import stepend

LABEL_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,15}\Z")
LABEL_RULE = "1 to 16 characters of A-Z a-z 0-9 _ . - (no slash, no space), the first a letter or digit"
RULE_FIELDS = ("preflight_version", "R_um", "t_R", "rule_version", "k_source", "profile")
MAX_SHEETS = 127   # p_sheet's int8 (P10BC-R147 (a))
FILES = ("preflight.json", "problems3d.npz", "owners.npz")
POOL_FILE, POOL_VERSION = "POOL.json", 1


def labels_refused(labels):
    """Why the sets' LABELS are refused (LABEL_RULE; distinct), or None. Shared by sections2d.planfile."""
    bad = [x for x in labels if not isinstance(x, str) or not LABEL_RE.match(x)]
    if bad:
        return "LABEL: %r: a label is %s" % (bad[0], LABEL_RULE)
    if len(set(labels)) != len(labels):
        return "LABEL: %s: the labels are not distinct" % sorted(labels)
    return None


def _sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def pool(sets, out):
    """Write the pooled preflight of SETS [(label, dir)] to the new directory OUT; returns POOL.json's content."""
    why = labels_refused([s[0] for s in sets]) if sets else "SET: no set given"
    if why:
        raise P3.PreflightRefused(*why.split(": ", 1))   # LABEL: .. or SET: ..
    if os.path.exists(out):
        raise P3.PreflightRefused("OUT", "%s exists: a preflight is written once" % out)
    seen = {}                                         # P10BC-R163 (m2): one preflight under two labels is counted twice
    for label, d in sorted(sets):
        for k in (os.path.realpath(d), tuple(_sha256(os.path.join(d, f)) if os.path.isfile(os.path.join(d, f)) else d
                                             for f in FILES)):
            if k in seen:
                raise P3.PreflightRefused("SET", "sets %s and %s are one preflight (its path or its three files)" % (
                    seen[k], label))
            seen[k] = label
    read = []
    for label, d in sorted(sets):
        pre = P3.read_preflight(d)
        if pre["refused"]:
            raise P3.PreflightRefused("REFUSED-PROBLEMS", "set %s: its reader refuses %d problems" % (label, len(pre["refused"])))
        with np.load(os.path.join(d, "owners.npz"), allow_pickle=False) as f:
            tier = f["tier"].astype(np.uint8)
        read.append((label, d, pre, tier))
    first = read[0][2]["meta"]
    for label, _, pre, _ in read[1:]:
        for k in RULE_FIELDS:
            a, b = (json.dumps(m[k], sort_keys=True) for m in (first, pre["meta"]))
            if a != b:
                raise P3.PreflightRefused("MISMATCH", "%s: %s %s, %s %s" % (k, read[0][0], a, label, b))
    problems, tiers, owners, rec, offset, sheets = [], [], [], [], 0, []
    for label, d, pre, tier in read:
        moved = len(sheets)   # this set's sheet offset: its sheets follow those of the sets before it
        problems += [dict(P, owner=P["owner"] + offset, sheet=P["sheet"] + moved) for P in pre["problems"]]
        sheets += pre["meta"]["sheets"]
        tiers.append(tier)
        owners += [[label, o] for o in range(len(tier))]
        rec.append(dict(label=label, owners=len(tier), offset=offset, problems=len(pre["problems"]),
                        sheets=len(pre["meta"]["sheets"]), sheet_offset=moved,
                        files_sha256={k: _sha256(os.path.join(d, k)) for k in FILES},
                        mesh_sha256=pre["meta"]["mesh_sha256"], config_sha256=pre["meta"]["config_sha256"]))
        offset += len(tier)
    if len(sheets) > MAX_SHEETS:
        raise P3.PreflightRefused("SHEETS", "%d sheets in the pool: p_sheet (int8) holds %d" % (len(sheets), MAX_SHEETS))
    tmp = out + ".partial"   # written whole, then renamed: a stop leaves no directory OUT
    if os.path.exists(tmp):
        raise P3.PreflightRefused("OUT", "%s exists: a stopped pool's; remove it first" % tmp)
    os.makedirs(tmp)
    if len(read) == 1:
        for k in FILES:
            shutil.copyfile(os.path.join(read[0][1], k), os.path.join(tmp, k))
    else:
        meta = dict(first, sheets=sheets)
        for k in ("mesh_sha256", "config_sha256"):
            meta[k] = hashlib.sha256("".join(r[2]["meta"][k] for r in read).encode()).hexdigest()
        P3.write_preflight(tmp, meta, problems, np.concatenate(tiers))
    doc = dict(pool_version=POOL_VERSION, order="labels", sets=rec, owners=owners)
    P3.write_json(os.path.join(tmp, POOL_FILE), doc, indent=None)
    os.replace(tmp, out)
    return doc


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m keys.poolpreflight", description=__doc__.split("\n\n")[0])
    ap.add_argument("--set", nargs=2, action="append", required=True, metavar=("LABEL", "DIR"),
                    help="a product preflight directory and its label (LABEL_RULE); one or more")
    ap.add_argument("--out", required=True, help="the pooled preflight's directory (new)")
    a = ap.parse_args(argv)
    t0, rc = time.time(), 1
    try:
        rc = _main(a)
        return rc
    finally:  # the step's last line, for a harness: rc 0 only with the pooled preflight written whole
        stepend.print_end("poolpreflight", rc, int(rc == 0), 1, t0)


def _main(a):
    try:
        doc = pool([(label, os.path.abspath(d)) for label, d in a.set], os.path.abspath(a.out))
    except (OSError, ValueError, KeyError, P3.PreflightRefused) as err:
        print("POOLPREFLIGHT REFUSED-INPUT (%s)" % err)
        return 2
    print("POOLPREFLIGHT OK %s sets=%d owners=%d problems=%d"
          % (a.out, len(doc["sets"]), len(doc["owners"]), sum(s["problems"] for s in doc["sets"])))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
