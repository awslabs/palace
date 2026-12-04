# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P3 (ruling P3-R17): SOME ROWS OF A PER-CHAIN COLUMNS FILE as a file of those rows alone
(the in-tree canary of the contraction: test/data/identificationv2/provider/canary-att-*). The file is P2's per-chain
asset (dump_chain_reading.py) or a record of record_statement_calls.py: one row a chain, its columns nested by their
names: a column 'a.b' belongs to the longest list 'a' whose offsets 'a.off' are in the file (one entry an element of
a's own parent, the chain at the top); a column with its own '.off' is a list of its values. The global tables
'strings' and 'stacks' are kept whole (the codes stay valid); <in>.index.json's rows, when it exists, are kept too.
  python subset_rows.py <in.npz> <out.npz> <row>,<row>,...      (rows in the order given; stored, not deflated)
Not run by CTest."""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "statement"))
import asset_layout as AL  # noqa: E402

GLOBAL = ("strings", "stacks")


def parent(name, lists):
    """the longest proper dotted prefix of name that is a list (None: the chain)."""
    parts = name.split(".")
    for k in range(len(parts) - 1, 0, -1):
        p = ".".join(parts[:k])
        if p in lists:
            return p
    return None


def subset(a, rows, n):
    lists = {k[:-4] for k in a if k.endswith(".off") and k[:-4] not in GLOBAL}
    sel, out = {None: np.asarray(rows, np.int64)}, {}
    size = {None: n}
    for L in sorted(lists, key=lambda x: x.count(".")):   # parents first
        p, off = parent(L, lists), a[L + ".off"]
        assert len(off) == size[p] + 1, "list %s: %d offsets for %d elements of %s" % (L, len(off), size[p], p)
        size[L] = int(off[-1])
        e = sel[p]
        lo, hi = off[e], off[e + 1]
        sel[L] = np.concatenate([np.arange(x, y) for x, y in zip(lo, hi)] or [np.zeros(0, np.int64)]).astype(np.int64)
        out[L + ".off"] = np.concatenate([[0], np.cumsum(hi - lo)]).astype(off.dtype)
    for name, v in a.items():
        if name.endswith(".off") and name[:-4] in lists:
            continue
        if name in GLOBAL or (name.endswith(".off") and name[:-4] in GLOBAL):
            out[name] = v
            continue
        p = name if name in lists else parent(name, lists)
        assert len(v) == size[p], "column %s: %d values for %d elements of %s" % (name, len(v), size[p], p)
        out[name] = v[sel[p]]
    return out


def main():
    src, dst, rows = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split(",")]
    a = dict(np.load(src))
    ix_path = src[:-4] + ".index.json"
    ix = json.load(open(ix_path)) if os.path.exists(ix_path) else None
    n = len(ix["chains"]) if ix else len(a["T"])
    AL.save(dst, subset(a, rows, n), deflate=False)
    if ix:
        ix["chains"] = [ix["chains"][r] for r in rows]
        ix["head"] = dict(ix["head"], subset=dict(of=os.path.basename(src), rows=rows), chains=len(rows))
        json.dump(ix, open(dst[:-4] + ".index.json", "w"), sort_keys=True)
    print("%s: rows %s of %s (%d columns)" % (dst, rows, src, len(a)))


if __name__ == "__main__":
    main()
