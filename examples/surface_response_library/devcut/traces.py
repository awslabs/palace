# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE TRACE TOOL (design note P10b+c 8.2 (b); the schema page P3; the job driver's interface T15-R3): a model's run-time
wall traces made from its basis in entry.npz form, BYTE FOR BYTE DETERMINED BY THE BASIS (the stage step S1 writes them with
it, the proof step S5 re-makes them from the STORED entry.npz with it; RP-R6). One Palace PrescribedPotential trace a source
in Palace's Index order: check.csv, check2.csv (CHECK, CHECK2 from C, when the archive holds C), then the basis rows
lift-<k>.csv (group k = 1..G-1) and mode-<j>.csv (j = 0..K-1). The form is the lanes' (cfg/window_config.write_csv:
x,y,z,V,triangle; three rows a triangle, 1-based; x, y, z '%.12g', V '%.15g'; cfg/lib_config6.combination: a CHECK value
is the sum over C's nonzeros IN ROW ORDER of c times the row's printed value, '%.17g'). Written to OUTDIR.partial with
trace-manifest.tsv (file TAB sha256, Index order), then renamed to OUTDIR.
    python -m devcut.traces BASIS OUTDIR   -> last line TRACES-OK (rc 0) | REFUSED-INPUT <why> (rc 2; nothing at OUTDIR)"""
import hashlib
import os
import sys

import numpy as np

HEADER = "x,y,z,V,triangle\n"


class RefusedInput(Exception):
    """an input the trace tool cannot make traces from (REFUSED-INPUT)."""


def row_names(group, n_rows):
    """the basis rows' file names in the page's row order (F2): the G-1 lifts, then the modes."""
    G = int(group.max()) + 1 if len(group) else 0
    if G < 1 or n_rows < G - 1:
        raise RefusedInput("%d groups for %d basis rows" % (G, n_rows))
    return ["lift-%03d.csv" % k for k in range(1, G)] + ["mode-%03d.csv" % j for j in range(n_rows - (G - 1))]


def read_basis(path):
    """X, T, group, V and C (or None) of an entry.npz-form archive, their shapes checked."""
    try:
        with np.load(path, allow_pickle=False) as z:
            A = {k: z[k] for k in ("X", "T", "group", "V")}
            C = z["C"] if "C" in z.files else None
    except (KeyError, ValueError) as e:   # an OSError is the host's (prepare: a fault), re-raised as it is (P10BC-R170)
        raise RefusedInput("%s: %s" % (path, e))
    X, T, g, V = A["X"], A["T"], A["group"], A["V"]
    if X.ndim != 2 or X.shape[1] != 3 or T.ndim != 2 or T.shape[1] != 3 or g.shape != (len(X),) or \
            V.ndim != 2 or V.shape[1] != len(X) or (len(T) and (T.min() < 0 or T.max() >= len(X))):
        raise RefusedInput("%s: shapes X %s T %s group %s V %s" % (path, X.shape, T.shape, g.shape, V.shape))
    if C is not None and C.shape != (2, len(V)):
        raise RefusedInput("%s: C %s for %d rows" % (path, C.shape, len(V)))
    return X, T, g, V, C


def trace_bodies(X, T, group, V, C):
    """[(file, bytes)] in Palace's Index order."""
    xyz = ["%.12g,%.12g,%.12g," % (a, b, c) for a, b, c in X.tolist()]
    flat = T.reshape(-1).tolist()
    tri = [",%d\n" % (i // 3 + 1) for i in range(len(flat))]
    pre = [xyz[v] for v in flat]

    def body(vals, fmt):
        s = [fmt % x for x in vals]
        return (HEADER + "".join(p + s[v] + t for p, v, t in zip(pre, flat, tri))).encode()

    printed = [np.array([float(s) for s in ("%.15g" % x for x in row.tolist())]) for row in V]
    out = []
    if C is not None:
        for name, c in (("check.csv", C[0]), ("check2.csv", C[1])):
            acc = 0
            for r in np.flatnonzero(c).tolist():
                acc = acc + float(c[r]) * printed[r]
            vals = acc if not isinstance(acc, int) else np.zeros(len(X))
            out.append((name, body(vals.tolist(), "%.17g")))
    for name, row in zip(row_names(group, len(V)), V):
        out.append((name, body(row.tolist(), "%.15g")))
    return out


def make_traces(basis, outdir):
    """THE INTERFACE (P3): the traces of BASIS into OUTDIR (via OUTDIR.partial); returns the manifest {file: sha256}."""
    outdir = outdir.rstrip("/")
    part = outdir + ".partial"
    if os.path.exists(outdir) or os.path.exists(part):
        raise RefusedInput("%s or its .partial exists" % outdir)
    X, T, g, V, C = read_basis(basis)
    files = trace_bodies(X, T, g, V, C)
    os.makedirs(part)
    man = {}
    for name, data in files:
        with open(os.path.join(part, name), "wb") as f:
            f.write(data)
        man[name] = hashlib.sha256(data).hexdigest()
    with open(os.path.join(part, "trace-manifest.tsv"), "w") as f:
        f.write("".join("%s\t%s\n" % (n, man[n]) for n, _ in files))
    os.rename(part, outdir)
    return man


def main(argv):
    if len(argv) != 2:
        print("REFUSED-INPUT usage: python -m devcut.traces BASIS OUTDIR")
        return 2
    try:
        make_traces(argv[0], argv[1])
    except RefusedInput as e:
        print("REFUSED-INPUT %s" % e)
        return 2
    print("TRACES-OK")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
