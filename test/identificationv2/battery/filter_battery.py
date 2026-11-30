# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P1: THE EXACT FILTER'S BATTERY (TESTS T3; T1 in a later mode). Writes, by numpy, one .npz
per battery shape: per chording <c>__P (the stored binary64 polyline, unchanged), <c>__meta (closed, X, R) and <c>__kept =
the record nodefilter_r19e.kept(P, closed, whole_mesh_x(P), 1.9) (the filter of record, sha256 eb1679ad). The unit case
'IdentificationV2 filter battery against the record on stored arrays' compares the product's kept sets with it by array:
  python filter_battery.py t3 <curve-suite/battery dir> <identv2/proofs dir> <out dir>
  PALACE_IDV2_FILTER_BATTERY=<out dir> palace-unit-tests "IdentificationV2 filter battery*"
Not run by CTest (ruling P1-R11 (c)). The curve suite and the proofs are only read."""
import csv, hashlib, json, sys
from pathlib import Path
import numpy as np

R_UM = 1.9


def t3(battery, proofs, out):
    sys.path.insert(0, str(proofs))
    import nodefilter_r19e as NF
    assert hashlib.sha256(Path(NF.__file__).read_bytes()).hexdigest()[:8] == "eb1679ad"
    rows = []
    for m in ("MANIFEST.tsv", "MANIFEST-r19c.tsv"):
        with open(Path(battery) / m) as f:
            rows += list(csv.DictReader(f, delimiter="\t"))
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    shapes, cases = sorted({r["shape"] for r in rows}), 0
    for shape in shapes:
        z = np.load(Path(battery) / "polylines" / (shape + ".npz"))
        closed = bool(json.loads(str(z["meta"]))["closed"])
        rec = {}
        for r in (r for r in rows if r["shape"] == shape):
            P = z[r["chording"] + "__P"]
            assert hashlib.sha256(P.tobytes()).hexdigest() == r["sha256_P"] and len(P) == int(r["nodes"])
            X = NF.whole_mesh_x(P)
            rec[r["chording"] + "__P"] = P
            rec[r["chording"] + "__meta"] = np.array([float(closed), X, R_UM])
            rec[r["chording"] + "__kept"] = np.asarray(NF.kept(P, closed, X, R_UM), np.int64)
            cases += 1
        np.savez(out / (shape + ".npz"), **rec)
    print(f"t3: {len(shapes)} shapes, {cases} cases written to {out}")


if __name__ == "__main__":
    if sys.argv[1] == "t3":
        t3(*sys.argv[2:5])
    else:
        raise SystemExit("modes: t3")
