# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2, THE FOLD DECISION's GATE INPUTS (design note 7.8; FOLD-PIN.md version 2.1, K3, K6).
One set's mesh as the reference classifies it (the fold-pin lane's tools: sets.mesh for the small sets, chipcap.py's
reading for the chips), written as one .npz of float64 arrays for test-identificationv2fold.cpp:
  meta (X, R), X (the welded nodes), per recorded smooth_folds call k ('u' UNDECIDED, 'd' DIEL-UNDECIDED): k__T, k__metal
  (the flood's triangles), k__E (the sub-edges), k__lo, k__hi, k__t (the incidences), k__cand; u__trunc (F_box's input,
  the reference's tri_trunc); d__excl (a candidate on a metal or exterior edge); and, where the mesh has no volume
  elements, bt__xyz, bt__attr, bt__kind, bt__material: the array core's input (P1's path; material -1).
  python export_t7b.py <fold-pin lane> <set> <out.npz> [--stored]     (set: a golden set of goldens/v2 or v2nc, an
      offset of goldens/v2nc-fp-g7, designc or designb2)
  python export_t7b.py <fold-pin lane> --fixture <out dir>     (the in-tree fixture: foldpin-fixture-*, stored)
Refuses a foldpin.py that is not the pinned one and an interpreter other than CPython 3.12 or later. Not run by CTest."""
import hashlib
import json
import os
import pickle
import platform
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "statement"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "examples"))
from asset_layout import save  # noqa: E402  (the shared writer: members sorted, one fixed date)
from lane_names import lane_name  # noqa: E402  (the chips' directories keep their names: SPR_LANE_NAMES)

PINNED = "6ef7425b6c9fb2bf"  # foldpin.py, FOLD-PIN.md version 2.1 (fold-pin ruling FP-R20)
METAL, TRUNC, PORT = 1, 2, 4  # the array core's kind bits (identificationv2geometry.hpp)
# THE IN-TREE FIXTURE (the default stream's always-run case; supervisor's note 2: the fold check's port defects m1-m3 of
# fold-pin-r3b-check.md must each fail a case of it): two non-conforming sets (nc-hang-q: m1, m3; nc-red1, MFEM's
# 1-to-4 split: m2, m3) and the version-2 sets whose three fields are not trivial (tree4: 16 sections; tree5: past the
# bound; bump4: M's two orders, walks 2), each through the array core (P1's path), with its golden edges' gated fields;
# and stag1e-10 (ruling P2-R42 (2), the review's MINOR-4: its FP-SIDE decisions 1.23 and 1.65 guards off the cut plane
# read on it with the angle guard gA doubled, the review's F4: of the 116 small sets the one that catches F4).
FIXTURE = ["nc-hang-q", "nc-red1", "tree4", "tree5", "bump4", "stag1e-10"]
GATED = ("ends_hex", "before", "answer", "kind", "after", "branch_tie", "walks", "tie_bound")


def setup(lane):
    """the fold-pin lane's tools on the path (sets puts the reference and foldpin there), the pinned file checked."""
    if platform.python_implementation() != "CPython" or sys.version_info < (3, 12):
        sys.exit("export_t7b.py needs CPython 3.12 or later")
    sha = hashlib.sha256(open(os.path.join(lane, "foldpin.py"), "rb").read()).hexdigest()
    if sha[:16] != PINNED:
        sys.exit("foldpin.py is %s, not the pinned %s" % (sha[:16], PINNED))
    sys.path[:0] = [os.path.join(lane, "tools"), lane]
    import sets  # noqa: F401
    import foldpin
    return sets, foldpin


def kinds(md, st, ext):
    """the kind bits of a mesh with no volume elements (truncation = the exterior attributes; PEC exterior = metal)."""
    attr = md.tri_attr
    trunc = np.isin(attr, np.array(sorted(ext or []), dtype=np.int64))
    pec = trunc & np.array([st.conditions.get(int(a)) == "PEC" for a in attr], bool)
    metal = np.isin(attr, np.array(sorted(st.metal), dtype=np.int64)) | pec
    port = np.isin(attr, np.array(sorted(st.ports), dtype=np.int64))
    return METAL * metal + TRUNC * trunc + PORT * port


def chip(foldpin, name):
    """a chip's prepared mesh as the fold-pin lane's chipcap.py reads it (base 6's cache, read-only)."""
    from identv2.mesh import MeshData
    from identv2.params import Params
    cache = os.path.join(foldpin.V1, "identv2-ref", "base6", "runs", "chips", lane_name(name), "cache.npz")
    z = np.load(cache)
    st = pickle.load(open(cache + ".setup.pkl", "rb"))
    md = MeshData(X=z["X"], tri=z["tri"], tri_ho=z["tri"], tri_attr=z["tri_attr"], tet=np.zeros((0, 4), np.int64),
                  tet_attr=np.zeros(0, np.int64), order=1, face_count=z["count"], face_side=z["side"],
                  face_untagged=z["untagged"])
    return md, st, None, Params.make(float(z["R"]), float(z["extent"]), quantum=float(z["quantum"]))


def export(lane, name):
    """the set's arrays (module docstring)."""
    sets, foldpin = setup(lane)
    md, st, ext, p = chip(foldpin, name) if name in ("designc", "designb2") else sets.mesh(name)
    ec, calls = foldpin.capture(md, st, p, ext)
    f = {"meta": [p.extent, p.R], "X": np.asarray(ec.X, float)}
    for c in calls:
        k = "u" if c["cls"] == "UNDECIDED" else "d"
        assert k + "__T" not in f and np.array_equal(np.asarray(c["X"]), f["X"]), "one call of each class, one X"
        E = np.asarray(c["E"], np.int64)
        assert np.all(E[:, 0] < E[:, 1]) and np.all(np.diff(E[:, 0] * (len(f["X"]) + 1) + E[:, 1]) > 0), "E sorted"
        lo, hi, t = c["inc"]
        f.update({k + "__T": c["T"], k + "__metal": c["metal"], k + "__E": E, k + "__lo": lo, k + "__hi": hi,
                  k + "__t": t, k + "__cand": c["cand"]})
        if k == "u":
            f["u__trunc"] = np.asarray(ec.tri_trunc, bool)[: len(c["T"])]
            assert len(ec.tri_trunc) == len(c["T"]), "the UNDECIDED call's triangles are the classification's"
        else:
            f["d__excl"] = [1 if e else 0 for e in c["excluded"]]
    if len(md.tet) == 0 and md.face_side is None and md.face_untagged is None:  # the array core's input (P1's path)
        f.update({"bt__xyz": md.X[md.tri[:, :3]].reshape(-1, 9), "bt__attr": md.tri_attr,
                  "bt__kind": kinds(md, st, ext), "bt__material": -np.ones((len(md.tri), 2))})
    return {k: np.asarray(v, np.float64) for k, v in f.items()}


def head():
    """the interpreter, numpy and the pinned file, written into what the tool makes."""
    return dict(python=platform.python_version(), implementation=platform.python_implementation(),
                numpy=np.__version__, foldpin=PINNED)


def fixture(lane, out):
    """the in-tree fixture: per FIXTURE set its array-core input and its golden edges' gated fields (FOLD-PIN K3)."""
    os.makedirs(out, exist_ok=True)
    gold = os.path.join(lane, "goldens")
    names = []
    for name in FIXTURE:
        arrays = {k: v for k, v in export(lane, name).items() if k == "meta" or k.startswith("bt__")}
        assert "bt__xyz" in arrays, "a fixture set is read through the array core"
        save(os.path.join(out, "foldpin-fixture-%s.npz" % name), arrays, deflate=False)
        g = json.load(open(os.path.join(gold, "v2nc" if name.startswith("nc-") else "v2", "golden2-foldpin-%s.json" % name)))
        edges = [{k: e[k] for k in GATED} for e in g["edges"]]
        json.dump(dict(head=dict(head(), set=name, golden=g["head"]["form"]), edges=edges),
                  open(os.path.join(out, "foldpin-fixture-%s.json" % name), "w"), indent=0, sort_keys=True)
        names += ["foldpin-fixture-%s.npz" % name, "foldpin-fixture-%s.json" % name]
    with open(os.path.join(out, "foldpin-fixture-MANIFEST.sha256"), "w") as m:
        for n in names:
            m.write("%s  %s\n" % (hashlib.sha256(open(os.path.join(out, n), "rb").read()).hexdigest(), n))


def main(argv):
    if len(argv) == 4 and argv[2] == "--fixture":
        fixture(argv[1], argv[3])
        return 0
    if len(argv) not in (4, 5) or (len(argv) == 5 and argv[4] != "--stored"):
        sys.exit(__doc__)
    save(argv[3], export(argv[1], argv[2]), deflate=len(argv) == 4)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
