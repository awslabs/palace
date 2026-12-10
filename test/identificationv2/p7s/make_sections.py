#!/usr/bin/env python3
# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P7, commit p7-5: THE TEST FIXTURES OF THE SECTIONS AT THEIR
STATIONS (test-identificationv2stations.cpp). SYNTHETIC ONLY: two section problems drawn by
hand (no layout of a chip), built by the section builder of this tree
(examples/surface_response_library/sections2d, build.build with a real Palace) and stored by
its writer (store.write_build, store.publish_batch with the builders' test index writer, the
schema page's reference tool of record in sections2d/tests/fixtures):
  strip  the own strip on x > 0 beside a ground film on x < -1.5 um; no facing sheet.
  flip   the own strip [0, 2.6] between ground films; a grounded facing plane at 4.8 um.
Then, per build, THE BUILDER'S OWN PROJECTION of a device potential at the stations of one
straight stretch (drive.l2_project, 6 Gauss points a wall segment, then drive.vector's
gauge), the potential the C++ case writes into its device mesh:
  g(x, y, z) = 0.5 + x / 4 - y / 8 + 3 z / 8 + x y / 16 - z^2 / 32 + y z / 64 (um, V),
the stretch (0, 0.3, 0.1) -> (20, 0.3, 0.1) um, span [0, 20], metal side +1, the owner's
substrate side +1 (s_z by the entry's), the groups read at GROUP_POINTS: per station of the
p + 1 = 3 and p + 2 = 4 Gauss-Legendre stations (one sub-interval: the C++ mesh has no node
on the stretch) its K-vector a in the stored row order.
usage: make_sections.py PALACE OUT [--np N] [--launcher ARGV]   (OUT must not exist)
Writes OUT/store/ (the library) and OUT/builder-projection-<label>.npz."""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "examples", "surface_response_library"))

from devcut.entry import RULE_VERSION  # noqa: E402  (ruling RV-R1: the builders' one rule version)
from limit import convergence as LC  # noqa: E402
from sections2d import build as B  # noqa: E402
from sections2d import drive as DV  # noqa: E402
from sections2d import smp as S  # noqa: E402
from sections2d import stations as STN  # noqa: E402
from sections2d import store as ST  # noqa: E402
from sections2d.tests.test_store import index_writer  # noqa: E402
from sections2d.tests.test_smp import of_record  # noqa: E402

LEVELS = (0.008, 0.004)  # um: the builders' test levels (small meshes; not a library's)
REC = dict(source=STN.SCHEMA_P3B, substrate_side=1, K=80, K_cause="NONE", K_grow=0.0,
           metal_definition="hand-made test problem")
PROBLEMS = {
    "strip": {"own": [[-5.7, -1.5, "gnd"], [0.0, 5.7, "sig"]], "own_label": "sig",
              "ground": ["gnd"], "facing": None},
    "flip": {"own": [[-5.7, -2.0, "gnd"], [0.0, 2.6, "sig"], [4.0, 5.7, "gnd"]],
             "own_label": "sig", "ground": ["gnd"],
             "facing": {"g": 4.8, "intervals": [[-5.7, 5.7, "gnd"]]}},
}
POLYLINE = np.array([[0.0, 0.3, 0.1], [20.0, 0.3, 0.1]])
ORDER = 2
# Per build, one reading point a stored group (device frame, um; group 0 first): the
# potential is a polynomial, so any point serves; the C++ case reads the same points.
GROUP_POINTS = [[10.0, -3.0, 0.1], [10.0, 3.0, 0.1], [10.0, 0.0, 4.9]]


def potential(x):
    x, y, z = x[..., 0], x[..., 1], x[..., 2]
    return (0.5 + 0.25 * x - 0.125 * y + 0.375 * z + 0.0625 * x * y - 0.03125 * z * z
            + 0.015625 * y * z)


def stations():
    """(xi, point, tangent) of the p + 1 then the p + 2 stations of the one sub-interval."""
    out = []
    L = np.linalg.norm(POLYLINE[1] - POLYLINE[0])
    t = (POLYLINE[1] - POLYLINE[0]) / L
    for n in (ORDER + 1, ORDER + 2):
        xg, _ = np.polynomial.legendre.leggauss(n)
        for x in xg:
            xi = 0.5 * L + 0.5 * L * x
            out.append((xi, POLYLINE[0] + xi * t, t))
    return out


def projection(store, name):
    """The builder's own projection (drive.l2_project + the gauge of drive.drive_vector) of
    the potential at every station, over the build's stored knots, lifts and modes."""
    with open(os.path.join(store, name, "entry.json")) as f:
        e = json.load(f)
    z = np.load(os.path.join(store, name, "entry.npz"))
    a = e["smp"]["a"]
    kn = {"s": z["s"], "perimeter": 8 * a, "xy": z["xy"], "group": z["group"]}
    G = len(e["groups"])
    # up = +e_z (s_z by the entry's side +1, the rule before ruling WR-R22): by WR-R22 the
    # placement at a member whose substrate lies below its sheet; the C++ case says so.
    s_z = 1 if e["substrate_side"] == 1 else -1
    V = {k: float(potential(np.array(GROUP_POINTS[k]))) for k in range(G)}
    lift = {k: z["L"][k - 1] for k in range(1, G)}
    out = []
    for _, p, t in stations():
        n = np.array([-t[1], t[0], 0.0]) / np.hypot(t[0], t[1])
        up = np.array([0.0, 0.0, s_z])

        def g_fun(xy, p=p, n=n, up=up):
            return potential(p + xy[:, :1] * n + xy[:, 1:2] * up)

        c = DV.l2_project(kn, g_fun, nq=6)
        out.append(DV.drive_vector(kn, lift, z["Z"].T, V, V[0], c))
    return np.array(out), np.array([V[k] for k in range(G)])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("palace")
    ap.add_argument("out")
    ap.add_argument("--np", type=int, default=4)
    ap.add_argument("--launcher", default="mpirun -n")
    a = ap.parse_args(argv)
    os.makedirs(a.out)
    store = os.path.join(a.out, "store")
    os.makedirs(store)
    palace = B.Palace(a.palace, tuple(a.launcher.split()), None, a.np, 3600.0)
    library = ST.Library("THEORY", LEVELS, RULE_VERSION)
    rows, names = [], {}
    for rank, (label, raw) in enumerate(sorted(PROBLEMS.items())):
        smp = S.canonical(of_record(raw))
        work = os.path.join(a.out, "work", label)
        rec = B.build(smp, work, B.Recipe("THEORY", LEVELS, "meshed", LC.EPS_CONV), palace)
        if rec["status"] != "BUILT":
            raise SystemExit("%s: %s %s" % (label, rec["status"], rec.get("causes")))
        _, row = ST.write_build(store, work, library, rank=rank, station=REC)
        rows.append(row)
        names[label] = row["name"]
    print(ST.publish_batch(store, rows, index_writer))
    record = {"potential": "0.5 + x/4 - y/8 + 3z/8 + xy/16 - z^2/32 + yz/64",
              "polyline": POLYLINE.tolist(), "span": [0.0, 20.0], "metal_side": 1,
              "substrate_side": 1, "order": ORDER, "builds": names,
              "group_points": GROUP_POINTS, "xi": [s[0] for s in stations()]}
    for label, name in names.items():
        amplitudes, V = projection(store, name)
        np.savez(os.path.join(a.out, "builder-projection-%s.npz" % label), a=amplitudes, V=V)
    with open(os.path.join(a.out, "builder-projection.json"), "w") as f:
        json.dump(record, f, indent=1, sort_keys=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
