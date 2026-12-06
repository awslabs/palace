# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""A stand-in for Palace in the build's tests: called as the launcher (argv: ranks, binary,
configuration), it writes Palace's two response-matrix CSVs with PLANTED energies.

For the leg's corner level h (read from its mesh's name) and Order p, every interface
entry's Q is E (I + J / (4 n)) over the n sources that are not check drives (the check
rows the same form of their weights: matrix), with E = 1 + 0.05 (h / 2 nm)^0.5 + q^p
for SA and MS (the order term converges with ratio r = q) and E = 2 + 0.05 (h / 2 nm)^0.5
for MA. FAKE_PALACE_Q sets q (default 0.1); FAKE_PALACE_Q_FINE, when set, is q at h below
FAKE_PALACE_FINE_BELOW um (default 0.001: a retry that converges). FAKE_PALACE_END: "signal-
once" ends the first run of a configuration with 139, "signal" every run, "fail" returns 1,
"sleep" sleeps 30 s, each after writing palace.json (Palace started: its BaseSolver writes
the record first); "launch" returns 255 with no palace.json (Palace never started: the
launcher's own end, as an image's mpirun not found).
"""

import json
import os
import re
import sys
import time

import numpy as np


def energies(h_um, order):
    q = float(os.environ.get("FAKE_PALACE_Q", "0.1"))
    below = float(os.environ.get("FAKE_PALACE_FINE_BELOW", "0.001"))
    if h_um < below - 1e-12 and "FAKE_PALACE_Q_FINE" in os.environ:
        q = float(os.environ["FAKE_PALACE_Q_FINE"])
    tail = 0.05 * (h_um / 0.002) ** 0.5
    return {"SA": 1.0 + tail + q**order, "MS": 1.0 + tail + q**order, "MA": 2.0 + tail}


def matrix(pots):
    """The planted form over the sources: I + J / (4 m) over the m sources that are not the
    check drives (check.csv, check2.csv), and each check row the same form of its weights
    over those sources: 1 on a lift whose metal it holds at 1 V (a lift's wall trace may be
    zero), the rest of its trace by least squares over the other traces: a bilinear
    response, as Palace's, so F4's identities hold to round-off."""
    name = [os.path.basename(p["DataFile"]) for p in pots]
    trace = [np.loadtxt(p["DataFile"], delimiter=",", skiprows=1, usecols=3) for p in pots]
    held = [set(p.get("TerminalAttributes", [])) for p in pots]
    rest = [i for i, f in enumerate(name) if f not in ("check.csv", "check2.csv")]
    m, lift = len(rest), [r for r in rest if name[r].startswith("lift")]
    A = np.zeros((len(pots), m))
    A[rest, range(m)] = 1.0
    free = [k for k, r in enumerate(rest) if r not in lift]
    for i in (i for i in range(len(pots)) if i not in rest):
        A[i, [rest.index(r) for r in lift]] = [float(held[r] <= held[i]) for r in lift]
        v = trace[i] - sum(A[i, rest.index(r)] * trace[r] for r in lift)
        T = np.array([trace[rest[k]] for k in free]).T
        A[i, free] = np.linalg.lstsq(T, v, rcond=None)[0]
    return A @ (np.eye(m) + 1.0 / (4 * m)) @ A.T


def end_now(cfg_path):
    """The planted end of this run, or None."""
    end = os.environ.get("FAKE_PALACE_END", "")
    marker = cfg_path + ".ran"
    first = not os.path.exists(marker)
    open(marker, "w").close()
    if end == "sleep":
        time.sleep(30)
    return {"signal": 139, "fail": 1, "launch": 255, "signal-once": 139 if first else None}.get(end)


def main(argv):
    cfg_path = os.path.abspath(argv[-1])
    with open(cfg_path) as f:
        cfg = json.load(f)
    out = cfg["Problem"]["Output"]
    if os.environ.get("FAKE_PALACE_END", "") != "launch":  # Palace started: its record first
        os.makedirs(out, exist_ok=True)
        with open(os.path.join(out, "palace.json"), "w") as f:
            json.dump({"GitTag": "planted-fake"}, f)  # Palace's own record names its build
    rc = end_now(cfg_path)
    if rc is not None:
        return rc
    h = (
        float(re.search(r"-([0-9.]+)nm", os.path.basename(cfg["Model"]["Mesh"])).group(1))
        / 1000
    )
    e = energies(h, cfg["Solver"]["Order"])
    pots = cfg["Boundaries"]["PrescribedPotential"]
    n, Q1 = len(pots), matrix(pots)
    digits = int(os.environ.get("FAKE_PALACE_DIGITS", "17"))  # the response table's significant digits
    cols = ["Q_ij (J)", "Q_ij normal (J)", "Q_ij tangential (J)", "Q_total_ij (J)"]
    cols += ["Q_total_ij normal (J)", "Q_total_ij tangential (J)"]
    with open(os.path.join(out, "surface-response-matrix.csv"), "w") as f:
        f.write(
            ",".join(["interface", "edge", "R (m)", "basis_i", "basis_j"] + cols) + "\n"
        )
        for d in cfg["Boundaries"]["Postprocessing"]["Dielectric"]:
            for i in range(1, n + 1):
                for j in range(i, n + 1):
                    q = e[d["Type"]] * Q1[i - 1, j - 1]
                    f.write(
                        "%d,1,1.9e-06,%d,%d," % (d["Index"], i, j)
                        + ",".join(["%.*e" % (digits - 1, q)] * 6)
                        + "\n"
                    )
    with open(os.path.join(out, "domain-response-matrix.csv"), "w") as f:
        f.write("basis_i,basis_j,Q_ij (J)\n")
        for i in range(1, n + 1):
            for j in range(i, n + 1):
                f.write("%d,%d,%.16e\n" % (i, j, 3.0 * (i == j) + 0.1))
    if cfg["Solver"]["Electrostatic"].get("CellMatrix") is not None:
        write_cells(out, cfg["Solver"]["Electrostatic"]["CellMatrix"], Q1, n, bool(cfg["Model"].get("Axisymmetric")))
    print("fake Palace: %d sources, h %g um, order %d" % (n, h, cfg["Solver"]["Order"]))
    return 0


def write_cells(out, key, Q1, n, axisymmetric=False):
    """the cut-cell key's two files, PLANTED: D = alpha x the planted form at both levels (F4's identities hold; alpha puts
    the checks' cell energies at 0.3 of their domain energy 3.1, the planted domain matrix's diagonal); the cell's
    area and centroid devcut.cellref's on the build's smp.json (the owned site among every site, the films removed) times
    1 + 5e-4 and + 0.01 um in x. AXISYMMETRIC (a curved section's leg, as Palace writes it since decision 2545): the key's
    sites read in (r, z), the reference's radial weight, and the file's V (m^3) = 2 pi r_e A_eq of the revolution with its
    mean (r, z)."""
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    from devcut import cellref
    from sections2d import axisym, build
    up = [os.path.join(d, "smp.json") for d in (os.path.dirname(out), os.path.dirname(os.path.dirname(out)))]
    with open([p for p in up if os.path.isfile(p)][0]) as f:
        smp = json.load(f)
    a, s = float(smp["a"]), key["Sites"]
    xy = axisym.section_xy(smp, [q[:2] for q in s]).tolist() if axisymmetric else [q[:2] for q in s]
    V, M, _ = cellref.reference_2d(xy, [q[2] for q in s], 0, key["Radius"], [-a, -a], [a, a],
                                   build.section_films(smp), **({"kappa": smp["kappa"]} if axisymmetric else {}))
    with open(os.path.join(out, "cell-response-matrix.csv"), "w") as f:
        f.write("Slot,Level,basis_i,basis_j,D_ij (J)\n")
        alpha = 0.3 * 3.1 / max(1.0, Q1[0, 0], Q1[1, 1])
        f.write("".join("0,%d,%d,%d,%.12e\n" % (L, i, j, alpha * Q1[i - 1, j - 1]) for L in (2, 3) for i in range(1, n + 1)
                        for j in range(i, n + 1)))
    with open(os.path.join(out, "cell-volume.csv"), "w") as f:
        if axisymmetric:   # the revolution: V = 2 pi r_e A_eq (um^3 -> m^3), its mean (r, z) (m)
            r_e, rz = axisym.edge_radius(smp), axisym.place_xy(smp, [M[0] + 0.01, M[1]])
            f.write("Slot,Level,V (m^3),x (m),y (m)\n" + "".join("0,%d,%.12e,%.12e,%.12e\n" % (
                L, 2.0 * np.pi * r_e * V[0] * (1 + 5e-4) * 1e-18, rz[0] * 1e-6, rz[1] * 1e-6) for L in (2, 3)))
            return
        f.write("Slot,Level,A (m^2),x (m),y (m)\n" + "".join("0,%d,%.12e,%.12e,%.12e\n" % (
            L, V[0] * (1 + 5e-4) * 1e-12, (M[0] + 0.01) * 1e-6, M[1] * 1e-6) for L in (2, 3)))


if __name__ == "__main__":
    sys.exit(main(sys.argv))
