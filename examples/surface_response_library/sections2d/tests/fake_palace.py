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
"sleep" sleeps 30 s.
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
    return {"signal": 139, "fail": 1, "signal-once": 139 if first else None}.get(end)


def main(argv):
    cfg_path = os.path.abspath(argv[-1])
    with open(cfg_path) as f:
        cfg = json.load(f)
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
    out = cfg["Problem"]["Output"]
    os.makedirs(out, exist_ok=True)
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
                        + ",".join(["%.16e" % q] * 6)
                        + "\n"
                    )
    with open(os.path.join(out, "domain-response-matrix.csv"), "w") as f:
        f.write("basis_i,basis_j,Q_ij (J)\n")
        for i in range(1, n + 1):
            for j in range(i, n + 1):
                f.write("%d,%d,%.16e\n" % (i, j, 3.0 * (i == j) + 0.1))
    with open(os.path.join(out, "palace.json"), "w") as f:
        json.dump({"GitTag": "planted-fake"}, f)  # Palace's own record names its build
    print("fake Palace: %d sources, h %g um, order %d" % (n, h, cfg["Solver"]["Order"]))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
