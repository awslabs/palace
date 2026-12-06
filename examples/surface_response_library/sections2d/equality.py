# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""THE EQUALITY CHECK OF A SECTION ACROSS HOSTS (design sec-scale 3 B6; SS-R4 (a); R4c, R7).

Two stored entries of one SMP are compared from the entries alone (entry.json, entry.npz).
The mesh bytes depend on the host's C library (glibc 2.34 against 2.35: the same triangle
counts, other bytes), so each leg's mesh sha256 is read ONLY between builds of one platform
string (the record's platform: kernel + glibc) on one CPU model (the record's CPU part);
the stored arrays are read always: C, L, xy, s and group bit for bit, Z to 8 digits and w to
12 (they move with the CPU generation on equal meshes: 9-11 and 13 digits measured, R7 (b)),
every served Q_s0 / QC_s0 / QX_s0 to 10 digits (11 measured on three kinds); a version-2 entry's
cell arrays at the provisional bars of DIGITS (ruling P10S-R5; an array with no bar reads
DIFFERENT 'no bar: <name>'). An array agrees to n digits when max |a - b| <= 10^-n max |a|
(the lane's measure, R7): it leaves an array's entries far below its largest unread (most of a
real Q: 93-97 % of its entries lie below 1e-3 of its largest). TWO PLATFORMS AND A LEG'S MESH OF ANOTHER ELEMENT COUNT
(rulings P10BC-R161 (3), R164 (b): the rehearsal's desktop and node meshes differed by 2-18 triangles in five of six) read
HOST-MESH, never DIFFERENT: the host's difference, counted by the caller, the arrays' readings kept as information; a
library's sections are built on one host kind. The count is the trigger, not the sha256: on two platforms equal meshes
have other bytes (the C library), and those pairs stay judged by the bars; one platform: a differing mesh is DIFFERENT.
"""

import gzip
import json
import os

import numpy as np

BIT_FOR_BIT = ("C", "L", "xy", "s", "group")
DIGITS = {  # THE ONE TABLE OF BARS: an array's digits across hosts, the measured value beside it
    "Z": 8,  # 9-11 measured across CPU generations (R7 (b))
    "w": 12,  # 13 measured (R7 (b))
    # version-2 cell arrays, PROVISIONAL (ruling P10S-R5): one straight section, the desktop against the node
    # soca-green-job (one CPU generation; two binaries whose planar legs are equal by the cut-cell lane's check)
    "D_s0": 9,  # 11.65 measured
    "DC_s0": 9,  # 11.61 measured
    "DX_s0": 9,  # 11.62 measured
    "DB_s0": 5,  # 7.98 measured: |DC at level 3 - DC at level 2|, a difference that carries its cancellation
    "EC": 12,  # bit-equal measured; 12 as w: the rebuild's hosts are another CPU generation
    "MR_s0": 12,  # bit-equal measured
    "VC_s0": 12,  # bit-equal measured
    "VM_s0": 12,  # bit-equal measured
    "VR_s0": 12,  # bit-equal measured
}
SERVED_DIGITS = 10  # every Q_s0_*, QC_s0_*, QX_s0_*
SERVED = ("Q_s0_", "QC_s0_", "QX_s0_")


def host_of(e):
    """(platform string, CPU part) of an entry's build (recorded only)."""
    rec = e.get("recorded") or {}
    return rec.get("platform") or None, (rec.get("image") or {}).get("cpu_part")


def leg_triangles(d):
    """{leg tag: its mesh's triangles} of the stored build's last attempt (the entry's records/build.json.gz), None where the
    entry holds no such record (P10BC-R165 (3) m6: then no leg reads moved)."""
    p = os.path.join(d, "records", "build.json.gz")
    if not os.path.isfile(p):
        return None
    with gzip.open(p) as f:
        att = (json.load(f).get("attempts") or [{}])[-1]
    return {str(lg.get("tag")): lg.get("triangles") for lg in att.get("legs") or []}


def digits_bar(name):
    """The digits an array must agree to, or None: bit for bit."""
    if name in BIT_FOR_BIT:
        return None
    if name in DIGITS:
        return DIGITS[name]
    if name.startswith(SERVED):
        return SERVED_DIGITS
    raise ValueError("an array the check does not know: %r" % name)


def agree(a, b, digits):
    """(agrees, the digits found) of two arrays: bit for bit when digits is None."""
    if a.shape != b.shape or a.dtype != b.dtype:
        return False, None
    if digits is None:
        return a.tobytes() == b.tobytes(), None
    scale, diff = float(np.abs(a).max(initial=0.0)), float(np.abs(a - b).max(initial=0.0))
    found = float("inf") if diff == 0.0 else (-np.log10(diff / scale) if scale > 0.0 else 0.0)
    return bool(diff <= 10.0 ** -digits * scale), found


def compare(entry_a, entry_b):
    """The check of two stored entries (directories) of one SMP. Returns {verdict EQUAL |
    DIFFERENT, read: the parts read, hosts, failures: [why], digits: {array: digits found}}."""
    E, A = [], []
    for d in (entry_a, entry_b):
        with open(os.path.join(d, "entry.json")) as f:
            E.append(json.load(f))
        with np.load(os.path.join(d, "entry.npz")) as z:
            A.append({k: z[k] for k in z.files})
    fails, found = [], {}
    for key in ("key", "state", "K"):
        if E[0][key] != E[1][key]:
            fails.append("%s: %r against %r" % (key, E[0][key], E[1][key]))
    hosts, key_fails = [host_of(e) for e in E], list(fails)
    read = ["arrays"]
    if hosts[0] == hosts[1] and None not in hosts[0]:  # one platform string, one CPU model
        read.insert(0, "mesh_sha256")
        m = [e["recorded"].get("mesh_sha256") or {} for e in E]
        if not m[0] or m[0] != m[1]:
            fails.append("mesh_sha256: the legs' meshes differ on one platform")
    if sorted(A[0]) != sorted(A[1]):
        fails.append("arrays: %s against %s" % (sorted(A[0]), sorted(A[1])))
    for name in sorted(set(A[0]) & set(A[1])):
        try:
            bar = digits_bar(name)
        except ValueError:  # an array with no bar yet (a version-2 cell array): DIFFERENT by name, never raised
            found[name] = agree(A[0][name], A[1][name], 0)[1]
            fails.append("no bar: %s" % name)
            continue
        ok, found[name] = agree(A[0][name], A[1][name], bar)
        if not ok:
            fails.append("%s: %s" % (name, "not bit for bit" if bar is None else "below %d digits" % bar))
    tri = [leg_triangles(d) for d in (entry_a, entry_b)] if hosts[0][0] != hosts[1][0] and not key_fails else [{}, {}]
    moved = [] if None in tri else sorted(k for k in set(tri[0]) | set(tri[1]) if tri[0].get(k) != tri[1].get(k))   # R164 (b);
    # R165 (3) m6: a leg reads moved only where both entries hold the build record
    if moved:                              # two platforms, a leg of another element count: the host's, never the build's
        return dict(verdict="HOST-MESH", read=read, hosts=[list(h) for h in hosts], failures=[], host_mesh=moved,
                    information=fails, digits=found)
    return dict(
        verdict="DIFFERENT" if fails else "EQUAL",
        read=read,
        hosts=[list(h) for h in hosts],
        failures=fails,
        digits=found,
    )
