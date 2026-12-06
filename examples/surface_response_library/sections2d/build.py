# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The build of one 2D section model: an SMP -> its thick legs at the corner levels (and the
thin leg), the drive set, Palace's response matrices, the convergence record, the served Q
under the library's one limit form, the stamps, with no hand step.

A leg that fails is a NOT BUILT cause from the closed list CAUSES, never repaired: MESHER
(the mesher raised), GATE-Gn (a gate failed), SOLVE (Palace failed), SIGNAL-TWICE (a run
ended by a signal twice: one re-run, ruling P10AE-R11 (c)), LIMIT (a run past its time cap),
CONVERGENCE (S2.12's record refused on SA or MS), PROFILE (a profile the builder does not
draw, or one its SMP's films and gaps cannot hold: W-P10a-15), WALL (a dielectric step,
until its comparison passes). A run that ends with a return code other than 0 having written
no Palace record is the vehicle's cause LAUNCH (palace_run.Launch; not a NOT BUILT cause):
the build ends at once with status NOT-RUN, writes no build.npz and is made again by the
run harness. A failed gate or a refused record takes THE ONE AUTOMATIC
RETRY: every leg rebuilt with the corner levels and the near-edge growth halved. The build
writes a WORK DIRECTORY (smp.json, build-record.json, build.npz, the traces), never a
library entry. Units: Q in J of a 1-um slice (Lc = 1 um).
"""

import argparse
import hashlib
import json
import os
import platform
import shutil
import time
from dataclasses import dataclass, field, replace

import numpy as np

from limit import convergence as LC
from limit import check as LK
from limit import exponents as LE
from limit import forms as LF
from limit import stamps as LS
from limit.profile import INTERFACE_TYPES, Drawn, ProfileRefused
from devcut import cellread, cellref
from devcut import recipe as DR
from devcut.recipe import MODE_COUNT   # P10BC-R85 (3): the one mode count of every stored model, 3D and sections

from . import axisym as AX
from . import config2d as CF
from . import drive as DV
from . import gates2d as GT
from . import mesh2d as MH
from . import palace_run as PR
from . import smp as S

CAUSES = (
    "MESHER",
    "GATE-Gn",
    "SOLVE",
    "SIGNAL-TWICE",
    "LIMIT",
    "CONVERGENCE",
    "PROFILE",
    "WALL",
    "CHECK-ROWS",
)
LAUNCH = "LAUNCH"  # B3 (SS-R3): the vehicle's cause, NOT a NOT BUILT cause: the build ends NOT-RUN
NOT_RUN = "NOT-RUN"  # the status of such a build: no build.npz; the entry writer refuses it


def cause_of(cause):
    """The closed list's name of a cause: GATE-G1 .. GATE-G8 are GATE-Gn."""
    name = "GATE-Gn" if cause.startswith("GATE-G") else cause
    if name not in CAUSES:
        raise ValueError("not a NOT BUILT cause: %r" % cause)
    return name


DRAWN = Drawn("sections2d", sloped_wall=True, top_rounding=True, bottom_rounding=True)
LEVELS_UM = (0.002, 0.001)  # the corner levels of record (h, h / 2)
CHECK_FILES = ("check.csv", "check2.csv")  # Palace's Index 1, 2 (F4); the rows from Index 3
CHECK_SUFFIX = "#check"  # a solve's matrix name + this: its CHECK and CHECK2 rows
ORDER = 4
DEVICE_SPACING_UM = 0.005


@dataclass
class Palace:
    """How Palace runs: the binary, its launcher's argv up to the rank count (the launch form,
    B7), an optional library directory, the ranks, the time cap of one run (s) and the image
    the binary runs from (B5: 'NAME:SHA256'; None outside an image). The last two are recorded."""

    binary: str
    launcher: tuple = PR.LAUNCHER
    lib: str = None
    nproc: int = 4
    timeout_s: float = 3600.0
    image: str = None


@dataclass
class Recipe:
    """The library's choices stamped on the entry: the limit form and its levels (coarse to
    fine, each the half of the one before), the thin-leg option, the convergence bar, the
    family tail (FAMILY-TAIL only), the order, the mode count (None: THE ONE COUNT, devcut.recipe.MODE_COUNT: P10BC-R85
    (3); S1.60's sentence decides nothing)."""

    limit_form: str = "THEORY"
    levels_um: tuple = LEVELS_UM
    thin_leg: str = "meshed"
    eps_conv: float = LC.EPS_CONV
    family: object = None
    order: int = ORDER
    K: int = None
    keep_mesh: bool = False
    devices: list = field(default_factory=list)
    wall_served: bool = None  # None: smp.WALL_SECTIONS_SERVED; True: a measurement (N1)
    entry_version: int = DR.ENTRY_VERSION  # the page's F6: 2 keys the thick legs at order p (page 7e's F8; CONTRACT-B2)


def write_sources(smp, kn, lift, Z, tdir, devices=()):
    """The DataFiles in Palace's Index order: CHECK and CHECK2 (F4 as SCH-R49 rules it: the
    combination of the stored rows by drive.check_weights, their metal held at 1 V the lift
    groups each weighs 1), then the lifts (sorted group id), the modes, and their manifest
    (drive.TRACE_MANIFEST, B4: the proof's); then one source per
    device drive (a comparison, not part of the model). Returns [(path, group(s) at 1 V or
    None)]."""
    os.makedirs(tdir, exist_ok=True)
    pl = (lambda xy: AX.place_xy(smp, xy)) if AX.curved(smp) else None
    perm, order = DV.stored_rows(smp, lift, Z.shape[1]), DV.group_order(smp)
    rows = [lift[g] for g in sorted(lift)] + [Z[:, j] for j in range(Z.shape[1])]
    C, src = DV.check_weights(len(lift), Z.shape[1]), []
    for k, name in enumerate(CHECK_FILES):
        p = os.path.join(tdir, name)
        DV.write_trace(p, kn, DV.check_trace(C[k], [rows[i] for i in perm]), pl)
        held = [order[1 + j] for j in range(len(lift)) if C[k, j] == 1.0]
        src.append((p, held or None))
    for gr in sorted(lift):
        p = os.path.join(tdir, "lift%02d.csv" % gr)
        DV.write_trace(p, kn, lift[gr], pl)
        src.append((p, gr))
    for j in range(Z.shape[1]):
        p = os.path.join(tdir, "mode%03d.csv" % j)
        DV.write_trace(p, kn, Z[:, j], pl)
        src.append((p, None))
    DV.write_trace_manifest(tdir, [os.path.basename(p) for p, _ in src])  # B4: the model's traces
    for k, device in enumerate(devices):
        src.append(device_source(smp, device, os.path.join(tdir, "device%03d.csv" % k)))
    return src


def device_source(smp, device, path):
    """A device drive in the reference gauge: the trace (g - V_ref) / s with the groups at
    V_k - V_ref = s held at 1 V (every offset 0 or one common s: one terminal)."""
    V, vref = device["V"], device["V"][smp["reference"]]
    offs = {gr: V[gr] - vref for gr in V if abs(V[gr] - vref) > 1e-12}
    sgn = sorted(set(round(v, 12) for v in offs.values()))
    if len(sgn) > 1:
        raise S.SMPError(
            "the device drive holds groups at two offsets %s: not one source" % sgn
        )
    s = sgn[0] if sgn else 1.0
    n = int(np.ceil(8 * smp["a"] / DEVICE_SPACING_UM))
    xy = DV.perimeter_xy(smp["a"], np.arange(n) * 8 * smp["a"] / n)
    pl = (lambda q: AX.place_xy(smp, q)) if AX.curved(smp) else None
    DV.write_trace(path, {"xy": xy}, (np.asarray(device["fun"](xy), float) - vref) / s, pl)
    return path, (sorted(offs) or None)


QUADRATURE_2D = "mfem-tri-order6"   # F8 (3): the rule a sub-triangle at p = 4 (order 2p - 2; recorded, not compared)


def section_sites(smp):
    """THE SITES OF THE 2D KEY (P7-R57, SCH-R55; CONTRACT-B2 2): every metal end of the own sheet inside the box (|x| < a) at
    its plane y = 0 in the section frame (um), the owned end (x = 0) slot 0, the others slots 1.. by increasing x."""
    a = float(smp["a"])
    ends = sorted({float(x) for iv in smp["own"] for x in iv[:2] if -a < x < a and x != 0.0})
    return [[0.0, 0.0, 0]] + [[x, 0.0, k] for k, x in enumerate(ends, start=1)]


def section_films(smp):
    """the metal of a section (the film removed from the reference, F8 (1)): the own sheet's intervals x [0, t], the facing
    sheet's x [g - t, g] (the profile of record: vertical, unrounded ends), as devcut.cellref's rectangles."""
    t, out = float(smp["profile"]["t"]), [(None, [iv[0], 0.0], [iv[1], float(smp["profile"]["t"])]) for iv in smp["own"]]
    fac = smp.get("facing")
    return out + ([(None, [iv[0], fac["g"] - t], [iv[1], fac["g"]]) for iv in fac["intervals"]] if fac else [])


def cell_key(smp, recipe):
    """the 2D CellMatrix key of a version-2 build's keyed legs ({Radius, Sites, OwnedSlots [0]}), or (None, why): version 1,
    or the gate G-CELL (the owned site's R-disk outside the box, a curved section's box clipped at the axis: no key, no
    array). A curved section's sites are written in its leg's (r, z) half-plane (axisym.place_xy; MINORS-OWED 57)."""
    if recipe.entry_version != 2:
        return None, None
    sites, a, R, (lo, hi) = section_sites(smp), float(smp["a"]), float(smp["R"]), S.box_x(smp)
    if not cellref.gate_2d([q[:2] for q in sites], [q[2] for q in sites], 0, R, [lo, -a], [hi, a]):
        return None, "G-CELL"
    at = AX.place_xy(smp, [q[:2] for q in sites]).tolist() if AX.curved(smp) else [q[:2] for q in sites]
    return {"Radius": R, "Sites": [[float("%.9f" % p[0]), float("%.9f" % p[1]), q[2]] for p, q in zip(at, sites)],
            "OwnedSlots": [0]}, None


def leg_tag(kind, h, order=ORDER):
    tag = "%s-%gnm" % (kind, round(h * 1000, 6))
    return tag if order == ORDER else "%s-p%d" % (tag, order)


def mesh_leg(smp, kn, kind, h, out, growth):
    """Mesh and gate one leg: (its record, the mesher's record, the mesh path or None)."""
    tag = leg_tag(kind, h)
    msh = os.path.join(out, tag + ".msh")
    r = {"tag": tag, "kind": kind, "h_um": h, "growth": growth}
    t0 = time.time()
    mk = AX.make_mesh if AX.curved(smp) else MH.make_mesh
    try:
        mrec, data = mk(smp, kind, h, kn, msh, growth=growth)
    except Exception as e:  # a mesher failure is a cause, never repaired
        r.update(
            status="NOT BUILT", cause="MESHER", detail=str(e)[:200], mesh_s=time.time() - t0
        )
        return r, None, None
    r["mesh_s"] = time.time() - t0
    r["gates"], r["mesh_class"], ok = GT.gates(smp, data, kind)
    r["triangles"], r["attributes"] = int(len(data["tri"])), mrec["attributes"]
    with open(msh, "rb") as f:
        r["mesh_sha256"] = hashlib.sha256(f.read()).hexdigest()
    if not ok:
        failed = GT.causes(r["gates"])
        r.update(status="NOT BUILT", cause=failed[0], detail=", ".join(failed))
        os.remove(msh)
        return r, mrec, None
    r["status"] = "MESHED"
    return r, mrec, msh


def run_once(cfgp, palace, log):
    rc, wall, gb = PR.run(
        cfgp,
        palace.binary,
        palace.nproc,
        palace.launcher,
        palace.lib,
        log,
        palace.timeout_s,
    )
    return rc, wall, gb, wall >= palace.timeout_s


def run_leg(cfgp, out, tag, palace):
    """Palace on one configuration; a run ended by a signal is re-run once (P10AE-R11 (c)).
    A run that did not start Palace (palace_run.Launch) is LAUNCH at once, never re-run.
    Returns (its record, the cause or None)."""
    r = {}
    try:
        rc, wall, gb, capped = run_once(cfgp, palace, tag + ".log")
        if not capped and PR.ended_by_signal(rc):
            os.replace(os.path.join(out, tag + ".log"), os.path.join(out, tag + ".signal.log"))
            r["signal_end"] = {"rc": rc, "palace_s": wall}
            shutil.rmtree(os.path.join(out, "post-" + tag), ignore_errors=True)
            rc, wall2, gb, capped = run_once(cfgp, palace, tag + ".log")
            wall += wall2
    except PR.Launch as err:  # B3: the vehicle's cause; the build ends NOT-RUN
        r.update(palace_rc=err.rc, palace_s=err.wall_s, nproc=palace.nproc, launch=str(err))
        return r, LAUNCH
    r.update(palace_rc=rc, palace_s=wall, palace_peak_gb=gb, nproc=palace.nproc)
    if capped:
        return r, "LIMIT"
    if PR.ended_by_signal(rc):
        return r, "SIGNAL-TWICE"  # a first signal was re-run above
    return r, (None if rc == 0 else "SOLVE")


def solve_leg(smp, mrec, msh, src, out, palace, kind, h, order, cell=None):
    """One solve of a meshed leg at one order: (its record, its matrices or None); CELL: the cut-cell key (cell_key)."""
    tag = leg_tag(kind, h, order)
    cfgp, post = os.path.join(out, tag + ".json"), os.path.join(out, "post-" + tag)
    cfg = CF.config(smp, mrec, msh, src, post, order=order)
    if cell is not None:   # page 7e's F8 (the ecell CONTRACT s8): the owned site's cell over every source
        cfg["Solver"]["Electrostatic"]["CellMatrix"] = cell
    CF.write(cfgp, AX.configure(cfg) if AX.curved(smp) else cfg)
    r, cause = run_leg(cfgp, out, tag, palace)
    r.update(tag=tag, order=order, entries=[list(e) for e in CF.dielectric_entries(mrec)])
    mats = None
    if cause is None:
        try:
            mats = read_leg(post, len(src), r["entries"])
            mats = AX.per_length(smp, mats) if AX.curved(smp) else mats
        except Exception as e:  # an unreadable output is a failed solve
            cause, r["detail"] = "SOLVE", str(e)[:200]
    if cause is not None:
        r.update(status=NOT_RUN if cause == LAUNCH else "NOT BUILT", cause=cause)
        logs = [os.path.basename(cfgp), tag + ".log", tag + ".signal.log"]
        r["records"] = [n for n in logs if os.path.exists(os.path.join(out, n))]
        return r, None
    r["status"] = "BUILT"
    r["records"] = keep_records(post) + [os.path.basename(cfgp), tag + ".log"]
    return r, mats


RECORD_FILES = ("surface-response-matrix.csv", "domain-response-matrix.csv", "palace.json", cellread.MATRIX, cellread.VOLUME)


def keep_records(post):
    """Keep the solve's record files (the schema page's I2: the response matrices and
    Palace's own record), relative to the work directory; every other output is removed."""
    kept = []
    for name in sorted(os.listdir(post)):
        path = os.path.join(post, name)
        if name in RECORD_FILES:
            kept.append(os.path.join(os.path.basename(post), name))
        elif os.path.isdir(path):
            shutil.rmtree(path)
        else:
            os.remove(path)
    return kept


def read_leg(post, n, entries):
    """{"D": the domain matrix, type: Q of the own owned cell, "<type>_<sheet>_<owned>": the
    others} of one solve over its n sources, each over the basis and device drives (Palace's
    Index 3 on), and beside each "<name>" + CHECK_SUFFIX its rows of CHECK and CHECK2 (Index
    1, 2) over every source: the checks' own energies at columns 0, 1, the cross terms
    after."""
    Q = PR.read_matrix(
        os.path.join(post, "surface-response-matrix.csv"), "Q_total_ij (J)", n
    )
    D = PR.read_matrix(
        os.path.join(post, "domain-response-matrix.csv"), "Q_ij (J)", n, key=()
    )
    full = {"D": D[()]}
    for idx, _, ty, sheet, owned in entries:
        full[ty if (sheet == "own" and owned) else "%s_%s_%d" % (ty, sheet, owned)] = Q[
            (idx,)
        ]
    nc, mats = len(CHECK_FILES), {}
    for name, M in full.items():
        mats[name], mats[name + CHECK_SUFFIX] = M[nc:, nc:], M[:nc, :]
    return mats


def build_legs(smp, kn, src, levels, growth, out, recipe, palace, cell=None):
    """Every leg of one attempt, stopping at the first that fails: the thick legs at each
    level (order p; orders p - 1 and p + 1 too at the finest, the convergence record's),
    then the thin leg at the coarsest level (solved only under thin_leg "solved"). Returns
    (the leg records, {(kind, h, order): matrices}, the first cause or None)."""
    p = recipe.order
    todo = [("thick", h, [p] + ([p - 1, p + 1] if h == levels[-1] else [])) for h in levels]
    todo.append(("thin", levels[0], [p] if recipe.thin_leg == "solved" else []))
    legs, mats = [], {}
    for kind, h, orders in todo:
        r, mrec, msh = mesh_leg(smp, kn, kind, h, out, growth)
        legs.append(r)
        if r["status"] == "NOT BUILT":
            return legs, mats, r["cause"]
        r["solves"] = []
        for order in orders:
            keyed = cell is not None and kind == "thick" and order == p and (DR.CELL_KEY_LEVELS == "all" or h == levels[-1])
            sr, m = solve_leg(smp, mrec, msh, src, out, palace, kind, h, order, cell if keyed else None)
            r["solves"].append(sr)
            if m is None:
                r.update(status=sr["status"], cause=sr["cause"])
                if not recipe.keep_mesh:
                    os.remove(msh)
                return legs, mats, sr["cause"]
            mats[(kind, h, order)] = m
        r["status"] = "BUILT" if orders else "MESHED"
        if not recipe.keep_mesh:
            os.remove(msh)
    return legs, mats, None


def built_levels(recipe):
    """The corner levels a section builds: the stamped ones (coarse to fine), and the level
    2 h before a single stamped level h, since the record's h / 2 step needs a pair."""
    levels = LF.check_levels(recipe.limit_form, recipe.levels_um)
    return [2.0 * levels[0]] + levels if len(levels) == 1 else levels


def diag(mats, key, nd):
    """{type: the basis drives' energies at one solve (Q's diagonal over nd drives)}."""
    return {t: np.diag(mats[key][t][:nd, :nd]).copy() for t in INTERFACE_TYPES}


def convergence_record(mats, levels, order, nd, eps_conv):
    """S2.12's record: orders p - 1, p, p + 1 at the finest level and p at the next one."""
    fine, coarse = levels[-1], levels[-2]
    keys = [("thick", fine, order - 1), ("thick", fine, order), ("thick", fine, order + 1)]
    keys.append(("thick", coarse, order))
    e = [diag(mats, k, nd) for k in keys]
    energies = {t: [x[t] for x in e] for t in INTERFACE_TYPES}
    return LC.model_record(energies, order, fine, coarse, eps_conv)


def third_level_check(proc, mats, levels, order, nd):
    """S2.7's third-level check on the three stamped levels (limit.check, the 2D bars) of
    the basis drives' energies; MA's by the two-term form of the profile's two lines
    (NL-R8 (b), limit.exponents.two_term_rates): REPORTED, it fails nothing."""
    e = [diag(mats, ("thick", h, order), nd) for h in levels]
    energies = {t: [x[t] for x in e] for t in INTERFACE_TYPES}
    return LK.check_model(
        "2D", energies, LE.exponents(proc), two_term=LE.two_term_rates(proc)
    )


def serve_and_stamp(proc, mats, stamped, recipe, conv, nd, builder):
    """(the served Q per type under the library's form, the check or None, the stamps)."""
    rates, p = LE.exponents(proc), recipe.order
    q = {
        h: {t: mats[("thick", h, p)][t][:nd, :nd] for t in INTERFACE_TYPES} for h in stamped
    }
    served = LF.serve(recipe.limit_form, stamped, q, rates, recipe.family)
    nc, x = len(CHECK_FILES), CHECK_SUFFIX  # the checks' rows at the same form (F4: linear)
    qc = {
        h: {t: mats[("thick", h, p)][t + x][:, : nc + nd] for t in INTERFACE_TYPES}
        for h in stamped
    }
    served.update(
        {
            t + x: v
            for t, v in LF.serve(
                recipe.limit_form, stamped, qc, rates, recipe.family
            ).items()
        }
    )
    chk = None
    if recipe.limit_form == "THEORY+CHECK":
        chk = third_level_check(proc, mats, stamped, p, nd)
    stamps = LS.entry_stamps(
        proc,
        limit_form=recipe.limit_form,
        levels_um=stamped,
        rates=LE.type_rates(proc),
        convergence=conv,
        check=chk,
        thin_leg=recipe.thin_leg,
        builder=builder,
    )
    return served, chk, stamps


def tool_versions():
    """The tools the mesh bytes and values depend on (recorded, never compared)."""
    import gmsh
    import scipy

    return {
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "gmsh": gmsh.__version__,
    }


def drive_set(smp, out, recipe):
    """The knots, lifts and modes of the SMP, written as DataFiles (kn, lift, Z, w, src)."""
    kn = DV.knots(smp)
    lift = DV.lifts(kn, smp)
    Z, w = DV.modes(kn, MODE_COUNT if recipe.K is None else recipe.K)
    src = write_sources(smp, kn, lift, Z, os.path.join(out, "traces"), recipe.devices)
    return kn, lift, Z, w, src


def palace_identity(palace, out):
    """T2 (recorded, never compared): the Palace binary that ran, the sha256 of its file
    (null when the name is no file: a path inside an image), the GitTag of the build's first
    palace.json, the image it ran from (B5: {name, sha256} or null), the launch form (B7)
    and the CPU model of the host (B6: /proc/cpuinfo's CPU part)."""
    path = shutil.which(palace.binary) or palace.binary
    sha = None
    if os.path.isfile(path):
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for block in iter(lambda: f.read(1 << 20), b""):
                h.update(block)
        sha = h.hexdigest()
    tag = None
    for d, subs, files in sorted(os.walk(out)):
        if "palace.json" in files:
            with open(os.path.join(d, "palace.json")) as f:
                tag = json.load(f).get("GitTag")
            break
    return {"binary": palace.binary, "sha256": sha, "GitTag": tag, "image": image_stamp(palace.image),
            "launcher": " ".join(palace.launcher), "cpu_part": cpu_part()}


def image_stamp(text):
    """B5: 'NAME:SHA256' as {name, sha256} (None: no image); anything else a ValueError."""
    if text is None:
        return None
    name, _, sha = str(text).rpartition(":")
    if not name or len(sha) != 64 or any(c not in "0123456789abcdef" for c in sha):
        raise ValueError("IMAGE: %r is not NAME:SHA256 (64 lower-case hex digits)" % (text,))
    return {"name": name, "sha256": sha}


def cpu_part(path="/proc/cpuinfo"):
    """B6: the host's CPU model, /proc/cpuinfo's first 'CPU part' (an Arm core's part number:
    0xd40 Neoverse V1, 0xd4f Neoverse V2), or None where it names none."""
    try:
        with open(path) as f:
            for line in f:
                key, _, value = line.partition(":")
                if key.strip() == "CPU part":
                    return value.strip()
    except OSError:
        pass
    return None


def refusal(smp, wall_served=None):
    """None if this builder builds the SMP, else (cause, reason): PROFILE, WALL (a step it
    does not serve yet, or cannot draw: mesh2d.wall_misfit). A curved section (kappa) is
    built through axisym.py's mesher, configuration and scale."""
    try:
        S.buildable(smp, DRAWN, wall_served)
    except (ProfileRefused, S.WallRefused) as e:
        return e.cause, e.reason
    why = MH.profile_misfit(smp)
    if why is not None:
        return "PROFILE", why
    why = MH.wall_misfit(smp)
    return None if why is None else (S.WALL, why)


def run_attempts(smp, out, kn, src, recipe, palace, nd, cell=None):
    """The build and its one automatic retry (a failed gate or a refused record): every leg
    rebuilt with the corner levels and the near-edge growth halved. Returns (the attempts,
    the cause or None, the last attempt's matrices, built levels, stamped levels)."""
    levels, stamped, growth = built_levels(recipe), list(recipe.levels_um), MH.GROWTH
    attempts = []
    for attempt in (0, 1):
        adir = out if attempt == 0 else os.path.join(out, "retry")
        os.makedirs(adir, exist_ok=True)
        legs, mats, cause = build_legs(smp, kn, src, levels, growth, adir, recipe, palace, cell)
        a = {"attempt": attempt, "levels_um": levels, "growth": growth, "legs": legs}
        attempts.append(a)
        if cause is None:
            a["convergence"] = convergence_record(
                mats, levels, recipe.order, nd, recipe.eps_conv
            )
            state, cause = LC.decide(a["convergence"], attempt)
            if state == "BUILT":
                return attempts, None, mats, levels, stamped
        if attempt == 1 or not (cause is None or cause.startswith("GATE-")):
            return attempts, cause, mats, levels, stamped
        levels, stamped = LC.retry_levels(levels), LC.retry_levels(stamped)
        growth = growth / 2.0


def build_K(station, K=None):
    """The wall modes a build takes (P10BC-R42): the recipe's K where given, else the station
    record's K where it is above the builder's own (the one count), else the one count."""
    if K is not None:
        return K
    return int(station["K"]) if station is not None and station["K"] > MODE_COUNT else MODE_COUNT


def build(smp, out, recipe=None, palace=None, station=None):
    """Build one section model into the work directory out; returns its build record.
    station: the representative station's record (stations.record; P10AE-R32): where its K
    is above the builder's own (the one count), the build takes the larger (P10BC-R42)."""
    recipe = recipe or Recipe()
    if recipe.K is None and build_K(station) != MODE_COUNT:
        recipe = replace(recipe, K=build_K(station))
    out = os.path.abspath(out)
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    with open(os.path.join(out, "smp.json"), "w") as f:
        json.dump(smp, f, indent=1, sort_keys=True)
    rec = {"sha": S.sha(smp), "smp_version": smp["version"], "states": S.states(smp)}
    rec.update(status="NOT BUILT", causes=[], tool_versions=tool_versions())
    rec["build_frame"] = "the own sheet's substrate drawn at y < 0"  # a fact, not the side
    if station is not None:
        rec["station"] = dict(station)
    refused = refusal(smp, recipe.wall_served)
    rows = len(smp["groups"]) - 1 + (MODE_COUNT if recipe.K is None else recipe.K)
    if refused is None and rows > DV.CHECK_ROWS_MAX:  # F4's precondition (SCH-R47)
        refused = ("CHECK-ROWS", "%d basis rows: above %d" % (rows, DV.CHECK_ROWS_MAX))
    if refused is not None:
        rec.update(causes=[refused[0]], detail=refused[1])
        return write_record(out, rec, t0)
    kn, lift, Z, w, src = drive_set(smp, out, recipe)
    nd = len(lift) + Z.shape[1]
    rec.update(K=int(Z.shape[1]), n_lift=len(lift), lift_groups=sorted(lift))
    rec.update(n_knots=len(kn["s"]), n_sources=len(src), n_devices=len(recipe.devices))
    key, why = cell_key(smp, recipe)
    attempts, cause, mats, levels, stamped = run_attempts(
        smp, out, kn, src, recipe, palace, nd, key
    )
    rec["attempts"] = attempts
    rec.update(palace=palace_identity(palace, out), platform=platform.platform())
    arr = {"s": kn["s"], "xy": kn["xy"], "group": kn["group"], "Z": Z, "w": w}
    arr["L"] = (
        np.stack([lift[g] for g in sorted(lift)], 1)
        if lift
        else np.zeros((len(kn["s"]), 0))
    )
    if cause == LAUNCH:  # B3: Palace did not run: NOT-RUN, no arrays, nothing to store
        rec.update(status=NOT_RUN, causes=[LAUNCH])
        return write_record(out, rec, t0)
    if cause is not None:
        cause_of(cause)  # a cause of the closed list, or a ValueError
        rec["causes"] = [cause]
        return write_record(out, rec, t0, arr)
    builder = {"Sha": rec["sha"], "SmpVersion": smp["version"], "States": rec["states"]}
    served, chk, rec["stamps"] = serve_and_stamp(
        S.process(smp), mats, stamped, recipe, attempts[-1]["convergence"], nd, builder
    )
    if chk is not None:  # the check's whole record (MA's two-term bias) in records/convergence.json
        attempts[-1]["convergence"]["third_level_check"] = chk
    rec.update(status="BUILT", levels_um=levels, stamped_levels_um=stamped)
    fill_arrays(arr, mats, served, nd)
    if recipe.entry_version == 2 and key is not None:   # page 7e's F8: the finest leg's cell (CONTRACT-B2 3)
        carr, rec["cell"] = cell_arrays(smp, key, attempts, levels, out, recipe.order, nd, len(src))
        arr.update(carr)
    elif recipe.entry_version == 2:                    # the gate G-CELL: a version-2 entry with no array
        rec["cell"] = {"entry_version": 2, "gate": why,
                       "why": why}
    if recipe.devices:
        rec["devices"] = device_values(kn, lift, Z, smp, recipe.devices, mats, levels, nd)
    return write_record(out, rec, t0, arr)


# P10BC-R96 Q3, R109 (MINORS-OWED 71): the section condition (a claim's ends at least R from every out-of-plane edge) is the
# device side's; the cell record names its basis: the plan's reach K6 (2.414 R; CONTRACT-B2, note (a3))
SECTION_CONDITION = {"owner": "the device side (part B)", "basis": "the plan's reach K6", "reach_R": 2.414}


def cell_arrays(smp, key, attempts, levels, out, order, nd, n_src):
    """THE CELL OF A VERSION-2 SECTION (F8; E11: ONE leg, the thick leg of the finest level at order p): {name: array} in the
    build's row order (store.entry_arrays permutes D and DX as Q), and the record: each keyed level's VC, VM, DC, DB, the
    reference VR, MR (devcut.cellref on every site, the films removed, the 2D box) and the routine's GitTag."""
    adir = out if len(attempts) == 1 else os.path.join(out, "retry")
    posts = [(h, os.path.join(adir, "post-" + leg_tag("thick", h, order))) for h in levels
             if DR.CELL_KEY_LEVELS == "all" or h == levels[-1]]
    curved = AX.curved(smp)
    got = [(h, cellread.read_leg_cells(p, nd, n_src, [0], 2, curved)) for h, p in posts]
    if curved:   # MINORS-OWED 57, P10BC-R104: the whole revolution's arrays in a straight section's per-um form
        got = [(h, AX.per_length_cells(smp, c)) for h, c in got]
    a, R, sites, (lo, hi) = float(smp["a"]), float(smp["R"]), key["Sites"], S.box_x(smp)
    xy = AX.section_xy(smp, [q[:2] for q in sites]).tolist() if curved else [q[:2] for q in sites]   # the SMP's frame
    VR, MR, cut = cellref.reference_2d(xy, [q[2] for q in sites], 0, R, [lo, -a], [hi, a], section_films(smp),
                                       **({"kappa": float(smp["kappa"])} if curved else {}))
    one, EC = got[-1][1]["slots"][0], got[-1][1]["EC"]
    arr = {"cell-%s" % k: np.asarray(one[k], float) for k in ("D", "DC", "DX", "DB", "VC", "VM")}
    arr.update({"cell-VR": VR, "cell-MR": MR + 0.0, "cell-EC": EC})
    with open(os.path.join(posts[-1][1], "palace.json")) as f:
        tag = json.load(f).get("GitTag")
    if not isinstance(tag, str):
        raise cellread.CellLegRefused("%s/palace.json holds no GitTag" % posts[-1][1])
    levels_rec = [{"level_um": h, "leg": leg_tag("thick", h, order), "stored": h == posts[-1][0], "EC": c["EC"].tolist(),
                   "VC": float(c["slots"][0]["VC"][0]),
                   "VM": c["slots"][0]["VM"].tolist(), "DC": c["slots"][0]["DC"].tolist(), "DB": c["slots"][0]["DB"].tolist()}
                  for h, c in got]
    if len(got) > 1:   # SCH-R52: the signed change of DC from the next coarser level over EC (information)
        levels_rec[-1]["dDC_over_EC"] = ((one["DC"] - got[-2][1]["slots"][0]["DC"]) / EC).tolist()
    return arr, {"entry_version": 2, "gate": "PASS", "routine_version": tag, "VR": float(VR[0]), "MR": MR.tolist(),
                 "lattice_undecided_um3": float(cut), "levels": levels_rec, "key": key,
                 "section_condition": dict(SECTION_CONDITION)}


def array_name(name, kind, h, order):
    lv = "%gnm" % round(h * 1000, 6)
    lv = lv if kind == "thick" else "thin-" + lv
    return "%s@%s" % (name, lv) if order == ORDER else "%s@%s-p%d" % (name, lv, order)


def fill_arrays(arr, mats, served, nd):
    """Every solve's matrices (named <matrix>@<level>[-p<order>]) and the served Q per type
    (<type>@served, over the nd basis drives)."""
    for (kind, h, order), m in mats.items():
        for k, v in m.items():
            arr[array_name(k, kind, h, order)] = v
    for t, q in served.items():
        arr["%s@served" % t] = q


def write_record(out, rec, t0, arr=None):
    """build-record.json (with the build's time and memory) and build.npz (uncompressed)."""
    solves = [
        sv
        for a in rec.get("attempts", [])
        for lg in a["legs"]
        for sv in lg.get("solves", [])
    ]
    legs = [lg for a in rec.get("attempts", []) for lg in a["legs"]]
    rec["wall_s"] = time.time() - t0
    rec["palace_s"] = sum(sv.get("palace_s", 0.0) for sv in solves)
    rec["core_s"] = sum(sv.get("palace_s", 0.0) * sv.get("nproc", 1) for sv in solves)
    rec["core_s"] += sum(lg.get("mesh_s", 0.0) for lg in legs)
    rec["peak_gb"] = max([sv.get("palace_peak_gb", 0.0) for sv in solves] + [0.0])
    if arr is not None:
        np.savez(os.path.join(out, "build.npz"), **arr)
    with open(os.path.join(out, "build-record.json"), "w") as f:
        json.dump(rec, f, indent=1, sort_keys=True)
    return rec


SLICE_M, EPS0 = 1e-6, 8.8541878128e-12


def device_values(kn, lift, Z, smp, devices, mats, levels, nd, rates=None):
    """Per device drive k (source nd + k), the owned energies per unit length in J / m /
    eps0: DIRECT (its own solve) and LIBRARY (a^T Q a, a its drive coefficients), per level
    and at the theory limit of the two finest (rates: the profile's exponents unless given),
    the library value also with the modes truncated to the first K' (nested)."""
    rates = rates or LE.exponents(S.process(smp))
    u, (h1, h2), out = 1.0 / (SLICE_M * EPS0), levels[-2:], []
    for k, dev in enumerate(devices):
        c = DV.l2_project(kn, dev["fun"])
        a = DV.drive_vector(kn, lift, Z, dev["V"], dev["V"][smp["reference"]], c)
        rec, j = {"drive": [float(x) for x in a]}, nd + k
        for ty, ex in rates.items():
            m = {h: mats[("thick", h, ORDER)][ty] for h in levels}
            d = {"direct": {}, "library": {}, "library_K": {}}
            for h in sorted(levels, reverse=True):
                d["direct"]["%gnm" % round(h * 1000, 6)] = float(m[h][j, j]) * u
                d["library"]["%gnm" % round(h * 1000, 6)] = (
                    float(a @ m[h][:nd, :nd] @ a) * u
                )
            d["direct"]["lim"] = float(LF.extrapolate(m[h1][j, j], m[h2][j, j], ex)) * u
            Ql = LF.extrapolate(m[h1][:nd, :nd], m[h2][:nd, :nd], ex)
            d["library"]["lim"] = float(a @ Ql @ a) * u
            for Kp in (10, 20, 40, 80, 160):
                if len(lift) + Kp <= nd:
                    at = a.copy()
                    at[len(lift) + Kp :] = 0.0
                    d["library_K"][str(Kp)] = float(at @ Ql @ at) * u
            rec[ty] = d
        out.append(rec)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="Build one 2D section model (sections2d).")
    ap.add_argument("smp_json", help="a canonical SMP (smp.json)")
    ap.add_argument("out", help="the build's work directory")
    ap.add_argument("--palace", required=True, help="the Palace executable")
    ap.add_argument("--palace-lib", default=None, help="put first on LD_LIBRARY_PATH")
    ap.add_argument(
        "--launcher", default=" ".join(PR.LAUNCHER), help="argv to the rank count"
    )
    ap.add_argument("--np", type=int, default=4)
    ap.add_argument("--image", default=None, help="NAME:SHA256 of the image the binary runs from (B5)")
    ap.add_argument(
        "--timeout", type=float, default=3600.0, help="the time cap of one run, s"
    )
    ap.add_argument("--form", default="THEORY", choices=LF.FORMS)
    ap.add_argument("--levels", default="0.002,0.001", help="um, coarse to fine")
    ap.add_argument("--thin", default="meshed", choices=LS.THIN_LEG_OPTIONS)
    ap.add_argument("--eps-conv", type=float, default=LC.EPS_CONV)
    ap.add_argument(
        "--K", type=int, default=None, help="wall modes (default: the one count, devcut.recipe.MODE_COUNT)"
    )
    ap.add_argument("--keep-mesh", action="store_true")
    ap.add_argument("--without-facing", action="store_true", help="drop the facing sheet")
    ap.add_argument("--entry-version", type=int, choices=(1, 2), default=DR.ENTRY_VERSION,
                    help="2: the thick legs keyed for F8's cell arrays (default the recipe's, P10BC-R142)")
    a = ap.parse_args(argv)
    with open(a.smp_json) as f:
        smp = S.read(json.load(f))
    smp = S.without_facing(smp) if a.without_facing else smp
    levels = tuple(float(x) for x in a.levels.split(","))
    recipe = Recipe(a.form, levels, a.thin, a.eps_conv, K=a.K, keep_mesh=a.keep_mesh, entry_version=a.entry_version)
    palace = Palace(a.palace, tuple(a.launcher.split()), a.palace_lib, a.np, a.timeout, a.image)
    image_stamp(a.image)  # a malformed stamp is refused before any leg
    rec = build(smp, a.out, recipe, palace)
    print(json.dumps({k: rec.get(k) for k in ("sha", "status", "causes", "K", "core_s")}))
    return 0 if rec["status"] == "BUILT" else 1


if __name__ == "__main__":
    raise SystemExit(main())
