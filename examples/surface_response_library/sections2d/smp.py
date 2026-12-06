# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""The section model problem (SMP): the input of the 2D section builder (spec S2.1).

Within |x| <= a along the in-plane normal through a station: the metal intervals of the
OWN sheet (y = 0) and of the FACING sheet (the other chip, y = g), each with its conductor's
kind (OWN, GROUND, OTHER) and potential group; profile, layers, substrate permittivity;
the owned cell. Frame: the own edge at x = 0, own metal on x > 0. canonical() gives the one
form of every reading (mirror, order and labels removed, 1-pm rounding); sha() names the
model and is made here only (ruling P10AE-R2). Version smp-2 adds kappa (the own edge's
signed curvature, 1/um, + convex: S1.20's, never the builder's) and walls (dielectric steps
in the ring D <= |x| < a), each written only when not default, so smp-1 keeps its sha.
"""

import hashlib
import json
import math

from limit.profile import MATCHING_RADIUS_UM, Layer, Process, Profile, one_process, refuse_undrawn

QUANTUM_UM = 1e-6  # coordinates rounded to 1 pm: far below t = 0.02 R and the film 0.1 um
R_UM = MATCHING_RADIUS_UM  # the profile's literal (P10BC-R134): the builders' one definition, limit.profile
A_R = 3.0  # the box half-width a = 3 R
D_R = 1.0 + math.sqrt(
    2.0
)  # S1.49: F / W / C / DIEL items within D = R + sqrt 2 R cut a claim
PROFILE = {"t": 0.1, "oe": 0.05, "angle_deg": 90.0, "r_top": 0.0, "r_bot": 0.0}
LAYERS = {"SA": [0.002, 4.0], "MS": [0.002, 11.45], "MA": [0.002, 10.0]}
EPS_SUB = 11.45
VERSION_1, VERSION_2 = "smp-1", "smp-2"
SHEETS = ("own", "facing")
CLIPPED_BOX = "CLIPPED-BOX"  # the named state of a curved section whose box holds the axis
WALL = (
    "WALL"  # the named state (and NOT BUILT cause) of a section holding a dielectric step
)
# THE ONE SWITCH of the wall section (P10AE-R4, R30, R34): N1' (the 2D wall section against
# the device's own cross-section at a near parallel rim, like for like) passed on two sites:
# a section whose every step lies in the NEAR RING (|x_w| < NEAR_RING_R R) is built and
# served; a step in the far ring (no site long enough to test it) is refused WALL at build,
# stored as the state WALL, skipped by the plan (wall_cause; a station: walls_served).
WALL_SECTIONS_SERVED = True
NEAR_RING_R = 2.7
# THE SECTION-VALIDITY BOUND (SPEC 0.98 S1.48: the taper cut's gamma_max; P10AE-R36): a
# section assumes that nothing in its box moves along the edge faster than |dx / ds| =
# GAMMA_MAX; a wall rim alike: a step is served only where every end's |rate| is at most it.
GAMMA_MAX = 0.071
WALL_RATE, WALL_NO_RATE = "WALL-RATE", "WALL-NO-RATE"  # the causes held by a rate
WALL_FACING, WALL_FLOOR = "WALL-FACING", "WALL-FLOOR"  # held (P10AE-R37; N1'', lane p10g:
# the facing step's site could not judge, both planted faults within the bar; no floor in
# any box of the producer's files; the rate band and a rim near D passed: served)


class SMPError(ValueError):
    """An input that is not a section of its own edge: never repaired."""


class WallRefused(ValueError):
    """A section holding a dielectric step, refused until its comparison passes (R4)."""

    cause = WALL

    def __init__(self, reason):
        super().__init__("WALL: " + reason)
        self.reason = reason


def qz(x):
    """x rounded to the quantum, as a plain float with a stable decimal form."""
    return float("%.6f" % (round(float(x) / QUANTUM_UM) * QUANTUM_UM)) + 0.0


def _sheet(ivs, a, flip):
    """One sheet's intervals [[x0, x1, label]]: mirrored if flip, clipped to [-a, a],
    rounded, merged where one label touches itself; two labels touching is not a layout."""
    out = []
    for x0, x1, lab in ivs:
        x0, x1 = (-float(x1), -float(x0)) if flip else (float(x0), float(x1))
        x0, x1 = qz(max(-a, min(x0, x1))), qz(min(a, max(x0, x1)))
        if x1 - x0 >= QUANTUM_UM:
            out.append([x0, x1, lab])
    out.sort(key=lambda v: (v[0], v[1]))
    merged = []
    for v in out:
        if merged and v[0] <= merged[-1][1]:
            if v[2] != merged[-1][2]:
                raise SMPError("two conductors touch at x = %g" % v[0])
            merged[-1][1] = max(merged[-1][1], v[1])
        else:
            merged.append(v)
    return merged


def owned_cell(own, a):
    """The cell between the midpoints to the nearest other own metal ends (None: open)."""
    ends = sorted({x for x0, x1, _ in own for x in (x0, x1) if -a < x < a and x != 0.0})
    left, right = [x for x in ends if x < 0], [x for x in ends if x > 0]
    return [qz(left[-1] / 2) if left else None, qz(right[0] / 2) if right else None]


def _walls(walls, a, R, flip, g):
    """The dielectric steps [[sheet, x_w, side, depth]] inside the box (side -1 | +1: the
    pocket at x < x_w | x > x_w; a depth beyond the floor clamped to it), and those beyond.
    g = None: no facing sheet in the box. A step within D of the own edge is no section."""
    inside, beyond = [], []
    for w in walls:
        sheet, x_w, side, depth = w
        if sheet not in SHEETS or side not in (-1, 1) or not float(depth) > 0.0:
            raise SMPError(
                "a wall is [own | facing, x_w, -1 | +1, depth > 0], got %r" % (w,)
            )
        x_w, side = qz(-float(x_w) if flip else float(x_w)), (
            -int(side) if flip else int(side)
        )
        if abs(x_w) < D_R * R:
            raise SMPError(
                "a dielectric step at x = %g lies within D of the edge (S1.49)" % x_w
            )
        if abs(x_w) >= a or (sheet == "facing" and g is None):
            beyond.append([sheet, x_w, side, qz(depth)])
            continue
        floor = a if sheet == "own" else a - g
        inside.append([sheet, x_w, side, qz(min(float(depth), floor))])
    return sorted(inside), beyond


def _facing_process(fac, prof, eps_sub, layers):
    """A facing sheet may state its own profile, eps_sub or layers (one it does not state is
    the own sheet's); a flip chip whose two chips differ is refused PROFILE (S2.8)."""
    if not fac or not any(k in fac for k in ("profile", "eps_sub", "layers")):
        return
    own = process({"profile": prof, "eps_sub": eps_sub, "layers": layers})
    other = process(
        {
            "profile": dict(prof, **fac.get("profile", {})),
            "eps_sub": float(fac.get("eps_sub", eps_sub)),
            "layers": dict(layers, **fac.get("layers", {})),
        }
    )
    one_process(own, other)


def _groups(labels, own_label, ground):
    """The potential groups numbered by first appearance (all ground one group), their
    kinds, and each label's group."""
    gid, kinds = {}, {}
    for lab in labels:
        key = "GROUND" if lab in ground else ("L", lab)
        if key not in gid:
            gid[key] = len(gid)
            kinds[gid[key]] = (
                "GROUND" if key == "GROUND" else ("OWN" if lab == own_label else "OTHER")
            )
    return gid, [{"id": i, "kind": kinds[i]} for i in range(len(gid))]


def canonical(raw):
    """The canonical SMP of a raw reading {own: [[x0, x1, label]], facing: {g, intervals} or
    None, own_label, ground: [labels], mirrored (own metal on x < 0), a, R, profile, layers,
    eps_sub, cell, kappa, walls, info}. Only kinds and groups of the labels are kept. R, the
    profile (its five keys), the layers (SA, MS, MA) and eps_sub have no default: the
    process is an input of the build (D2388): a reading without one is an SMPError naming
    it."""
    missing = [k for k in ("R", "profile", "layers", "eps_sub") if k not in raw]
    missing += ["profile." + k for k in PROFILE if k not in raw.get("profile", PROFILE)]
    missing += ["layers." + k for k in LAYERS if k not in raw.get("layers", LAYERS)]
    if missing:
        raise SMPError("the raw reading has no %s (no default)" % ", ".join(missing))
    R = float(raw["R"])
    # P10BC-R134, R139 F3: an R that is not the profile's literal is refused, never snapped by qz
    if R.hex() != MATCHING_RADIUS_UM.hex():
        raise SMPError(
            "MATCHING-RADIUS: the raw reading's R %r is not the profile's literal %r (bits)"
            % (raw["R"], MATCHING_RADIUS_UM)
        )
    a = qz(raw.get("a", A_R * R))
    flip = bool(raw.get("mirrored", False))
    own = _sheet(raw["own"], a, flip)
    fac = raw.get("facing")
    g = None if not fac else qz(fac["g"])
    prof = dict(raw["profile"])
    beyond = g is not None and g + prof["oe"] >= a
    far = _sheet(fac["intervals"], a, flip) if (g is not None and not beyond) else []
    layers = {k: list(map(float, v)) for k, v in raw["layers"].items()}
    eps_sub = float(raw["eps_sub"])
    _facing_process(fac, prof, eps_sub, layers)
    ol, ground = raw["own_label"], set(raw.get("ground", []))
    if not any(x0 == 0.0 and lab == ol for x0, _, lab in own):
        raise SMPError("no own-conductor interval starts at the own edge x = 0")
    gid, groups = _groups([v[2] for v in own] + [v[2] for v in far], ol, ground)
    grp = lambda lab: gid["GROUND" if lab in ground else ("L", lab)]
    kind = lambda lab: "OWN" if lab == ol else ("GROUND" if lab in ground else "OTHER")
    ref = gid["GROUND"] if "GROUND" in gid else grp(ol)
    cell = raw.get("cell") or owned_cell(own, a)
    out = {
        "version": VERSION_1,
        "R": qz(R),
        "a": a,
        "eps_sub": eps_sub,
        "profile": prof,
        "layers": layers,
        "own": [[x0, x1, kind(lab), grp(lab)] for x0, x1, lab in own],
        "facing": (
            None
            if (g is None or beyond)
            else {
                "g": g,
                "intervals": [[x0, x1, kind(lab), grp(lab)] for x0, x1, lab in far],
            }
        ),
        "groups": groups,
        "reference": ref,
        "cell": [None if c is None else qz(c) for c in cell],
    }
    g_in = None if out["facing"] is None else g
    walls, walls_beyond = _walls(raw.get("walls", []), a, R, flip, g_in)
    kappa = qz(raw.get("kappa", 0.0))
    if kappa != 0.0:
        out["kappa"] = kappa
    if walls:
        out["walls"] = walls
    if "kappa" in out or "walls" in out:
        out["version"] = VERSION_2
    info = dict(raw.get("info", {}), facing_beyond_wall=bool(beyond))
    info["label_groups"] = {str(v[2]): grp(v[2]) for v in own + far}
    if walls_beyond:
        info["walls_beyond"] = walls_beyond
    out["info"] = info
    return out


def identity(smp):
    """The SMP without its provenance (info): what decides the model."""
    return {k: v for k, v in smp.items() if k != "info"}


def dumps(smp):
    return json.dumps(identity(smp), sort_keys=True, separators=(",", ":"))


def sha(smp):
    """The model's name: the sha256 of the canonical JSON without its provenance."""
    return hashlib.sha256(dumps(smp).encode()).hexdigest()


REQUIRED = (
    "version",
    "R",
    "a",
    "eps_sub",
    "profile",
    "layers",
    "own",
    "facing",
    "groups",
    "reference",
    "cell",
)


def read(smp):
    """A stored SMP (smp-1 or smp-2) taken as it is; an unknown version or a missing field
    is refused, never defaulted."""
    missing = [k for k in REQUIRED if k not in smp]
    if missing:
        raise SMPError("the SMP lacks %s" % ", ".join(missing))
    if smp["version"] not in (VERSION_1, VERSION_2):
        raise SMPError("unknown SMP version %r" % (smp["version"],))
    if (smp["version"] == VERSION_2) != ("kappa" in smp or "walls" in smp):
        raise SMPError("smp-2, and only smp-2, carries kappa or walls")
    return smp


def process(smp):
    """limit's Process of the SMP's profile, substrate and layers (refused PROFILE)."""
    p = smp["profile"]
    layers = {k: Layer(float(v[0]), float(v[1])) for k, v in smp["layers"].items()}
    profile = Profile(p["t"], p["oe"], p["angle_deg"], p["r_top"], p["r_bot"])
    return Process(profile, float(smp["eps_sub"]), layers)


def reaches_axis(smp):
    """The box |x| <= a reaches the own edge's curvature axis x = 1 / kappa: 1 / |kappa| < a
    (the named state CLIPPED-BOX; no margin: an axis on the wall is not inside)."""
    return abs(smp.get("kappa", 0.0)) * smp["a"] > 1.0


def states(smp):
    """The named states of an SMP: CLIPPED-BOX (a curved section whose box reaches its
    curvature axis: reaches_axis) and WALL (a dielectric step).
    """
    out = []
    if reaches_axis(smp):
        out.append(CLIPPED_BOX)
    if smp.get("walls"):
        out.append(WALL)
    return out


def box_x(smp):
    """The box's x range (lo, hi): [-a, a], or for CLIPPED-BOX the part on the own edge's
    side of the axis x = 1 / kappa (r = 0 of the curved section: axisym.py)."""
    a, k = smp["a"], smp.get("kappa", 0.0)
    if not reaches_axis(smp):
        return -a, a
    return (-a, 1.0 / k) if k > 0.0 else (1.0 / k, a)


def wall_cause(walls, R, a):
    """The named cause holding the wall section of these steps [[sheet, x_w, side, depth]]
    by their geometry (None: served; no step: None): WALL where a step lies within D or in
    the far ring |x_w| >= NEAR_RING_R R, or the switch is off (P10AE-R34); WALL-FACING a
    step on the facing sheet, WALL-FLOOR an own step whose floor lies inside the box (its
    depth below a by more than a quantum): forms not measured (P10AE-R37). A build and an
    entry read this alone: a section problem holds no rate (its stations do: walls_served).
    """
    R, walls = float(R), walls or []
    near = all(D_R * R <= abs(qz(float(w[1]))) < NEAR_RING_R * R for w in walls)
    cause = None if near and (WALL_SECTIONS_SERVED or not walls) else WALL
    if cause is None and any(w[0] == "facing" for w in walls):
        cause = WALL_FACING
    floor_in = [w for w in walls if w[0] == "own" and float(w[3]) < a - QUANTUM_UM]
    return WALL_FLOOR if cause is None and floor_in else cause


def rate_cause(rates):
    """The cause holding steps by their ends' signed rates dx_w / ds (one pair a step; None
    for a step with no rate): WALL-NO-RATE where an end has none (None or NaN), WALL-RATE
    where an end's |rate| is above GAMMA_MAX (an infinite one too), else None (P10AE-R36).
    """
    ends = [r for p in rates for r in ((None, None) if p is None else p)]
    if any(r is None or math.isnan(float(r)) for r in ends):
        return WALL_NO_RATE
    return WALL_RATE if any(abs(float(r)) > GAMMA_MAX for r in ends) else None


def walls_served(walls, R, a, rates):
    """True if a station's steps are served: their geometry in its box a (wall_cause) and
    every end's |rate| <= GAMMA_MAX (rate_cause; rates one pair a step, P10AE-R36); no step:
    True."""
    if walls and len(rates) != len(walls):
        raise SMPError(
            "one rate pair a step: %d steps, %d pairs" % (len(walls), len(rates))
        )
    return not walls or (wall_cause(walls, R, a) is None and rate_cause(rates) is None)


def buildable(smp, drawn, wall_served=None):
    """The SMP's process if the builder may build it: a profile it does not draw is refused
    PROFILE; a dielectric step WALL unless the wall section is served (wall_cause: its
    geometry, the near ring; wall_served True: a measurement build, N1's).
    """
    proc = refuse_undrawn(process(smp), drawn)
    walls = smp.get("walls")
    why = (
        wall_cause(walls, smp["R"], smp["a"])
        if wall_served is None
        else (None if wall_served else WALL)
    )
    if walls and why is not None:
        raise WallRefused(
            "%d dielectric step(s) in the box held %s by their geometry (wall_cause; the"
            " near ring is |x_w| < %g R): the fallback serves"
            % (len(walls), why, NEAR_RING_R)
        )
    return proc


def without_facing(smp):
    """The same problem with its facing sheet (and the facing sheet's walls) removed."""
    gk = {g_["id"]: g_["kind"] for g_ in smp["groups"]}
    own = [[x0, x1, (k, gr)] for x0, x1, k, gr in smp["own"]]
    ol = [lab for x0, _, lab in own if x0 == 0.0 and lab[0] == "OWN"][0]
    raw = {
        "own": own,
        "facing": None,
        "own_label": ol,
        "ground": [lab for _, _, lab in own if gk[lab[1]] == "GROUND"],
        "a": smp["a"],
        "R": smp["R"],
        "profile": smp["profile"],
        "layers": smp["layers"],
        "eps_sub": smp["eps_sub"],
        "cell": smp["cell"],
        "kappa": smp.get("kappa", 0.0),
        "walls": [w for w in smp.get("walls", []) if w[0] == "own"],
        "info": dict(smp.get("info", {}), derived="without_facing of %s" % sha(smp)[:16]),
    }
    return canonical(raw)
