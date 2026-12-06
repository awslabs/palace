# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""TEST CODE: a synthetic solved model for the entry writer: the model directory in the product's layout (build.json,
kinds.json, frame.json, drive/ from devcut.drive's own basis on the box wall, lib/ from devcut.configure's ownership file)
and each leg's fetched tables as Palace writes them (palace_config_resolved.json, surface-response-matrix.csv), the
response a known symmetric matrix over [CHECK, CHECK2, rows] made from the rows' matrix and C, so every value is known."""
import hashlib
import json
import os

import numpy as np

from devcut import configure, drive, entrycheck, recipe, traces
from devcut.tests import synth_wall as sw
from limit.profile import MATCHING_RADIUS_UM

R, K, KC, TYPES = MATCHING_RADIUS_UM, recipe.MODE_COUNT, recipe.MODE_COUNT_CAUSE, ("SA", "MS", "MA")   # P10BC-R85 (3), R134
LEVELS = {"base": 0.01, "cr2": 0.005, "cr4": 0.0025, "gapcheck": 0.01}   # gapcheck: NL-R13
K_INPUTS = {"own": [1], "planes_z": [0.0], "box": [0.0, 0.0, 10.0, 10.0]}   # the drive set's inputs (drive.wall_inputs)
CELL_OWNED, CELL_OTHER = [5.0, 3.0, 0.0, 5.0, 7.0, 0.0], [[5.0, 0.5, 0.0, 5.0, 3.0, 0.0], [5.0, 7.0, 0.0, 5.0, 9.5, 0.0]]
CELL_T = 0.1
CELL_PSET = {"Process": {"MetalThickness": CELL_T, "Overetch": 0.05}, "Planes": [{"Name": "L1", "SurfaceZ": 0.0, "Facing": "up",
             "Polygons": [{"Conductor": 1, "Outer": [[5.0, 0.0], [10.0, 0.0], [10.0, 10.0], [5.0, 10.0]], "Holes": []}]}]}


def cell_exact():
    """(VR um^3, MR um) of the synthetic version-2 model's owned cell in closed form: a tube of length 4 about x = 5, z = 0 cut
    flat at its collinear neighbours, the film x >= 5, z in [0, T] removed."""
    s = np.sqrt(R * R - CELL_T ** 2)
    A = (CELL_T * s + R * R * np.arcsin(CELL_T / R)) / 2.0
    area = np.pi * R * R - A
    return 4.0 * area, np.array([5.0 - (R * R * CELL_T - CELL_T ** 3 / 3.0) / 2.0 / area, 5.0, -(R ** 3 - s ** 3) / 3.0 / area])


def write_cells(fetched, C, k):
    """a keyed leg's cell files at level index K (devcut.tests.synth_cell: one field set, the checks C @ the rows): VC 2e-4 and
    1e-4 k above the closed form, level 2 2e-4 below level 3, VM 0.01 + 0.005 k um off MR; palace.json's GitTag."""
    from devcut.tests import synth_cell
    G = np.random.RandomState(11).standard_normal((C.shape[1], 3)) * 1e5
    V, M = cell_exact()
    v3 = V * (1.0 + 2e-4 + 1e-4 * k) * 1e-18
    c = (M + [0.01 + 0.005 * k, 0.0, 0.0]) * 1e-6
    synth_cell.write_leg(os.path.join(fetched, "postpro"), np.vstack([C @ G, G]), {(0, 2): v3 * (1.0 - 2e-4), (0, 3): v3},
                         {(0, 2): c, (0, 3): c}, domain=1e-15)
    dump(os.path.join(fetched, "postpro", "palace.json"), {"GitTag": "synthetic-routine"})


def basis():
    """(X, T, group, sheet, V, C, lam): two groups on the box wall (ground 0 on face x0, conductor 1 on face x1)."""
    X, T = sw.box_wall()
    g = sw.crossing(X, np.full(len(X), -1), 0, "x0", 2.0, 8.0)
    g = sw.crossing(X, g, 1, "x1", 3.0, 7.0).astype(np.int32)
    X = X + 0.0
    T, _, _ = drive.wind(X, T, R)
    V, lam = drive.wall_basis(X, T, g, 2, K)
    return X, T, g, drive.sheet_flags(X, g, [0.0]), V, drive.check_rows(2, K), lam


def rows_q(n, seed, scale):
    """a symmetric positive matrix over the basis rows (J)."""
    a = np.random.RandomState(seed).standard_normal((n, n))
    return scale * 1e-24 * (a @ a.T + n * np.eye(n))


def counts(k):
    """a thick mesh's counts at level k (devcut.gates.mesh_counts' form; a tetrahedral mesh's usual ratios): 16,007,538
    H1 unknowns at Order 4 at k = 0 (one node by S-R6's table), 32,015,076 at k = 1 (two nodes)."""
    return {"V": 250000 * (1 + k), "E": 1750000 * (1 + k), "F": 3000000 * (1 + k), "T": 1507538 * (1 + k)}


def write_model(root, levels=("base",), built=True, problem_version=2, staged=True, gap_scale=None, cell=False):
    """the model directory ROOT/m and its problem; returns (mdir, problem path, {tag: rows' Q of (T, slot)}). STAGED: its
    traces' manifest in MODEL_DIR/traces as the stage step leaves it (else the command's traces step makes it). A model of
    the junction-gap class holds 'gapcheck' in LEVELS: its gap check leg's Q = the base leg's x GAP_SCALE[Type]. CELL: a
    version-2 build (page 7e's F8): the owned edge x = 5, y 3..7 between collinear pieces of the other slot (its cell a tube
    cut flat, devcut.tests.synth_cell's closed form), every level's leg keyed, its metal x >= 5, z in [0, T] (write_cells)."""
    mdir = os.path.join(root, "m")
    os.makedirs(os.path.join(mdir, "drive"))
    X, T, g, sh, V, C, lam = basis()
    rows = ["lift-001"] + ["mode-%03d" % j for j in range(K)]
    drive.save_npz(os.path.join(mdir, "drive", "basis.npz"), X=X, T=T, group=g, sheet=sh, V=V, C=C)
    groups = [{"group": 0, "kind": "GROUND", "served": False, "sheets": [0], "conductor": 0, "device_conductor": 0},
              {"group": 1, "kind": "OWN", "served": True, "sheets": [0], "conductor": 1, "device_conductor": 7}]
    comps = drive.wall_refusal(X, T, g, sh, 2)
    dump(os.path.join(mdir, "drive", "drive.json"), {"tag": levels[0], "K": K, "K_cause": KC, "rows": rows, "groups": groups,
                                                     "lam": lam.tolist(), "wall_components": comps, "grading": {"far_R": 7.0},
                                                     "wall_sha256": drive.wall_sha256(X, T, g, sh), "wall_vertices": len(X),
                                                     "wall_triangles": len(T), "k_inputs": K_INPUTS,
                                                     "K_check": drive.k_stored(K, KC, {"K": K, "K_cause": KC} if
                                                                               problem_version == 2 else {})[2]})
    man = [(n, hashlib.sha256(b).hexdigest()) for n, b in traces.trace_bodies(X, T, g, V, C)]
    if staged:
        os.makedirs(os.path.join(mdir, "traces"))
        with open(os.path.join(mdir, "traces", "trace-manifest.tsv"), "w") as f:   # the manifest (no trace files)
            f.write("".join("%s\t%s\n" % r for r in man))
    att = [{"tag": "base", "recipe": [0.01, 0.25, 0.25, 0.5]}]
    lv = [{"tag": t, "recipe": [LEVELS[t], 0.25, 0.25, 0.5]} for t in ("cr2", "cr4") if t in levels or t == "cr2"]
    dump(os.path.join(mdir, "build.json"), {"built": built, "R_um": R, "cause": None if built else "r:G7", "levels": lv,
                                            "junction_gap_class": "gapcheck" in levels,   # P10BC-R75: one boolean
                                            "base": {"attempts": att, "final": "PASS" if built else "FAIL",
                                                     "final_tag": "base" if built else None},
                                            "number": None if built else {"reason": "MESH-GATE", "word": "G7", "cause": "r:G7",
                                                                          "cause_chain": "r:G7 -> half:G7"},
                                            "meshes": {"thick-%s.msh2" % t: ["%064x" % i, 1] for i, t in enumerate(levels)},
                                            "stamps": {"platform": {"machine": "test"}},
                                            "recipe": {"version": "test", "recipe_version": recipe.RECIPE_VERSION},   # P10BC-R109
                                            "sizes": [{"tag": t, "thick_tets": 1507538 * (1 + k), "thick_counts": counts(k)}
                                                      for k, t in enumerate(levels)]})
    if "gapcheck" in levels:                          # NL-R13: the class's record and its gap check leg (passing)
        with open(os.path.join(mdir, "build.json")) as f:
            b = json.load(f)
        b.update(junction_gap={"class": True, "by_sentence": True}, gap_check={"tag": "gapcheck", "recipe": [0.01, 0.25, 0.25, 0.5],
                 "thick_tets": 1507538, "boxes": [{"plane": "L1", "gap_um": 0.2, "size_um": 0.025, "ratio": 2.5}],
                 "gates": {"pass": True, "failed": []},
                 "gap_counts": [{"plane": "L1", "gap_um": 0.2, "size_um": 0.05, "floor_triangles": 40,
                                 "median_floor_edge_um": 0.0125, "N2": 16.0}]})   # size_um: gap / 4, as jgap.gap_counts
        dump(os.path.join(mdir, "build.json"), b)
    dump(os.path.join(mdir, "kinds.json"), {"conductors": {"0": {"kind": "GROUND"}, "1": {"kind": "OWN"}}})
    dump(os.path.join(mdir, "frame.json"), {"O": [12.5, -3.25], "M": [[0.0, 1.0], [-1.0, 0.0]]})
    lib = os.path.join(mdir, "lib")
    os.makedirs(lib)
    n = configure.write_ownership(os.path.join(lib, "ownership.csv"), [[[10.0, 3.0, 0.0, 10.0, 7.0, 0.0]]],
                                  [[0.0, 2.0, 0.0, 0.0, 8.0, 0.0]], R) if not cell else configure.write_ownership(
        os.path.join(lib, "ownership.csv"), [[CELL_OWNED]], CELL_OTHER, R)
    names = {"base": "thick-r", "cr2": "thick-r2", "cr4": "thick-r4", "gapcheck": "thick-gapcheck"}
    dump(os.path.join(lib, "legs.json"), dict({"slots": n, "owned_slots": 1, "legs": [{"name": names[t], "tag": t, "sources": len(rows) + 2}
                                                                                       for t in levels]}, **({"cell": {
        "entry_version": 2, "group": 1, "legs": sorted(names[t] for t in levels if t != "gapcheck"), "key_levels": "all"}} if cell else {})))
    q = {}
    for k, t in enumerate(levels):
        os.makedirs(os.path.join(lib, names[t]))
        q[t] = {(ty, s): rows_q(len(rows), 10 * k + 3 * i + s, 1.0 + 0.1 * k)
                for i, ty in enumerate(TYPES) for s in range(len(n))} if t != "gapcheck" else {
            key: v * gap_scale[key[0]] for key, v in q["base"].items()}
        write_leg(os.path.join(root, "runs", names[t], "fetched"), rows, q[t], C, len(n))
        write_inputs(os.path.join(root, "runs", names[t]), "%064x" % k, dict(man), os.path.join(lib, "ownership.csv"))
        if cell and t != "gapcheck":
            write_cells(os.path.join(root, "runs", names[t], "fetched"), C, k)
    if cell:
        os.makedirs(os.path.join(mdir, "mesh", "w0000"), exist_ok=True)
        dump(os.path.join(mdir, "mesh", "w0000", "pset-thick.json"), CELL_PSET)
    p = os.path.join(root, "problem.json")
    prob = {"version": 1, "kind": "compound", "model_kind": "compound", "profile": [0.1, 0.05, 90.0, 0.0, 0.0], "z0": 0.0,
            "R": R} if problem_version == 1 else page_problem()
    dump(p, prob)
    np.savez(os.path.join(mdir, "device.npz"), planes_json=np.array(json.dumps([{"z": 0.0, "facing": "up"}])))
    bind(mdir, p)
    return mdir, p, q


def bind(mdir, problem):
    """what the mesh step writes into build.json (P10BC-R58): the problem file's sha256 and key digest."""
    from devcut import entry
    bp = os.path.join(mdir, "build.json")
    with open(bp) as f:
        b = json.load(f)
    with open(problem) as f:
        v1 = json.load(f).get("problem_version") is None
    dump(bp, dict(b, problem_file=entry.problem_file_record(entry.read_problem(problem, test=v1))))


PLAN_PROBLEM = {"readings": [{"tag": "synthetic", "S": [[0.0, 0.0], [1.0, 0.0]]}],     # a stand-in of the plan's bytes
                "frames": [{"O": [0.0, 0.0], "M": [[1.0, 0.0], [0.0, 1.0]]}], "K": K, "K_cause": KC, "K_grow": 0.0}
PLAN = {"rank": 7, "problem": PLAN_PROBLEM}            # the plan row's part (W16)


def page_problem():
    """the page's A (draft 7b), every field, for the synthetic corner; its key the digest of PLAN_PROBLEM's readings."""
    return {"problem_version": 2, "kind": "corner-compound", "key_digest": entrycheck.canon_digest(PLAN_PROBLEM["readings"]),
            "t_R": 0.02, "R": R, "O": [0.0, 0.0], "chord": [[1.0, 0.0], [0.0, 1.0]], "S": [[[0.0, 0.0], [1.0, 0.0]]], "z0": 0.0,
            "zf": None, "dz_R": None, "A": [], "B": [], "lab": [], "cond": [], "own": [1], "ground": [0],
            "profile": dict(zip(("MetalThickness", "OveretchDepth", "SidewallAngle", "TopRoundingRadius", "BottomRoundingRadius"),
                                (0.1, 0.05, 90.0, 0.0, 0.0))), "owned": [], "members": [], "substrate_side": -1, "K": K,
            "K_cause": KC, "K_grow": 0.0, "device": {"mesh_sha256": "0" * 64, "config_sha256": "0" * 64}}


def write_leg(d, rows, q, C, slots, order=None):
    """a leg's fetched tables: the resolved configuration (at ORDER, default configure.ORDER) and the response over [CHECK,
    CHECK2, rows] (+ rows at 2 R)."""
    os.makedirs(os.path.join(d, "postpro"))
    src = ["check", "check2"] + rows
    diel, lines, k = [], ["interface,edge,R (m),basis_i,basis_j,Q_ij (J),Q_total_ij (J)"], 0
    E = np.vstack([C, np.eye(len(rows))])                       # the sources over the rows
    for ty in TYPES:
        for s in range(slots):
            k += 1
            lay = configure.INTERFACE_LAYERS[ty]
            diel.append({"Index": k, "Type": ty, "OwnershipSlot": s, "EdgeDistances": [R], "Thickness": lay[0],
                         "Permittivity": lay[1]})
            F = E @ q[(ty, s)] @ E.T
            for Rr in (R, 2 * R):          # Q_total_ij (J) another number (3 Q_ij at R): the served column is Q_ij (J)
                lines += ["%d,1,%.12e,%d,%d,%.17g,%.17g" % (k, Rr * 1e-6, i + 1, j + 1, F[i, j] * (Rr / R), 3.0 * F[i, j])
                          for i in range(len(src)) for j in range(i, len(src))]
    cfg = {"Boundaries": {"PrescribedPotential": [{"Index": i + 1, "DataFile": "/r/traces/%s.csv" % r} for i, r in enumerate(src)],
                          "Postprocessing": {"Dielectric": diel}}, "Solver": {"Order": order or configure.ORDER}}
    dump(os.path.join(d, "postpro", "palace_config_resolved.json"), cfg)
    with open(os.path.join(d, "postpro", "surface-response-matrix.csv"), "w") as f:
        f.write("\n".join(lines) + "\n")


def write_inputs(run, mesh_sha, man, ownership):
    """the harness's record of a leg's inputs (RUN/inputs.json beside fetched/): the mesh, the traces, the ownership file."""
    with open(ownership, "rb") as f:
        osha = hashlib.sha256(f.read()).hexdigest()
    files = [{"key": "/Model/Mesh", "path": "/r/mesh.msh2", "state": "OK", "sha256": mesh_sha}]
    files += [{"key": "/Boundaries/PrescribedPotential[%d]/DataFile" % i, "path": "/r/traces/" + n, "state": "OK", "sha256": s}
              for i, (n, s) in enumerate(man.items())]
    files += [{"key": "/Boundaries/Postprocessing/Dielectric[0]/OwnershipDataFile", "path": "/r/lib/ownership.csv",
               "state": "OK", "sha256": osha}]
    dump(os.path.join(run, "inputs.json"), {"utc": "2026-12-02T00:00:00Z", "files": files})


def dump(path, obj):
    with open(path, "w") as f:
        json.dump(obj, f, indent=1)
