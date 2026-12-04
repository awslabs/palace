# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""THE GENERATOR OF THE FIXTURE producer-synth/ (P10AE-R47 with the data rule of decision 2524; not run by the suite):
THE PRODUCER'S STATION FILES ON A SYNTHETIC LAYOUT. The bytes are written by P3b's recorder (palace2-p3b test/identificationv2/sections/record_stations.py
at bb731d1652, read-only: its stretch_table, _chunk, statement_kR and write, unchanged) from a planted base-13 state, as
base 13's own tests plant one (tests/test_sr1_13.py): no chip, no plan, no tile record of a chip. THE LAYOUT (um, R 1.9):
  conductor 1 (OWN): the curve suite's synthetic design circle_r10 (radius 10 R at the suite's synthetic offset and
    rotation, geom.CHIP_OFFSET / rot 23.7 deg), case nq8-even-n0-free-hNone: its 32-node chord polygon, metal inside;
  conductor 2 (OTHER, own sheet): a 5 x 8 um rectangle 1 R outside the circle at angle THETA_OTHER;
  conductor 3 (facing sheet, z = ZF): a 12 x 12 um square over the circle's edge at angle THETA_FACING;
  one dielectric wall: a vertical substrate step (eps 11.45 | 1) crossing the circle's edge at angle THETA_WALL;
  claims: chain 0 (the circle) a section run of three claim parts (the second with S_TAPER) and one 3D part (TRUNC),
    chain 1 (the rectangle) one 3D part. kR by P2's bridge on the stage-A asset of the one circle case (statement_kR):
    finite on the circle; NaN on the rectangle (no statement chain: the producer's 'no chain' path).
usage (the producer's checkout and the references it runs on, by environment: P3B_SECTIONS = the recorder's directory,
BASE13 = base 13's code, IDV2_LANE = the curve suite's lane (its synthetic designs), BRIDGE = palace-idv2-bridge):
    make_producer_synth.py asset OUT.npz      the stage-A asset of the one circle case (P2's dump_stage_a.py)
    make_producer_synth.py stations ASSET OUTDIR    the producer's files, layout.json and PROVENANCE.json"""
import hashlib
import json
import os
import sys

import numpy as np

P3B, B13, BRIDGE = (os.environ.get(k, "") for k in ("P3B_SECTIONS", "BASE13", "BRIDGE"))
FAMILY, CASE = "circle_r10", "nq8-even-n0-free-hNone"
R, ZF = 1.9, 3.8
WALL_X = 4.85                    # the step 4.85 um beyond the edge: inside the near ring D <= |x_w| < 2.7 R (served)
THETA_OTHER, THETA_FACING, THETA_WALL = 0.0, 2.2, 4.0       # rad, from the circle's centre
OWN, OTHER, FACING = 1, 2, 3                                   # the layout's conductor labels (base 13's naming form)
if __name__ == "__main__" and sys.argv[1:2] == ["asset"]:   # before the recorder's imports (base 13 shadows names)
    import runpy
    LANE, P2 = os.environ["IDV2_LANE"], os.path.join(os.path.dirname(P3B), "statement")
    sys.path[:0] = [LANE + "/curve-suite", LANE + "/proofs", P2]
    os.environ.update(SUITE_P2_FORM="r10a", SUITE_INPUT_FILTER="exact-r19e", SUITE_INPUT_WRITE="full-r19f",
                      SUITE_FAMILIES="families", GUARD19H_MODE="pin", PYTHONDONTWRITEBYTECODE="1")
    import harness as H
    _all = H.cases
    H.cases = lambda quick=False: [c for c in _all(quick) if H.tag(c) == CASE]   # ONE case: one statement chain
    assert len(H.cases(False)) == 1
    sys.argv = [os.path.join(P2, "dump_chain_reading.py"), LANE, "main", sys.argv[2], "--stage-a", "--only=" + FAMILY,
                "--stored"]
    runpy.run_path(sys.argv[0], run_name="__main__")
    sys.exit(0)
sys.path.insert(0, P3B)
import record_sections as RS  # noqa: E402
import record_stations as RT  # noqa: E402

RS.reference(B13)
import sr1_13 as S  # noqa: E402
from identv2 import problem as PB  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402


class Chain:
    """a base-13 chain as sr1_13 reads one: x (n, 3), s (n + 1 on a loop), loop, nmetal (a row a segment)."""

    def __init__(self, P, z, loop):
        Q = np.vstack([P, P[:1]]) if loop else P
        d = np.diff(Q, axis=0)
        self.x, self.loop = np.c_[P, np.full(len(P), z)], loop
        self.s = np.r_[0.0, np.cumsum(np.linalg.norm(d, axis=1))]
        u = d / np.linalg.norm(d, axis=1)[:, None]
        self.nmetal = np.c_[-u[:, 1], u[:, 0], np.zeros(len(u))]    # metal on the left of the node order


def circle_of(asset):
    """the asset's one chain: its polygon (closed, metal_left), centre and radius (the chord polygon's own)."""
    z = np.load(asset)
    assert len(z["T"]) == 1 and bool(z["closed"][0]) and bool(z["metal_left"][0]), "one closed metal-left chain"
    P = z["P"][z["P.off"][0]:z["P.off"][1]].reshape(-1, 2).astype(float)
    c = P.mean(axis=0)
    return P, c, float(np.linalg.norm(P - c, axis=1).mean())


def box_at(c, r, theta, d0, d1, half):
    """a CCW rectangle from radial distance d0 to d1 beyond r at angle theta, +-half along the tangent."""
    e, t = np.array([np.cos(theta), np.sin(theta)]), np.array([-np.sin(theta), np.cos(theta)])
    return np.array([c + (r + d0) * e - half * t, c + (r + d1) * e - half * t, c + (r + d1) * e + half * t,
                     c + (r + d0) * e + half * t])


def write_wall(outdir, c, r, theta):
    """the dielectric faces: ONE STEP (a recess: its vertical wall WALL_X outside the circle's edge, parallel to its tangent
    at THETA, 10 um long, z -8 .. 0, its floor at z -8 below the box) and two far vertical faces 45 um from the centre
    that make the faces' plan outline (so that the step lies inside it); a tiny msh2 (nodes, triangles) and the faces npz
    in diel_faces.py's form (nodes, unit normal, eps_pair, low_side: the lower permittivity's side along the normal,
    flat). Substrate eps 11.45 under the sheet, vacuum in the recess and beyond the far faces."""
    e, t = np.array([np.cos(theta), np.sin(theta)]), np.array([-np.sin(theta), np.cos(theta)])
    p, q = c + (r + WALL_X) * e, c + (r + WALL_X + 8.0) * e
    X = [np.r_[p - 5.0 * t, -8.0], np.r_[p + 5.0 * t, -8.0], np.r_[p + 5.0 * t, 0.0], np.r_[p - 5.0 * t, 0.0],
         np.r_[q - 5.0 * t, -8.0], np.r_[q + 5.0 * t, -8.0]]
    tri, vac = [[0, 1, 2], [0, 2, 3], [0, 4, 5], [0, 5, 1]], [e, e, None, None]
    for sg in (1.0, -1.0):                                         # the far faces: vertical, normal +-(1, 1) / sqrt 2
        f, g = sg * np.array([1.0, 1.0]) / np.sqrt(2.0), np.array([-1.0, 1.0]) / np.sqrt(2.0)
        o, k = c + 45.0 * f, len(X)
        X += [np.r_[o - g, -2.0], np.r_[o + g, -2.0], np.r_[o + g, 0.0], np.r_[o - g, 0.0]]
        tri += [[k, k + 1, k + 2], [k, k + 2, k + 3]]
        vac += [f, f]
    X, tri = np.array(X), np.array(tri)
    mesh = os.path.join(outdir, "synth-wall.msh2")
    with open(mesh, "w") as fh:
        fh.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n%d\n" % len(X))
        fh.write("".join("%d %.17g %.17g %.17g\n" % (i + 1, *x) for i, x in enumerate(X)))
        fh.write("$EndNodes\n$Elements\n%d\n" % len(tri))
        fh.write("".join("%d 2 2 1 1 %d %d %d\n" % (k + 1, *(w + 1)) for k, w in enumerate(tri)) + "$EndElements\n")
    V = X[tri]
    n = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
    n /= np.linalg.norm(n, axis=1)[:, None]
    toward = np.array([[0.0, 0.0, 1.0] if v is None else [v[0], v[1], 0.0] for v in vac])   # the vacuum's direction
    side = np.where((n * toward).sum(1) > 0, 1, -1).astype(np.int8)
    faces = os.path.join(outdir, "synth-wall-faces.npz")
    np.savez(faces, nodes=tri, normal=n, eps_pair=np.tile([11.45, 1.0], (len(tri), 1)), low_side=side,
             flat=np.abs(n[:, 2]) >= 1.0 - 1e-3)
    return mesh, faces


def s_at(ch, c, theta):
    """the arclength of the circle chain CH (centre C) at the angle THETA (its nodes' angles unwrapped from node 0)."""
    Q = np.vstack([ch.x[:, :2], ch.x[:1, :2]])
    ang = np.unwrap(np.arctan2(Q[:, 1] - c[1], Q[:, 0] - c[0]))
    return float(np.interp(ang[0] + np.mod(theta - ang[0], 2 * np.pi), ang, ch.s))


def claims(ch0, ch1, c):
    """the tile-record stand-in rows (section, s_taper, taper_nb, trunc_cond, home) and the claim parts (row, chain, a,
    b), each a few um (a small fixture): chain 0 three section parts at the other conductor, the facing square (S_TAPER)
    and the wall, one 3D part (TRUNC) at 1 rad; chain 1 one 3D part of 3 um on its edge facing the circle."""
    r = {"section": np.array([1, 1, 1, 0, 0]), "s_taper": np.array([0, 1, 0, 0, 0]), "taper_nb": np.zeros(5, int),
         "trunc_cond": np.array([0, 0, 0, 1, 0]), "home": np.array([0, 1, 2, -1, -1])}
    win = [(THETA_OTHER, 0.08), (THETA_FACING, 0.08), (THETA_WALL, 0.06), (1.0, 0.05)]
    parts = [[k, 0, s_at(ch0, c, t - d), s_at(ch0, c, t + d)] for k, (t, d) in enumerate(win)]
    s3 = float(ch1.s[3])                                     # chain 1's edge facing the circle: nodes 3 -> 0
    return r, np.array(parts + [[4, 1, s3 + 2.5, s3 + 5.5]], float)


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def main(asset, outdir):
    """plant the layout as sr1_13.setup and record_stations.setup would hold it, then the recorder's own steps."""
    os.makedirs(outdir)
    P0, c, r = circle_of(asset)
    P1 = box_at(c, r, THETA_OTHER, R, R + 5.0, 4.0)
    P2 = box_at(c, r, THETA_FACING, -6.0, 6.0, 6.0)
    lay = PB.Layout([P0, P1, P2], [True, True, True], [0.0, 0.0, ZF], [OWN, OTHER, FACING], R)
    chains = [Chain(P0, 0.0, True), Chain(P1, 0.0, True)]
    da, db = np.full((1, 3), 1e6), np.full((1, 3), 1e6 + 1)        # no DIEL edge (as base 13's tests plant none)
    S._G.update(lay=lay, chains=chains, ground=[], R=R, da=da, db=db, dout=np.zeros(1, bool), dseg=np.arange(1),
                dtree=cKDTree(0.5 * (da + db)), dhalf=0.5)
    import station13 as ST
    os.makedirs(outdir + ".in")                                  # the faces' inputs: not part of the fixture
    mesh, faces = write_wall(outdir + ".in", c, r, THETA_WALL)
    RS._H["S"] = S
    tr, parts = claims(chains[0], chains[1], c)
    C = RS._H["C"] = RT.claim_table(tr, parts)
    sp = {}
    for i in np.nonzero(C["section"])[0].tolist():
        sp.setdefault(int(C["g"][i]), []).append(i)
    RS._H["secparts"] = {g: (np.array(v, np.int64), C["a"][v], C["b"][v]) for g, v in sp.items()}
    RS._H["F"] = RT.wall_faces(faces, mesh, sorted(lay.sheets), R, S.A_R * R, ST.OUTLINE_UM)
    sub, sta, dg = RT._chunk(RT.stretch_table(C))
    for k in "mwi":
        sta[k + "_off"] = np.r_[0, np.cumsum(sta.pop(k + "_n"))].astype(np.int64)
    rec = dict(layout="synthetic (make_producer_fixture.py)", R=R, a=float(S.A_R * R), mesh=os.path.basename(mesh),
               mesh_sha256=sha256(mesh), tiles_digest=hashlib.sha256(parts.tobytes()).hexdigest())
    sta["kR"], rec["kap_read"] = RT.statement_kR(sta["x"], sta["chain"], sta["s"], asset, BRIDGE, outdir.rstrip("/") + ".kr")
    rec["kap_source"] = dict(asset=os.path.basename(asset), asset_sha256=sha256(asset), bridge=os.path.basename(BRIDGE),
                             bridge_sha256=sha256(BRIDGE))
    sta["kap"] = sta["kR"] / R
    RT.write(outdir, sub, sta, dg, rec)
    truth = dict(R=R, labels=dict(OWN=OWN, OTHER=OTHER, FACING=FACING), zf=ZF, wall_x=WALL_X,
                 circle=dict(centre=c.tolist(), radius=r),
                 chains={"0": "the circle (OWN)", "1": "the rectangle (OTHER)"},
                 claims=dict(section=tr["section"].tolist(), s_taper=tr["s_taper"].tolist(),
                             trunc_cond=tr["trunc_cond"].tolist(), parts=parts.tolist()))
    json.dump(truth, open(os.path.join(outdir, "layout.json"), "w"), indent=1)



def provenance(asset, outdir):
    """PROVENANCE.json: the producer's commit and files, the references and their files, the inputs' sha256, this
    generator's sha256 and the producer's own checker on the files (check_stations.py: rc 0, no finding)."""
    import subprocess
    lane = os.environ["IDV2_LANE"]
    files = lambda d, names: {n: sha256(os.path.join(d, n)) for n in names}                  # noqa: E731
    chk = subprocess.run([sys.executable, "-B", os.path.join(P3B, "check_stations.py"), outdir, repr(R), repr(RS.T_R)],
                         capture_output=True, text=True)
    rec = dict(producer=dict(branch="idv2-p3b", commit=subprocess.run(["git", "-C", P3B, "rev-parse", "HEAD"],
                                                                        capture_output=True, text=True).stdout.strip(),
                             files=files(P3B, ("record_stations.py", "record_sections.py", "check_stations.py"))),
               base13=files(B13, ("tools/sr1_13.py", "tools/station13.py", "tools/sec13.py", "identv2/problem.py")),
               curve_suite=dict(family=FAMILY, case=CASE, files=files(lane, ("curve-suite/families.py", "curve-suite/harness.py",
                                                                               "curve-suite/geom.py"))),
               asset_sha256=sha256(asset), bridge_sha256=sha256(BRIDGE), generator_sha256=sha256(os.path.abspath(__file__)),
               check_stations=dict(rc=chk.returncode, findings=json.loads(chk.stdout)["findings"] if chk.returncode == 0 else
                                   chk.stdout[-400:]))
    json.dump(rec, open(os.path.join(outdir, "PROVENANCE.json"), "w"), indent=1, sort_keys=True)
    return rec


if __name__ == "__main__" and sys.argv[1:2] == ["stations"]:
    main(*sys.argv[2:4])
    print(json.dumps(provenance(*sys.argv[2:4])["check_stations"]))
