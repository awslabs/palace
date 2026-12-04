# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2, worker A (rulings P2-R14, P2-R18, P2-R19 MINOR-4, P2-R22): THE STAGE-A INPUTS AND
THE STAGE-A GUARD RECORD of a gated set, made from the pinned statement (round 19i: classify_r10a_i through guard_r19i,
GUARD19H_MODE=pin) as the harness builds the set, in the same run form and chain order as the dump tools beside it:
  - <out>-in.npz: per chain the chain classify_chain reads (P rows x, y after the harness's exact filter, as handed in),
    closed, metal_left and the guard's X (asset_layout's columns); <out>-in.index.json: per chain family, case tag, k,
    and a head (the interpreter, numpy, the pinned files' sha256, the selection);
  - with --sites, <out>-sites.jsonl: per chain the guard's RECORD CALLS (guard_r19i._rec) made by STAGE A (classify_chain
    from its first line to the cut 'subs = []', and record()), per call string: [records, values, flips, inside, gsum] with
    values = the elements recorded, flips = those whose pinned answer differs from the plain one, inside = d <= g, gsum =
    the guard values g summed (the per-site guard of record, its first-order factor carried: R19H.A-2);
  - with --dump-stage-a, <out>-a.npz instead: dump_stage_a.py's stage-A asset of the same chains (run in this process).
  python stagea_inputs.py <identv2 lane> <set> <out prefix> [--sites | --dump-stage-a] [--only=f1,f2] [--ncases=k]
                          [--select=fixture] [--stored]
  python stagea_inputs.py <identv2 lane> --fixture <out dir>
--fixture makes THE IN-TREE FIXTURE test/data/identificationv2/statement/stagea-* (the always-run stage-A case): for the
sets map, r16, r17 the inputs with the record and the stage-A asset of the chains fixture_case selects, every member
stored (read on a build without zlib), and stagea-MANIFEST.sha256; it re-makes them byte for byte. --select=fixture
reads only those chains (with --flips=family|tag,... the first reading's). Single-threaded (OMP / BLAS threads 1); numpy of the rule lane's venv; refuses CPython below
3.12 (the pinned file's built-in sums: ruling P2-R19 MINOR-4). Not run by CTest."""
import hashlib
import json
import os
import platform
import runpy
import subprocess
import sys

import numpy as np

if sys.version_info < (3, 12):
    raise SystemExit("stagea_inputs.py: CPython %s; the stage-A fixture is made on 3.12 or later" % platform.python_version())
HERE = os.path.dirname(os.path.abspath(__file__))
L, SET, OUT = sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else ""
FIXTURE_DIR = OUT if SET == "--fixture" else None
SITES = "--sites" in sys.argv
DUMP = "--dump-stage-a" in sys.argv
STORED = "--stored" in sys.argv
SELECT = "--select=fixture" in sys.argv
FAST = "--fast" in sys.argv and not SITES   # the inputs only, from harness.build (no reading)
ONLY = next((a[7:].split(",") for a in sys.argv[4:] if a.startswith("--only=")), None)
NCASES = next((int(a[9:]) for a in sys.argv[4:] if a.startswith("--ncases=")), None)
FAMS = dict(main="families", map="families_r12", att="families_r13", r15="families_r15", scan="families_r15scan",
            r16="families_r16", r17="families_r17", bd="families_r17bd", r18="families_r18", r19="families_r19")

# THE FIXTURE'S SELECTION (ruling P2-R22; a rule, not a hand pick): the four families of the review's MAJOR-2, EVERY 8TH
# CASE of each (in harness.cases order), and THE NAMED CHAINS: f17_c170_r2's five chains at a tie of a core's maximum
# (ruling P2-R12, the 2.6-times pair jog1 / jog5 among them), r16_cvertex135's needle tips (its spike cases: G-U31) and
# map12_loop_p10's case 0 (a closed loop); and, made in a first reading of the four families, THE FIRST CHAIN OF EACH
# FAMILY WHOSE PINNED STAGE-A RECORD HOLDS A FLIP AT A CALL STRING, for each call string (a value the guard decides
# against the plain comparison: where a fault in a guarded comparison shows; P2-R22's rule for the planted fault F2,
# caught by the full families and missed by the stride). No chain of the ten sets holds a collapsed half turn (no
# collapsed node turns above 3.0 rad): the in-tree synthetic cases hold it.
FIXTURE = dict(map=["map12_arm_end_d3", "map12_loop_p10"], r16=["r16_cvertex135"], r17=["f17_c170_r2"])
FOUR = {f for fams in FIXTURE.values() for f in fams}
FIXTURE_TIES = {"f17_c170_r2": ["nq8-even-n0-free-h0.5-" + t for t in ("bump0.5", "bump2", "bump5", "jog1", "jog5")]}
# AND THE CHAINS OF THE TEN-SET GATE THAT CATCH A MUTATION THE FOUR FAMILIES MISS (the lane's 9 and the review's 4): the
# first chain of the gate's atoms compare (sets in its order) at which each is caught: MA8 (S-JOIN at c_lo, not c_lo
# (1 - band)) on att, RV2 (isV_rec's tg / 3, not tg / 4) on r18.
GATE_SETS = dict(att={"att13_loop_p21.5": ["nq4-jit30-n0-free-hNone"]}, r18={"k18_r100_k30": ["nq4-even-n0-free-hNone"]})
GATE_CAUGHT = {f: t for fams in GATE_SETS.values() for f, t in fams.items()}
FIXTURE.update({s: sorted(fams) for s, fams in GATE_SETS.items()})
FLIPS = set(next((a[8:].split(",") for a in sys.argv[4:] if a.startswith("--flips=")), []))   # family|tag


def fixture_case(name, i, tag):
    """the fixture holds case i (tag) of family name."""
    return ((name in FOUR and i % 8 == 0) or tag in FIXTURE_TIES.get(name, ()) or tag in GATE_CAUGHT.get(name, ())
            or (name == "r16_cvertex135" and "-spike" in tag) or (name == "map12_loop_p10" and i == 0)
            or name + "|" + tag in FLIPS)


def first_flips(pre, fams):
    """the first reading (every case of fams, the record): per family and call string the first chain with a flip."""
    subprocess.run([sys.executable, os.path.abspath(__file__), L, os.path.basename(pre)[7:], pre + "-all", "--sites",
                    "--only=" + ",".join(fams)], check=True)
    index = json.load(open(pre + "-all-in.index.json"))["chains"]
    first = {}
    for line in open(pre + "-all-sites.jsonl"):
        r = json.loads(line)
        for site, v in sorted(r["s"].items()):
            if v[2] > 0:
                first.setdefault((index[r["k"]][0], site), "%s|%s" % tuple(index[r["k"]][:2]))
    for f in ("-all-in.npz", "-all-in.index.json", "-all-sites.jsonl"):
        os.remove(pre + f)
    return sorted(set(first.values()))


def make_fixture(out_dir):
    """the in-tree fixture: per set the first reading, the inputs with the record, then the stage-A asset, each in a
    fresh process."""
    os.makedirs(out_dir, exist_ok=True)
    for s, fams in sorted(FIXTURE.items()):
        pre = os.path.join(out_dir, "stagea-" + s)
        flips = first_flips(pre, [f for f in fams if f in FOUR]) if any(f in FOUR for f in fams) else []
        for mode in ("--sites", "--dump-stage-a"):
            subprocess.run([sys.executable, os.path.abspath(__file__), L, s, pre, mode, "--select=fixture", "--stored",
                            "--only=" + ",".join(fams), "--flips=" + ",".join(flips)], check=True)
    names = sorted(f for f in os.listdir(out_dir) if f.startswith("stagea-") and not f.endswith(".sha256"))
    with open(os.path.join(out_dir, "stagea-MANIFEST.sha256"), "w") as f:
        for n in names:
            f.write("%s  %s\n" % (hashlib.sha256(open(os.path.join(out_dir, n), "rb").read()).hexdigest(), n))
    print(json.dumps(dict(fixture=out_dir, files=len(names), bytes=sum(os.path.getsize(os.path.join(out_dir, n))
                                                                       for n in names))))


if FIXTURE_DIR is not None:
    make_fixture(FIXTURE_DIR)
    sys.exit(0)
os.environ.update(SUITE_P2_FORM="r19i", SUITE_INPUT_FILTER="exact-r19e", SUITE_INPUT_WRITE="full-r19f",
                  SUITE_FAMILIES=FAMS[SET], GUARD19H_MODE="pin", PYTHONDONTWRITEBYTECODE="1")
os.environ.pop("GUARD19H_RECORD", None)
if SET == "bd":   # as the dump tools run it (the provider's caps; the statement does not read them)
    os.environ.update(SUITE_PB_CAPS=L + "/curve-suite/pb_caps_r15.json", PROVIDER15_ARMS=L + "/proofs/arms_r16.json")
sys.path[:0] = [L + "/curve-suite", L + "/proofs", HERE]
import asset_layout as AL  # noqa: E402
import harness as H  # noqa: E402

if SELECT:   # --select=fixture: read_case reads only the cases fixture_case holds (the others are not built)
    _CASES = {H.tag(c): i for i, c in enumerate(H.cases(False))}
    _read_case = H.read_case

    def _selected_read_case(mod, fam, c, name, *a, **k):
        if fixture_case(name, _CASES[H.tag(c)], H.tag(c)):
            return _read_case(mod, fam, c, name, *a, **k)
        return None
    H.read_case = _selected_read_case


def head():
    """what made the file (ruling P2-R19 MINOR-4): the interpreter, numpy, the pinned files, the selection."""
    pinned = ("proofs/classify_r10a_i.py", "proofs/guard_r19i.py", "proofs/classify_r6_i.py")
    return dict(python=platform.python_version(), implementation=platform.python_implementation(),
                numpy=np.__version__, select="fixture" if SELECT else "all", only=ONLY, ncases=NCASES,
                pinned_sha256={f: hashlib.sha256(open(os.path.join(L, f), "rb").read()).hexdigest() for f in pinned})


if DUMP:   # the shared dump tool in this process, so that it reads the same selection; its index gains the head
    sys.argv = [os.path.join(HERE, "dump_chain_reading.py"), L, SET, OUT + "-a.npz", "--stage-a"] + \
        ["--stored"] * STORED + (["--only=" + ",".join(ONLY)] if ONLY else []) + \
        (["--ncases=%d" % NCASES] if NCASES else [])
    runpy.run_path(sys.argv[0], run_name="__main__")
    with open(OUT + "-a.index.json") as f:
        index = json.load(f)
    index["head"]["made_by"] = head()
    with open(OUT + "-a.index.json", "w") as f:
        json.dump(index, f, sort_keys=True)
    sys.exit(0)

STAGE = ["-"]       # 'A' inside stage A of a classify_chain call, 'B' after its cut, '-' outside
CUR = [None]        # the site record of the chain being read
INSIDE = [False]    # inside suite_read (the chains the asset holds)


def main():
    mod = H.load(L + "/proofs/classify_r10a_i.py")
    G = mod._G
    cut = AL.cut_line(mod)
    cols, index, recs = AL.Columns(), [], []
    cur = [None, None, 0]
    orig_cc, orig_rec, orig_record, orig_sr = mod.classify_chain, G._rec, mod.record, mod.suite_read

    def classify_chain(P, closed, others=(), prm=None):
        if not INSIDE[0]:
            return orig_cc(P, closed, others, prm)
        P = np.asarray(P, float)
        assert P.ndim == 2 and P.shape[1] == 2, P.shape
        cols.vector("P", P)
        cols.scalar("closed", 1 if closed else 0, "|u1")
        cols.scalar("metal_left", 1 if (prm or {}).get("metal_left", True) else 0, "|u1")
        cols.scalar("guard_X", float(G.STATE["X"]))
        index.append([cur[0], cur[1], cur[2]])
        cur[2] += 1
        CUR[0], STAGE[0] = {}, "A"
        try:
            return orig_cc(P, closed, others, prm)
        finally:
            recs.append(CUR[0])
            STAGE[0] = "-"

    def record(*a, **k):
        was, STAGE[0] = STAGE[0], "A"
        try:
            return orig_record(*a, **k)
        finally:
            STAGE[0] = was

    def rec(site, kind, d, g, ref, flip=0, g0=None):
        if STAGE[0] == "A" and CUR[0] is not None:
            dd, gg = np.atleast_1d(np.asarray(d, float)), np.asarray(g, float)
            gb = np.broadcast_to(gg, dd.shape)
            with np.errstate(invalid="ignore"):
                ins = int(np.sum(dd <= gb)) if dd.size else 0
            r = CUR[0].setdefault(site, [0, 0, 0, 0, 0.0])
            r[0], r[1], r[2], r[3] = r[0] + 1, r[1] + int(dd.size), r[2] + int(flip), r[3] + ins
            r[4] += float(sum(float(x) for x in gb.ravel()))   # the guard values, summed in call order

    def suite_read(ins, prm=None):
        INSIDE[0] = True
        cur[2] = 0
        try:
            return orig_sr(ins, prm)
        finally:
            INSIDE[0] = False

    def tracer(frame, event, arg):
        if frame.f_code is orig_cc.__code__:
            def local(fr, ev, a):
                if ev == "line" and fr.f_lineno == cut and STAGE[0] == "A":
                    STAGE[0] = "B"
                return local
            return local
        return None

    def take(P, closed, X):   # --fast: the input as read_case hands it, no reading
        P = np.asarray(P, float)
        assert P.ndim == 2 and P.shape[1] == 2, P.shape
        cols.vector("P", P)
        cols.scalar("closed", 1 if closed else 0, "|u1")
        cols.scalar("metal_left", 1, "|u1")
        cols.scalar("guard_X", X)
        index.append([cur[0], cur[1], cur[2]])
        cur[2] += 1

    mod.classify_chain, mod.record, mod.suite_read = classify_chain, record, suite_read
    if SITES:
        G.REC_DIR, G._rec = "stagea-inputs", rec
        sys.settrace(tracer)
    run(mod, cur, take if FAST else None)
    sys.settrace(None)
    AL.save(OUT + "-in.npz", cols.arrays(), deflate=not STORED)
    with open(OUT + "-in.index.json", "w") as f:
        json.dump(dict(set=SET, head=head(), chains=index), f)
    if SITES:
        with open(OUT + "-sites.jsonl", "w") as f:
            for k, r in enumerate(recs):
                r = {s: v[:4] + [v[4] if np.isfinite(v[4]) else None] for s, v in r.items()}   # JSON: no NaN
                f.write(json.dumps(dict(k=k, s=r), sort_keys=True) + "\n")
    import resource
    print(json.dumps(dict(set=SET, chains=len(index), sites=SITES, peak_rss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)))


def run(mod, cur, take=None):
    fams = H.FAM.families()
    for name in [n for n in sorted(fams) if ONLY is None or n in ONLY]:
        fam = fams[name]
        for ch in fam["chains"]:
            ch["_len"] = sum(sg.length for sg in ch["segs"])
        for c in H.cases(False)[:NCASES]:
            cur[:] = [name, H.tag(c), 0]
            if take is not None:   # read_case's own input (rm=False, no start shift): build()'s chains, X by begin()
                ins = [dict(P=ch["P"], closed=ch["closed"]) for ch in H.build(fam, c, name)]
                mod._G.begin(ins)
                for ch in ins:
                    take(ch["P"], ch["closed"], float(mod._G.STATE["X"]))
            else:
                H.read_case(mod, fam, c, name, rm=False)


if __name__ == "__main__":
    main()
