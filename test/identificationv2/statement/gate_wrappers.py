# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2, worker B (design note 10.2 G1, 11.3 B6): THE PER-POINT GATE of the C++ statement.
  python gate_wrappers.py points <identv2 lane> <set> <out.npz> [--part=i/n]
writes the harness's design points of every chain of a set (read_case's sq: u = arange(0, len, du_R R) mapped through the
node parameters onto the chain's arclength; rot 23.7, no start shift), chains in the dump tools' order (sorted families,
cases, chains), as 'q' with its CSR 'q.off', and <out>.index.json (per chain: family, case tag, chain k). No statement is
run: harness.build alone (SUITE_INPUT_FILTER=exact-r19e, SUITE_INPUT_WRITE=full-r19f, as the goldens were written).
  python gate_wrappers.py golden <C++ read dir|npz> <points .index.json> <golden dir> [--tau=1e-7] [--json=out.json]
compares palace-idv2-bridge read's per-point columns with a golden set (golden-r19h-<set> or golden-r19g-<set>), family by
family: code nsub band mask coarse poly tail tail_cls EXACT, theta L kR within tau (NaN where NaN), and the golden's ctx /
ctx_cls all NaN / 'nan' (the provider's, not the statement's). Exit 0 when every family read is equal.
  python gate_wrappers.py layout <C++ read dir|npz> <points .index.json> <out dir>
writes the C++ columns (palace-idv2-bridge fullread or read) in THE GOLDEN LAYOUT (design note 9.2): per family
<family>.npz with the goldens' fields and dtypes (per-chain CSR off, the case tags; ctx NaN, ctx_cls 'nan').
  python gate_wrappers.py g1 <identv2 lane> <layout dir> <golden dir> --json=out.json [--tau=1e-7]
G1 BOTH WAYS (MINOR-2): the rule lane's rules19g/cmp19g.py <layout> <golden> and <golden> <layout>; exit 0 only when
both list every golden family, none missing, all discrete-equal with keys within tau, and the field sets are equal.
  python gate_wrappers.py g5 <identv2 lane> <layout dir> <base 13's goldens of the set> <g19h-vs-19f record> --json=out.json
G5 THE ORACLE: cmp19g.py of the C++ against base 13's re-read, per family and case the same differences as the rule
lane's record of golden-r19h against golden-r19f. Exit 0 when every family agrees.
  python gate_wrappers.py checks <harness json of the C++> <the pinned pass's harness json> --json=out.json [--tol=1e-7]
THE HARNESS'S CHECKS WITH THE C++ AS CANDIDATE (N2; harness.py --classifier cpp_statement.py): per family every report
field but 'seconds' equal to the pinned pass's (floats within tol absolute), the bars equal. Exit 0 when all are.
  python gate_wrappers.py battery <identv2 lane> <out dir> <nproc> --json=out.json [--record=g19g]
G3 THE BATTERY (MINOR-3): the battery's reader over cpp_statement.py (PALACE_IDV2_BRIDGE), its rows EQUAL field by field to
battery/record-r10a-<record>.json, check F's P-1 readings as cmp_record names them. Exit 0 when all are.
  python gate_wrappers.py uturns <identv2 lane> <nproc> --json=out.json
G10 THE 180-DEGREE TURN: main's two U-turn families through cpp_statement.py by rules19h/tools/r1cases19h.py's reader
(drawn, reversed, mirrored, both), per case EQUAL to that reader's rows of the pinned file. Exit 0 when all are.
  python gate_wrappers.py sites <DECISIONS-r19h.tsv> <tally>... --sources=<stage B's .cpp,...> [--json=out.json]
compares the guard's per-site tally of stage B and read() (palace-idv2-bridge record, one file per set) summed over the
sets with the record's DECISIONS rows (calls, values, values inside the guard, values flipped, values inside the raised
guard only: EQUAL; the largest raise g / g0 within 1e-9 relative) (the record's runs read the harness's checks too: informative).
  python gate_wrappers.py record <identv2 lane> <set> <out dir>
  python gate_wrappers.py recsites <record dir> <tally> --sources=<stage B's .cpp,...> [--json=out.json]
the pinned file's own GUARD19H_RECORD of the gates' reading (suite_read and each chain's first at(); read_case's later
reads off) and its per-site compare with the C++ tally of the same set: calls, values, values inside the guard and inside
the raised guard only EQUAL, the largest raise within 1e-9 relative; the flips (plain against pinned) EQUAL at every site
but the two of FLIP_EXEMPT, whose counts are listed.
  python gate_wrappers.py pysum
prints the unit case's table of Python's built-in sum() over its drawn cases (test-identificationv2members.cpp).
  python gate_wrappers.py fsum
prints the unit case's table of math.fsum over its drawn cases (round 19i's one sum rule; test-identificationv2kernels.cpp).
Not run by CTest. REFUSES an interpreter other than CPython 3.12 or later (review MINOR-4, ruling P2-R19: the built-in
sum() of floats is compensated from CPython 3.12 and plain before it, and the design points sum segment lengths with it,
until round 19i states the sums); every file it makes names the interpreter (python, numpy)."""
import json
import os
import platform
import re
import sys

if sys.implementation.name != "cpython" or sys.version_info < (3, 12):
    raise SystemExit("gate_wrappers: %s %s refused: the pinned sums need CPython 3.12 or later (ruling P2-R19)"
                     % (platform.python_implementation(), platform.python_version()))

import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import asset_layout as AL  # noqa: E402

INTERP = dict(python=platform.python_version(), numpy=np.__version__)   # written into every output
_NUMBER = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")   # a number inside a harness report's text

EXACT = ("code", "nsub", "band", "mask", "coarse", "poly", "tail", "tail_cls")
KEYS = ("theta", "L", "kR")
TAIL = {v: k for k, v in AL.TAIL.items() if k is not None}   # TailCode -> the golden's name
# THE TWO SITES WHOSE FLIPS ARE NOT COMPARED (review MINOR-3, ruling P2-R19): their values sit at exact ties (a node at a
# piece cut; a piece length a multiple of R / 8), where the plain answer (not the pinned one) follows the round-off of
# the value: the plain answers differ there, the pinned answers do not; their counts are listed beside the compare.
FLIP_EXEMPT = ("10a:444:39", "10a:446:24")
# the sets' family lists, as dump_chain_reading.py names them
FAMS = dict(main="families", map="families_r12", att="families_r13", r15="families_r15", scan="families_r15scan",
            r16="families_r16", r17="families_r17", bd="families_r17bd", r18="families_r18", r19="families_r19")


def points(L, SET, OUT, part):
    """read_case's design points [harness.py:221-227], per chain in the dump tools' order."""
    os.environ.update(SUITE_P2_FORM="r10a", SUITE_INPUT_FILTER="exact-r19e", SUITE_INPUT_WRITE="full-r19f",
                      SUITE_FAMILIES=FAMS[SET], GUARD19H_MODE="pin", PYTHONDONTWRITEBYTECODE="1")
    if SET == "bd":
        os.environ.update(SUITE_PB_CAPS=L + "/curve-suite/pb_caps_r15.json", PROVIDER15_ARMS=L + "/proofs/arms_r16.json")
    sys.path[:0] = [L + "/curve-suite", L + "/proofs"]
    import harness as H
    PI, PN = (int(x) for x in part.split("/"))
    fams = H.FAM.families()
    every = sorted(fams)
    q, off, index = [], [0], []
    for name in every[PI * len(every) // PN:(PI + 1) * len(every) // PN]:
        fam = fams[name]
        for ch in fam["chains"]:
            ch["_len"] = sum(sg.length for sg in ch["segs"])
        for c in H.cases(False):
            for k, ch in enumerate(H.build(fam, c, name, 23.7)):
                s = H.node_s(ch["P"], ch["closed"])
                U = ch["U"]
                U2 = np.r_[U, U[0] + ch["T"]] if ch["closed"] else U
                u = np.arange(0.0, fam["chains"][k]["_len"], H.BARS["du_R"] * H.R)
                q.append(np.interp(u, U2, s))
                off.append(off[-1] + len(u))
                index.append([name, H.tag(c), k])
    np.savez(OUT, **{"q": np.concatenate(q) if q else np.zeros(0), "q.off": np.asarray(off, "<i8")})
    with open(OUT[:-4] + ".index.json", "w") as f:
        json.dump(dict(set=SET, part=part, chains=index, **INTERP), f)
    print(json.dumps(dict(set=SET, part=part, chains=len(index), points=off[-1], **INTERP)))


def record(L, SET, OUT_DIR):
    """the pinned file's own GUARD19H_RECORD of a set read as the gates read it (read_case, rm off: suite_read, then each
    chain's at() at its design points), written to OUT_DIR/rec-<pid>.json by guard_r19h's flush."""
    os.environ.update(SUITE_P2_FORM="r10a", SUITE_INPUT_FILTER="exact-r19e", SUITE_INPUT_WRITE="full-r19f",
                      SUITE_FAMILIES=FAMS[SET], GUARD19H_MODE="pin", GUARD19H_RECORD=OUT_DIR, PYTHONDONTWRITEBYTECODE="1")
    if SET == "bd":
        os.environ.update(SUITE_PB_CAPS=L + "/curve-suite/pb_caps_r15.json", PROVIDER15_ARMS=L + "/proofs/arms_r16.json")
    sys.path[:0] = [L + "/curve-suite", L + "/proofs"]
    import harness as H
    import guard_r19h as GR
    mod = H.load(L + "/proofs/classify_r10a_h.py")
    orig, on = mod.suite_read, GR.REC_DIR

    def first_at(at0):
        """each chain's first at() (the design points) recorded; read_case's later reads (its own checks) not."""
        seen = [False]

        def at(q):
            GR.REC_DIR = "" if seen[0] else on
            seen[0] = True
            try:
                return at0(q)
            finally:
                GR.REC_DIR = ""
        return at

    def wrapped(ins, prm=None):
        GR.REC_DIR = on
        try:
            rd = orig(ins, prm)
        finally:
            GR.REC_DIR = ""
        for r in rd:
            r["at"] = first_at(r["at"])
        return rd
    mod.suite_read = wrapped
    fams = H.FAM.families()
    for name in sorted(fams):
        fam = fams[name]
        for ch in fam["chains"]:
            ch["_len"] = sum(sg.length for sg in ch["segs"])
        for c in H.cases(False):
            H.read_case(mod, fam, c, name, rm=False)
    GR.REC_DIR = on
    GR.flush()
    os.makedirs(OUT_DIR, exist_ok=True)
    with open(os.path.join(OUT_DIR, "interpreter.json"), "w") as f:   # not a rec-*.json: recsites skips it
        json.dump(INTERP, f)
    guard_r19h = GR
    print(json.dumps(dict(set=SET, record=OUT_DIR, sites=len(guard_r19h._REC), **INTERP)))


def recsites(REC_DIR, tally, sources, out_json):
    """one set: the C++ tally of stage B's call strings against the pinned file's record of the same reading (record
    above): calls, values, values inside the guard and inside the raised guard only EQUAL; the largest raise within 1e-9
    relative; the flips EQUAL at every site but FLIP_EXEMPT's two (cpp / record [3]), listed with their counts."""
    import re
    want = set()
    for src in sources:
        for m in re.finditer(r"\bk(10a|r6)_(\d+)_(\d+)([a-z]?)\b", open(src).read()):
            want.add("%s:%s:%s%s" % m.groups())
    S, RA = {}, {}
    for f in sorted(os.listdir(REC_DIR)):
        if f.startswith("rec-") and f.endswith(".json"):
            d = json.load(open(os.path.join(REC_DIR, f)))
            S.update(d["sites"])
            RA.update(d["raise_"])
    cpp = {}
    for line in open(tally):
        if not line.startswith("#") and line.strip():
            s, c, v, i, fl, q, mr, nr = line.split("\t")
            cpp[s] = ([int(c), int(v), int(i), int(fl), int(nr)], float(mr), float(q))
    rows = []
    for s in sorted(want):
        c, mr, q = cpp.get(s, ([0, 0, 0, 0, 0], 1.0, float("inf")))
        e, ra = S.get(s, {}), RA.get(s, {})
        rec = [int(e.get("calls", 0)), int(e.get("n", 0)), int(e.get("n_in", 0)), int(e.get("n_flip", 0)),
               int(ra.get("n_raised", 0))]
        rmr = float(ra.get("max_raise", 1.0))
        # the flips (values whose plain answer differs from the pinned one) are compared at every site but FLIP_EXEMPT
        keep = (0, 1, 2, 4) if s in FLIP_EXEMPT else (0, 1, 2, 3, 4)
        ok = [rec[k] for k in keep] == [c[k] for k in keep] and \
            abs(mr - rmr) <= 1e-9 * max(abs(mr), abs(rmr))
        rows.append(dict(site=s, cpp=c, record=rec, max_raise=mr, max_raise_record=rmr, min_q=q,
                         min_q_record=float(e.get("min_q", float("inf"))), equal=ok))
    equal = sum(1 for r in rows if r["equal"])
    head = dict(record=REC_DIR, tally=tally, sites=len(rows), equal=equal, **INTERP,
                flips_not_compared={r["site"]: dict(cpp=r["cpp"][3], record=r["record"][3]) for r in rows
                                    if r["site"] in FLIP_EXEMPT})
    if out_json:
        with open(out_json, "w") as f:
            json.dump(dict(head, rows=rows), f, indent=1)
    print(json.dumps(dict(head, differ=[r["site"] for r in rows if not r["equal"]][:12])))
    return 0 if equal == len(rows) else 1


def lcg_values(n, spread):
    """the test values of Python's built-in sum (test-identificationv2members.cpp draws the same): binary64 exactly,
    mantissa m in [-2^52, 2^52) times 2^(e - 52), e in [-spread, spread], from a 64-bit LCG seeded n 1000 + spread."""
    import math
    s, out, M = n * 1000 + spread, [], (1 << 64) - 1
    for _ in range(n):
        s = (s * 6364136223846793005 + 1442695040888963407) & M
        m = ((s >> 11) & ((1 << 53) - 1)) - (1 << 52)
        s = (s * 6364136223846793005 + 1442695040888963407) & M
        e = (s >> 33) % (2 * spread + 1) - spread
        out.append(math.ldexp(float(m), e - 52))
    return out


def pysum_cases():
    """prints, as C++ for the unit case, Python's built-in sum() of each drawn case (sizes 1..64, 100, 128, 200, 333, 400;
    spreads 0, 20, 60) and how many a plain left-to-right sum misses."""
    import platform
    rows, plain = [], 0
    for spread in (0, 20, 60):
        for n in list(range(1, 65)) + [100, 128, 200, 333, 400]:
            v = lcg_values(n, spread)
            r = 0.0
            for x in v:
                r += x
            got = sum(v)
            plain += r != got
            rows.append('    {%d, %d, "%s"},' % (n, spread, got.hex()))
    print("// Python %s's built-in sum() (gate_wrappers.py pysum); a plain sum differs on %d of %d."
          % (platform.python_version(), plain, len(rows)))
    print("\n".join(rows))


def fsum_cases():
    """prints, as C++ for the unit case of THE ONE SUM RULE (round 19i, R19I-R4; test-identificationv2kernels.cpp), math.fsum
    of each drawn case (sizes 1, 2, 3, 5, 8, 9, 16, 33, 64, 100, 400; spreads 0, 20, 60; a cancel case appends the negatives
    of the first half of the drawn values) and how many a plain left-to-right sum misses."""
    import math
    import platform
    rows, plain = [], 0
    for spread in (0, 20, 60):
        for cancel in (0, 1):
            for n in (1, 2, 3, 5, 8, 9, 16, 33, 64, 100, 400):
                v = lcg_values(n, spread)
                v = v + [-x for x in v[: n // 2]] if cancel else v
                r = 0.0
                for x in v:
                    r += x
                got = math.fsum(v)
                plain += r != got
                rows.append('    {%d, %d, %d, "%s"},' % (n, spread, cancel, got.hex()))
    print("// Python %s's math.fsum (gate_wrappers.py fsum); a plain sum differs on %d of %d."
          % (platform.python_version(), plain, len(rows)))
    print("\n".join(rows))


def family_differs(cpp, lo, hi, offs, g, tau):
    """the fields of one family that differ from its golden (the chains' point counts first)."""
    if not np.array_equal(np.diff(offs), np.diff(g["off"])):
        return ["off"]
    bad = []
    for f in EXACT:
        a = cpp[f][lo:hi]
        a = np.array([TAIL[int(x)] for x in a], dtype=g[f].dtype) if f == "tail_cls" else a.astype(g[f].dtype)
        if not np.array_equal(a, g[f]):
            bad.append(f)
    for f in KEYS:
        a, b = cpp[f][lo:hi], g[f]
        same = (a == b) | (np.isnan(a) & np.isnan(b)) | (np.abs(a - b) <= tau)
        if not same.all():
            bad.append(f)
    if not (np.isnan(g["ctx"]).all() and (g["ctx_cls"] == "nan").all()):
        bad.append("ctx")   # the statement's goldens carry no context reading
    return bad


def golden(CPP, INDEX, GOLD, tau, out_json):
    cpp, chains = AL.load(CPP), json.load(open(INDEX))["chains"]
    off, fams = cpp["off"], {}
    for i, (fam, _, _) in enumerate(chains):
        fams.setdefault(fam, []).append(i)
    rows = []
    for fam, ch in fams.items():
        if ch != list(range(ch[0], ch[-1] + 1)):
            raise SystemExit("golden: the chains of %s are not contiguous" % fam)
        lo, hi = int(off[ch[0]]), int(off[ch[-1] + 1])
        with np.load(os.path.join(GOLD, fam + ".npz")) as z:
            g = {k: z[k] for k in z.files}
        rows.append(dict(family=fam, points=hi - lo, differ=family_differs(cpp, lo, hi, off[ch[0]:ch[-1] + 2], g, tau)))
    equal = sum(1 for r in rows if not r["differ"])
    head = dict(golden=GOLD, families=len(rows), equal=equal, points=int(sum(r["points"] for r in rows)), tau=tau,
                **INTERP)
    if out_json:
        with open(out_json, "w") as f:
            json.dump(dict(head, rows=rows), f, indent=1)
    print(json.dumps(dict(head, differ=[r["family"] for r in rows if r["differ"]][:10])))
    return 0 if equal == len(rows) else 1


# THE GOLDEN LAYOUT (design note 9.2): a golden set's per-family fields, in its order and dtypes (strings: numpy's)
GOLDEN_FIELDS = ("code", "nsub", "band", "mask", "coarse", "poly", "tail", "tail_cls", "ctx", "ctx_cls", "theta", "L",
                 "kR", "off", "tags")
GOLDEN_DTYPE = dict(code=np.int64, nsub=np.int64, band=bool, mask=np.int64, coarse=bool, poly=bool, tail=bool)
CMP19G = os.path.join("rules19g", "cmp19g.py")   # in the rule lane: <dirA> <dirB> <out.json> [key_tol]


def families_of(chains):
    """family -> its chains' indices, contiguous as the dump tools order them."""
    fams = {}
    for i, (fam, _, _) in enumerate(chains):
        fams.setdefault(fam, []).append(i)
    for fam, ch in fams.items():
        if ch != list(range(ch[0], ch[-1] + 1)):
            raise SystemExit("the chains of %s are not contiguous" % fam)
    return fams


def layout(CPP, INDEX, OUT):
    """the bridge's per-point columns as a golden set: per family <family>.npz with GOLDEN_FIELDS (the per-chain CSR
    'off', the case tags in order; ctx NaN and ctx_cls 'nan': the provider's, not the statement's)."""
    cpp, chains = AL.load(CPP), json.load(open(INDEX))["chains"]
    off = cpp["off"]
    os.makedirs(OUT, exist_ok=True)
    for fam, ch in families_of(chains).items():
        lo, hi = int(off[ch[0]]), int(off[ch[-1] + 1])
        col = {f: cpp[f][lo:hi].astype(t) for f, t in GOLDEN_DTYPE.items()}
        u, inv = np.unique(cpp["tail_cls"][lo:hi], return_inverse=True)
        col["tail_cls"] = np.array([TAIL[int(v)] for v in u] or [""], dtype="<U24")[inv.reshape(-1)]
        col["ctx"], col["ctx_cls"] = np.full(hi - lo, np.nan), np.full(hi - lo, "nan", dtype="<U24")
        col.update({f: cpp[f][lo:hi].astype(np.float64) for f in KEYS})
        col["off"] = (off[ch[0]:ch[-1] + 2] - lo).astype(np.int64)
        tags = [chains[i][1] for i in ch]
        col["tags"] = np.array([t for k, t in enumerate(tags) if k == 0 or tags[k - 1] != t])
        np.savez_compressed(os.path.join(OUT, fam + ".npz"), **{f: col[f] for f in GOLDEN_FIELDS})
    print(json.dumps(dict(layout=OUT, families=len(families_of(chains)), points=int(off[-1]), **INTERP)))
    return 0


def g1(LANE, PROD, GOLD, tol, out_json):
    """G1 BOTH WAYS (design note 10.2, MINOR-2): cmp19g.py <product> <golden> and <golden> <product> (it reads its FIRST
    argument's families and fields); 0 only when both ways list every golden family, none missing, each discrete-equal
    with keys within tol, and the FIELD SETS EQUAL."""
    import subprocess
    names = lambda d: sorted(f[:-4] for f in os.listdir(d) if f.endswith(".npz"))
    res = {}
    for way, (a, b) in dict(pg=(PROD, GOLD), gp=(GOLD, PROD)).items():
        j = "%s.%s.json" % (out_json, way)
        subprocess.run([sys.executable, os.path.join(LANE, CMP19G), a, b, j, repr(tol)], check=True,
                       stdout=subprocess.DEVNULL)
        res[way] = json.load(open(j))["families"]
    fields = [f for f in names(GOLD) if os.path.exists(os.path.join(PROD, f + ".npz")) and
              sorted(np.load(os.path.join(PROD, f + ".npz")).files) != sorted(np.load(os.path.join(GOLD, f + ".npz")).files)]
    c = {k: [sum(1 for v in res[w].values() if v.get(k)) for w in ("pg", "gp")] for k in ("missing", "bit", "disc", "keys")}
    n = len(names(GOLD))
    dmax = {k: max([v.get("dmax", {}).get(k, 0.0) for v in res["pg"].values()] + [0.0]) for k in KEYS}
    head = dict(product=PROD, golden=GOLD, key_tol=tol, golden_files=n, files=[len(res["pg"]), len(res["gp"])], **c,
                key_max_diff=dmax, field_sets_differ=fields, **INTERP)
    head["equal"] = (head["files"] == [n, n] and c["missing"] == [0, 0] and c["disc"] == [n, n] and
                     c["keys"] == [n, n] and not fields)
    with open(out_json, "w") as f:
        json.dump(head, f, indent=1)
    print(json.dumps(head))
    return 0 if head["equal"] else 1


def g5(LANE, PROD, REF, RECORD, tol, out_json):
    """G5 THE ORACLE ON THE FILTERED INPUT (design note 10.2): the C++ in the golden layout (PROD) against base 13's re-read
    of the set (REF: identv2-ref/base13/runs/oracle/gold-canon13/<set>: the reference's own filter and seam) by cmp19g.py,
    family by family and case by case, against the rule lane's record of golden-r19h against golden-r19f (RECORD:
    rules19h/scratch/g19h-vs-19f/<set>.json; base 13 equals golden-r19f where its record compares): the same families
    missing, discrete-equal, keys-equal, and the same cases with the same fields. Exit 0 when every family agrees."""
    import subprocess
    j = out_json + ".cmp.json"
    subprocess.run([sys.executable, os.path.join(LANE, CMP19G), PROD, REF, j, repr(tol)], check=True,
                   stdout=subprocess.DEVNULL)
    got, rec = json.load(open(j))["families"], json.load(open(RECORD))["families"]
    form = lambda v: (bool(v.get("missing")), v.get("disc"), v.get("keys"),  # noqa: E731
                      {c: sorted(f) for c, f in v.get("cases", {}).items()})
    differ = sorted(f for f in set(got) | set(rec) if f not in got or f not in rec or form(got[f]) != form(rec[f]))
    head = dict(product=PROD, reference=REF, record=RECORD, key_tol=tol, families=len(set(got) | set(rec)),
                agree=len(set(got) | set(rec)) - len(differ), differing_from_reference=sum(1 for v in got.values()
                if not (v.get("disc") and v.get("keys"))), differ=differ, **INTERP)
    with open(out_json, "w") as f:
        json.dump(head, f, indent=1)
    print(json.dumps(dict(head, differ=differ[:12])))
    return 0 if not differ else 1


def sites(TSV, tallies, sources, out_json):
    """stage B's guarded call strings (every k<site> its sources call) against the record's DECISIONS rows: the counts
    EQUAL and the largest raise within 1e-9 relative; the smallest margin / guard beside the record's."""
    import re
    want = set()
    for src in sources:
        for m in re.finditer(r"\bk(10a|r6)_(\d+)_(\d+)([a-z]?)\b", open(src).read()):
            want.add("%s:%s:%s%s" % m.groups())
    cpp = {}
    for path in tallies:
        for line in open(path):
            if line.startswith("#") or not line.strip():
                continue
            s, c, v, i, f, q, mr, nr = line.split("\t")
            r = cpp.setdefault(s, [0, 0, 0, 0, 0, float("inf"), 1.0])
            r[:5] = [x + int(y) for x, y in zip(r[:5], (c, v, i, f, nr))]
            r[5], r[6] = min(r[5], float(q)), max(r[6], float(mr))
    rec = {}
    with open(TSV) as f:
        head = f.readline().rstrip("\n").split("\t")
        for line in f:
            row = dict(zip(head, line.rstrip("\n").split("\t")))
            rec[row["id"]] = row
    rows = []
    for s in sorted(want | set(cpp)):
        c, r = cpp.get(s, [0, 0, 0, 0, 0, float("inf"), 1.0]), rec.get(s)
        cols = ("calls", "values", "values_inside_19h_guard", "values_flipped", "values_inside_g19h_not_g19g")
        want_c = [int(r[k] or 0) for k in cols] if r else None   # '' = none recorded (no 19g guard: argmin0, sort_by)
        mr = float(r["max_g19h_over_g19g"] or 1.0) if r else None
        same_raise = mr is not None and abs(c[6] - mr) <= 1e-9 * max(abs(c[6]), abs(mr))
        keep = (0, 1, 2, 4) if s in FLIP_EXEMPT else (0, 1, 2, 3, 4)   # the flips as recsites compares them
        rows.append(dict(site=s, cpp=c[:5], record=want_c, max_raise=c[6], max_raise_record=mr,
                         equal=want_c is not None and [want_c[k] for k in keep] == [c[k] for k in keep] and same_raise,
                         min_q=c[5],
                         min_q_record=float(r["min_margin_19h_guards"] or "inf") if r else None))
    equal = sum(1 for r in rows if r["equal"])
    head = dict(record=TSV, sites=len(rows), equal=equal, sets=len(tallies), **INTERP)
    if out_json:
        with open(out_json, "w") as f:
            json.dump(dict(head, rows=rows), f, indent=1)
    print(json.dumps(dict(head, differ=[r["site"] for r in rows if not r["equal"]][:12])))
    return 0 if equal == len(rows) else 1


def _same(x, y, tol):
    """two values of a harness report: floats within tol absolute (NaN = NaN), lists element by element, a text's numbers
    within tol and the rest of it equal (a fail message prints a round-off figure), else equal."""
    if isinstance(x, list) and isinstance(y, list):
        return len(x) == len(y) and all(_same(u, v, tol) for u, v in zip(x, y))
    if isinstance(x, str) and isinstance(y, str):
        nx, ny = _NUMBER.findall(x), _NUMBER.findall(y)
        return _NUMBER.sub("#", x) == _NUMBER.sub("#", y) and all(abs(float(u) - float(v)) <= tol for u, v in zip(nx, ny))
    if isinstance(x, float) or isinstance(y, float):
        if not isinstance(x, (int, float)) or not isinstance(y, (int, float)):
            return False
        return x == y or abs(x - y) <= tol or (np.isnan(x) and np.isnan(y))
    return x == y


def checks(OURS, PINNED, tol, out_json):
    """the harness's report of the C++ candidate (harness.py --classifier cpp_statement.py --json) against the pinned
    pass's of the same set (rules19h/scratch/gold/suite-<set>.json): per family every field but 'seconds' (_same), the
    bars equal; the differing fields listed per family. Exit 0 when every family of both is equal."""
    a, b = (json.load(open(p)) for p in (OURS, PINNED))
    fa, fb = ({r["family"]: r for r in x["families"]} for x in (a, b))
    fams, diff = sorted(set(fa) | set(fb)), {}
    for fam in fams:
        ra, rb = fa.get(fam, {"missing": 1}), fb.get(fam, {"missing": 1})
        d = [k for k in sorted(set(ra) | set(rb)) if k != "seconds" and not _same(ra.get(k), rb.get(k), tol)]
        diff.update({fam: d} if d else {})
    out = dict(ours=OURS, pinned=PINNED, tol=tol, families=len(fams), equal=len(fams) - len(diff),
               bars_equal=a["bars"] == b["bars"], differ=diff, **INTERP)
    with open(out_json, "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(dict(out, differ=sorted(diff)[:12])))
    return 0 if not diff and out["bars_equal"] else 1


def battery(LANE, OUT, nproc, record_name, out_json):
    """G3 THE BATTERY (design note 10.2; MINOR-3): every stored polyline read through cpp_statement.py by the battery's
    own reader (read_battery.read_shape, the exact filter; its reads written under OUT, the polylines and c2 flags linked),
    its rows made by table_battery.rows_of and asserted EQUAL, field by field, to record-r10a-<record_name>.json; check F's
    P-1 readings counted against cmp_record's named readings. Exit 0 when every row is equal and every P-1 as named."""
    from multiprocessing import Pool
    if os.environ.setdefault("SUITE_INPUT_FILTER", "exact-r19e") != "exact-r19e":
        raise SystemExit("battery: the record was read through exact-r19e")
    B = os.path.join(LANE, "curve-suite", "battery")
    sys.path.insert(1, B)
    import cmp_record as CR, read_battery as RB, table_battery as TB  # noqa: E401
    os.makedirs(OUT, exist_ok=True)
    for f in ("polylines", "c2-flags.json"):
        os.path.lexists(os.path.join(OUT, f)) or os.symlink(os.path.join(B, f), os.path.join(OUT, f))
    RB.HERE = TB.HERE = OUT
    tag, names = "cpp-" + record_name, sorted(f[:-4] for f in os.listdir(os.path.join(B, "polylines")) if f.endswith(".npz"))
    with Pool(nproc) as pool:
        read = sum(k for _, k in pool.imap_unordered(RB.read_shape, [("cpp_statement", tag, n) for n in names]))
    key = lambda c: (c["shape"], c["ch"])  # noqa: E731
    rows = {key(r): r for r in TB.rows_of(tag)}
    rec = {key(r): r for r in json.load(open(os.path.join(B, "record-r10a-%s.json" % record_name)))["cases"]}
    differ = sorted("%s/%s" % k for k in set(rows) | set(rec) if rows.get(k) != rec.get(k))
    p1 = [CR.p1(r) for r in rows.values() if CR.p1(r)]
    named = sum(1 for s, got in p1 if CR.P1["t10a-" + record_name][s] == got)
    out = dict(record="record-r10a-%s.json" % record_name, shapes=len(names), cases_read=read, rows=len(rows),
               record_rows=len(rec), equal=len(set(rows) | set(rec)) - len(differ), fails=sum(r["fail"] for r in rows.values()),
               p1=len(p1), p1_as_named=named, differ=differ, **INTERP)
    with open(out_json, "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(dict(out, differ=differ[:12])))
    return 0 if not differ and named == len(p1) else 1


_U = {}   # per process (G10): the rule lane's U-turn reader and main's families, loaded once


def _uturn_job(arg):
    import cpp_statement as CPP
    RC, (name, i) = _U["RC"], arg
    if "fams" not in _U:
        _U["fams"] = RC.H.FAM.families()
        for f in RC.FAMS:
            for ch in _U["fams"][f]["chains"]:
                ch["_len"] = sum(sg.length for sg in ch["segs"])
    c = RC.H.cases(False)[i]
    return name, RC.H.tag(c), RC.one_case(CPP, _U["fams"][name], c, name)


def uturns(LANE, nproc, out_json):
    """G10 THE 180-DEGREE TURN (design note 10.2; R19H.A-1 (i)): main's two U-turn families, every case, through
    cpp_statement.py by the rule lane's own reader (rules19h/tools/r1cases19h.py one_case: AS DRAWN, REVERSED, MIRRORED,
    MIRRORED + REVERSED; the chains are open: no renumbered reading) against that reader's rows of classify_r10a_h
    (rules19h/scratch/r1cases.json.rows.jsonl): per case the folds, S-FOLD points and class / member differences outside
    the bands EQUAL; counted beside: the cases whose four readings agree (folds, S-FOLD points, no difference)."""
    import multiprocessing as mp
    argv, sys.argv = sys.argv, sys.argv[:1]   # r1cases19h takes its families from sys.argv at import
    sys.path.insert(1, os.path.join(LANE, "rules19h", "tools"))
    import r1cases19h as RC
    sys.argv, _U["RC"] = argv, RC
    jobs = [(f, i) for f in RC.FAMS for i in range(len(RC.H.cases(False)))]
    with mp.get_context("fork").Pool(nproc) as pool:
        got = {(n, t): o for n, t, o in pool.imap_unordered(_uturn_job, jobs, chunksize=4)}
    rec = {}
    for line in open(os.path.join(LANE, "rules19h", "scratch", "r1cases.json.rows.jsonl")):
        m, n, t, o = json.loads(line)
        rec.update({(n, t): o} if m == "classify_r10a_h" else {})
    agree = lambda rows: sum(1 for o in rows.values() if len(set(o["folds"].values())) == 1  # noqa: E731
                             and len(set(o["sfold"].values())) == 1 and not any(o["diff"].values()))
    differ = sorted("%s/%s" % k for k in set(got) | set(rec) if got.get(k) != rec.get(k))
    out = dict(record="rules19h/scratch/r1cases.json.rows.jsonl (classify_r10a_h)", families=RC.FAMS, cases=len(got),
               record_cases=len(rec), equal=len(set(got) | set(rec)) - len(differ), four_agree=agree(got),
               four_agree_record=agree(rec), with_folds=sum(1 for o in got.values() if o["folds"]["drawn"]), differ=differ, **INTERP)
    with open(out_json, "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(dict(out, differ=differ[:12])))
    return 0 if not differ else 1


if __name__ == "__main__":
    opt = {a.split("=")[0]: a.split("=", 1)[1] for a in sys.argv[2:] if a.startswith("--")}
    arg = [a for a in sys.argv[2:] if not a.startswith("--")]
    if len(sys.argv) > 1 and sys.argv[1] == "points" and len(arg) == 3:
        points(*arg, opt.get("--part", "0/1"))
    elif len(sys.argv) > 1 and sys.argv[1] == "golden" and len(arg) == 3:
        sys.exit(golden(*arg, float(opt.get("--tau", "1e-7")), opt.get("--json")))
    elif len(sys.argv) > 1 and sys.argv[1] == "layout" and len(arg) == 3:
        sys.exit(layout(*arg))
    elif len(sys.argv) > 1 and sys.argv[1] == "g1" and len(arg) == 3 and opt.get("--json"):
        sys.exit(g1(*arg, float(opt.get("--tau", "1e-7")), opt["--json"]))
    elif len(sys.argv) > 1 and sys.argv[1] == "pysum":
        pysum_cases()
    elif len(sys.argv) > 1 and sys.argv[1] == "fsum":
        fsum_cases()
    elif len(sys.argv) > 1 and sys.argv[1] == "record" and len(arg) == 3:
        record(*arg)
    elif len(sys.argv) > 1 and sys.argv[1] == "recsites" and len(arg) == 2:
        src = opt.get("--sources", "").split(",")
        sys.exit(recsites(arg[0], arg[1], [s for s in src if s], opt.get("--json")))
    elif len(sys.argv) > 1 and sys.argv[1] == "sites" and len(arg) >= 2:
        src = opt.get("--sources", "").split(",")
        sys.exit(sites(arg[0], arg[1:], [s for s in src if s], opt.get("--json")))
    elif len(sys.argv) > 1 and sys.argv[1] == "g5" and len(arg) == 4 and opt.get("--json"):
        sys.exit(g5(*arg, float(opt.get("--tau", "1e-7")), opt["--json"]))
    elif len(sys.argv) > 1 and sys.argv[1] == "uturns" and len(arg) == 2 and opt.get("--json"):
        sys.exit(uturns(arg[0], int(arg[1]), opt["--json"]))
    elif len(sys.argv) > 1 and sys.argv[1] == "battery" and len(arg) == 3 and opt.get("--json"):
        sys.exit(battery(arg[0], arg[1], int(arg[2]), opt.get("--record", "g19g"), opt["--json"]))
    elif len(sys.argv) > 1 and sys.argv[1] == "checks" and len(arg) == 2 and opt.get("--json"):
        sys.exit(checks(*arg, float(opt.get("--tol", "1e-7")), opt["--json"]))
    else:
        raise SystemExit(__doc__)
