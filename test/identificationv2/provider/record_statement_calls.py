# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P3 (ruling P3-R9): THE STATEMENT'S THREE CALLS AS THE PINNED MAP MAKES THEM, per chain, and
THE MAP'S OUTPUTS beside them (the C++ map's expected answers). Round 19i's provider goldens' set-up (rules19i/tools/
provgold19i.py: read19i.py's build, arith np, move none; provider_r16_i over classify_r10a_i, GUARD19H_MODE=pin,
arms_r16.json as of record; main readings, rm=False, at the harness's design points). RECORDED: every call of C10.read,
C10.section_stretches and C10.arc_length_of whose caller is provider_r16_i (kind 0 / 1 / 2; phase 0 the map's build in
classify, 1 the main reading; the map's stack of provider_r16_i functions, outer first, '>'-joined; argument bits; result
fields); per chain, provider site and stack ('prov:*') the guard's calls, values and flips (guard_r19i's _rec, raw). Chains in P2's
per-chain asset order (sorted families, harness.cases(False), chain k = dump_chain_reading.py's index). AT A FACTOR ROW
(a call handing in an F; rulings P3-R16, P3-R20, P3-R21) per chain and site, its stacks summed: fcalls.site / calls / n /
nF / nb and the digest of its calls' (n, F, g, b, d, ref) as fcall_digest.py defines it, read from the pinned guard's frame.
  python record_statement_calls.py <identv2 lane> <set> <out.npz> [--only=f1,f2] [--ncases=k] [--part=i/n] [--stored]
      [--golden=<dir>] [--needles] [--status] [--fvalues=<chain>:<site>];
  python record_statement_calls.py merge <out.npz> <part0.npz> ...;   python record_statement_calls.py selftest
writes <out.npz> (asset_layout.save) and <out>.index.json; --fvalues: that chain's (its row in this record) calls at
that factor site value by value to <out>.fvalues.npz (where a digest differs: the C++ test's PALACE_IDV2_PROVIDER_FVALUES
writes the same columns); --golden=<golden-provmap-r19i-<set> dir>: every expected field
checked against it (pb as a set, prov_c modulo T on a loop: rules19h/PAGE-PINNED.md); --needles: needles() alone, per case
(needle_family); --status (commit 6): per chain the spans of every member and the status of every point of the main reading
(status_record: shares_r15.py's labels with each member's FORM A status, the pinned map's member_status; the labels that
are no member's by status14.py over arms_r18.json). Not run by CTest."""
import hashlib
import json
import os
import sys

STACK_COLS = ("calls.stack", "sites.stack")
STRING_COLS = ("sites.call", "arms.cls", "arms.risks", "arms.flag", "pb.src", "tails.cls", "offset_iv.cls", "tail12_cls",
               "ctx12_cls", "status.label", "status.word", "fcalls.site")


def merge_parts(out, paths):
    """the records of consecutive parts of one set as one record: every coded column remapped to one table (in the
    parts' order of first use), then the columns merged as asset_layout.merge merges them; the indices concatenated."""
    import numpy as np
    import asset_layout as AL
    parts, tabs, index = [], {"strings": [""], "stacks": []}, None
    for path in paths:
        a = dict(np.load(path))
        for name, cols in (("strings", STRING_COLS), ("stacks", STACK_COLS)):
            o, b = a.pop(name + ".off", np.zeros(1, np.int64)), a.pop(name, np.zeros(0, np.uint8))   # a part of no chain: none
            own = [bytes(b[o[i]:o[i + 1]]).decode() for i in range(len(o) - 1)]
            tabs[name] += [x for x in dict.fromkeys(own) if x not in tabs[name]]
            m = np.array([tabs[name].index(x) for x in own], np.int64)
            for c in cols:
                if c in a and len(a[c]):
                    a[c] = m[a[c]].astype(a[c].dtype)
        parts.append(a)
        ix = json.load(open(path[:-4] + ".index.json"))
        index = ix if index is None else dict(index, chains=index["chains"] + ix["chains"])
    arrays, cols = AL.merge(parts), AL.Columns()
    for name in ("strings", "stacks"):
        for x in tabs[name]:
            cols.vector(name, list(x.encode()), "|u1")
    arrays.update(cols.arrays())
    AL.save(out, arrays)
    index["head"] = dict(index["head"], part="merged", parts=paths, stacks=tabs["stacks"], chains=len(index["chains"]))
    json.dump(index, open(out[:-4] + ".index.json", "w"), sort_keys=True)


if sys.argv[1:2] == ["merge"]:
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "statement"))
    merge_parts(sys.argv[2], sys.argv[3:])
    sys.exit(0)
if sys.argv[1:2] == ["selftest"]:   # the digest's known answers (fcall_digest.py), before any record is made
    import fcall_digest
    print(" ".join("0x%016X" % x for x in fcall_digest.self_test()))
    sys.exit(0)

L, SET, OUT = sys.argv[1:4]
OPT = dict((a[2:].split("=", 1) + [""])[:2] for a in sys.argv[4:] if a.startswith("--"))
ONLY = OPT["only"].split(",") if OPT.get("only") else None
NCASES = int(OPT["ncases"]) if OPT.get("ncases") else None
PI, PN = (int(x) for x in (OPT.get("part") or "0/1").split("/"))   # block i of n of the sorted families
TOOLS, HERE = os.path.join(L, "rules19i", "tools"), os.path.dirname(os.path.abspath(__file__))
os.environ.update(PROVIDER15_ARMS=L + "/proofs/arms_r16.json", RV_CLF=L + "/proofs/provider_r16_i.py", LANE19H=L,
                  OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
os.environ.pop("GUARD19H_RECORD", None)
sys.argv = [TOOLS + "/read19i.py", SET, "np", "none", "/var/tmp/record_statement_calls-unused.json", "1"]
sys.path[:0] = [TOOLS, os.path.join(HERE, "..", "statement")]
import numpy as np  # noqa: E402
import read19i as RV  # noqa: E402   (its set-up only: the harness's build, the plain arithmetic; the map provider_r16_i)
import asset_layout as AL  # noqa: E402
import fcall_digest as FD  # noqa: E402
import gen_sites as GS  # noqa: E402

H = RV.H
os.environ["PROVIDER16_CLASSIFIER"] = "classify_r10a_i"   # read19i's set-up names 19h's: the map reads the pinned one
MOD = H.load(RV.CLF)
C10, G = MOD.C10, MOD._G
PROV = os.path.abspath(MOD.__file__)
KIND = {"read": 0, "section_stretches": 1, "arc_length_of": 2}
# P3-R16, P3-R21: the provider group's factor rows (gen_sites.py over the pinned file: a call handing in an F), their
# digest (fcall_digest.py); --fvalues=<chain>:<site> names one chain and site whose calls are written value by value.
FACTOR_SITES = {c for c, e in GS.sites_of([("prov", PROV)]).items() if e["factor"]}
FD.self_test()   # the digest's known answers hold before any record is made
FVALUES = (int(OPT["fvalues"].split(":", 1)[0]), OPT["fvalues"].split(":", 1)[1]) if OPT.get("fvalues") else None
READ_F = ("code", "theta", "L", "nsub", "kR", "band", "mask", "coarse", "poly", "tail", "tail_cls")


class Rec:
    """the chain being read (its global index; None outside any chain), the chains' calls and site counts, and the buffer of
    one at() call (the harness's main reading is chosen after the case)."""

    def __init__(self):
        self.cur, self.phase, self.buf, self.key, self.calls, self.sites, self.stacks = None, 0, None, {}, {}, {}, []
        self.seq = 0   # --fvalues: the order of the named site's calls

    def stack(self, f):
        names = []
        while f is not None:
            if os.path.abspath(f.f_code.co_filename) == PROV:
                names.append(f.f_code.co_name)
            f = f.f_back
        s = ">".join(names[::-1])
        if s not in self.stacks:
            self.stacks.append(s)
        return self.stacks.index(s)

    def calls_of(self):
        return self.buf[0] if self.buf is not None else self.calls.setdefault(self.cur, [])

    def sites_of(self):
        return self.buf[1] if self.buf is not None else self.sites.setdefault(self.cur, {})


REC = Rec()


def _statement(name):
    orig = getattr(C10, name)

    def w(*a):
        r = orig(*a)
        f = sys._getframe(1)
        if os.path.abspath(f.f_code.co_filename) == PROV:
            if name == "read":
                arg, out = np.array(a[1], float), {k: np.array(r[k]) for k in READ_F}
            elif name == "section_stretches":
                arg = np.array([float(a[1]), float(bool(a[2]))] + [float(x) for e in a[0] for x in e])
                out = np.array([float(x) for e in r for x in e])
            else:
                arg, out = np.array([float(a[0])]), np.array([float(r)])
            REC.calls_of().append((KIND[name], REC.phase, REC.stack(f), arg, out))
        return r
    setattr(C10, name, w)


def fcall_values(f, d, g, ref):
    """one guarded call's (n, F, g, b, d, ref) as fcall_digest.py defines them, read from the pinned guard's own frame f
    (its helper's locals: F as handed in, broadcast to the values; argmin0: its keys' factors in key order; cmp's b)."""
    shape, loc, helper = np.shape(d), f.f_locals, f.f_code.co_name

    def each(v):
        return np.broadcast_to(np.asarray(v, float), shape).ravel()
    if helper == "argmin0":
        F = [x for k in loc["keys"] if len(k) > 3 and k[3] is not None for x in np.asarray(k[3], float).ravel()]
    else:
        F = [] if loc.get("F") is None else each(loc["F"])
    b = each(loc["b"]) if helper in ("cmp", "_cmp1") else []
    return int(np.size(d)), F, each(g), b, each(d), each(ref)


def _site_rec(site, kind, d, g, ref, flip=0, g0=None):
    """guard_r19h's _rec: per chain and provider site the calls, the values and the flips, as the guard hands them in;
    at a factor row (P3-R16, P3-R21) also the values with an F, with a b, and the calls' digest (fcall_digest.py), and
    with --fvalues=<chain>:<site> that site's calls of that chain value by value (with their order)."""
    if site.startswith("prov:"):
        f = sys._getframe(1)
        e = REC.sites_of().setdefault((site, REC.stack(f)), [0, 0, 0, 0, 0, 0, []])
        e[0], e[1], e[2] = e[0] + 1, e[1] + int(np.size(d)), e[2] + int(flip)
        if site in FACTOR_SITES:
            v = fcall_values(f, d, g, ref)
            e[3], e[4], e[5] = e[3] + len(v[1]), e[4] + len(v[3]), (e[5] + FD.call_digest(*v)) & FD.MASK
            if FVALUES == (REC.cur, site):
                REC.seq += 1
                e[6].append((REC.seq, v))


def _chain_fn(name, which):
    """a provider function that reads one chain (argument which): the chain it reads is the current one while it runs."""
    orig = getattr(MOD, name)

    def w(*a, **k):
        prev, REC.cur = REC.cur, REC.key.get(id(a[which]["P"]), REC.cur)
        try:
            return orig(*a, **k)
        finally:
            REC.cur = prev
    setattr(MOD, name, w)


def _classify():
    orig = C10.classify

    def w(chains, prm=None):
        out = orig(chains, prm)
        REC.key = {id(r["P"]): REC.base + k for k, r in enumerate(out)}
        return out
    C10.classify = w


for _n in KIND:
    _statement(_n)
for _n, _w in (("provider_map", 0), ("ctx_corners", 0), ("offset_intervals", 1), ("_uncertain_corners", 0), ("read", 0)):
    _chain_fn(_n, _w)
_classify()
G.REC_DIR, G._rec, G._case = "/var/tmp/record_statement_calls-unused", _site_rec, (lambda chains: None)


class Cap:
    """the map module as the harness sees it: every at() call kept with its answer and what it called (the main reading
    is the call whose answer IS the case's r['out'], as provgold19h.py finds it)."""

    def __init__(self):
        self.last, self.NeedleChain = None, MOD.NeedleChain

    def suite_read(self, ins):
        REC.phase, REC.buf = 0, None
        self.last = MOD.suite_read(ins)
        for x in self.last:
            x["at"] = (lambda q, f=x["at"], x=x: self.at(q, f, x))
        return self.last

    def at(self, q, f, x):
        prev = REC.phase, REC.buf
        REC.phase, REC.buf = 1, ([], {})
        try:
            o = f(q)
            x.setdefault("at_calls", []).append((np.array(q, float), o, REC.buf))
        finally:
            REC.phase, REC.buf = prev
        return o

STRINGS = [""]
STF = None   # --status: status_functions()


def code(s):
    """a string's index in the record's table 'strings' (None and '' are 0)."""
    s = "" if s is None else str(s)
    if s not in STRINGS:
        STRINGS.append(s)
    return STRINGS.index(s)


def put_calls(cols, calls, sites):
    cols.count("calls", len(calls))
    for kind, phase, stack, arg, out in calls:
        cols.scalar("calls.kind", kind, "|i1"), cols.scalar("calls.phase", phase, "|i1")
        cols.scalar("calls.stack", stack, "<i8"), cols.vector("calls.arg", arg)
        cols.vector("calls.out", [] if kind == 0 else out)
        rd = out if kind == 0 else {}
        for f, dt in zip(READ_F, ("|i1", "<f8", "<f8", "<i8", "<f8", "|u1", "<i8", "|u1", "|u1", "|u1", "|i1")):
            v = rd.get(f, [])
            v = [AL.TAIL[t] for t in v] if f == "tail_cls" else v
            cols.vector("calls." + f, np.asarray(v).astype(dt) if len(v) else [], dt)
    cols.count("sites", len(sites))
    for s in sorted(sites, key=lambda s: (s[0], REC.stacks[s[1]])):   # by site and stack, whatever the tables' order
        cols.scalar("sites.call", code(s[0]), "<i8"), cols.scalar("sites.stack", s[1], "<i8")
        for j, f in enumerate(("calls", "n", "flips")):
            cols.scalar("sites." + f, sites[s][j], "<i8")
    put_fcalls(cols, sites)


def put_fcalls(cols, sites):
    """P3-R16, P3-R21: per factor site of the chain (its stacks summed) the calls, values, values with an F, values with
    a b, and the digest of its calls (fcall_digest.py; int64), in the order of the site's name."""
    acc = {}
    for (s, _), e in sites.items():
        if s in FACTOR_SITES:
            a = acc.setdefault(s, [0, 0, 0, 0, 0])
            a[:] = [a[0] + e[0], a[1] + e[1], a[2] + e[3], a[3] + e[4], (a[4] + e[5]) & FD.MASK]
    cols.count("fcalls", len(acc))
    for s in sorted(acc):
        cols.scalar("fcalls.site", code(s), "<i8")
        for f, x in zip(("calls", "n", "nF", "nb"), acc[s]):
            cols.scalar("fcalls." + f, x, "<i8")
        cols.scalar("fcalls.digest", FD.to_i8(acc[s][4]), "<i8")


def put_fvalues(calls):
    """--fvalues=<chain>:<site> (P3-R21 (1), where a digest differs): that chain's calls at that site in their order,
    value by value (n and the five fields of fcall_digest.py), written to <out>.fvalues.npz."""
    cols, path = AL.Columns(), OUT[:-4] + ".fvalues.npz"
    cols.count("fv", len(calls))
    for _, (n, F, g, b, d, ref) in calls:
        cols.scalar("fv.n", n, "<i8")
        for f, v in zip(FD.FIELDS, (F, g, b, d, ref)):
            cols.vector("fv." + f, v)
    AL.save(path, cols.arrays(), deflate="stored" not in OPT)
    print("fvalues: chain %d site %s: %d calls -> %s" % (FVALUES[0], FVALUES[1], len(calls), path))


def put_map(cols, res):
    """the pinned map's records of one chain (res['pm'], res['offset_iv']); a None member as -2, an absent key as -1."""
    pm = res["pm"]
    cols.scalar("loop_model", 1 if pm["loop_model"] else 0, "|u1"), cols.scalar("null", 1 if res.get("null") else 0, "|u1")
    cols.scalar("T", float(res["T"])), cols.scalar("closed", 1 if res["closed"] else 0, "|u1")
    ids = [id(c) for c in res["clusters"]]   # a member unrolled by WM (round 19i) is a copy: its 'tt' is the cluster's own
    tts = [id(c["tt"]) for c in res["clusters"]]
    cols.vector("members", [ids.index(id(c)) if id(c) in ids else tts.index(id(c["tt"])) for c in pm["members"]], "<i8")
    lists = dict(pieces=[("a", 0, "<f8"), ("b", 1, "<f8"), ("prov", 2, "<i8"), ("member", 3, "<i8")],
                 pb=[("a", 0, "<f8"), ("b", 1, "<f8")], unm=[("a", 0, "<f8"), ("b", 1, "<f8")],
                 tails=[("a", 0, "<f8"), ("b", 1, "<f8"), ("cls", 2, "<i8"), ("x", 3, "<f8"), ("side", 4, "<f8"), ("member", 5, "<i8")],
                 offset_iv=[("a", 0, "<f8"), ("b", 1, "<f8"), ("cls", 2, "<i8"), ("band", 3, "<i8"), ("xe", 4, "<f8")])
    for name, fields in lists.items():
        rows = res.get("offset_iv", []) if name == "offset_iv" else pm.get(name) or []
        cols.count(name, len(rows))
        for row in rows:
            for f, j, dt in fields:
                v = row[j]
                v = code(v) if f == "cls" else (-2 if v is None else v)
                cols.scalar(name + "." + f, v, dt)
    for j, s in enumerate(pm.get("pb_src") or []):
        cols.scalar("pb.src", code(s), "<i8")
    put_members(cols, pm)


def put_members(cols, pm):
    """per sorted member: its arm record, its risks (sorted names, ','-joined) and its flag."""
    arms, risks, flags = pm["arms"], pm.get("risks") or [], pm.get("flags") or []
    cols.count("arms", len(arms))
    for k, a in enumerate(arms):
        for f in ("ga", "gb", "mL", "mR", "tL", "tR"):
            cols.scalar("arms." + f, float(a[f]))
        cols.scalar("arms.cls", code(a["cls"]), "<i8"), cols.scalar("arms.cls.none", 1 if a["cls"] is None else 0, "|u1")
        cols.scalar("arms.unmeas", 1 if a["unmeas"] else 0, "|u1"), cols.scalar("arms.near", 1 if a["near"] else 0, "|u1")
        cols.scalar("arms.open_tail", int(a["open_tail"]) if "open_tail" in a else -1, "|i1")
        cols.scalar("arms.envelope", int(a["envelope"]) if "envelope" in a else -1, "|i1")
        cols.scalar("arms.risks", code(",".join(sorted(risks[k]))) if k < len(risks) else 0, "<i8")
        cols.scalar("arms.flag", code(flags[k]) if k < len(flags) else 0, "<i8")

POINT_F = (("prov", "<i8"), ("prov_c", "<f8"), ("prov_hits", "<i8"), ("prov_band", "|u1"), ("tail12", "|u1"),
           ("tail12_cls", "<i8"), ("arm_unm", "|u1"), ("ctx12", "|u1"), ("ctx12_cls", "<i8"), ("ctx12_dom", "|u1"),
           ("mesh_dep", "|u1"))


def put_points(cols, q, out):
    """the main reading's per-point fields of the map (its eleven) at its points q; strings by their 'strings' code."""
    cols.vector("q", q)
    for f, dt in POINT_F:
        v = np.asarray(out[f]) if out is not None else np.zeros(0)
        cols.vector(f, [code(s) for s in v] if dt == "<i8" and f.endswith("_cls") else v.astype(dt), dt)


def chain_record(cols, r, x, gid):
    """one chain: the calls of its map build and of its main reading, its site counts, the map's records and points."""
    main = [(q, o, buf) for q, o, buf in x.get("at_calls", []) if o is r["out"]]
    assert len(main) == 1 and len(main[0][0]) == len(r["u"]), "the main reading not found"
    q, o, (bc, bs) = main[0]
    sites = REC.sites.pop(gid, {})
    for s, v in bs.items():
        e = sites.setdefault(s, [0, 0, 0, 0, 0, 0, []])
        e[:] = [e[0] + v[0], e[1] + v[1], e[2] + v[2], e[3] + v[3], e[4] + v[4], (e[5] + v[5]) & FD.MASK, e[6] + v[6]]
    if FVALUES is not None and FVALUES[0] == gid:
        put_fvalues(sorted(c for (s, _), e in sites.items() if s == FVALUES[1] for c in e[6]))
    put_calls(cols, REC.calls.pop(gid, []) + bc, sites)
    put_map(cols, x["res"])
    put_points(cols, q, o)


def chain_stopped(cols):
    """a chain of a case the map refuses (NeedleChain, R15.M-8): no call, no record, no point."""
    put_calls(cols, [], {})
    cols.scalar("loop_model", 0, "|u1"), cols.scalar("null", 0, "|u1"), cols.scalar("T", float("nan"))
    cols.scalar("closed", 0, "|u1"), cols.vector("members", [], "<i8")
    for name in ("pieces", "pb", "unm", "tails", "offset_iv", "arms"):
        cols.count(name, 0)
    put_points(cols, np.zeros(0), None)


def needle_family(name, fam, cols, index):
    """--needles (commit 5): per case the input chains as the harness hands them to suite_read (P, closed; chain rows in
    P2's order), the guard's X after _G.begin, needles()' answer and its sites' calls, values and flips (the main record
    holds none: needles() runs before any chain is read)."""
    for ch in fam["chains"]:
        ch["_len"] = sum(sg.length for sg in ch["segs"])
    for c in H.cases(False)[:NCASES]:
        ins = [dict(P=np.asarray(ch["P"], float), closed=ch["closed"]) for ch in H.build(fam, c, name)]
        G.begin(ins)
        REC.cur = ("needles", len(index))
        bad = MOD.needles(ins)
        sites = REC.sites.pop(REC.cur, {})
        REC.cur = None
        cols.scalar("X", float(G.STATE["X"])), cols.count("needles", len(bad)), cols.count("sites", len(sites))
        for i, k in bad:
            cols.scalar("needles.chain", i, "<i8"), cols.scalar("needles.node", k, "<i8")
        for s in sorted(sites, key=lambda s: (s[0], REC.stacks[s[1]])):
            cols.scalar("sites.call", code(s[0]), "<i8")
            for j, f in enumerate(("calls", "n", "flips")):
                cols.scalar("sites." + f, sites[s][j], "<i8")
        put_fcalls(cols, sites)
        cols.count("chains", len(ins))
        for k, x in enumerate(ins):
            cols.vector("P", x["P"][:, :2].ravel()), cols.scalar("closed", 1 if x["closed"] else 0, "|u1")
            index.append([name, H.tag(c), k])


def status_functions():
    """--status: a member's status by the pinned map's member_status (FORM A, round 19i: R19I-R36 (4), R37, R38) and the
    labels that are no member's by status14.status_of with arms_r18.json's classes, brackets and compound_proven (the
    product's table; member_status reads the map's table arms_r16.json, which differs from it only in V120c's arm length:
    no status reads an arm length)."""
    sys.path.insert(0, os.path.join(L, "proofs"))
    import status14 as ST
    return MOD.member_status, ST.status_of, ST.load(os.path.join(L, "proofs", "arms_r18.json"))


def label_status(lb, status_of, tab):
    """a label's letter and word: a member's label carries its letter ('<TURN|ARM>|kind|x|letter'), its word by the letter;
    any other label's by status14.status_of."""
    if lb.startswith(("ARM|", "TURN|")):
        return lb[-1], {"b": "PROVEN", "c": "BRACKETED", "f": "window"}.get(lb[-1], "UNPROVEN")
    return status_of(lb, *tab)


def status_labels(member_status, r, q, o):
    """--status: shares_r15.device()'s per-point labels [l.152-198] at the main reading's points (a TURN member's owned
    piece where code 1, a later piece over an earlier; then an arm piece where prov 1 and unlabelled), the pinned map's
    _inside; a member's label '<TURN|ARM>|kind|x|letter' by its member_status, read once a labelling member in member
    order (np.unique, as rules19i/tools/bins19if.py's chain_rows); a facing point's label is 'FACE|'; a null chain is
    labelled alike (device() skips it)."""
    T, closed = r["T"], r["closed"]
    code, prov = np.asarray(o["code"]), np.asarray(o["prov"])
    t12, c12 = np.asarray(o["tail12"], bool), np.asarray(o["ctx12"], bool)
    lab = np.full(len(q), "", dtype=object)
    lab[code == 1] = "TURN"
    lab[code == 2] = "WINDOW"
    own = (code == 0) & (prov == 0)
    lab[own] = np.where(c12[own], "FLAG-CTX", np.where(t12[own], "OWN-TAIL", "PLAIN"))
    pm = r["pm"]
    mem, pre = np.full(len(q), -1), np.full(len(q), "", dtype=object)
    for a, b, pv, k in pm["pieces"]:
        if pv == 2 and k >= 0 and pm["members"][k]["cls"] == "TURN":
            m2 = MOD._inside(q, a, b, T, closed, True) & (code == 1)
            mem[m2], pre[m2] = k, "TURN|"
        elif pv == 1 and k >= 0:
            m = MOD._inside(q, a, b, T, closed, True) & (prov == 1) & (lab == "") & (mem < 0)
            mem[m], pre[m] = k, "ARM|"
    for k in np.unique(mem[mem >= 0]):
        kind, x, letter = member_status(pm["members"][k], pm["arms"][k], dict(r["p"], **MOD.P12))
        for i in np.flatnonzero(mem == k):
            lab[i] = "%s%s|%s|%s" % (pre[i], kind, x, letter)
    lab[(prov == 3) & (lab == "")] = "FACE|"
    lab[lab == ""] = "OTHER"
    return lab


def status_record(cols, r, x, gid, stf):
    """--status (commit 6): one chain's spans (PR.spans of every member with an arm record (a whole-loop window has
    none): sL, sR, its left and right pieces as a, b
    pairs) and per point of the main reading its status label, letter and word; the guard's calls, values and flips of
    these two passes alone (stacks 'spans' and '_inside'; the map's own are the main record's)."""
    (member_status, status_of, tab), stop = stf, r is None
    REC.sites.pop(gid, None), REC.calls.pop(gid, None)
    q, o = (np.zeros(0), None) if stop else [(q, o) for q, o, _ in x.get("at_calls", []) if o is r["out"]][0]
    prev, REC.cur, REC.buf = REC.cur, gid, None
    res = None if stop else x["res"]
    spans = [] if stop else [MOD.spans(res, k) for k in range(len(res["pm"]["arms"]))]   # a member with an arm record
    lab = [] if stop else status_labels(member_status, res, q, o)
    REC.cur, sites = prev, REC.sites.pop(gid, {})
    cols.count("spans", len(spans))
    for sL, sR, pcs in spans:
        cols.scalar("spans.sL", float(sL)), cols.scalar("spans.sR", float(sR))
        for side, nm in (("L", "left"), ("R", "right")):
            cols.vector("spans." + nm, [float(v) for pc in pcs[side] for v in pc])
    st = [label_status(str(lb), status_of, tab) for lb in lab]
    cols.vector("q", q), cols.vector("status.label", [code(lb) for lb in lab], "<i8")
    cols.vector("status.letter", [ord(L_) for L_, _ in st], "|u1"), cols.vector("status.word", [code(w) for _, w in st], "<i8")
    cols.count("sites", len(sites))
    for s in sorted(sites, key=lambda s: (s[0], REC.stacks[s[1]])):
        cols.scalar("sites.call", code(s[0]), "<i8"), cols.scalar("sites.stack", s[1], "<i8")
        for j, f in enumerate(("calls", "n", "flips")):
            cols.scalar("sites." + f, sites[s][j], "<i8")


def one_family(name, fam, cols, index):
    for ch in fam["chains"]:
        ch["_len"] = sum(sg.length for sg in ch["segs"])
    cap = Cap()
    for c in H.cases(False)[:NCASES]:
        tag = H.tag(c)
        try:
            rd, stop = H.read_case(cap, fam, c, name, rm=False), 0
        except MOD.NeedleChain:
            rd, stop = [None] * len(H.build(fam, c, name)), 1
        for k, r in enumerate(rd):
            cols.scalar("stop", stop, "|u1")
            if STF is not None:
                status_record(cols, r, None if stop else cap.last[k], REC.base + k, STF)
            else:
                chain_record(cols, r, cap.last[k], REC.base + k) if not stop else chain_stopped(cols)
            index.append([name, tag, k])
        REC.base += len(rd)
        REC.calls.clear(), REC.sites.clear()


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    global STF
    STF = status_functions() if "status" in OPT else None
    REC.base, cols, index = 0, AL.Columns(), []
    fams = H.FAM.families()
    every = [n for n in sorted(fams) if ONLY is None or n in ONLY]
    names = every[PI * len(every) // PN:(PI + 1) * len(every) // PN]
    for name in names:
        (needle_family if "needles" in OPT else one_family)(name, fams[name], cols, index)
    for s in STRINGS:
        cols.vector("strings", list(s.encode()), "|u1")
    for s in REC.stacks:
        cols.vector("stacks", list(s.encode()), "|u1")
    arrays = AL.save(OUT, cols, deflate="stored" not in OPT)
    pinned = ["provider_r16_i.py", "classify_r10a_i.py", "classify_r6_i.py", "guard_r19i.py", "arms_r16.json"] + \
        (["status14.py", "arms_r18.json"] if STF is not None else [])
    head = dict(set=SET, part="%d/%d" % (PI, PN), families=len(names), chains=len(index), cases=NCASES, only=ONLY, stacks=REC.stacks,
                bytes=int(sum(a.nbytes for a in arrays.values())), tool=sha(os.path.abspath(__file__)),
                pinned_sha256={f: sha(os.path.join(L, "proofs", f)) for f in pinned}, harness=sha(H.__file__))
    with open(OUT[:-4] + ".index.json", "w") as f:
        json.dump(dict(head=head, chains=index), f, sort_keys=True)
    if OPT.get("golden"):
        import compare_provider as CK
        head["golden"] = CK.check(arrays, index, OPT["golden"], STRINGS)
    import resource
    print(json.dumps(dict(head, stacks=len(REC.stacks), peak_rss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)))


if __name__ == "__main__":
    main()
