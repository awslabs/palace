# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2: THE SITE TABLE OF ONE GROUP (design note 6.5 (a), as ruled 2026-12-01: one generated
table per group, owned by the package that owns its pinned file). Every guarded call of the group's pinned Python
file(s) (through guard_r19h) is keyed on its call string, the first argument under which the guard's record files it.
The tool reads the call strings from the files' syntax trees and writes one header: in namespace
palace::identv2::sites_<group>, kTable (one SiteInfo per call string, in file order: the helper, the guard kind, the
source text of the first-order factor F, the Python file, function and line, the number of calls, the DECISIONS.tsv
ids mapped to it: an id decorated m / s / r maps to its undecorated call string) and one named reference per row
('10a:292:14b' -> k10a_292_14b); a half_turn call adds its derived sign 'site' + 'r'. The CALLED-IN sources are
where scripts/check-identificationv2-sites counts the group's calls.
  python gen_sites.py census TAG=PATH...
  python gen_sites.py write --group G --source TAG=PATH [--source ...] [--decisions TSV --no-row CALL ...]
      [--pq-labels] --called-in models/<file>.cpp [--called-in ...] --out palace/models/identificationv2sites<g>.hpp
THE STATEMENT'S GROUP (this package): --group statement --source r10a=<proofs>/classify_r10a_h.py
  --source r6=<proofs>/classify_r6_h.py --decisions <identv2>/rules19g/DECISIONS.tsv --no-row 10a:292:14b
  --no-row 10a:440:61b --no-row 10a:177:18r --pq-labels --called-in ... --out palace/models/identificationv2sites.hpp
ALL THREE TABLES OF P2 AT ONCE, with the arguments of record: test/identificationv2/gen_all_sites.py
(ruling P2-R30 (3)). Not run by CTest; the standard library only."""
import argparse
import ast
import hashlib
import os
import sys

# the guard's helpers: the position of the kind argument (None: a fixed kind) and of a positional F
HELPERS = {"cmp": (4, None), "count": (None, None), "arange": (None, None), "round_": (3, 4), "sign": (2, 3),
           "mod": (3, 5), "half_turn": (None, 3), "searchsorted": (4, 5), "argmin0": (2, None), "sort_by": (3, None)}
FIXED_KIND = {"count": "N", "arange": "N", "half_turn": "A"}


def _arg(call, pos, name):
    """the argument at position pos or keyword name (None when absent)."""
    for kw in call.keywords:
        if kw.arg == name:
            return kw.value
    return call.args[pos] if pos is not None and len(call.args) > pos else None


def _factor(helper, call):
    """the source text of the first-order factor the call hands in ('' when none, or None written)."""
    if helper == "argmin0":   # R19H.A-2: a key's fourth element holds its factors per candidate
        keys = _arg(call, 3, "keys")
        texts = [ast.unparse(e.elts[3]) for e in getattr(keys, "elts", [])
                 if isinstance(e, ast.Tuple) and len(e.elts) > 3
                 and not (isinstance(e.elts[3], ast.Constant) and e.elts[3].value is None)]
        return "; ".join(texts)
    f = _arg(call, HELPERS[helper][1], "F")
    if f is None or (isinstance(f, ast.Constant) and f.value is None):
        return ""
    return ast.unparse(f)


def calls_of(path):
    """every guarded call of the file, in source order: dicts of call, helper, kind, factor, function, line."""
    tree = ast.parse(open(path).read(), filename=path)
    out = []

    def walk(node, fn):
        for ch in ast.iter_child_nodes(node):
            name = ch.name if isinstance(ch, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) else fn
            if (isinstance(ch, ast.Call) and isinstance(ch.func, ast.Attribute)
                    and isinstance(ch.func.value, ast.Name) and ch.func.value.id == "_G"
                    and ch.func.attr in HELPERS):
                site = ch.args[0]
                if not (isinstance(site, ast.Constant) and isinstance(site.value, str)):
                    raise SystemExit("%s:%d: a guarded call whose call string is not a literal" % (path, ch.lineno))
                helper = ch.func.attr
                k = FIXED_KIND.get(helper) or ast.literal_eval(_arg(ch, HELPERS[helper][0], "kind"))
                out.append(dict(call=site.value, helper=helper, kind=k, factor=_factor(helper, ch), function=fn,
                                line=ch.lineno))
            walk(ch, name)

    walk(tree, "<module>")
    return sorted(out, key=lambda c: (c["line"], c["call"]))


def sites_of(sources):
    """the call strings of the (tag, path) sources in file order, then HalfTurn's derived sign 'site' + 'r'
    [guard_r19h:223], each with its calls; a call string must keep one helper, kind and factor over its calls."""
    sites = {}
    for tag, path in sources:
        for c in calls_of(path):
            e = sites.setdefault(c["call"], dict(c, file=tag, calls=0))
            if (e["helper"], e["kind"], e["factor"]) != (c["helper"], c["kind"], c["factor"]):
                raise SystemExit("call string %s: two forms" % c["call"])
            e["calls"] += 1
    for name, e in list(sites.items()):
        if e["helper"] == "half_turn":
            sites[name + "r"] = dict(e, call=name + "r", helper="sign", calls=e["calls"], derived=True)
    return sites


def census(sources):
    s = sites_of(sources)
    calls = [c for _, p in sources for c in calls_of(p)]
    per = ", ".join("%s %d" % (tag, len(calls_of(p))) for tag, p in sources)
    print("guarded calls: %d (%s); with an F: %d" % (len(calls), per, sum(1 for c in calls if c["factor"])))
    per = ", ".join("%s %d" % (tag, sum(e["file"] == tag and not e.get("derived") for e in s.values()))
                    for tag, _ in sources)
    print("call strings: %d (%s, derived %d); with an F: %d" % (
        len(s), per, sum(bool(e.get("derived")) for e in s.values()), sum(1 for e in s.values() if e["factor"])))
    for h in sorted({e["helper"] for e in s.values()}):
        hs = [c for c in calls if c["helper"] == h]
        print("  %-12s calls %3d, with an F %3d" % (h, len(hs), sum(1 for c in hs if c["factor"])))
    print("called more than once:", [n for n, e in s.items() if e["calls"] > 1])


# the propagated quantity (design note 6.4, PQ1-PQ24) each factor-taking site hands in, by its 10a line (the call
# string's middle field); line 300 holds two (its columns); a factor-taking site not listed here stops the tool
PQ_BY_LINE = {177: 2, 182: 2, 185: 2, 192: 2, 238: 6, 283: 6, 303: 6, 944: 6, 1148: 6, 1150: 6, 292: 8, 948: 8,
              298: 7, 384: 15, 388: 16, 437: 19, 439: 19, 465: 5, 467: 5, 479: 5, 531: 5, 571: 9, 581: 10,
              1139: 10, 611: 13, 624: 12, 663: 18, 720: 18, 783: 18, 785: 18, 1010: 18, 1179: 18, 805: 14, 836: 11,
              869: 20, 870: 20, 871: 20, 893: 21, 894: 21, 901: 21, 902: 21, 903: 21, 914: 21, 918: 21, 923: 22,
              924: 22, 925: 22, 1017: 23, 1079: 24, 1080: 24}
# round 19i: NTN reads PQ1 of the raw polyline; O180's two sites the F_th of r6:306:7 (PQ18)
PQ_BY_CALL = {"10a:300:16": 7, "10a:300:31": 8, "10a:NTN:1": 1, "r6:306:O1": 18, "r6:306:O2": 18,
              "r6:308:7": 18}


def pq_of(e, labelled):
    """'PQ<n>' of a factor-taking site of the statement's group (labelled), '' otherwise."""
    if not (labelled and e["factor"]):
        return ""
    name = e["call"][:-1] if e.get("derived") else e["call"]
    n = PQ_BY_CALL.get(name) or PQ_BY_LINE.get(int(name.split(":")[1]))
    if n is None:
        raise SystemExit("call string %s takes a factor that the PQ table does not name" % name)
    return "PQ%d" % n


def rows_of(sites, decisions):
    """per call string the DECISIONS.tsv ids that map to it: the id itself, or an id decorated m / s / r whose
    undecorated form is the call string (an id that is itself a call string keeps its own row)."""
    rows = {n: [] for n in sites}
    with open(decisions) as f:
        next(f)
        for line in f:
            i = line.split("\t", 1)[0]
            if i in rows:
                rows[i].append(i)
            elif i[-1:] in ("m", "s", "r") and i[:-1] in rows:
                rows[i[:-1]].append(i)
    return rows


KINDS = {"L": "kL", "LR": "kLR", "A": "kA", "U": "kU", "Ur": "kUr", "D": "kD", "N": "kN"}
HELPER_ENUM = {"cmp": "kCmp", "count": "kCount", "arange": "kArange", "round_": "kRound", "sign": "kSign",
               "mod": "kMod", "half_turn": "kHalfTurn", "searchsorted": "kSearchSorted", "argmin0": "kArgMin0",
               "sort_by": "kSortBy"}


def _cstr(t):
    return '"' + t.replace("\\", "\\\\").replace('"', '\\"') + '"'


def identifier(call):
    """the C++ name of a call string: 'k' + the string with every character outside [A-Za-z0-9] as '_'
    ('10a:292:14b' -> k10a_292_14b, 'p2:plane' -> kp2_plane)."""
    return "k" + "".join(ch if ch.isalnum() else "_" for ch in call)


def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def _table_lines(group, sites, rows, no_row, labelled):
    """the rows of kTable and the named references to them, in the same order; a row of no DECISIONS.tsv id must
    be named by --no-row when a DECISIONS.tsv is read."""
    tb, refs, names = [], [], set()
    for i, (n, e) in enumerate(sites.items()):
        r = rows.get(n, []) if rows is not None else []
        if rows is not None and not r and n not in no_row:
            raise SystemExit("call string %s has no row in DECISIONS.tsv and is not named by --no-row" % n)
        k = identifier(n)
        if k in names:
            raise SystemExit("call strings collide in their C++ name %s" % k)
        names.add(k)
        tb.append("    SiteInfo{%s, %d, %s, GuardHelper::%s, GuardKind::%s, %s, %s, %s, %s, %d, %d, %s}," % (
            _cstr(group), i, _cstr(n), HELPER_ENUM[e["helper"]], KINDS[e["kind"]], _cstr(e["factor"]),
            _cstr(pq_of(e, labelled)), _cstr(e["file"]), _cstr(e["function"]), e["line"], e["calls"],
            _cstr(" ".join(r))))
        refs.append("inline constexpr const SiteInfo &%s = kTable[%d];  // %s %s:%d" % (
            k, i, e["function"], e["file"], e["line"]))
    return tb, refs


HEAD = """// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// GENERATED by test/identificationv2/statement/gen_sites.py; do not edit: regenerate it
// when its pinned file moves (the command is in the tool's help). THE SITE TABLE OF ONE
// GROUP (identificationv2guard.hpp, SiteInfo): one row per call string of the group's
// pinned file. Written from (sha256, file):
%(src)s
// The lines below are read by scripts/check-identificationv2-sites (paths under palace/):
// SITE-GROUP %(group)s
%(called)s

#ifndef %(guard)s
#define %(guard)s

#include <array>
#include "models/identificationv2guard.hpp"

namespace palace::identv2::sites_%(group)s
{

// clang-format off
inline constexpr std::array<SiteInfo, %(n)d> kTable = {{
"""

MID = """
}};

"""

TAIL = """
// clang-format on

}  // namespace palace::identv2::sites_%(group)s

#endif  // %(guard)s
"""


def write(a):
    sources = [tuple(s.split("=", 1)) for s in a.source]
    sites = sites_of(sources)
    rows = rows_of(sites, a.decisions) if a.decisions else None
    tb, refs = _table_lines(a.group, sites, rows, set(a.no_row), a.pq_labels)
    src = [p for _, p in sources] + ([a.decisions] if a.decisions else [])
    guard = "PALACE_MODELS_" + os.path.basename(a.out).upper().replace(".", "_")
    text = (HEAD % dict(src="\n".join("//   %s %s" % (_sha(p), os.path.basename(p)) for p in src), group=a.group,
                        called="\n".join("// CALLED-IN %s" % f for f in a.called_in), guard=guard, n=len(sites))
            + "\n".join(tb) + MID + "\n".join(refs) + TAIL % dict(group=a.group, guard=guard))
    with open(a.out + ".tmp", "w") as f:
        f.write(text)
    os.replace(a.out + ".tmp", a.out)
    print("%s: group %s, %d call strings, %d with a factor" % (
        a.out, a.group, len(sites), sum(1 for e in sites.values() if e["factor"])))


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("census", help="count the guarded calls of the pinned files")
    c.add_argument("source", nargs="+", help="TAG=PATH of a pinned Python file")
    w = sub.add_parser("write", help="write one group's table")
    w.add_argument("--group", required=True, help="the group's name (a C++ identifier part)")
    w.add_argument("--source", action="append", required=True, help="TAG=PATH of a pinned Python file")
    w.add_argument("--decisions", help="the DECISIONS.tsv whose ids map to the call strings")
    w.add_argument("--no-row", action="append", default=[], help="a call string with no DECISIONS.tsv id")
    w.add_argument("--pq-labels", action="store_true", help="label factors by the statement's PQ table")
    w.add_argument("--called-in", action="append", required=True, help="a source (under palace/) that calls it")
    w.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "census":
        census([tuple(s.split("=", 1)) for s in a.source])
    else:
        write(a)


if __name__ == "__main__":
    main(sys.argv[1:])
