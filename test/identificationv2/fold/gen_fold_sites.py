# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, package P2, THE FOLD DECISION: THE FOLD GROUP'S SITE TABLE (ruling P2-R28). The fold page's guard
(FOLD-PIN.md G1-G6) is the pinned file's own Reading (an error field carried per quantity, margins mu), not guard_r19h,
so the statement's gen_sites.py cannot read it. This tool reads foldpin.py at its pinned sha256, finds every decision
call of the Reading (near, lexsign, axis, note) with its function and line, maps each by SITES below to the page's site
name (a call SITES does not name, or an entry of SITES with no call, is an error) and writes one header: one SiteInfo row
per site the C++ ports (version 2.1's path, foldpin.PIN21), its calls = that path's calls of the site.
  python gen_fold_sites.py write <foldpin.py> <palace/models/identificationv2sitesfold.hpp>
  python gen_fold_sites.py check <foldpin.py> <palace/models/identificationv2sitesfold.hpp>
check re-generates the header in memory and compares it byte for byte (exit 1 when it differs). Not run by CTest; the
standard library only."""
import ast
import hashlib
import sys

PINNED = "6ef7425b6c9fb2bf"  # the first 16 of foldpin.py's sha256: FOLD-PIN.md version 2.1 (fold-pin ruling FP-R20)
PORTED = {  # (function, site) -> (helper, kind) of a ported decision call
    ("_cut_pin", "FP-SIDE"): ("kCmp", "kL"), ("_cut_pin", "FP-COPLANAR"): ("kCount", "kN"),
    ("_cut_sub", "FP-SIDE"): ("kCmp", "kL"), ("_pieces", "FP-COPLANAR"): ("kCount", "kN"),
    ("_flood_sub", "FP-FAN"): ("kCount", "kN"), ("_keep", "FP-NEAR"): ("kCmp", "kL"),
    ("_cands", "FP-JOIN"): ("kCmp", "kL"), ("_dedup", "FP-DUP"): ("kCount", "kN"),
    ("_straightest", "FP-TURN"): ("kCmp", "kA"), ("_step", "FP-CLIP"): ("kCmp", "kL"),
    ("_frame", "FP-DIR"): ("kSign", "kA"), ("_frame", "FP-AXIS"): ("kArgMin0", "kA"),
    ("_sense_reversed", "FP-SENSE"): ("kSign", "kL"), ("_sense_reversed", "FP-SENSE-PAL"): ("kCount", "kN"),
    ("plane_basis_pin", "FP-NORM"): ("kSign", "kA"), ("plane_basis_pin", "FP-NAXIS"): ("kArgMin0", "kA"),
}
NOT_PORTED = {  # (function, site) -> why the C++ has no such call
    ("_flood_pin", "FP-NEAR"): "version 2's flood (foldpin.PIN), read through _flood_sub in version 2.1",
    ("_flood_pin", "FP-FAN"): "version 2's flood (foldpin.PIN), read through _flood_sub in version 2.1",
    ("_branch_pin", "FP-JOIN"): "version 1's walk (foldpin.PIN1), replaced by FP-R6's walks",
    ("_ocmp", "FP-ORDER"): "the mutation of FP-R1's frame order (order 'lex')",
    ("_order_pick", "FP-CLIP"): "the mutation of FP-R1's frame order (order 'lex')",
    ("_order_pick", "FP-ORDER-TIE"): "the mutation of FP-R1's frame order (order 'lex')",
    ("_sections", "FP-HALVES-EXC"): "the halves check (halves_check: tools/halvescheck.py), not the form",
}
PRIMITIVES = ("near", "lexsign", "axis", "note")  # the Reading's decisions; its own methods call them on 'site'


def decision_calls(tree):
    """every decision call as (function, site, line, the guard argument's source text)."""
    out = []

    def visit(node, fn, cls):
        for ch in ast.iter_child_nodes(node):
            if isinstance(ch, ast.ClassDef):
                visit(ch, fn, ch.name)
                continue
            if isinstance(ch, ast.FunctionDef):
                visit(ch, ch.name, cls)
                continue
            if isinstance(ch, ast.Call) and isinstance(ch.func, ast.Attribute) and ch.func.attr in PRIMITIVES:
                a0 = ch.args[0] if ch.args else None
                if isinstance(a0, ast.Constant) and isinstance(a0.value, str):
                    g = "" if ch.func.attr == "note" else ast.unparse(ch.args[-1])
                    out.append((fn, a0.value, ch.lineno, g))
                elif cls != "Reading":
                    sys.exit("foldpin.py:%d: a decision call with no named site" % ch.lineno)
            visit(ch, fn, cls)
    visit(tree, "", "")
    return out


def rows_of(src):
    """the ported sites in the order of their first call: [site, helper, kind, guards, functions, first line, calls]."""
    found = decision_calls(ast.parse(src))
    keys = {(f, s) for f, s, _, _ in found}
    for f, s, line, _ in found:
        if (f, s) not in PORTED and (f, s) not in NOT_PORTED:
            sys.exit("foldpin.py:%d: the decision call %s in %s is not named here" % (line, s, f))
    for key in list(PORTED) + list(NOT_PORTED):
        if key not in keys:
            sys.exit("the site %s of %s has no call in foldpin.py" % (key[1], key[0]))
    rows = {}
    for f, s, line, g in found:
        if (f, s) not in PORTED:
            continue
        r = rows.setdefault(s, [s, PORTED[(f, s)][0], PORTED[(f, s)][1], [], [], line, 0])
        if (r[1], r[2]) != PORTED[(f, s)]:
            sys.exit("the site %s has two helpers or kinds" % s)
        r[3] += [g] if g and g not in r[3] else []
        r[4] += [f] if f not in r[4] else []
        r[6] += 1
    return list(rows.values())


HEAD = """// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// GENERATED by test/identificationv2/fold/gen_fold_sites.py; do not edit: regenerate it
// when foldpin.py moves (the command is in the tool's help). THE FOLD GROUP's SITE TABLE
// (ruling P2-R28; identificationv2guard.hpp, SiteInfo): one row per named decision site of
// the fold page (FOLD-PIN.md version 2.1) that the C++ ports, its calls = that site's calls
// on the path of foldpin.PIN21. THE FOLD's GUARD IS NOT THE STATEMENT's: the statement's
// Guard takes a decision's guard from X by the call's kind (round 19h); the fold's
// FoldGuard is handed it, the error field the page carries beside each quantity (G1-G5),
// and records the margins of G6. Written from (sha256, file):
//   %(sha)s foldpin.py
// The lines below are read by scripts/check-identificationv2-sites (paths under palace/):
// SITE-GROUP fold
// CALLED-IN models/identificationv2fold.cpp

#ifndef PALACE_MODELS_IDENTIFICATIONV2SITESFOLD_HPP
#define PALACE_MODELS_IDENTIFICATIONV2SITESFOLD_HPP

#include <array>
#include "models/identificationv2guard.hpp"

namespace palace::identv2::sites_fold
{

// clang-format off
"""
TAIL = """// clang-format on

}  // namespace palace::identv2::sites_fold

#endif  // PALACE_MODELS_IDENTIFICATIONV2SITESFOLD_HPP
"""


def header(path):
    """the table's text from foldpin.py at path (its sha256 checked)."""
    data = open(path, "rb").read()
    sha = hashlib.sha256(data).hexdigest()
    if sha[:16] != PINNED:
        sys.exit("foldpin.py is %s, not the pinned %s" % (sha[:16], PINNED))
    rows = rows_of(data.decode())
    text = [HEAD % dict(sha=sha), "inline constexpr std::array<SiteInfo, %d> kTable = {{\n" % len(rows)]
    for i, (s, helper, kind, guards, fns, line, calls) in enumerate(rows):
        text.append('    SiteInfo{"fold", %d, "%s", GuardHelper::%s, GuardKind::%s, "%s", "", "foldpin", "%s", %d, %d, ""},\n'
                    % (i, s, helper, kind, " | ".join(guards).replace("\\", "\\\\").replace('"', '\\"'), " ".join(fns),
                       line, calls))
    text.append("}};\n\n")
    for i, (s, _, _, _, fns, line, _) in enumerate(rows):
        name = "k" + "".join(c if c.isalnum() else "_" for c in s)
        text.append("inline constexpr const SiteInfo &%s = kTable[%d];  // %s foldpin:%d\n" % (name, i, fns[0], line))
    return "".join(text) + TAIL


def main(argv):
    if len(argv) != 4 or argv[1] not in ("write", "check"):
        sys.exit(__doc__)
    text = header(argv[2])
    if argv[1] == "write":
        open(argv[3], "w").write(text)
        return 0
    same = open(argv[3]).read() == text
    print("%s: %s" % (argv[3], "BYTE-EQUAL to its re-generation" if same else "DIFFERS from its re-generation"))
    return 0 if same else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
