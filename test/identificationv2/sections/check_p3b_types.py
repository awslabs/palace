#!/usr/bin/env python3
# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Package P3b of identification v2: THE ONE HEADER AGAINST THE NOTE'S LISTS (design note sec. 12, 12.2; P3B-R13). Every
'LIST <Name>' table of the design note is read (field names, base types, fixed inner dimensions, in order) and compared
with palace/models/identificationv2p3btypes.hpp's structs (and LIST Reason with enum ReasonBit), the supervisor's errata
of the note's version 3 applied (ERRATA below). Prints every difference; exit 1 on any. Not run by CTest (the note is the
lane's text, not a product file).
usage: check_p3b_types.py DESIGN-NOTE.md [identificationv2p3btypes.hpp] [--errata=ERRATA-v3.md] [--plant]
  (--plant: three faults planted in copies of the header, each must be reported)"""
import hashlib
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HEADER = os.path.join(HERE, "..", "..", "..", "palace", "models", "identificationv2p3btypes.hpp")
BASE = {"int8": "std::int8_t", "uint8": "std::uint8_t", "uint16": "std::uint16_t", "int32": "std::int32_t",
        "int64": "std::int64_t", "float64": "double"}
# ERRATA-v3.md E2 (P3B-R20, R22): StationList gains w_side int8 after w_flags (written in prose there: kept here).
# The errata file's TABLE rows (E5 on: 'LIST <Name> gains one row after <a>, <b>:' and the row) are read from the
# file itself with --errata (errata_rows).
ERRATA = {"StationList": [("w_flags", "w_side", ("int8", ()))]}
# Where a list's rows live in the header: LIST MetalInBox's inputs are the query's, its index is KeptIndex (commit 2).
STRUCTS = {"MetalInBox": ("MetalInBoxQuery", "MetalInBox")}
SKIP = {("MetalInBox", "index")}


def note_lists(text):
    """{name: [(field, (base, dims))]} of every LIST table of the note, in order."""
    out, lines = {}, text.splitlines()
    for i, ln in enumerate(lines):
        m = re.fullmatch(r"LIST (\w+)", ln.strip())
        if not m:
            continue
        rows, j = [], i + 3                                   # the marker, the header row, the separator
        while j < len(lines) and lines[j].startswith("|"):
            cells = [c.strip() for c in lines[j].strip().strip("|").split("|")]
            rows.extend(_row(cells[0], cells[1]))
            j += 1
        out[m.group(1)] = rows
    return out


def _row(field, typ):
    """one table row's fields: names split at ',' / ';', types expanded ('T x k' is k fields of T)."""
    field = re.sub(r"^\((in|out)\)\s*", "", field)
    if typ.startswith("bit "):                               # LIST Reason: a name and its bit
        return [(field, ("bit", (int(typ.split()[1]),)))]
    if field == "box":                                       # 'x0 <= x1, y0 <= y1 float64'
        return [(n, (typ.split()[-1], ())) for n in ("x0", "x1", "y0", "y1")]
    names = [n.strip() for n in re.split(r"[;,]", field) if n.strip()]
    types = []
    for tok in [t.strip() for t in re.split(r"[;,]", typ) if t.strip()]:
        m = re.fullmatch(r"(\w+)((?:\[[^\]]*\])*)(?:\s*x\s*(\d+))?", tok)
        if not m:
            return [(n, ("unparsed:" + typ, ())) for n in names]
        dims = tuple(int(d) for d in re.findall(r"\[(\d+)\]", m.group(2)))
        types += [(m.group(1), dims)] * int(m.group(3) or 1)
    if len(types) == 1 and len(names) > 1:                  # 't0_k, t1_k | float64': one type for every name
        types *= len(names)
    if len(types) != len(names):
        return [(n, ("count-mismatch:" + typ, ())) for n in names]
    return list(zip(names, types))


def errata_rows(text):
    """{list: [(anchor, field, type)]} of the errata file's table rows: a row '| f | T | unit | meaning |' right under a
    line 'LIST <Name> gains one row after <a>, <b>:' goes after the anchor's last field, its fields in order (E5)."""
    out, target = {}, None
    for ln in text.splitlines():
        m = re.search(r"LIST (\w+) gains one row after ([\w, ]+):", ln)
        if m:
            target = [m.group(1), m.group(2).split(",")[-1].strip()]
        elif target and ln.startswith("|"):
            cells = [c.strip() for c in ln.strip().strip("|").split("|")]
            for f, t in _row(cells[0], cells[1]):
                out.setdefault(target[0], []).append((target[1], f, t))
                target[1] = f
        else:
            target = None
    return out


def header_lists(text):
    """{struct: [(field, (base, dims))]} of the header's structs in order, and 'Reason' from enum ReasonBit."""
    inv, out = {v: k for k, v in BASE.items()}, {}
    for m in re.finditer(r"^struct (\w+)\n\{(.*?)^\};", text, re.S | re.M):
        body = re.sub(r"//[^\n]*", "", m.group(2))
        rows = []
        for decl in [d.strip() for d in body.split(";") if d.strip()]:
            d = re.match(r"(?:std::vector<)?(std::array<([\w:]+),\s*(\d+)>|[\w:]+)>?\s+(.*)", decl, re.S)
            base, dims = (d.group(2), (int(d.group(3)),)) if d.group(2) else (d.group(1), ())
            for n in d.group(4).split(","):
                rows.append((re.sub(r"=.*", "", n, flags=re.S).strip(), (inv.get(base, base), dims)))
        out[m.group(1)] = rows
    e = re.search(r"enum ReasonBit[^{]*\{(.*?)\};", text, re.S)
    out["Reason"] = [(_reason_name(a), ("bit", (int(b),))) for a, b in re.findall(r"(kReason\w+)\s*=\s*(\d+)", e.group(1))]
    return out


def _reason_name(cpp):
    return cpp[len("kReason"):].upper()


def compare(note, header, errata=ERRATA):
    """the differences, one line each: a list, its position, the note's field and the header's."""
    diffs, used = [], set()
    for name, rows in note.items():
        want = [(f.replace("-", "") if name == "Reason" else f, t) for f, t in rows if (name, f) not in SKIP]
        for anchor, f, t in errata.get(name, []):
            want.insert([w[0] for w in want].index(anchor) + 1, (f, t))
        parts = STRUCTS.get(name, (name,))
        used.update(parts)
        got = [r for p in parts for r in header.get(p, [])]
        for k in range(max(len(want), len(got))):
            a, b = want[k] if k < len(want) else None, got[k] if k < len(got) else None
            if a != b:
                diffs.append(f"LIST {name} row {k}: note {a} | header {b}")
    diffs += [f"header struct {s} is in no LIST" for s in header if s not in used]
    return diffs


def planted(note, header_text, errata):
    """--plant: each fault planted in a copy of the header must be reported (E5's two fields)."""
    faults = [("ev_node0 as int64", "std::vector<std::int32_t> ev_node0, ev_node1;",
               "std::vector<std::int64_t> ev_node0;\n  std::vector<std::int32_t> ev_node1;"),
              ("ev_node1 dropped", "ev_node0, ev_node1;", "ev_node0;"),
              ("the pair before ev_kind", "std::vector<std::int32_t> ev_node0, ev_node1;", "")]
    caught = 0
    for what, old, new in faults:
        text = header_text.replace(old, new)
        if what.startswith("the pair"):
            text = text.replace("std::vector<std::uint8_t> ev_kind0, ev_kind1;", old + "\n  " +
                                "std::vector<std::uint8_t> ev_kind0, ev_kind1;")
        found = text != header_text and len(compare(note, header_lists(text), errata)) > 0
        caught += found
        print(f"planted fault '{what}': {'reported' if found else 'NOT REPORTED'}")
    return caught == len(faults)


def main(argv):
    args = [a for a in argv[1:] if not a.startswith("--")]
    text, errata = open(args[0]).read(), {k: list(v) for k, v in ERRATA.items()}
    for a in argv[1:]:
        if a.startswith("--errata="):
            for name, rows in errata_rows(open(a.split("=", 1)[1]).read()).items():
                errata.setdefault(name, []).extend(rows)
    header_text = open(args[1] if len(args) > 1 else HEADER).read()
    note, header = note_lists(text), header_lists(header_text)
    diffs = compare(note, header, errata)
    print(f"note sha16 {hashlib.sha256(text.encode()).hexdigest()[:16]}; lists {len(note)}: "
          + ", ".join(f"{k} {len(v)}" for k, v in note.items()))
    added = ", ".join(f"{n} {f}" for n, rows in errata.items() for _, f, _ in rows)
    print("\n".join(diffs) if diffs else f"header = note's lists (errata applied: {added}): 0 differences")
    if "--plant" in argv and not planted(note, header_text, errata):
        return 1
    return 1 if diffs else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
