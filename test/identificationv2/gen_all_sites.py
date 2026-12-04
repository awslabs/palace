# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""Identification v2, packages P2 and P3: THE FOUR SITE TABLES FROM ONE DRIVER (ruling P2-R30 (3): the two generators
joined). The statement's group (gen_sites.py over classify_r10a_i.py, classify_r6_i.py and DECISIONS.tsv), P2's group
(gen_sites.py over plane_rule.py), the fold's group (gen_fold_sites.py over foldpin.py) and the provider's group (P3's:
gen_sites.py over provider_r16_i.py and DECISIONS-r19h.tsv), each with the arguments of record below.
  python gen_all_sites.py check <identv2 rule lane> <fold-pin lane>   (re-generates all four in a temporary directory
      and compares each with palace/models/identificationv2sites*.hpp byte for byte; exit 1 when one differs)
  python gen_all_sites.py write <identv2 rule lane> <fold-pin lane>   (writes the four tables into the tree)
scripts/check-identificationv2-sites then checks every table it finds (each group's calls in its CALLED-IN sources).
Not run by CTest; the standard library only."""
import contextlib
import io
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TREE = os.path.dirname(os.path.dirname(HERE))
sys.path[:0] = [os.path.join(HERE, "statement"), os.path.join(HERE, "fold")]
import gen_fold_sites  # noqa: E402
import gen_sites  # noqa: E402

STATEMENT_CALLED_IN = ["kernels", "polyline", "reading", "members", "windows", "cells", "read"]
PROVIDER_CALLED_IN = ["arms", "provider", "context"]
# round 19i's new call strings of the provider (no DECISIONS-r19h.tsv id)
PROVIDER_NO_ROW = ["prov:st:1", "prov:st:2", "prov:st:3", "prov:259:e", "prov:643:c", "prov:724:b", "prov:799:e",
                   "prov:802:e", "prov:773:SD", "prov:773:SDc", "prov:840:c"]


def arguments(identv2, foldpin, out):
    """per table (its file name): the generator and its arguments of record, writing into the directory out"""
    called = sum((["--called-in", "models/identificationv2%s.cpp" % s] for s in STATEMENT_CALLED_IN), [])
    # round 19i's new call strings carry no DECISIONS.tsv id (the DECISIONS file of record is 19g's)
    no_row = sum((["--no-row", s] for s in ("10a:292:14b", "10a:440:61b", "10a:177:18r", "10a:185:Cb", "10a:NTN:1",
                                            "10a:W:1", "10a:W:2", "10a:649:e", "r6:306:O1", "r6:306:O2")), [])
    proofs = os.path.join(identv2, "proofs")
    return [
        ("identificationv2sites.hpp", gen_sites.main,
         ["write", "--group", "statement", "--source", "r10a=" + os.path.join(proofs, "classify_r10a_i.py"),
          "--source", "r6=" + os.path.join(proofs, "classify_r6_i.py"),
          "--decisions", os.path.join(identv2, "rules19g", "DECISIONS.tsv")] + no_row + ["--pq-labels"] + called
         + ["--out", os.path.join(out, "identificationv2sites.hpp")]),
        ("identificationv2sitesp2.hpp", gen_sites.main,
         ["write", "--group", "p2", "--source", "p2=" + os.path.join(HERE, "statement", "plane_rule.py"),
          "--called-in", "models/identificationv2kernels.cpp", "--out", os.path.join(out, "identificationv2sitesp2.hpp")]),
        ("identificationv2sitesfold.hpp", lambda argv: gen_fold_sites.main([""] + argv),
         ["write", os.path.join(foldpin, "foldpin.py"), os.path.join(out, "identificationv2sitesfold.hpp")]),
        ("identificationv2sitesprovider.hpp", gen_sites.main,
         ["write", "--group", "provider", "--source", "prov=" + os.path.join(proofs, "provider_r16_i.py"),
          "--decisions", os.path.join(identv2, "rules19h", "DECISIONS-r19h.tsv")]
         + sum((["--no-row", s] for s in PROVIDER_NO_ROW), [])
         + sum((["--called-in", "models/identificationv2%s.cpp" % s] for s in PROVIDER_CALLED_IN), [])
         + ["--out", os.path.join(out, "identificationv2sitesprovider.hpp")]),
    ]


def main(argv):
    if len(argv) != 4 or argv[1] not in ("write", "check"):
        sys.exit(__doc__)
    models = os.path.join(TREE, "palace", "models")
    with tempfile.TemporaryDirectory() as tmp:
        out = models if argv[1] == "write" else tmp
        differ = 0
        for name, gen, args in arguments(argv[2], argv[3], out):
            with contextlib.redirect_stdout(io.StringIO()):
                gen(args)
            if argv[1] == "check":
                same = open(os.path.join(tmp, name), "rb").read() == open(os.path.join(models, name), "rb").read()
                differ += 0 if same else 1
                print("%s: %s" % (name, "BYTE-EQUAL to its re-generation" if same else "DIFFERS from its re-generation"))
            else:
                print("%s: written" % name)
    return 1 if differ else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
