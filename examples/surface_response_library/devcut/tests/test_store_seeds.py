# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0
"""P10BC-R154 (5), PR1: THE 3D PLAN'S STORE READER (keys.problem3d.read_store: plan3d --store, the seeds and the look-up)
reads the entries THIS BUILDER WRITES: a version-2 entry (the K record's box, K_cause ONE-COUNT) and a version-1 one, each
written by devcut.entry.write_entry on the synthetic model of synth_entry (test_entry_v2's and test_entry's writers),
indexed as a store's process-library.json lists them. Before: every version-2 entry refused FIELD-EXTRA."""
import json
import os
import unittest

from devcut import entrycheck
from devcut.tests import test_entry as TE
from devcut.tests import test_entry_v2 as TV
from keys import problem3d as P3
from keys.tests.test_cover3d import moved


def written(case_class, test_name):
    """(the stored entry's directory, its store) by CASE_CLASS's own writer (setUp, write; tearDown at the test's end)."""
    case = case_class(test_name)
    case.setUp()
    word = case.write()[0]
    assert word == "STORED", word
    return case, case.target, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.dirname(case.target))))))


def index(store, target, version=None):
    """the store's process-library.json (the page's I3: the fields read_store reads) listing the one entry; (path, entry).
    VERSION: first the entry's problem readings and frames are a keys problem's (problem_record at VERSION): synth_entry's
    stand-in readings name no arrays a plan can read back; every other field stays the writer's (the box, K, K_cause)."""
    path = os.path.join(target, "entry.json")
    with open(path) as f:
        e = json.load(f)
    if version is not None:
        rec = P3.problem_record(moved(0, 0.0), version)
        e["problem"].update(readings=rec["readings"], frames=rec["frames"])
        parts = os.path.relpath(target, store).split(os.sep)   # 3d/<key>/<recipe>/<stamp>/<form>/b0001: the key moves
        e["key"] = parts[1] = entrycheck.canon_digest(rec["readings"])
        moved_to = os.path.join(store, *parts)
        os.makedirs(os.path.dirname(moved_to))
        os.rename(target, moved_to)
        target, path = moved_to, os.path.join(moved_to, "entry.json")
        with open(path, "w") as f:
            json.dump(e, f)
    row = dict(key=e["key"], kind=e["kind"], name=os.path.relpath(target, store), entry_json_sha256=entrycheck.sha256(path),
               state=e["state"], served=True, rank=e["rank"])
    out = os.path.join(store, "process-library.json")
    with open(out, "w") as f:  # RuleVersion = the entries' stamp (RV-R4: read_store refuses another or none)
        json.dump(dict(Version=4, MatchingTolerance=e["stamps"]["t_R"], Fabrication=e["stamps"]["profile"],
                       RuleVersion=e["stamps"]["rule_version"], Entries3D=[row]), f)
    return out, e, target


class StoreSeeds(unittest.TestCase):
    def test_a_version_2_and_a_version_1_entry_of_this_writer_are_seeds(self):
        for cls, test, version in ((TV.Version2, "test_the_writers_refusals_by_name", 2),
                                   (TE.EntryWriter, "test_a_built_entry_at_one_level_is_stored_in_the_page_form_and_never_replaced", 1)):
            case, target, store = written(cls, test)
            self.addCleanup(case.tearDown)
            path, e, target = index(store, target, version)
            self.assertEqual((e["entry_version"], e["state"]), (version, "BUILT"))
            got = P3.read_store(path)
            self.assertEqual([(s["rank"], s["key"], s["K"]) for s in got["seeds"]], [(e["rank"], e["key"], e["problem"]["K"])])
            self.assertEqual(got["seeds"][0]["recipe"], os.path.relpath(target, store).split(os.sep)[2])  # -10 | -9
            if version == 2:  # the reader before (version-1 rules on every entry) refused it
                with self.assertRaises(entrycheck.EntryRefused):
                    entrycheck.problem_record(e["problem"])
                bad = dict(e, problem={k: v for k, v in e["problem"].items() if k != "K_box"})
                with open(os.path.join(target, "entry.json"), "w") as f:
                    json.dump(bad, f)
                index(store, target)
                with self.assertRaises(P3.PreflightRefused) as c:  # a version-2 entry without its box: refused by name
                    P3.read_store(path)
                self.assertIn("FIELD-MISSING", str(c.exception))


if __name__ == "__main__":
    unittest.main()
