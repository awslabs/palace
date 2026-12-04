#!/usr/bin/env python3
# Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
# SPDX-License-Identifier: Apache-2.0

"""Coverage / confidence report for a corrected thin-mesh surface-response run (readiness STAGE D).

Reads ONLY what a Palace run already writes (its postpro directory: config_resolved.json,
palace.json, surface-Q-corrected / -edge, the surface-response-* CSVs, the iterationNN/ ladder)
plus the preflight manifest (surface-response-requirements.json) and writes
coverage-report.{json,md} with four blocks (DESIGN.md, readiness-20261029/coverage):

  A  COVERAGE: per interface Type the within-R raw surface energy W_t partitioned by what the
     library did with it (Exact / Interpolated / near-matched models vs the RAW classes: Missing,
     SCP holes, DomainBoundary, ConductorConsistency, GeometryFallbacks per class, the Maxwell
     loop remainder, the UNCLAIMED remainder as its own row: OI-COVERAGE-EXCLUSION-ENERGY),
     in ENERGY (the PatchEnergy raw partition; a PROXY by length when absent) and in LENGTH.
     The pre-freeze fixes (decisions 1125 / 1126 / 1128 / 1129): the raw-class CSVs' Total row
     is not a class; the Unclaimed remainder = the SCP-dropped vertex coupons' in-box windows,
     CREDITED to their OWNER clusters (F2, scp_owner_credit); the exclusion export's classes are
     a SECOND partition (Excluded:<class> rows beside the physical one, EXCLUDED_ROW_PREFIX),
     UnprobedModels among them is APPLIED energy. v2 (fix round P1; decisions 1209 / 1230 / 1233): the ES rows
     are read PER SOURCE (--source; a multi-source run carries every source's blocks and the union), the F2 credit
     is CAPPED at the dropped coupons' in-box energy (the SCP clipped-correction CSV; else the SCP RAW row), the
     uncredited remainder is the RAW row Unclaimed (unattributed), the no-energy RAW classes (UnpatchedPairs, the
     identification-decided exclusions) carry an ESTIMATE of it by length, and a binary's `unpatched` label is read
     as the MEASURED UnpatchedPairs row.
  B  the NAMED RESIDUAL TABLE: the terms the band does not calibrate, with their bounds of record.
  C  the PREDICTED ERROR BAND per Type from a calibration file (data/coverage_bands_v5.json, written by
     coverage_calibration.py) and ONE label HIGH / MEDIUM / LOW with its reasons; the gap term
     100 x [r_other |g| + sum_c r_c b_c] (band_table; b_CornerArmTrim = |g_corner|).
  D  QUOTABILITY: the AMR ladder (ft per Type and its steps), the DEPTH rule, the closure spread.

NOT-APPLIED (decision 1847 E-1): under Coverage.Policy MarkNotApplied a marked corrected cell prints nan (its value in the
`... partial (uncovered part raw)` twin). A ladder solve whose ft of a Type (or whose E_elec / E_norm corrected) is such a nan
is NOT dropped: the Type's DEPTH reading is NOT-APPLIED when the ladder would have had >= 2 solves, and its band (block C)
is WITHHELD (no band, never a narrower one) with a LOW reason. A Type whose corrected cell is MARKED in the EVALUATED solve
(the report's own solve and source; decision 1875: single-solve trees as ladders; MARKED = non-finite AND (palace.json
SurfaceResponse.Coverage.Policy MarkNotApplied OR the cell's twin column present), decision 1880) gets NO band either
(NOT-APPLIED, a LOW reason); the JSON lists those Types per evaluated source (`not_applied_types`) and the C band of that
source is withheld too. A tree without a non-finite corrected cell reads exactly as before; so does a Warn tree without twins.

EXPLICIT MARKS (decisions 1908 / 1914; coverage_marks.py; this paragraph supersedes the token rules above): on a MarkNotApplied tree
(any signal of coverage_marks.tree_signals: a twin / exposure / mark column, the config's or palace.json's Coverage.Policy) a corrected
cell (ft, ff, E_elec / E_norm) is NOT-APPLIED only when its mark column is 1 (ES `coverage mark[k]` / `coverage mark E_elec`;
Maxwell `coverage mark E_surf` / `coverage mark E_norm`); an unmarked ft / ff / E_elec / E_norm cell that is not a finite number, or a
missing mark column, is a REFUSAL (one line, exit 5, no report written). The ladder's not_applied entry is keyed on the marks only
(decision 1897: a Warn tree has none). USER 1867 Q3 (keep + flag): the ladder's ft fraction is built from E_elec / E_norm, so a solve
whose normalization is marked is NOT-APPLIED for every Type; in the evaluated solve a Type with a marked cell has no band, a covered
Type under the marked normalization keeps its band WITH the EXPOSURE flag when its ladder has no NOT-APPLIED step (the JSON's
q3_flagged_types; a LOW reason), and the C band of that source is withheld. A Warn / pre-policy tree reads as before, except that a
text token (one float() refuses) in a read ft / ff / E_elec / E_norm cell is a REFUSAL.

ROUND 3 (decision 1934): the JSON carries `provenance` (this file's name and sha256, the sha256 of coverage_marks.py, explicit_marks
true; coverage_marks.provenance), so that a consumer can tell a report of this writer from one of a reader that is not on its allowed
list; the markdown and stdout are unchanged. A mark column's token is kept as its text and read one way (coverage_marks.mark_token:
'1' / '0' exactly); a table naming a mark / twin / exposure column twice is a REFUSAL.

THE BORROWED LADDER (decision 1966; FLIP-LIST-v5 s4 item 3): --ladder-run takes the ladder run's POSTPRO directory. A directory
that holds no ladder table (no surface-Q-corrected.csv at its root nor in an iterationNN/ of it: e.g. the run directory above the
postpro), or whose tables give no readable solve, is a REFUSAL (one line, exit 5, nothing written; LadderRunRefusal). Before, it
gave an EMPTY ladder without a word.

Pure Python (no numpy); exit 0 when the report was written, 2 when a required input is missing.
"""

import argparse
import glob
import hashlib
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import coverage_marks as cm  # noqa: E402

# The explicit-mark rule's module (decision 1914): this reader is of record only with this file (sha256-16 asserted).
COVERAGE_MARKS_SHA256_16 = "3feaa623f05d4598"


def _assert_coverage_marks():
    with open(cm.__file__, "rb") as handle:
        got = hashlib.sha256(handle.read()).hexdigest()[:16]
    if got != COVERAGE_MARKS_SHA256_16:
        raise SystemExit(f"{cm.__file__} sha256-16 {got} != {COVERAGE_MARKS_SHA256_16} (coverage_report.py reads marks with that file only)")


_assert_coverage_marks()

TYPES = ("SA", "MS", "MA")
# The corrected-model statuses, each its own row: NearMatched (the GDS scatter band of the translational
# pairs) and GeometricNearMatched (the geometric band of the cluster keys) are CORRECTED by a near model,
# never Missing, and are counted apart from Exact (identification fix round DESIGN sections 4 / 5; decisions
# 1075 Q1 / 1079 / 1096 (2)).
MODEL_STATUSES = ("Exact", "Interpolated", "QuantumNearMatched", "NearMatched", "GeometricNearMatched")
# The manifest counts LegacyContract requirements as corrected by exact-contract models.
STATUS_ROW = {"Exact": "Exact", "LegacyContract": "Exact", "Interpolated": "Interpolated",
              "QuantumNearMatched": "QuantumNearMatched", "NearMatched": "NearMatched",
              "GeometricNearMatched": "GeometricNearMatched"}
RAW_ROWS = ("Missing", "SCP", "DomainBoundary", "ConductorConsistency", "GeometryFallbacks",
            "LoopRemainder", "Unclaimed")
# The raw partition's labels that are not model groups: `unclaimed` (the remainder of the physical tree) and `unpatched`
# (fix round 2B: the UnpatchedPair features' within-R raw energy, exported by a binary that carries the label; read as the
# MEASURED UnpatchedPairs RAW row, superseding the reader's ESTIMATE below).
NON_MODEL_LABELS = ("unclaimed", "unpatched")
UNPATCHED_LABEL = "unpatched"
UNPATCHED_ROW = "UnpatchedPairs"
# The SCP clipped-correction export (decisions 958 (b) / 960 / 969): per dropped coupon patch its window's raw within-R
# energy (`raw whole energy[k]`) and the part outside every cluster box (`raw outside energy[k]`); the difference is the
# dropped coupon's IN-BOX energy = the energy the F2 owner credit may move at most (fix round 2A (i): the credit CAP).
SCP_CLIPPED_CSV = "surface-response-spatial-cluster-priority-clipped-correction.csv"
FALLBACK_CLASSES = ("OverlapExcluded", "UnlocatedPatch", "InterfaceMappingConflict", "KeyMismatch",
                    "NoMatchedFeature", "AllPatchesOutside", "NoPerimeter", "ContinuationUnresolved",
                    "ReferenceInGap", "MaxwellPatchExcluded", "BranchingPerimeter", "UnorientedEdge", "DegenerateFace",
                    "DuplicateBoundary")
# The identification fix round's record classes (decisions 1065 / 1069 / 1075 / 1077 / 1078 / 1081 / 1084 / 1085; 1096 (4)),
# each a NAMED row of the report, read from the manifest:
#  - RAW rows (uncorrected length): UnclusterableComponent / BranchingPerimeter (Identification.Exclusions classes the
#    identification decides on physical targeted perimeter: the length joins the partition's total), UnpatchedPairs
#    (Summary.UnpatchedPairs: matched pairs the placement refused; their length leaves the corrected rows by the feature's
#    requirement Status: C1's 52.3 um Exact-never-placed, decision 1077 Q3);
#  - NAMED residual rows (corrected length whose correction is an approximation, listed with its treatment): TaperCrossings
#    (ApproximatedByIsolatedEdge, 1069), TaperMeanKeys (KeyedAtTheMean, 1078) + PlacedLocalDeviation (placed length whose
#    local cross-section deviates > 10 %, 1078), CornerArmOnArc (the arm direction read on the chord, 1081), RemainderBelowBar
#    (sub-bar remainders left as features, 1077 Q1 (B)).
IDENTIFICATION_RAW_EXCLUSION_CLASSES = ("UnclusterableComponent", "BranchingPerimeter")
# The RAW classes the binary exports NO energy for (manifest-only rows; v1 printed them "(in Unclaimed)"): the reader's
# 2A (iii) ESTIMATE splits the unattributed remainder among them by length.
NO_ENERGY_RAW_CLASSES = (UNPATCHED_ROW,) + IDENTIFICATION_RAW_EXCLUSION_CLASSES
NAMED_RECORD_ROWS = (
    ("TaperCrossings", "Summary", "the monotone sub-2R stretch at a taper's 2R crossing stays claimed by the isolated-edge model (ApproximatedByIsolatedEdge; decision 1069)"),
    ("TaperMeanKeys", "Summary", "features composed from a chord-group link whose separation range exceeds the 5 % pair tolerance are keyed at the link's MEAN cross-section (KeyedAtTheMean; OI-TAPER-MEAN-KEY, decision 1078)"),
    ("PlacedLocalDeviation", "Summary", "placed PEC / pair / strip length whose local side separation deviates > 10 % from the keyed offset (decision 1078)"),
    ("CornerArmOnArc", "Summary", "corners whose arm lies on a fitted arc keep the terminal chord's direction (record only; OI-CORNER-ARM-CHORD, decision 1081)"),
    ("RemainderBelowBar", "Diagnostics", "isolated-edge remainders shorter than RemainderAbsorptionOverR x R left as features (record only; decision 1077 Q1 (B))"),
    # mx-sc-magnetic DESIGN-v2 option (C) / decision 1229 Q4: applied patches whose model carries NO magnetic (inductive)
    # leaf (the spatial families, a refused or absent leaf): their correction is ELECTRIC-ONLY (the K-side term dK is
    # absent). Written by the preflight only when a loaded model carries a leaf; the energy share from the model-energy CSV.
    ("MagneticElectricOnly", "Summary", "patches whose model carries no magnetic (inductive) leaf: electric-only correction, the "
                                        "within-R inductive defect of finite-thickness metal is missing there (option (C); the "
                                        "spatial families, refused leaves; mx-sc-magnetic DESIGN-v2, decision 1229)"),
)
# DESIGN section 4: the class of a model = its requirement Topology, SpatialEdgeCluster split by
# EdgeCount band (the PLAN A.1.3 cost classes S / M / L use the same cuts); the jjsa key named.
SEC_BANDS = ((2, 3, "SpatialEdgeCluster-2-3"), (4, 8, "SpatialEdgeCluster-4-8"),
             (9, 20, "SpatialEdgeCluster-9-20"), (21, 10 ** 9, "SpatialEdgeCluster-gt20"))
JUNCTION_LEAD_KEYS = ("a16b8a6772d3",)
GROWN_COUPON_KEYS = ("a5e14f9da16f", "278e279fac2b", "85a2520aa7d3", "a16b8a6772d3")
# Label rules (PLAN section 4 item 3 + AMENDMENT 1 MINOR-7; DESIGN 1.3).
HIGH_EXACT_SHARE = 0.95
CLASS_MATERIAL_SHARE = 0.05
RAW_CLASS_HIGH_BAR = 0.01
RAW_CLASS_LOW_BAR = 0.10
# Decision 1132 MINOR-1 (the FREEZE ruling; relayed as 1133 (ii)): the F2 owner credit rests on an unmeasured premise (the
# owner cluster corrects its in-box region; decision 1125), so a credit > 1 % of W_t on any Type limits the label to MEDIUM.
SCP_OWNER_CREDIT_MEDIUM_BAR = 0.01
CALIBRATED_MIN_WINDOWS = 3
# The DEPTH rule (DESIGN 1.2): the last ft step > 0.3 pt is not quotable; a step ratio >= 0.7 over the
# last three solves is not shrinking (DEPTH-UNBOUNDED); the Richardson tail is capped at 3 x the step.
QUOTABLE_LAST_STEP_PT = 0.3
# The DEPTH status of a Type whose ladder holds a marked (nan) corrected value (decision 1847 E-1): no DEPTH reading, no band.
LADDER_NOT_APPLIED = "NOT-APPLIED (a marked corrected value in the ladder)"
DEPTH_RATIO_UNBOUNDED = 0.7
DEPTH_TAIL_CAP_FACTOR = 3.0
INDUCTIVE_EMAG_OVER_EELEC = 1.0
INDUCTIVE_LOOP_SHARE = 0.05
ENERGY_BOOKKEEPING_REL_TOL = 1e-9
LENGTH_BOOKKEEPING_TOL_UM = 1e-6
# The committed band files live in data/ (OI-SCHEMA-TEST-COVERAGE-BANDS, decision 1065: a non-config JSON at the
# examples/<dir>/ level is read by test-schema's "Example Configs" case as a Palace config).
# v3 (idfix lane C, decision 1096 (4)): the re-fit on records-v3 (the new-binary manifests); every fitted number equals v2's (the
# new records change the LENGTH partition and the named rows, not the ENERGY-mode raw shares / class levers the fit reads).
# RG-8's calibration WITH the exclusion-energy column (DESIGN 8 (e); records with the export ON) = coverage_bands_v4 (decision 1101;
# the re-grade lane's record, not committed: its per-class gap form is band_table's since decision 1128).
# v5 (idfix covfix, decisions 1125 / 1126 (4) / 1128 / 1129): the v3 fit re-run with the corrected reader (the Total row, the F2
# owner credit, UnprobedModels applied, the two partitions): the fitted numbers + LOO identical to v3; median_g and every run's
# gap term move (the band file's "note" says which and why). v2 / v3 kept.
# v6 (fix round P1; DESIGN-v3 s7; decisions 1230 / 1233 (6) / 1236): the ES block re-fit on the 20 v5 inputs + the 8 stage-E ES windows
# (W31 excluded, named) with the v2 reader, the candidate M3 and the 0.85 UNCALIBRATED rule (M0 on every Type; the C band holds the
# measured +0.15..+0.33); the Maxwell block UNCALIBRATED (the 12 PROXY inputs: best unwidened LOO 10 / 12 = 0.833 < 0.85 -> LOW)
# until the ENERGY-form re-fit v6.1 (P0's PatchEnergy-ON runs). The records: readiness-20261029/fixround/P1/bands/records-v6.json.
# v6.1 (fix round P4 re-freeze; REFREEZE-DESIGN s1 DATA-1b / s3 step 5; decisions 1236 (A) / 1364): the Maxwell block re-fit with the three
# stage-E ENERGY-form cells (W06-mx / W05-mx / FE6-mx, the P0 mxenergy runs; cells under the 422 tail form = the whole population's form;
# the static-limit C of record on the ported lines; FE6's C omitted, F-40), n 12 -> 15: SA / MS CALIBRATED (M0 widened), MA_sharp / C stay
# UNCALIBRATED (LOW); the ES block = v6's, bit-identical. The records: readiness-20261029/fixround/P4/bands/records-v6.1.json. v6 kept.
DEFAULT_BANDS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "coverage_bands_v6.1.json")
# v2 of the reader (fix round P1, decisions 1209 / 1230 / 1233 (2); DESIGN-v3 s2 2A + s6): the ES rows read PER SOURCE
# (select_source; the multi-source union), the F2 owner credit CAPPED at the dropped coupons' in-box energy, the uncredited
# remainder printed as Unclaimed (unattributed), the no-energy RAW classes' ESTIMATE rows, the measured `unpatched` label.
TOOL_VERSION = "coverage_report.py v2"


class MissingInput(Exception):
    """A required input of the report is absent (exit code 2; the file is named)."""


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_json(path):
    if not os.path.isfile(path):
        raise MissingInput(path)
    with open(path) as f:
        return json.load(f)


def read_csv(path, required=False):
    """Palace CSV -> list of dict rows (stripped headers; '#' comment lines skipped; floats parsed; a MARK column's token kept as
    its text: the one reading of coverage_marks.mark_token, decision 1934). A header naming a mark / twin / exposure column twice
    is a Refusal (decision 1934)."""
    if not os.path.isfile(path):
        if required:
            raise MissingInput(path)
        return None
    rows = []
    header = None
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            cells = [c.strip() for c in line.split(",")]
            if header is None:
                header = cells
                cm.refuse_duplicate_columns(header, path)
                raw = {key for key in header if cm.is_mark_header(key)}
                continue
            row = {}
            for key, cell in zip(header, cells):
                row[key] = cell if key in raw else _parse_cell(cell)
            rows.append(row)
    return rows


def _parse_cell(cell):
    try:
        return float(cell)
    except ValueError:
        return cell


# The suffix of the MarkNotApplied twin columns (kCoveragePartialColumnSuffix, surfaceresponsecoverage.hpp): a twin is never
# read as the column it twins (decision 1847 E-1: 'E_surf postprocessed fixed-trace[1] (J) partial (uncovered part raw)' matched
# the prefix 'E_surf postprocessed fixed-trace' and, appended last, overwrote the marked nan with the partial value).
PARTIAL_COLUMN_SUFFIX = " partial (uncovered part raw)"


def indexed_columns(row, prefix):
    """{interface index: value} for columns like 'E_surf raw[3] (J)' / 'raw energy[3] (J)' / 'share[3]' (never a twin column)."""
    out = {}
    pat = re.compile(r"^" + re.escape(prefix) + r"\[(\d+)\]")
    for key, value in row.items():
        m = pat.match(key)
        if m and not key.endswith(PARTIAL_COLUMN_SUFFIX):
            out[int(m.group(1))] = value
    return out


def indexed_corrected(row, prefix, mark_of, marked_tree, where, rule=True):
    """indexed_columns' {interface index: value} of a CORRECTED column family through its explicit marks (decision 1914): None for
    a NOT-APPLIED (mark 1) cell; a Refusal for an unmarked cell that is not a finite number (rule False: the cell is carried, never
    turned into a reading: only its mark applies). A Warn / pre-policy tree: the parsed values, a text token refused."""
    out = {}
    pat = re.compile(r"^" + re.escape(prefix) + r"\[(\d+)\]")
    for key, value in row.items():
        m = pat.match(key)
        if m and not key.endswith(PARTIAL_COLUMN_SUFFIX):
            i = int(m.group(1))
            out[i] = corrected_cell(row, key, mark_of(i), marked_tree, where, rule)
    return out


def corrected_cell(row, column, mark_column, marked_tree, where, rule=True):
    """One corrected cell through coverage_marks (None = NOT-APPLIED; an absent column None, as row.get); `rule` False = only the
    mark applies (a cell carried, never turned into a reading)."""
    if column not in row:
        return None
    if rule:
        return cm.read_cell(row, column, mark_column, marked_tree, where)
    if not marked_tree:
        return row[column]
    return None if cm.mark_is_set(row, mark_column, where) else row[column]


def is_number(x):
    return isinstance(x, float) and not math.isnan(x)


def fmt_pct(x, digits=2):
    return "n/a" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{100.0 * x:+.{digits}f} %"


def fmt_pt(x, digits=2):
    return "n/a" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:+.{digits}f} pt"


# --------------------------------------------------------------------------------------------------
# The run (one Palace postpro directory, ES or Maxwell)
# --------------------------------------------------------------------------------------------------


def load_interfaces(config):
    """Dielectric[] -> {index: {"Type", "R_um", "LocalizeEdgeEnergy"}} (R = EdgeDistances.back())."""
    out = {}
    for entry in config.get("Boundaries", {}).get("Postprocessing", {}).get("Dielectric", []):
        if "Index" not in entry or "Type" not in entry:
            continue
        distances = entry.get("EdgeDistances") or []
        out[int(entry["Index"])] = {
            "Type": entry["Type"],
            "R_um": float(distances[-1]) if distances else None,
            "LocalizeEdgeEnergy": bool(entry.get("LocalizeEdgeEnergy", False)),
        }
    return out


def solver_kind(config):
    problem = config.get("Problem", {})
    kind = problem.get("Type", "")
    if kind == "Electrostatic":
        return "ES"
    if kind == "Driven":
        return "Maxwell"
    return kind or "unknown"


def target_interfaces(config, kind):
    """The ResponseCorrection section: ES Solver.Electrostatic.ResponseCorrection; Maxwell
    Solver.SurfaceResponseCorrection. Returns (TargetInterfaces, the section)."""
    solver = config.get("Solver", {})
    if kind == "ES":
        rc = solver.get("Electrostatic", {}).get("ResponseCorrection", {})
    else:
        rc = solver.get("SurfaceResponseCorrection", {})
    return [int(i) for i in rc.get("TargetInterfaces", [])], rc


def es_sources(postpro):
    """The ES run's sources = the `i` column of surface-Q-corrected.csv (one row per terminal excitation), in file order."""
    rows = read_csv(os.path.join(postpro, "surface-Q-corrected.csv"), required=True)
    out = []
    for row in rows:
        i = row.get("i")
        if is_number(i) and int(i) not in out:
            out.append(int(i))
    return out


def select_source(rows, source):
    """The rows of ONE source (the `source` / `i` column: an ES multi-terminal run writes one block per source). `source`
    None = the FIRST row's source (the single-source form); rows without a source column pass unchanged (v2, decision
    1209: the v1 reader keyed on ("f (GHz)", "exc") only and let the LAST source overwrite the first on W10 / W12 / W13)."""
    if not rows:
        return rows
    col = "source" if "source" in rows[0] else ("i" if "i" in rows[0] else None)
    if col is None:
        return rows
    key = rows[0].get(col) if source is None else float(source)
    return [r for r in rows if r.get(col) == key]


def load_surface_energies(postpro, kind, source=None, marked_tree=False):
    """Per interface index: E_surf raw / fixed-trace (ft) / fixed-flux (ff) / self-consistent (sc) in J,
    the closure columns; evaluation = ONE source's row (ES: --source, default the first; Maxwell: the first f / exc).
    `marked_tree` (decision 1914): the corrected cells through their explicit marks (None = NOT-APPLIED; `marks`)."""
    path = os.path.join(postpro, "surface-Q-corrected.csv")
    rows = read_csv(path, required=True)
    if not rows:
        raise MissingInput(os.path.join(postpro, "surface-Q-corrected.csv") + " (no rows)")
    out = {"interfaces": {}, "closure": {}}
    if kind == "ES":
        selected = select_source(rows, source)
        if not selected:
            raise MissingInput(os.path.join(postpro, "surface-Q-corrected.csv") + f" (no row of source {source})")
        row = selected[0]
        out["source"] = int(row["i"]) if is_number(row.get("i")) else None
        where = f"{path} source {out['source']}"
        raw = indexed_columns(row, "E_surf raw")
        ft = indexed_corrected(row, "E_surf postprocessed fixed-trace", cm.MARK_INTERFACE.format, marked_tree, where)
        ff = indexed_corrected(row, "E_surf postprocessed fixed-flux", cm.MARK_INTERFACE.format, marked_tree, where)
        sc = indexed_corrected(row, "E_surf corrected", cm.MARK_INTERFACE.format, marked_tree, where, rule=False)
        for i in raw:
            out["interfaces"][i] = {"raw": raw[i], "ft": ft.get(i), "ff": ff.get(i), "sc": sc.get(i)}
        out["E_elec_raw"] = row.get("E_elec raw (J)")
        out["E_elec_ft"] = corrected_cell(row, "E_elec postprocessed fixed-trace (J)", cm.MARK_E_ELEC, marked_tree, where)
        out["twins"] = {k for k in row if k.endswith(PARTIAL_COLUMN_SUFFIX)}
        if marked_tree:
            out["marks"] = {"whole": cm.mark_is_set(row, cm.MARK_E_ELEC, where),
                            "interfaces": {i: cm.mark_is_set(row, cm.MARK_INTERFACE.format(i), where) for i in raw},
                            "exposure_share": row.get(cm.EXPOSURE_HEADERS[1])}
        out["closure"] = {
            "max trace closure spread": row.get("max trace closure spread"),
            "response-weighted local trace closure spread": row.get("response-weighted local trace closure spread"),
            "confidence pass": row.get("confidence pass"),
        }
    else:
        first = rows[0]
        key = (first.get("f (GHz)"), first.get("exc"))
        where = f"{path} at {key}"
        marks = {}
        for row in rows:
            if (row.get("f (GHz)"), row.get("exc")) != key:
                continue
            i = int(row["interface"])
            at = f"{where} interface {i}"
            out["interfaces"][i] = {"raw": row.get("E_surf raw (J)"),
                                    "ft": corrected_cell(row, "E_surf corrected (J)", cm.MARK_E_SURF, marked_tree, at),
                                    "ff": corrected_cell(row, "E_surf corrected fixed-flux (J)", cm.MARK_E_SURF, marked_tree, at),
                                    "sc": corrected_cell(row, "E_surf self-consistent (J)", cm.MARK_E_SURF, marked_tree, at, rule=False)}
            if marked_tree:
                marks[i] = cm.mark_is_set(row, cm.MARK_E_SURF, at)
        out["E_elec_raw"] = first.get("E_norm raw (J)")
        out["E_elec_ft"] = corrected_cell(first, "E_norm corrected (J)", cm.MARK_E_NORM, marked_tree, where)
        out["twins"] = {k for k in first if k.endswith(PARTIAL_COLUMN_SUFFIX)}
        if marked_tree:
            out["marks"] = {"whole": cm.mark_is_set(first, cm.MARK_E_NORM, where), "interfaces": marks, "exposure_share": None}
        out["evaluation_key"] = {"f_GHz": key[0], "exc": key[1]}
        conf = read_csv(os.path.join(postpro, "surface-response-confidence.csv"))
        if conf:
            c = conf[0]
            out["closure"] = {
                "max trace closure spread": c.get("max trace closure spread"),
                "response-weighted local trace closure spread": c.get("response-weighted local trace closure spread"),
                "confidence pass": c.get("confidence pass"),
                "loop residual": c.get("loop residual"),
                "response-weighted loop residual": c.get("response-weighted loop residual"),
            }
            if marked_tree:
                out["marks"]["exposure_share"] = c.get(cm.EXPOSURE_HEADERS[0])
    return out


def load_edge_energies(postpro, source=None):
    """surface-Q-edge.csv -> {interface: E_out (J)} at the library radius (ONE source's block: ES --source, default the
    first; Maxwell the first f / exc)."""
    rows = read_csv(os.path.join(postpro, "surface-Q-edge.csv"), required=True)
    if source is not None and rows and "i" in rows[0]:
        rows = select_source(rows, source)
    out = {}
    key = None
    for row in rows:
        k = (row.get("i", row.get("f (GHz)")), row.get("exc"))
        if key is None:
            key = k
        if k != key:
            break
        out[int(row["interface"])] = {"E_out": row.get("E_out (J)"), "R_m": row.get("R (m)")}
    return out


def within_r_by_type(interfaces, targets, energies, edges):
    """W_t = sum over the Type's target interfaces of (E_surf raw[i] - E_out[i]); plus the ft / ff / sc sums."""
    out = {}
    for i in targets:
        if i not in interfaces or i not in energies["interfaces"]:
            continue
        t = interfaces[i]["Type"]
        e = energies["interfaces"][i]
        e_out = edges.get(i, {}).get("E_out", 0.0) or 0.0
        acc = out.setdefault(t, {"W": 0.0, "E_raw": 0.0, "E_out": 0.0, "ft": 0.0, "ff": 0.0, "sc": 0.0,
                                 "interfaces": []})
        acc["W"] += (e["raw"] or 0.0) - e_out
        acc["E_raw"] += e["raw"] or 0.0
        acc["E_out"] += e_out
        for k in ("ft", "ff", "sc"):
            acc[k] = (acc[k] + e[k]) if (is_number(e.get(k)) and acc[k] is not None) else None
        acc["interfaces"].append(i)
    return out


def load_catalog(palace):
    """palace.json SurfaceResponse.ModelCatalog -> {Index: {"Name", "Topology", "PatchCount"}}."""
    sr = palace.get("SurfaceResponse", {})
    out = {}
    for m in sr.get("ModelCatalog", []):
        out[int(m["Index"])] = {"Name": m.get("Name"), "Topology": m.get("Topology"),
                                "PatchCount": m.get("PatchCount"), "PatchWeight": m.get("PatchWeight")}
    return out


# --------------------------------------------------------------------------------------------------
# The preflight manifest (surface-response-requirements.json): classes and the LENGTH partition
# --------------------------------------------------------------------------------------------------


def requirement_class(req):
    """DESIGN section 4: Topology, SpatialEdgeCluster split by EdgeCount band, the jjsa key named."""
    topology = req.get("Topology") or "Unknown"
    key = (req.get("Hash") or "")[:12]
    if topology == "SpatialEdgeCluster":
        if key in JUNCTION_LEAD_KEYS or any(k in (s.get("Name") or "") for s in req.get("SelectedModels", [])
                                            for k in JUNCTION_LEAD_KEYS):
            return "JunctionLead"
        count = (req.get("Signature") or {}).get("EdgeCount")
        if isinstance(count, (int, float)):
            for lo, hi, name in SEC_BANDS:
                if lo <= count <= hi:
                    return name
        return "SpatialEdgeCluster-unknown"
    return topology


def requirement_types(req, all_types):
    types = sorted({i.get("Type") for i in req.get("Interfaces", []) if i.get("Type")})
    return types or list(all_types)


def load_manifest(path):
    """-> {"models": {name: {Status, Class, Topology, Grown, Unboxable, Hash}}, "requirements": [...], raw manifest}."""
    manifest = read_json(path)
    models = {}
    for req in manifest.get("Requirements", []):
        cls = requirement_class(req)
        grown = bool(((req.get("SpatialSupport") or {}).get("CornerContainment") or {}).get("Growth")) or \
            (req.get("Hash") or "")[:12] in GROWN_COUPON_KEYS
        for sel in req.get("SelectedModels", []):
            name = sel.get("Name")
            if not name:
                continue
            models.setdefault(name, {"Status": req.get("Status"), "Class": cls, "Topology": req.get("Topology"),
                                     "Grown": grown, "Hash": (req.get("Hash") or "")[:12],
                                     "Unboxable": bool((req.get("Signature") or {}).get("Unboxable"))})
    by_topology = {}
    for req in manifest.get("Requirements", []):
        if req.get("Status") not in STATUS_ROW:
            continue
        topo = req.get("Topology")
        length = float(req.get("TotalEdgeLength") or 0.0)
        if topo not in by_topology or length > by_topology[topo]["Length"]:
            by_topology[topo] = {"Status": req.get("Status"), "Class": requirement_class(req), "Length": length,
                                 "Hash": (req.get("Hash") or "")[:12]}
    return {"models": models, "by_topology": by_topology, "manifest": manifest, "path": path, "sha256": sha256_file(path),
            "scp_dropped": scp_dropped_coupons(manifest)}


def scp_dropped_coupons(manifest):
    """The vertex / corner coupons SpatialClusterPriority DROPPED inside an owner cluster's box, from the manifest's
    Identification.Diagnostics.SpatialClusterPriority.Patches[] (the record the OI-COVERAGE-UNCLAIMED-INCELL diagnosis
    read; decisions 1124 / 1125): -> [{patch, feature, model, topology, owner_model, owner_patch, window_length_um,
    outside_length_um, in_box_length_um}]. in_box = WindowLength - OutsideLength (the part the owner coupon corrects by the SCP
    contract; the OutsideLength part is the SCP RAW row). Empty when the manifest carries no such block."""
    block = ((manifest.get("Identification") or {}).get("Diagnostics") or {}).get("SpatialClusterPriority") or {}
    out = []
    for p in block.get("Patches") or []:
        owner = p.get("Owner") or {}
        window = float(p.get("WindowLength") or 0.0)
        outside = float(p.get("OutsideLength") or 0.0)
        out.append({"patch": p.get("Patch"), "feature": p.get("Feature"), "model": p.get("Model"), "topology": p.get("Topology"),
                    "owner_model": owner.get("Model"), "owner_patch": owner.get("Patch"), "window_length_um": window,
                    "outside_length_um": outside, "in_box_length_um": max(window - outside, 0.0)})
    return out


def length_partition(loaded, types, discovery=None):
    """Block A LENGTH column per Type (um): the model rows by Status x class, the RAW rows by class, the
    bookkeeping vs Identification.Totals.AssignedLength."""
    manifest = loaded["manifest"]
    unbuildable = set()
    if discovery:
        for key in discovery.get("UnbuildableRequirements", []) or []:
            unbuildable.add((key.get("Hash") if isinstance(key, dict) else str(key))[:12])
    out = {}
    for t in types:
        out[t] = {"models": {}, "classes": {}, "raw": {}, "missing_sub": {"Unboxable": 0.0, "Unbuildable": 0.0,
                                                                            "buildable": 0.0}, "grown": 0.0}
    for req in manifest.get("Requirements", []):
        length = float(req.get("TotalEdgeLength") or 0.0)
        status = req.get("Status")
        cls = requirement_class(req)
        key = (req.get("Hash") or "")[:12]
        grown = bool(((req.get("SpatialSupport") or {}).get("CornerContainment") or {}).get("Growth")) or \
            key in GROWN_COUPON_KEYS
        for t in requirement_types(req, types):
            if t not in out:
                continue
            if status in STATUS_ROW:
                row = STATUS_ROW[status]
                out[t]["models"][row] = out[t]["models"].get(row, 0.0) + length
                out[t]["classes"][cls] = out[t]["classes"].get(cls, 0.0) + length
                if grown:
                    out[t]["grown"] += length
            elif status == "Missing":
                out[t]["raw"]["Missing"] = out[t]["raw"].get("Missing", 0.0) + length
                sub = "Unboxable" if (req.get("Signature") or {}).get("Unboxable") else \
                    ("Unbuildable" if key in unbuildable else "buildable")
                out[t]["missing_sub"][sub] += length
            elif status == "DomainBoundary":
                out[t]["raw"]["DomainBoundary"] = out[t]["raw"].get("DomainBoundary", 0.0) + length
    summary = manifest.get("Summary", {})
    identification = manifest.get("Identification", {}) or {}
    diagnostics = identification.get("Diagnostics", {}) or {}
    scp_outside = float((summary.get("SpatialClusterPriority") or {}).get("OutsideLength") or 0.0)
    db_raw = float((summary.get("DomainBoundary") or {}).get("RawPortionLength") or 0.0)
    fallbacks = diagnostics.get("GeometryFallbacks") or {}
    # UnpatchedPairs (decisions 1075 Q3 / 1077 Q3): the refused features' length leaves the corrected row of their
    # requirement (by the feature's Hash -> Status / class) and becomes the RAW row UnpatchedPairs.
    status_by_hash = {(r.get("Hash") or ""): (r.get("Status"), requirement_class(r), requirement_types(r, types))
                      for r in manifest.get("Requirements", [])}
    unpatched = (diagnostics.get("UnpatchedPairs") or {}).get("Features") or []
    feature_hash = {f.get("Id"): f.get("Hash") for f in identification.get("Features", []) or []}
    unpatched_rows = []
    for entry in unpatched:
        length = float(entry.get("Length") or 0.0)
        status, cls, req_types = status_by_hash.get(feature_hash.get(entry.get("Id"), ""), (None, None, list(types)))
        unpatched_rows.append({"Id": entry.get("Id"), "Type": entry.get("Type"), "Length": length, "Status": status, "Class": cls})
        for t in req_types:
            if t not in out:
                continue
            out[t]["raw"]["UnpatchedPairs"] = out[t]["raw"].get("UnpatchedPairs", 0.0) + length
            row = STATUS_ROW.get(status)
            if row is not None:
                out[t]["models"][row] = out[t]["models"].get(row, 0.0) - length
                out[t]["classes"][cls] = out[t]["classes"].get(cls, 0.0) - length
    identification_raw = {}
    for e in identification.get("Exclusions", []) or []:
        if e.get("Class") in IDENTIFICATION_RAW_EXCLUSION_CLASSES:
            identification_raw[e["Class"]] = identification_raw.get(e["Class"], 0.0) + float(e.get("Length") or 0.0)
    named = {}
    for name, where, treatment in NAMED_RECORD_ROWS:
        record = (summary if where == "Summary" else diagnostics).get(name)
        if not isinstance(record, dict):
            continue
        named[name] = {"Count": record.get("Count"), "Length": float(record.get("Length") or 0.0),
                       "Treatment": record.get("Treatment"), "What": treatment}
    for t in types:
        if scp_outside:
            out[t]["raw"]["SCP"] = scp_outside
        if db_raw and "DomainBoundary" not in out[t]["raw"]:
            out[t]["raw"]["DomainBoundary"] = db_raw
        for entry in fallbacks.get("Entries", []) or []:
            if entry.get("Interfaces") and t not in entry["Interfaces"]:
                continue
            name = "GeometryFallbacks:" + str(entry.get("Class"))
            out[t]["raw"][name] = out[t]["raw"].get(name, 0.0) + float(entry.get("Length") or 0.0)
        for cls, length in identification_raw.items():
            # physical targeted perimeter the identification withdrew RAW (not in AssignedLength): it joins the total
            out[t]["raw"][cls] = length
        total = sum(out[t]["models"].values()) + sum(out[t]["raw"].values())
        out[t]["total"] = total
        out[t]["named"] = {name: dict(v, Share=(v["Length"] / total if total else 0.0)) for name, v in named.items()}
        for part in ("models", "classes", "raw"):
            out[t][part + "_share"] = {k: (v / total if total else 0.0) for k, v in out[t][part].items()}
        out[t]["raw_share_total"] = sum(out[t]["raw"].values()) / total if total else 0.0
        out[t]["grown_share"] = out[t]["grown"] / total if total else 0.0
    assigned = (manifest.get("Identification", {}).get("Totals") or {}).get("AssignedLength")
    status_sum = sum(float(r.get("TotalEdgeLength") or 0.0) for r in manifest.get("Requirements", []))
    bookkeeping = None if assigned is None else status_sum - float(assigned)
    exclusions = [{"Class": e.get("Class"), "Count": e.get("Count"), "Length": e.get("Length")}
                  for e in manifest.get("Identification", {}).get("Exclusions", []) or []]
    return {"types": out, "assigned_length": assigned, "requirements_length": status_sum,
            "bookkeeping_miss_um": bookkeeping, "exclusions": exclusions,
            "fallback_locations": [{"Class": e.get("Class"), "What": e.get("What"), "Site": e.get("Site"),
                                    "ExampleOrigin": e.get("ExampleOrigin"), "Length": e.get("Length")}
                                   for e in fallbacks.get("Entries", []) or []][:20],
            "uncovered_by_type": (summary.get("Uncovered") or {}).get("ByType"),
            "counts": summary.get("Counts"),
            "unpatched_pairs": unpatched_rows, "identification_raw_exclusions": identification_raw, "named_records": named,
            "geometric_near_pairs": (manifest.get("Library") or {}).get("GeometricNearPairs") or []}


# --------------------------------------------------------------------------------------------------
# Block A ENERGY: the PatchEnergy raw partition by model -> Status / class, the RAW class CSVs
# --------------------------------------------------------------------------------------------------

RAW_CSV_FILES = {
    "Missing": ("surface-response-uncovered-energy.csv", "uncovered raw energy"),
    "DomainBoundary": ("surface-response-domain-boundary-energy.csv", "domainboundary raw energy"),
    "SCP": ("surface-response-spatial-cluster-priority-energy.csv", "spatialclusterpriority raw energy"),
    "ConductorConsistency": ("surface-response-conductor-consistency-energy.csv", "conductorconsistency raw energy"),
}
# The binary's sum row in every raw-class CSV (its `type` column) and in the Maxwell loop-remainder CSV (its `model` column).
RAW_CSV_TOTAL_ROW = "Total"
# The exclusion-energy export's rows in the ENERGY column: Excluded:<class>. Decision 1129: the export's classes are a SECOND,
# overlapping partition of the within-R energy (the CLASSIFIED edge tree, every segment incl. the exclusion segments) while the
# raw partition's labels come from the PHYSICAL tree; their energy sits under CLAIMED labels there (RG-8 C4: the 'unclaimed'
# label 0 J vs CornerArmTrim 0.69 % SA). So they are NOT subtracted from the unclaimed label; they stay RAW rows beside it,
# bounded in the gap term by their b_c (band_table: CornerArmTrim |g_corner|, the others |g|): questionable-model energy, the
# nearest physical patch's coupon may not represent the cut / fold / non-manifold / trimmed edge. Decision 1096 (4)'s premise
# ("the Excluded rows partition the former Unclaimed") is superseded by 1129.
EXCLUDED_ROW_PREFIX = "Excluded:"
# The export's class of APPLIED patches the conductor-consistency gate cannot probe: corrected energy, never a RAW row
# (decisions 1123 / 1126 (3)).
UNPROBED_MODELS_CLASS = "UnprobedModels"


def _eval0(rows):
    return [r for r in (rows or []) if r.get("evaluation", 0.0) == 0.0]


def _first_eval_rows(rows, source=None):
    """The evaluation-0 rows of ONE source (select_source: the ES `source` column; v2) and of the FIRST (f, exc) key
    (Maxwell has one block per excitation)."""
    rows = select_source(_eval0(rows), source)
    if not rows:
        return rows
    key = (rows[0].get("f (GHz)"), rows[0].get("exc"))
    return [r for r in rows if (r.get("f (GHz)"), r.get("exc")) == key]


def _sum_by_type(index_values, interfaces, targets):
    out = {}
    for i, v in index_values.items():
        if i in targets and i in interfaces and is_number(v):
            t = interfaces[i]["Type"]
            out[t] = out.get(t, 0.0) + v
    return out


def _accumulate(dst, add):
    for t, v in add.items():
        dst[t] = dst.get(t, 0.0) + v


def raw_class_energies(postpro, interfaces, targets, kind, source=None):
    """The recorded RAW classes' within-R raw energy per Type: {row: {Type: J}} plus their locations. The binary writes a
    `Total` row (type == "Total") after the per-type rows of every raw-class CSV: it is the SUM of the rows above it, never a
    class (decision 1125: summing it doubled Missing / DomainBoundary / SCP / ConductorConsistency on every report of record)."""
    rows_out = {}
    locations = {}
    for row_name, (fname, prefix) in RAW_CSV_FILES.items():
        rows = read_csv(os.path.join(postpro, fname))
        if rows is None:
            continue
        acc = {}
        for r in _first_eval_rows(rows, source):
            if str(r.get("type")) == RAW_CSV_TOTAL_ROW:
                continue
            _accumulate(acc, _sum_by_type(indexed_columns(r, prefix), interfaces, targets))
            if r.get("portions", 0) or r.get("length (m)", 0):
                locations.setdefault(row_name, []).append({"type": r.get("type"), "portions": r.get("portions"),
                                                           "length_m": r.get("length (m)")})
        rows_out[row_name] = acc
    fallbacks = read_csv(os.path.join(postpro, "surface-response-geometry-fallbacks.csv"))
    if fallbacks is not None:
        for r in fallbacks:
            name = "GeometryFallbacks:" + str(r.get("class"))
            t = r.get("type")
            acc = rows_out.setdefault(name, {})
            # columns: raw energy (J) = the fallback portions' own within-R raw energy; within-R energy (J) = the
            # Type's whole within-R energy (the denominator of 'share')
            if t in TYPES and is_number(r.get("raw energy (J)")):
                acc[t] = acc.get(t, 0.0) + r["raw energy (J)"]
                locations.setdefault(name, []).append({"type": t, "count": r.get("count"),
                                                       "length_m": r.get("length (m)")})
    if kind == "Maxwell":
        # the loop-remainder CSV's sum row is in its `model` column ("m<idx>" rows, then "Total"; postoperator.cpp:2769): the
        # same rule as the four raw-class CSVs above (review d1126 MAJOR-1: designd-C1 Maxwell read 2 x its loop remainder)
        loops = read_csv(os.path.join(postpro, "surface-response-loop-remainder-energy.csv"))
        if loops is not None:
            acc = {}
            for r in _first_eval_rows(loops, source):
                if str(r.get("model")) == RAW_CSV_TOTAL_ROW:
                    continue
                _accumulate(acc, _sum_by_type(indexed_columns(r, "remainder energy"), interfaces, targets))
            rows_out["LoopRemainder"] = acc
    exclusion = exclusion_energy_rows(postpro, source)
    for cls, by_type in exclusion["classes"].items():
        rows_out[EXCLUDED_ROW_PREFIX + cls] = by_type
        locations[EXCLUDED_ROW_PREFIX + cls] = exclusion["portions"].get(cls, [])
    return rows_out, locations


def exclusion_energy_rows(postpro, source=None):
    """surface-response-exclusion-energy.csv (the section-8 export, DESIGN section 8 / decision 1076; Diagnostics.ExclusionEnergy
    on): the within-R raw energy of the EXCLUDED / unclaimed portions per class x Type for the first excitation block (columns
    by NAME: class, type, class portions, class length (m), raw energy (J), interface raw energy (J)); the Claimed and Total
    rows are not classes. UnprobedModels (the raw claims of APPLIED patches the conductor-consistency gate cannot probe;
    surfaceresponseoperator.hpp RecordUnprobedPatchClaims) is corrected energy: it is reported under "applied_unprobed" and
    never as a class (decisions 1123 / 1126 (3)). -> {"present", "classes": {class: {Type: J}}, "portions": {class: [...]},
    "interface_raw": {Type: J}, "claimed": {Type: J}, "applied_unprobed": {Type: J}}; every dict empty when the file is
    absent (the records of record carry none: the flag is OFF)."""
    rows = read_csv(os.path.join(postpro, "surface-response-exclusion-energy.csv"))
    out = {"present": rows is not None, "classes": {}, "portions": {}, "interface_raw": {}, "claimed": {}, "applied_unprobed": {}}
    if not rows:
        return out
    rows = select_source(rows, source)
    if not rows:
        return out
    block_keys = [k for k in ("f (GHz)", "m", "exc", "source") if k in rows[0]]
    first = tuple(rows[0].get(k) for k in block_keys)
    for r in rows:
        if tuple(r.get(k) for k in block_keys) != first:
            continue
        cls, t = str(r.get("class")), str(r.get("type"))
        if t not in TYPES:
            continue
        energy = r.get("raw energy (J)")
        if not is_number(energy):
            continue
        if cls == "Claimed":
            out["claimed"][t] = out["claimed"].get(t, 0.0) + energy
            continue
        if cls == "Total":
            continue
        if cls == UNPROBED_MODELS_CLASS:
            out["applied_unprobed"][t] = out["applied_unprobed"].get(t, 0.0) + energy
            continue
        out["classes"].setdefault(cls, {})
        out["classes"][cls][t] = out["classes"][cls].get(t, 0.0) + energy
        out["portions"].setdefault(cls, []).append({"type": t, "portions": r.get("class portions"), "length_m": r.get("class length (m)")})
        if is_number(r.get("interface raw energy (J)")):
            out["interface_raw"][t] = r["interface raw energy (J)"]
    return out


def model_energies(postpro, interfaces, targets, source=None):
    """surface-response-model-energy.csv evaluation 0 of ONE source -> {model index: {Type: fabricated energy (J)}}."""
    rows = read_csv(os.path.join(postpro, "surface-response-model-energy.csv"), required=True)
    out = {}
    for r in _first_eval_rows(rows, source):
        idx = int(r["model"])
        out[idx] = _sum_by_type(indexed_columns(r, "fabricated surface energy"), interfaces, targets)
    return out


def magnetic_electric_only(manifest, fab, types):
    """The magnetic (inductive) leaves (DESIGN-v2 section 3; decision 1229 Q4): the preflight manifest's Library.Magnetic
    (the rules; per model Index / Status / Rule / PsdRatio ...) joined with the model-energy CSV's evaluation-0 fabricated
    energies -> per Type the ENERGY share of the models that carry no magnetic term (Status not Applied / Finding) over the
    fabricated total; {"present": False} when the library has no leaves (the row and the share are then absent)."""
    magnetic = (manifest.get("Library") or {}).get("Magnetic")
    if not isinstance(magnetic, dict):
        return {"present": False}
    models = magnetic.get("Models") or []
    carries = {int(m["Index"]): m.get("Status") in ("Applied", "Finding") for m in models if "Index" in m}
    out = {"present": True, "rules": magnetic.get("Rules"), "models": models, "by_type": {}}
    for t in types:
        total = sum(v.get(t, 0.0) for v in fab.values())
        electric_only = sum(v.get(t, 0.0) for idx, v in fab.items() if not carries.get(idx, False))
        out["by_type"][t] = {"fabricated_total_J": total, "electric_only_J": electric_only,
                             "electric_only_energy_share": (electric_only / total) if total else 0.0,
                             "models_without_term": sorted(idx for idx in fab if not carries.get(idx, False))}
    return out


def raw_partition(postpro, interfaces, targets, source=None):
    """surface-response-model-raw-energy.csv (PatchEnergy) -> ({label: {Type: J}}, {label: [model indices]},
    {label: weight length (m)}) for evaluation 0 of ONE source; None when the run has no raw partition (the PROXY path)."""
    rows = read_csv(os.path.join(postpro, "surface-response-model-raw-energy.csv"))
    if rows is None:
        return None
    labels = {}
    for r in _first_eval_rows(rows, source):
        labels[str(r["label"])] = _sum_by_type(indexed_columns(r, "raw energy"), interfaces, targets)
    groups = read_csv(os.path.join(postpro, "surface-response-model-raw-groups.csv")) or []
    members = {}
    weights = {}
    for g in groups:
        label = str(g["label"])
        members.setdefault(label, []).append(int(g["model"]))
        weights[(label, int(g["model"]))] = g.get("weight length (m)", 0.0)
    for label in labels:
        if label not in NON_MODEL_LABELS and label not in members:
            members[label] = [int(m[1:]) for m in label.split("+") if m.startswith("m")]
    return {"labels": labels, "members": members, "weights": weights}


# A solve-time catalog name absent from the manifest is the FIRST-ORDER CURVATURE TERM of a straight-like feature (the
# kappa0.1 node models of the curvature family; surfaceresponseoperator.cpp FindFirstOrderNodes: "described by its
# straight model (its anchor)", an additive term on the anchor's patches). Decision 1052 (the ANCHOR rule): such a
# model is credited to the Status / class of the manifest-known model it shares a raw-partition label with (its
# anchor). A model with no anchor in any label of the run falls back to the catalog Topology -> the LONGEST manifest
# requirement of that topology (the first topology present wins); every mapping is RECORDED (block_A.anchor_mapped_models
# with the energy share it carries). The catalog exports no requirement hash (a candidate export: ModelCatalog[].RequirementHash).
# Decision 1053 (the TIE-BREAK, order-independent over EVERY label the model appears in): prefer the STRAIGHT-LIKE known
# member (isolated edge / strip / gap: the families FindFirstOrderNodes anchors); among several, the member sharing the
# most raw energy with the model (summed over their shared labels and Types); then the lowest model index.
TOPOLOGY_FALLBACK = {"curved edge": ("CurvedEdge", "IsolatedEdge"), "isolated edge": ("IsolatedEdge",),
                     "convex corner": ("ConvexCorner",), "concave corner": ("ConcaveCorner",),
                     "parallel-edge cluster": ("ParallelEdgeCluster",), "spatial edge cluster": ("SpatialEdgeCluster",),
                     "same-conductor strip": ("SameConductorStrip",), "same-conductor gap": ("SameConductorGap",),
                     "different-conductor gap": ("DifferentConductorGap",)}
STRAIGHT_LIKE_TOPOLOGIES = frozenset({"isolatededge", "sameconductorstrip", "sameconductorgap", "differentconductorgap"})


def is_straight_like(topology):
    """True for the straight families the C++ anchors a curvature node to (isolated edge / strip / gap), whichever
    spelling the source uses (the manifest's IsolatedEdge, the catalog's 'isolated edge' / 'same-conductor strip')."""
    return re.sub(r"[^a-z]", "", str(topology or "").lower()) in STRAIGHT_LIKE_TOPOLOGIES


def anchor_models(partition, catalog, manifest_models):
    """{manifest-absent model index: the index of the manifest-known model it shares a raw label with} (the ANCHOR
    rule, decision 1052). Candidates = the known members of EVERY label the model appears in, ranked by the decision-1053
    tie-break: straight-like first, then the most raw energy shared with the model, then the lowest index (independent
    of the CSV row order)."""
    anchors = {}
    if partition is None:
        return anchors
    candidates = {}  # absent model -> {known member: shared raw energy (J)}
    for label, members in partition["members"].items():
        known = [m for m in members if catalog.get(m, {}).get("Name") in manifest_models]
        if not known:
            continue
        energy = sum(partition["labels"].get(label, {}).values())
        for m in members:
            if m in known:
                continue
            shared = candidates.setdefault(m, {})
            for k in known:
                shared[k] = shared.get(k, 0.0) + energy
    for m, shared in candidates.items():
        def rank(k):
            topology = manifest_models[catalog[k]["Name"]].get("Topology") or catalog[k].get("Topology")
            return (not is_straight_like(topology), -shared[k], k)
        anchors[m] = min(shared, key=rank)
    return anchors


def classify_model(idx, catalog, manifest_models, by_topology=None, mapped=None, anchors=None):
    """-> (status row, class, requirement info) of a catalog model via its manifest requirement (by name; else via its
    ANCHOR; else by topology fallback); a name with no requirement at all -> ("Unknown", Topology, None)."""
    entry = catalog.get(idx, {})
    info = manifest_models.get(entry.get("Name"))
    if info is None:
        topo = str(entry.get("Topology") or "")
        anchor = (anchors or {}).get(idx)
        if anchor is not None:
            info = manifest_models.get(catalog.get(anchor, {}).get("Name"))
            if mapped is not None:
                mapped.append({"model": idx, "name": entry.get("Name"), "topology": topo, "via": "anchor",
                               "anchor_model": anchor, "anchor_name": catalog.get(anchor, {}).get("Name"),
                               "mapped_to": info["Topology"], "status": info["Status"], "class": info["Class"]})
        elif by_topology:
            for candidate in TOPOLOGY_FALLBACK.get(topo, (topo,)):
                if candidate in by_topology:
                    info = by_topology[candidate]
                    if mapped is not None:
                        mapped.append({"model": idx, "name": entry.get("Name"), "topology": topo, "via": "topology",
                                       "anchor_model": None, "anchor_name": None, "mapped_to": candidate,
                                       "status": info["Status"], "class": info["Class"]})
                    break
    if info is None:
        return "Unknown", str(entry.get("Topology") or "Unknown"), None
    return STATUS_ROW.get(info["Status"], str(info["Status"])), info["Class"], info


def scp_owner_credit(remainder, scp_dropped, manifest_models):
    """F2 (decisions 1124 / 1125 / 1126 (2) / 1128 Q2): the Unclaimed remainder of one Type (the unclaimed label minus the
    in-label recorded RAW rows) is the SCP-dropped vertex coupons' in-box windows (the arms / wedges inside an owner cluster's
    box; 100 % on O4 / O1 / S5 / S7, 99.7 % on O3 by the diagnosis). It is CREDITED to the owner cluster models' Status / class
    in proportion to each dropped coupon's in-box window length. PREMISE (named by the review d1117): the owner corrects its
    in-box region (the SCP contract of record), supported by the letters, not separately measured. No credit when the
    remainder is <= 0, when no coupon was dropped, or when an owner is not a manifest model (recorded). -> (credited J, record).
    EXTENT (review d1126 MINOR-4): the WHOLE remainder is credited whenever >= 1 drop exists and the remainder > 0; no record
    carries the in-box windows' own energy, so a non-SCP residual (O3's 0.3 %) is credited too, and the credits of the windows
    the diagnosis did not split (S1 / S4 / C1 / C2 ...) rest on its 19-window correlation (UNCLAIMED > 0 <=> drops >= 1). A
    credit > 1 % of W_t caps the label at MEDIUM (SCP_OWNER_CREDIT_MEDIUM_BAR; decision 1133 (ii))."""
    record = {"energy": 0.0, "owners": [], "dropped": len(scp_dropped), "in_box_length_um": 0.0,
              "rule": "the Unclaimed remainder credited to the SCP-dropped coupons' OWNER clusters by in-box window length "
                      "(WindowLength - OutsideLength); the OutsideLength part stays the SCP RAW row",
              "premise": "the owner cluster corrects its in-box region (the SpatialClusterPriority contract of record): supported by "
                         "the letters of record, not separately measured (decision 1125)"}
    by_owner = {}
    for c in scp_dropped:
        if c["in_box_length_um"] > 0.0 and c.get("owner_model"):
            by_owner[c["owner_model"]] = by_owner.get(c["owner_model"], 0.0) + c["in_box_length_um"]
    total = sum(by_owner.values())
    record["in_box_length_um"] = total
    if remainder <= 0.0 or total <= 0.0:
        return 0.0, record
    credited = 0.0
    for owner, length in sorted(by_owner.items()):
        info = manifest_models.get(owner)
        if info is None:
            record["owners"].append({"model": owner, "in_box_length_um": length, "status": None, "class": None, "energy": 0.0,
                                     "note": "owner not a manifest model: not credited"})
            continue
        e = remainder * length / total
        credited += e
        record["owners"].append({"model": owner, "in_box_length_um": length, "status": STATUS_ROW.get(info["Status"], str(info["Status"])),
                                 "class": info["Class"], "grown": bool(info.get("Grown")), "energy": e})
    record["energy"] = credited
    return credited, record


def scp_in_box_energy(postpro, interfaces, targets, source=None):
    """{Type: J} = the SCP-dropped coupons' in-box raw energy (raw whole - raw outside, evaluation 0 of ONE source, summed
    over the dropped patches) from the clipped-correction CSV; None when the run exports none (fix round 2A (i))."""
    rows = read_csv(os.path.join(postpro, SCP_CLIPPED_CSV))
    if rows is None:
        return None
    acc = {}
    for r in _first_eval_rows(rows, source):
        whole = indexed_columns(r, "raw whole energy")
        outside = indexed_columns(r, "raw outside energy")
        inside = {k: whole[k] - outside.get(k, 0.0) for k in whole if is_number(whole[k]) and is_number(outside.get(k, 0.0))}
        _accumulate(acc, _sum_by_type(inside, interfaces, targets))
    return acc


def cap_scp_owner_credit(credited, record, cap, cap_source):
    """2A (i): the F2 owner credit may not exceed the dropped coupons' in-box energy `cap` (the clipped-correction CSV; else
    the SCP RAW row's own energy): every owner's credit is scaled by cap / credited; the record names both numbers."""
    record["uncapped_energy"] = credited
    record["cap_J"] = cap
    record["cap_source"] = cap_source
    record["capped"] = False
    if credited <= 0.0 or credited <= cap:
        return credited, record
    factor = max(cap, 0.0) / credited
    for owner in record["owners"]:
        owner["energy"] *= factor
    record["energy"] = credited * factor
    record["capped"] = True
    record["rule"] += ("; CAPPED (fix round 2A (i)) at the dropped coupons' in-box energy " + cap_source
                       + ": the uncredited remainder is the RAW row Unclaimed (unattributed)")
    return credited * factor, record


def no_energy_raw_estimates(unattributed, lengths_t, energy_raw):
    """2A (iii): the RAW classes the run exports no energy for (UnpatchedPairs, the identification-decided exclusions)
    receive an ESTIMATE = the unattributed remainder x (their length / the sum of the no-energy RAW lengths); an upper bound
    when one class carries the whole remainder (W31). -> {row: J} (empty when no such class has length)."""
    no_energy = {k: v for k, v in (lengths_t.get("raw") or {}).items() if v > 0.0 and k in NO_ENERGY_RAW_CLASSES and k not in energy_raw}
    total = sum(no_energy.values())
    if unattributed <= 0.0 or total <= 0.0:
        return {}
    return {k: unattributed * v / total for k, v in no_energy.items()}


def energy_partition(postpro, interfaces, targets, kind, catalog, manifest_models, W, lengths, by_topology=None, scp_dropped=None,
                     source=None):
    """Block A ENERGY column per Type. ENERGY mode when the raw partition exists; else the PROXY
    (model rows = W_t x the LENGTH share; the recorded RAW rows' own energies; Unclaimed = the remainder).
    Two partitions of the within-R energy are read (decision 1129): the PHYSICAL-tree one (the model labels + the in-label
    recorded RAW rows + the Unclaimed remainder, which sums to W_t) and the exclusion export's CLASSIFIED-tree classes
    (Excluded:<class> RAW rows beside it, never subtracted from the label). The F2 owner credit (scp_owner_credit) moves the
    Unclaimed remainder to the owner clusters' rows; g_corner = the correction ratio over the corner-class models (the
    CornerArmTrim bound of band_table)."""
    partition = raw_partition(postpro, interfaces, targets, source)
    fab = model_energies(postpro, interfaces, targets, source)
    raw_rows, locations = raw_class_energies(postpro, interfaces, targets, kind, source)
    exclusion = exclusion_energy_rows(postpro, source)
    in_box = scp_in_box_energy(postpro, interfaces, targets, source)
    mode = "ENERGY" if partition is not None else "PROXY"
    anchors = anchor_models(partition, catalog, manifest_models)
    scp_dropped = scp_dropped if scp_dropped is not None else []
    out = {"mode": mode, "types": {}, "locations": locations, "anchor_mapped_models": [], "source": source,
           "scp_in_box_energy_J": in_box,
           "exclusion_export": {"present": exclusion["present"],
                                "classes": sorted(k[len(EXCLUDED_ROW_PREFIX):] for k in raw_rows if k.startswith(EXCLUDED_ROW_PREFIX)),
                                "applied_unprobed_J": exclusion["applied_unprobed"],
                                "reading": "a second, overlapping partition (the classified tree): questionable-model energy under "
                                           "claimed labels of the physical tree, bounded conservatively at b_c in the gap term; "
                                           "not subtracted from the unclaimed label (decision 1129)"}}
    first_type = next(iter(W), None)
    for t, w in W.items():
        W_t = w["W"]
        acc = {"W": W_t, "E_out": w["E_out"], "models": {}, "classes": {}, "raw": {}, "unclaimed_label": None,
               "fab_total": 0.0, "raw_models_total": 0.0, "g": None, "g_corner": None, "grown": 0.0, "mapped_models": 0.0,
               "scp_owner_credit": None, "unprobed_applied": exclusion["applied_unprobed"].get(t, 0.0),
               "raw_estimated": {}, "unclaimed_unattributed": None}
        fab_t = sum(v.get(t, 0.0) for v in fab.values())
        acc["fab_total"] = fab_t
        if partition is not None:
            raw_corner = fab_corner = 0.0
            for label, by_type in partition["labels"].items():
                e = by_type.get(t, 0.0)
                if label == "unclaimed":
                    acc["unclaimed_label"] = e
                    continue
                if label == UNPATCHED_LABEL:
                    # 2B: the MEASURED UnpatchedPairs raw energy (a RAW row of the physical tree, inside the unclaimed
                    # integral of a binary without the label; here its own label)
                    acc["raw"][UNPATCHED_ROW] = acc["raw"].get(UNPATCHED_ROW, 0.0) + e
                    continue
                members = partition["members"].get(label, [])
                weights = [partition["weights"].get((label, m), 0.0) for m in members]
                wsum = sum(weights) or float(len(members))
                for m, wgt in zip(members, weights):
                    share = (wgt / wsum) if wsum else 1.0 / max(len(members), 1)
                    status, cls, info = classify_model(m, catalog, manifest_models, by_topology,
                                                       out["anchor_mapped_models"] if t == first_type else None, anchors)
                    acc["models"][status] = acc["models"].get(status, 0.0) + e * share
                    acc["classes"][cls] = acc["classes"].get(cls, 0.0) + e * share
                    acc["raw_models_total"] += e * share
                    if cls in CORNER_CLASSES:
                        raw_corner += e * share
                        fab_corner += fab.get(m, {}).get(t, 0.0) * share
                    if (info or {}).get("Grown"):
                        acc["grown"] += e * share
                    if catalog.get(m, {}).get("Name") not in manifest_models:
                        acc["mapped_models"] += e * share
            for row_name, by_type in raw_rows.items():
                acc["raw"][row_name] = by_type.get(t, 0.0)
            measured_unpatched = acc["raw"].get(UNPATCHED_ROW, 0.0)
            recorded_in_label = sum(v for k, v in acc["raw"].items() if not k.startswith(EXCLUDED_ROW_PREFIX)) - measured_unpatched
            remainder = (acc["unclaimed_label"] or 0.0) - recorded_in_label
            credited, acc["scp_owner_credit"] = scp_owner_credit(remainder, scp_dropped, manifest_models)
            if in_box is not None:
                cap, cap_source = in_box.get(t, 0.0), SCP_CLIPPED_CSV + " (raw whole - raw outside)"
            else:
                cap, cap_source = acc["raw"].get("SCP", 0.0), "the SCP RAW row's own energy (no clipped-correction CSV)"
            credited, acc["scp_owner_credit"] = cap_scp_owner_credit(credited, acc["scp_owner_credit"], cap, cap_source)
            for owner in acc["scp_owner_credit"]["owners"]:
                if owner["status"] is None:
                    continue
                acc["models"][owner["status"]] = acc["models"].get(owner["status"], 0.0) + owner["energy"]
                acc["classes"][owner["class"]] = acc["classes"].get(owner["class"], 0.0) + owner["energy"]
                acc["raw_models_total"] += owner["energy"]
                if owner.get("grown"):
                    acc["grown"] += owner["energy"]
            unattributed = remainder - credited
            acc["unclaimed_unattributed"] = unattributed
            estimates = no_energy_raw_estimates(unattributed, lengths["types"].get(t, {}), acc["raw"])
            for row_name, e in estimates.items():
                acc["raw"][row_name] = e
                acc["raw_estimated"][row_name] = "ESTIMATE (2A (iii)): the unattributed remainder x its length share among the no-energy RAW classes"
            acc["raw"]["Unclaimed"] = unattributed - sum(estimates.values())
            if acc["raw_models_total"] > 0.0:
                acc["g"] = (fab_t - acc["raw_models_total"]) / acc["raw_models_total"]
            if raw_corner > 0.0:
                acc["g_corner"] = (fab_corner - raw_corner) / raw_corner
            physical = sum(acc["models"].values()) + sum(v for k, v in acc["raw"].items() if not k.startswith(EXCLUDED_ROW_PREFIX))
            acc["bookkeeping_miss_rel"] = (physical - W_t) / W_t if W_t else 0.0
        else:
            L = lengths["types"].get(t, {})
            for status, share in L.get("models_share", {}).items():
                acc["models"][status] = W_t * share
            for cls, share in L.get("classes_share", {}).items():
                acc["classes"][cls] = W_t * share
            for row_name, by_type in raw_rows.items():
                acc["raw"][row_name] = by_type.get(t, 0.0)
            for row_name, share in L.get("raw_share", {}).items():
                if row_name not in acc["raw"]:
                    acc["raw"][row_name] = W_t * share
            acc["raw"]["Unclaimed"] = W_t - sum(acc["models"].values()) - sum(v for k, v in acc["raw"].items()
                                                                               if not k.startswith(EXCLUDED_ROW_PREFIX))
            acc["raw_models_total"] = sum(acc["models"].values())
            acc["grown"] = W_t * L.get("grown_share", 0.0)
            acc["bookkeeping_miss_rel"] = 0.0
        for part in ("models", "classes", "raw"):
            acc[part + "_share"] = {k: (v / W_t if W_t else 0.0) for k, v in acc[part].items()}
        acc["raw_share_total"] = sum(acc["raw"].values()) / W_t if W_t else 0.0
        acc["excluded_shares"] = {k[len(EXCLUDED_ROW_PREFIX):]: v for k, v in acc["raw_share"].items() if k.startswith(EXCLUDED_ROW_PREFIX)}
        acc["raw_share_physical"] = acc["raw_share_total"] - sum(acc["excluded_shares"].values())
        acc["exact_share"] = acc["models_share"].get("Exact", 0.0)
        acc["grown_share"] = acc["grown"] / W_t if W_t else 0.0
        acc["unclaimed_share"] = acc["raw_share"].get("Unclaimed", 0.0)
        acc["mapped_models_share"] = acc["mapped_models"] / W_t if W_t else 0.0
        if acc["scp_owner_credit"] is not None:
            acc["scp_owner_credit"]["share"] = acc["scp_owner_credit"]["energy"] / W_t if W_t else 0.0
        out["types"][t] = acc
    return out


# --------------------------------------------------------------------------------------------------
# Block D: the AMR ladder (ft per Type per solve), the steps, the DEPTH rule
# --------------------------------------------------------------------------------------------------


def iteration_dirs(base):
    """iterationNN/ (zero-padded or not: 'iteration1', 'iteration02') in numeric order."""
    found = []
    for d in glob.glob(os.path.join(base, "iteration*")):
        m = re.match(r"iteration(\d+)$", os.path.basename(d))
        if m and os.path.isdir(d):
            found.append((int(m.group(1)), d))
    return [d for _, d in sorted(found)]


class LadderRunRefusal(cm.Refusal):
    """A --ladder-run directory without the ladder's tables (decision 1966): printed as one line, exit REFUSAL_EXIT, no output file."""

    def __init__(self, ladder_dir, why):
        self.where, self.column, self.token, self.why = ladder_dir, "--ladder-run", "", why
        hint = " (its postpro/ holds one)" if os.path.isfile(os.path.join(ladder_dir, "postpro", "surface-Q-corrected.csv")) else ""
        Exception.__init__(self, f"REFUSED (decision 1966): --ladder-run {ladder_dir}: {why}: pass the ladder run's postpro "
                                 f"directory{hint}")


def check_ladder_dir(ladder_dir):
    """Validate a --ladder-run directory before anything is read (decision 1966): it must hold surface-Q-corrected.csv at its root
    or in an iterationNN/ of it; else LadderRunRefusal (never an empty ladder without a word)."""
    if not any(os.path.isfile(os.path.join(d, "surface-Q-corrected.csv")) for d in iteration_dirs(ladder_dir) + [ladder_dir]):
        raise LadderRunRefusal(ladder_dir, "no ladder table (no surface-Q-corrected.csv in it or in an iterationNN/ of it)")


def ladder(postpro, interfaces, targets, kind, ladder_dir=None, source=None, marked_tree=None):
    """Every iterationNN/ + the root (the FINAL solve) -> per Type the ft fraction ft / E_elec_ft and its
    step in pt relative to the final; the DOF ladder from palace.json where present. `marked_tree` (decision 1914): the ladder
    tree's MarkNotApplied signal (None: read from the tree's tables, coverage_marks.tree_signals)."""
    base = ladder_dir or postpro
    if marked_tree is None:
        marked_tree = bool(cm.tree_signals(base))
    dirs = iteration_dirs(base)
    solves = []
    for d in dirs + [base]:
        if not os.path.isfile(os.path.join(d, "surface-Q-corrected.csv")):
            continue
        try:
            e = load_surface_energies(d, kind, source, marked_tree)
        except MissingInput:
            continue
        edges = load_edge_energies(d, source) if os.path.isfile(os.path.join(d, "surface-Q-edge.csv")) else {}
        W = within_r_by_type(interfaces, targets, e, edges)
        denom = e.get("E_elec_ft")
        entry = {"dir": os.path.basename(d) if d != base else "final", "E_elec_ft": denom, "ft": {}, "raw": {}}
        for t, w in W.items():
            entry["ft"][t] = (w["ft"] / denom) if (is_number(denom) and denom and w["ft"] is not None) else None
            entry["raw"][t] = (w["E_raw"] / denom) if (is_number(denom) and denom) else None
        marked = marked_ft_types(e, W)
        if marked:
            entry["not_applied"] = marked
        solves.append(entry)
    if ladder_dir is not None and not solves:
        raise LadderRunRefusal(ladder_dir, "its ladder tables give no readable solve")
    dofs = None
    pj = os.path.join(base, "palace.json")
    if os.path.isfile(pj):
        amr = read_json(pj).get("AdaptiveMeshRefinement")
        if isinstance(amr, list):
            dofs = [a.get("DegreesOfFreedom") for a in amr if isinstance(a, dict)] or None
        elif isinstance(amr, dict):
            dofs = amr.get("DegreesOfFreedom") if isinstance(amr.get("DegreesOfFreedom"), list) else None
    return {"source": base, "borrowed": ladder_dir is not None, "solves": solves, "dofs": dofs,
            "types": depth_rule(solves)}


def marked_ft_types(energies, W):
    """The Types whose ft reading of this solve is NOT-APPLIED by an EXPLICIT mark (decisions 1897 / 1914): an interface's ft cell
    marked, or the marked E_elec / E_norm (the ft fraction is built from it: every Type). A Warn / pre-policy solve: none."""
    marks = energies.get("marks")
    if not marks:
        return []
    return sorted(t for t, w in W.items() if marks["whole"] or any(marks["interfaces"].get(i) for i in w["interfaces"]))


def evaluated_marks(energies, W):
    """The EVALUATED solve's explicit marks (decision 1914) -> (the Types with a marked cell: no band; the covered Types under the
    marked normalization: USER 1867 Q3 keep + flag, a band WITH the EXPOSURE flag; whether the normalization is marked). A Warn /
    pre-policy solve: ([], [], False)."""
    marks = energies.get("marks")
    if not marks:
        return [], [], False
    marked = sorted(t for t, w in W.items() if any(marks["interfaces"].get(i) for i in w["interfaces"]))
    q3 = sorted(t for t in W if t not in marked) if marks["whole"] else []
    return marked, q3, bool(marks["whole"])


def depth_rule(solves):
    """Per Type: the last ft step (pt of the final ft), the step ratio over the last three solves, the
    quotability verdict, and the Richardson tail (DESIGN 1.2 DEPTH). A Type with a marked solve (decision 1847 E-1) whose
    ladder would have >= 2 solves is LADDER_NOT_APPLIED: no step, no tail, no quotability."""
    out = {}
    types = set()
    for s in solves:
        types.update(s["ft"].keys())
    for t in sorted(types):
        values = [s["ft"].get(t) for s in solves if s["ft"].get(t) is not None]
        n_marked = sum(1 for s in solves if t in s.get("not_applied", ()))
        rec = {"solves": len(values), "last_step_pt": None, "step_ratio": None, "quotable": None,
               "tail_pt": 0.0, "status": "ladder: not in this run" if len(values) < 2 else "ok",
               "steps_pt": []}
        if n_marked and len(values) + n_marked >= 2:
            rec.update({"status": LADDER_NOT_APPLIED, "not_applied_solves": n_marked})
            out[t] = rec
            continue
        if len(values) >= 2 and values[-1]:
            steps = [100.0 * (values[i] - values[i - 1]) / values[-1] for i in range(1, len(values))]
            rec["steps_pt"] = steps
            rec["last_step_pt"] = steps[-1]
            if len(steps) >= 2 and steps[-2] != 0.0:
                rec["step_ratio"] = abs(steps[-1]) / abs(steps[-2])
            rec["quotable"] = abs(steps[-1]) <= QUOTABLE_LAST_STEP_PT
            ratio = rec["step_ratio"]
            if rec["quotable"]:
                rec["status"] = "quotable"
            elif ratio is not None and ratio >= DEPTH_RATIO_UNBOUNDED:
                rec["status"] = "DEPTH-UNBOUNDED"
                rec["tail_pt"] = math.copysign(DEPTH_TAIL_CAP_FACTOR * abs(steps[-1]), steps[-1])
            else:
                rec["status"] = "DEPTH"
                tail = abs(steps[-1]) / (1.0 - ratio) if ratio is not None else abs(steps[-1])
                tail = min(tail, DEPTH_TAIL_CAP_FACTOR * abs(steps[-1]))
                rec["tail_pt"] = math.copysign(tail, steps[-1])
        out[t] = rec
    return out


# --------------------------------------------------------------------------------------------------
# Block B: the NAMED RESIDUAL TABLE (frozen data; a row prints when its trigger fires; decision 475)
# --------------------------------------------------------------------------------------------------

NAMED_RESIDUALS = (
    {"term": "grown-coupon (T5) excess", "decisions": "988 / 990",
     "bound": "+4.30 % of the grown box = +0.48 pt of the device MA_sharp on the transmon; scaled by the grown coupons' MA within-R share",
     "trigger": "a model of a grown key (a5e14f9da16f / 278e279fac2b / 85a2520aa7d3 / a16b8a6772d3) or a requirement with CornerContainment.Growth",
     "band_use": "ADDED one-sided to the MA upper edge", "key": "grown"},
    {"term": "the cut convention (reference side)", "decisions": "988",
     "bound": "direct - B = -2.71 pt of the box", "trigger": "always listed; fires on no thin run",
     "band_use": "REPORTED, never added", "key": "cut"},
    {"term": "the MA reading convention (raw vs sharp)", "decisions": "PLAN item 2; 994",
     "bound": "MA raw vs MA_sharp: the protocol band [-2, +9] %; the transmon raw +6.38 vs sharp +5.91",
     "trigger": "an MA Type whose config has no MA shell form", "band_use": "the MA band labelled 'MA raw' (LOW on MA)",
     "key": "ma_raw"},
    {"term": "p3-REFERENCE / u_p", "decisions": "973 / 978 / 994",
     "bound": "u_p 2.012 % is an ESTIMATE, not a bound; the transmon MA_sharp +5.91 % [+4.95, +6.57]",
     "trigger": "--reference-order 3 (the MA_sharp reading graded against a p3 reference; DESIGN 5.1)",
     "band_use": "the band WIDENED by u_p on the p3-graded Type (MA) only; labelled p3-REFERENCE",
     "key": "p3"},
    {"term": "the C form terms", "decisions": "921 / 936 / 938 / 949",
     "bound": "R-50 class +0.31 / +0.32 / +0.37 / +0.98 % (C4 / O2 / S5 / S6, Thomson); junction class -0.14..-0.26 % (Faraday EMF)",
     "trigger": "a Maxwell run: LumpedPort R = 50 ohm (R-50 class) or a junction-driven port (L_J / C_J)",
     "band_use": "the C column labelled by class; C never in the label", "key": "c_form"},
    {"term": "Maxwell INDUCTIVE", "decisions": "920 / 923 / 950 / 952",
     "bound": "C1: E_mag / E_elec 11.5, the [2] identity +4.25 % NOT MET (973 / 995)",
     "trigger": "E_mag / E_elec > 1 OR the max loop share > 0.05", "band_use": "labelled INDUCTIVE (OPERATOR); confidence capped at MEDIUM",
     "key": "inductive"},
    {"term": "DEPTH (ES / Maxwell)", "decisions": "1016 / 1024 / 1045 / 1047",
     "bound": "S7-rc SA -6.02 F (stopped at the 11th solve); S1b-rc SA -6.48 / MS -5.19 F (the AMR does not refine at junction footprints)",
     "trigger": "the run's own ladder (ES or Maxwell): the last ft step > 0.3 pt or the step ratio >= 0.7",
     "band_use": "NOT QUOTABLE: the band extended by the Richardson tail (ratio < 0.7) or DEPTH-UNBOUNDED (LOW)", "key": "depth"},
    {"term": "Maxwell FORM", "decisions": "929 D / 1024",
     "bound": "C_eff* +1.42 F [FORM / OPERATOR] on S7-rc (the S6 class); OI-MX-PEMBED-SLIVER-CONDITIONING",
     "trigger": "a P-embedded R2a port (--port-form r2a-pembed, or the config's LumpedPort Length override)",
     "band_use": "the C column labelled FORM; no Type band change",
     "key": "form"},
    {"term": "the junction-footprint AMR", "decisions": "1045",
     "bound": "OI-MX-JUNCTION-FOOTPRINT-AMR: the AMR error ~70 % at the 3 junction footprints",
     "trigger": "a Maxwell run with a junction LumpedPort and an error indicator that does not fall between solves",
     "band_use": "listed; the DEPTH rule carries it", "key": "jj_amr"},
    {"term": "the depth tail (ES / Maxwell)", "decisions": "PLAN item 2; 951 / 953",
     "bound": "+-0.2 pt ft; the transmon's last steps +0.43 / the W-i tail +0.50; S7-rc last ft steps SA +0.46 / MS +0.70 / MA +0.21",
     "trigger": "every run with >= 2 AMR solves", "band_use": "the Richardson tail of the DEPTH row", "key": "tail"},
    {"term": "the isolated-edge MS reading", "decisions": "994",
     "bound": "S1 MS +1.76 after stretchfix; the transmon MS -1.73",
     "trigger": "Type MS with > 50 % of its within-R energy under IsolatedEdge models", "band_use": "listed as the MS bias context",
     "key": "ms_isolated"},
    {"term": "SelfConsistentPreGate (the eigen conductor-consistency gate before the energies)", "decisions": "1064 (1)",
     "bound": "a NAMED LIMITATION: on an eigenmode the gate reads the mode BEFORE the self-consistent correction (ft / ff exact, ft = the result of record); a driven run gates between the raw and the SC solve",
     "trigger": "palace.json Diagnostics.ConductorConsistency Records[].SelfConsistentPreGate true", "band_use": "listed; no band change", "key": "pregate"},
    {"term": "FloorAppliedPatches (the conductor-consistency floor)", "decisions": "B.3 (c) / C.1 / C.4; 1082 Q2",
     "bound": "a patch whose pass rests on the amplitude floor (A_p < F = 1e-3 x the largest applied trace amplitude): FloorApplied does not imply a pass (C.4); the count is READ",
     "trigger": "Diagnostics.ConductorConsistency.FloorAppliedPatches > 0 (or Records[].FloorApplied)", "band_use": "listed (information)", "key": "floor"},
    {"term": "UnprobedModels / ConductorConsistency exclusions", "decisions": "1064 (2) / 1074 / 1082",
     "bound": "a model class without a probe rule (UnprobedModels: APPLIED energy the gate cannot probe, reported from the exclusion export, in no RAW row; decisions 1123 / 1126 (3)) or a patch the gate excluded (ConductorConsistency RAW row; the LOW-CONFIDENCE banner)",
     "trigger": "Diagnostics.ConductorConsistency.UnprobedModels non-empty or Count > 0", "band_use": "the ConductorConsistency RAW row carries the excluded patches; UnprobedModels is applied energy (listed, no band change)", "key": "unprobed"},
    {"term": "GeometricNearPairs (the library's in-band model pairs)", "decisions": "A.4 (c) / A.5 (b); 1079 Q1 (ii); 1097 Q4",
     "bound": "a Missing key within the band of two models is served by the nearer; the pair's correction difference must be <= 2 % per Type (v3-j: max 0.99 %); a pair over the bar is RECORDED (geometric_near_pairs.py), never excluded",
     "trigger": "the manifest's Library.GeometricNearPairs non-empty; --near-pairs adds CorrectionDifference", "band_use": "listed (information); flagged pairs named", "key": "near_pairs"},
)

GROWN_EXCESS_PT_PER_SHARE = 4.30  # +4.30 % of the grown box's MA energy (988 / 990)
P3_UP_PCT = 2.0122280303430604
# DESIGN 5.1: the transmon of record grades MA_sharp alone against the 973 r2.5 p3 reference (SA / MS / C vs the thick
# ES best), so --reference-order 3 widens the MA band only (DESIGN 1.2: "WIDENED by u_p on that Type").
P3_GRADED_TYPES = ("MA",)
PORT_FORMS = ("r2a-pembed",)


def maxwell_flags(postpro, config, energies, port_form=None):
    """INDUCTIVE (E_mag / E_elec, the max loop share), the C class (R-50 / junction), FORM (a P-embedded R2a port:
    --port-form r2a-pembed or the config's LumpedPort Length override; DESIGN 1.2 / decision 929 item D)."""
    flags = {"inductive": False, "E_mag_over_E_elec": None, "max_loop_share": None, "c_class": None,
             "form": port_form in PORT_FORMS, "port_form": port_form, "junction_port": False}
    ports = config.get("Boundaries", {}).get("LumpedPort", []) or []
    excited = [p for p in ports if p.get("Excitation")] or ports
    for p in excited:
        if (p.get("R") or 0.0) == 50.0:
            flags["c_class"] = "R-50"
        if (p.get("L") or 0.0) != 0.0 or (p.get("C") or 0.0) != 0.0:
            flags["junction_port"] = True
            flags["c_class"] = flags["c_class"] or "junction"
        if p.get("Length") is not None:
            flags["form"] = True
    fit = read_csv(os.path.join(postpro, "surface-response-loop-fit.csv"))
    if fit:
        flags["max_loop_share"] = _eval0(fit)[0].get("max loop share") if _eval0(fit) else None
    rows = read_csv(os.path.join(postpro, "domain-E.csv"))
    if rows:
        r = rows[0]
        e_mag = next((v for k, v in r.items() if k.startswith("E_mag")), None)
        e_elec = next((v for k, v in r.items() if k.startswith("E_elec")), None)
        if is_number(e_mag) and is_number(e_elec) and e_elec:
            flags["E_mag_over_E_elec"] = e_mag / e_elec
    if (flags["E_mag_over_E_elec"] or 0.0) > INDUCTIVE_EMAG_OVER_EELEC or \
            (flags["max_loop_share"] or 0.0) > INDUCTIVE_LOOP_SHARE:
        flags["inductive"] = True
    return flags


def indicator_falls(postpro):
    """error-indicators.csv of every iterationNN/ + the root: does the Norm fall between solves?"""
    norms = []
    for d in iteration_dirs(postpro) + [postpro]:
        rows = read_csv(os.path.join(d, "error-indicators.csv"))
        if rows and is_number(rows[0].get("Norm")):
            norms.append(rows[0]["Norm"])
    if len(norms) < 2:
        return None
    return norms[-1] < norms[0]


# Where Palace writes the conductor-consistency Records by default (the v1 cut, CUT-PLAN step 6:
# Diagnostics.ConductorConsistencyRecords "Directory"): <postpro>/<Diagnostics.Directory, else conductor-consistency>/ this
# file, the array at palace.json's key path; palace.json keeps the rest of the block ("Metadata" keeps the Records there).
CONDUCTOR_CONSISTENCY_RECORDS_FILE = "surface-response-conductor-consistency-records.json"
CONDUCTOR_CONSISTENCY_RECORDS_DIRECTORY = "conductor-consistency"


def conductor_consistency_records_path(postpro, config=None):
    """The records file of a run's postpro directory (`config`: its config_resolved.json, for Diagnostics.Directory)."""
    solver = (config or {}).get("Solver") or {}
    directory = CONDUCTOR_CONSISTENCY_RECORDS_DIRECTORY
    for block in (((solver.get("Electrostatic") or {}).get("ResponseCorrection")), solver.get("SurfaceResponseCorrection")):
        if isinstance(block, dict) and ((block.get("Diagnostics") or {}).get("Directory")):
            directory = block["Diagnostics"]["Directory"]
    return os.path.join(postpro, directory, CONDUCTOR_CONSISTENCY_RECORDS_FILE)


def conductor_consistency_summary(palace, postpro=None, config=None):
    """palace.json SurfaceResponse.Diagnostics.ConductorConsistency -> the counts the report names (decisions 1064 / 1082):
    excluded patches, the floor-applied count (the FloorAppliedPatches leaf, else the Records' FloorApplied flags), the
    SelfConsistentPreGate records (eigen), the UnprobedModels list; empty when the run wrote no block. The Records are
    palace.json's, else (`postpro` given) the records file's (conductor_consistency_records_path); `records_source` names
    where they were read, or that they were not found."""
    block = (((palace or {}).get("SurfaceResponse") or {}).get("Diagnostics") or {}).get("ConductorConsistency") or {}
    records_source = "palace.json" if "Records" in block else None
    records = block.get("Records") or []
    if block and records_source is None and postpro is not None:
        path = conductor_consistency_records_path(postpro, config)
        if os.path.isfile(path):
            records = ((((read_json(path).get("SurfaceResponse") or {}).get("Diagnostics") or {}).get("ConductorConsistency") or {})
                       .get("Records") or [])
            records_source = path
        else:
            records_source = f"not found ({path})"
    floor = block.get("FloorAppliedPatches")
    if floor is None:
        floor = sum(1 for r in records if r.get("FloorApplied"))
    return {"present": bool(block), "excluded": int(block.get("Count") or 0), "tested": block.get("TestedPatches"),
            "floor_applied": int(floor or 0), "pre_gate_records": sum(1 for r in records if r.get("SelfConsistentPreGate")),
            "record_only": sum(1 for r in records if r.get("RecordOnly")),
            "unprobed_models": list(block.get("UnprobedModels") or []), "maxwell": any(r.get("Maxwell") for r in records),
            "records_source": records_source}


def near_pairs_rows(manifest_pairs, near_pairs_record):
    """The manifest's Library.GeometricNearPairs joined with the geometric_near_pairs.py record (CorrectionDifference per pair,
    the flag) when one is given: -> [{ModelA, ModelB, Class, deviations..., CorrectionDifference, Flagged}]."""
    by_pair = {}
    for p in ((near_pairs_record or {}).get("Pairs") or []):
        by_pair[frozenset((p["ModelA"], p["ModelB"]))] = p
    rows = []
    for p in manifest_pairs or []:
        row = {k: v for k, v in p.items()}
        hit = by_pair.get(frozenset((p["ModelA"], p["ModelB"])))
        row["CorrectionDifference"] = (hit or {}).get("CorrectionDifference")
        row["MaxOverTypes"] = (hit or {}).get("MaxOverTypes")
        row["Flagged"] = bool((hit or {}).get("Flagged"))
        rows.append(row)
    return rows


def named_residuals(kind, energy, lengths, ladder_types, flags, reference_order, ma_shell, manifest_models, conductor=None, near_pairs=None):
    """-> list of rows {term, fired, detail}; the fired terms carry their band extensions per Type."""
    rows = []
    conductor = conductor or {}
    near_pairs = near_pairs or []
    # the grown coupons' within-R share: ENERGY where the run has the raw partition, else LENGTH (the proxy)
    grown_share = {t: acc.get("grown_share", 0.0) for t, acc in energy["types"].items()}
    for r in NAMED_RESIDUALS:
        fired = False
        detail = ""
        ext = {}
        k = r["key"]
        if k == "grown":
            fired = any(v > 0.0 for v in grown_share.values()) or any(m.get("Grown") for m in manifest_models.values())
            if fired:
                ma = grown_share.get("MA", 0.0)
                ext = {"MA": {"upper_pt": GROWN_EXCESS_PT_PER_SHARE * ma}}
                detail = f"grown coupons = {fmt_pct(ma)} of the MA within-R energy ({energy['mode']}) -> +{GROWN_EXCESS_PT_PER_SHARE * ma:.2f} pt (one-sided)"
        elif k == "ma_raw":
            fired = ("MA" in energy["types"]) and not ma_shell
            detail = "MA shells not in the config: the MA band is the sharp one, the run reads MA raw" if fired else ""
        elif k == "p3":
            fired = reference_order == 3
            if fired:
                ext = {t: {"half_pt": P3_UP_PCT} for t in energy["types"] if t in P3_GRADED_TYPES}
                detail = f"u_p {P3_UP_PCT:.3f} % added to the half-width of the p3-graded Type ({' / '.join(ext) or 'none in this run'})"
        elif k == "c_form":
            fired = kind == "Maxwell" and flags.get("c_class") is not None
            detail = f"C class {flags.get('c_class')}" if fired else ""
        elif k == "inductive":
            fired = bool(flags.get("inductive"))
            detail = f"E_mag / E_elec {flags.get('E_mag_over_E_elec')}; max loop share {flags.get('max_loop_share')}" if fired else ""
        elif k == "depth":
            bad = {t: v for t, v in ladder_types.items() if v["status"] in ("DEPTH", "DEPTH-UNBOUNDED")}
            fired = bool(bad)
            ext = {t: {"tail_pt": v["tail_pt"], "status": v["status"]} for t, v in bad.items()}
            detail = "; ".join(f"{t} {v['status']} last step {fmt_pt(v['last_step_pt'])} ratio {v['step_ratio']}" for t, v in bad.items())
        elif k == "form":
            fired = kind == "Maxwell" and bool(flags.get("form"))
            detail = (f"P-embedded R2a port ({flags.get('port_form') or 'the config Length override'}): the C column is FORM"
                      if fired else "")
        elif k == "jj_amr":
            fired = kind == "Maxwell" and bool(flags.get("junction_port")) and flags.get("indicator_falls") is False
            detail = "the error indicator does not fall between solves" if fired else ""
        elif k == "tail":
            fired = any(v["solves"] >= 2 for v in ladder_types.values())
            detail = "; ".join(f"{t} last step {fmt_pt(v['last_step_pt'])}" for t, v in ladder_types.items() if v["solves"] >= 2)
        elif k == "ms_isolated":
            ms = energy["types"].get("MS", {})
            share = ms.get("classes_share", {}).get("IsolatedEdge", 0.0)
            fired = share > 0.5
            detail = f"IsolatedEdge {fmt_pct(share)} of the MS within-R energy" if fired else ""
        elif k == "pregate":
            fired = conductor.get("pre_gate_records", 0) > 0
            detail = f"{conductor['pre_gate_records']} gate record(s) read before the self-consistent correction (eigen)" if fired else ""
        elif k == "floor":
            fired = conductor.get("floor_applied", 0) > 0
            detail = (f"FloorAppliedPatches {conductor['floor_applied']} of {conductor.get('tested')} tested"
                      + (" (Maxwell)" if conductor.get("maxwell") else "")) if fired else ""
        elif k == "unprobed":
            fired = bool(conductor.get("unprobed_models")) or conductor.get("excluded", 0) > 0
            detail = (f"UnprobedModels {conductor.get('unprobed_models')}; ConductorConsistency excluded {conductor.get('excluded', 0)}"
                      + (f"; RecordOnly records {conductor['record_only']} (a diagnostic form: not a run of record)" if conductor.get("record_only") else "")) if fired else ""
        elif k == "near_pairs":
            fired = bool(near_pairs)
            flagged = [p for p in near_pairs if p.get("Flagged")]
            detail = (f"{len(near_pairs)} in-band pair(s): " + "; ".join(
                f"{p['ModelA'][-12:]} ~ {p['ModelB'][-12:]} ({p.get('Class')}"
                + (f", max {p['MaxOverTypes']:.2e}" if p.get("MaxOverTypes") is not None else ", CorrectionDifference not supplied (--near-pairs)")
                + (" FLAGGED > 2 %" if p.get("Flagged") else "") + ")" for p in near_pairs)
                + (f"; FLAGGED {len(flagged)}" if flagged else "")) if fired else ""
        rows.append({"term": r["term"], "decisions": r["decisions"], "bound": r["bound"], "trigger": r["trigger"],
                     "band_use": r["band_use"], "fired": fired, "detail": detail, "extensions": ext})
    return rows


# --------------------------------------------------------------------------------------------------
# Block C: the predicted error band per Type from the calibration file, and the label
# --------------------------------------------------------------------------------------------------

CORNER_CLASSES = ("ConvexCorner", "ConcaveCorner")
# The exclusion export's class bounds b_c of the gap term (decisions 1117 / 1119 / 1128 Q1 (b)); a class not listed is |g|.
EXCLUDED_CLASS_BOUND_RULES = {"CornerArmTrim": "|g_corner| (1117); |g| when the run has no corner model",
                              "TruncationCut": "|g| (1119: 'fully wrong' until a mirror-off record exists on the PROXY set)",
                              "NonManifold": "|g| (1117)", "NonPlanar": "|g| (1117)"}


def class_predictors(lengths_t):
    """The M2 levers (LENGTH shares): the SpatialEdgeCluster share and the corner share."""
    shares = lengths_t.get("classes_share", {}) if lengths_t else {}
    sec = sum(v for k, v in shares.items() if k.startswith("SpatialEdgeCluster") or k == "JunctionLead")
    corner = sum(v for k, v in shares.items() if k in CORNER_CLASSES)
    return {"sec_share": sec, "corner_share": corner}


def predict_bias(band_t, predictors):
    """b_t(x) for the selected model: M0 beta0; M1 beta0 + beta1 x last step; M2 beta0 + beta1 sec + beta2 corner; M3 beta0 +
    beta1 x corner share (the corner-share trend alone; bands v6, decision 1233 (6) (b))."""
    coef = band_t.get("coefficients", {})
    model = band_t.get("model", "M0")
    b = coef.get("beta0", 0.0)
    if model == "M1":
        step = predictors.get("last_step_pt")
        b += coef.get("beta1", 0.0) * (step if step is not None else 0.0)
    elif model == "M2":
        b += coef.get("beta1", 0.0) * predictors.get("sec_share", 0.0) + coef.get("beta2", 0.0) * predictors.get("corner_share", 0.0)
    elif model == "M3":
        b += coef.get("beta1", 0.0) * predictors.get("corner_share", 0.0)
    return b


def load_bands(path):
    bands = read_json(path)
    bands["_path"] = path
    bands["_sha256"] = sha256_file(path)
    return bands


def band_table(bands, family, energy, lengths, ladder_types, residuals, proxy, marked=(), exposure=None):
    """Per Type: b +- h in pt with the gap term r_t |g_t| and the fired extensions; C beside (M0 only). `marked`: the Types whose
    corrected cell is marked in the evaluated solve (decision 1875): NO band for them, nor for C when any is marked. `exposure`
    (decision 1914; USER 1867 Q3): {"types": the covered Types under the marked normalization, "share", "whole"}: their band carries
    the EXPOSURE flag; the C band is withheld when the normalization is marked."""
    exposure = exposure or {}
    fam = (bands.get("families") or {}).get(family) or {}
    types_cal = fam.get("types") or {}
    out = {}
    for t, acc in energy["types"].items():
        cal = types_cal.get(t)
        lad = ladder_types.get(t, {})
        pred = class_predictors(lengths["types"].get(t))
        pred["last_step_pt"] = lad.get("last_step_pt")
        row = {"calibrated": cal is not None and not cal.get("uncalibrated"), "predictors": pred}
        if lad.get("status") == LADDER_NOT_APPLIED:
            # decision 1847 E-1: the DEPTH predictor reads a marked corrected value: NO band (never one without its extension)
            row.update({"not_applied": True, "note": f"NOT-APPLIED {family} / {t}: no band: the ladder holds a marked corrected "
                        f"value ({lad.get('not_applied_solves')} solve(s); Coverage.Policy MarkNotApplied)"})
            out[t] = row
            continue
        if t in marked:
            # decision 1875: the evaluated solve's corrected value of this Type is marked: NO band (a band on a value not printed)
            row.update({"not_applied": True, "note": f"NOT-APPLIED {family} / {t}: no band: the evaluated solve's corrected value "
                        "is marked (Coverage.Policy MarkNotApplied)"})
            out[t] = row
            continue
        if cal is None:
            row["note"] = f"no calibration for {family} / {t}"
            out[t] = row
            continue
        if cal.get("uncalibrated"):
            row["note"] = f"UNCALIBRATED {family} / {t} (bands v6 rule (5)): {cal.get('reason')}"
            row["uncalibrated"] = True
            out[t] = row
            continue
        b = predict_bias(cal, pred)
        H = cal.get("H_pt", 0.0) * cal.get("widened", 1.0)
        g = acc.get("g")
        g_source = "the run's own correction ratio"
        if g is None or proxy:
            g = cal.get("median_g", 0.0)
            g_source = "the calibration median (no raw partition)"
        r = acc.get("raw_share_total", 0.0)
        # The gap term (DESIGN 8 (b); decisions 1117 / 1119 / 1128 Q1 (b) / 1129): gap = 100 x [r_other |g| + sum_c r_c b_c] with
        # r_c = the exclusion export's class share of W_t (the Excluded:<class> RAW rows: the classified-tree partition, beside
        # the physical one) and b_c the class's bound: CornerArmTrim |g_corner| (the corner-class correction ratio of the run;
        # |g| when the run has no corner model), TruncationCut / NonManifold / NonPlanar / every other class |g| (TruncationCut
        # labelled "fully wrong" until a mirror-off record exists; 1119); r_other = the physical partition's raw share (the
        # in-label recorded rows + the Unclaimed remainder after the F2 owner credit). Without the export (the records of
        # record) it reduces to the TOTAL raw share x |g|. Relation to the re-grade's v4 form (regrade/tools/
        # coverage_calibration_v4_regrade_v1.py: r_other = max(R_L - sum_c r_c, 0) with R_L the label-based raw share; review
        # d1126 MAJOR-2 / decision 1133 (i)): gap_v5 - gap_v4 = min(R_L, sum_c r_c) |g| >= 0 - v5 >= v4 always; EQUAL where
        # R_L = 0 (RG-8 C4 / O2, and O4 / O3 once the F2 credit empties the remainder) or where sum_c r_c = 0 (no export: both
        # forms reduce to R_L |g|), more conservative by sum_c r_c |g| where R_L > sum_c r_c (RG-8 S7), by R_L |g| otherwise
        # (no clamp).
        excluded = acc.get("excluded_shares") or {}
        r_other = acc.get("raw_share_physical", r - sum(excluded.values()))
        g_corner = acc.get("g_corner")
        parts = {}
        for cls, r_c in sorted(excluded.items()):
            if cls == "CornerArmTrim" and g_corner is not None and not proxy:
                b_c, rule = abs(g_corner), "|g_corner| (1117)"
            else:
                b_c, rule = abs(g), EXCLUDED_CLASS_BOUND_RULES.get(cls, "|g|")
            parts[cls] = {"r_c": r_c, "b_c": b_c, "rule": rule, "term_pt": 100.0 * r_c * b_c}
        gap = 100.0 * r_other * abs(g) + sum(p["term_pt"] for p in parts.values())
        lo = b - H - gap
        hi = b + H + gap
        if proxy or acc.get("g") is None:
            pass  # two-sided: g is the calibration median, not the run's own (DESIGN 1.3)
        else:
            # one-sided in the direction of the THIN bias (PLAN section 4 item 3; decision 1052): the uncorrected share r
            # misses the library's correction g, so thin + library is LOW by r g when g > 0 and the discrepancy
            # (thin + library - thick) / thick can be MORE NEGATIVE: the band extends downward; g < 0 the mirror
            if g > 0:
                hi = b + H
            else:
                lo = b - H
        ext_notes = []
        for res in residuals:
            if not res["fired"]:
                continue
            e = res["extensions"].get(t)
            if not e:
                continue
            if "half_pt" in e:
                lo -= e["half_pt"]
                hi += e["half_pt"]
                ext_notes.append(f"{res['term']}: +-{e['half_pt']:.2f} pt")
            if "upper_pt" in e:
                hi += e["upper_pt"]
                ext_notes.append(f"{res['term']}: +{e['upper_pt']:.2f} pt (upper)")
            if "tail_pt" in e:
                # a positive step = the ft still RISING with depth = the thin result is LOW vs the converged
                # one, so the discrepancy (thin - thick) can be MORE NEGATIVE: the band extends downward
                if e["tail_pt"] >= 0:
                    lo -= e["tail_pt"]
                else:
                    hi -= e["tail_pt"]
                ext_notes.append(f"{res['term']}: {e['status']} tail {fmt_pt(e['tail_pt'])} (band extended {'down' if e['tail_pt'] >= 0 else 'up'})")
        if t in (exposure.get("types") or ()):
            # USER 1867 Q3 (keep + flag; decision 1914): the band of a covered Type under the marked normalization, flagged
            row.update({"flag": cm.FLAG_Q3, "exposure": f"EXPOSURE ({cm.FLAG_Q3}): {exposure.get('share')} of the raw normalization "
                        "energy is the marked cells' uncorrected within-R energy (the kept value's normalization is partial; its "
                        "factor unmeasured)"})
        row.update({"model": cal.get("model"), "coefficients": cal.get("coefficients"), "bias_pt": b, "H_pt": cal.get("H_pt"),
                    "widened": cal.get("widened", 1.0), "gap_pt": gap, "g": g, "g_source": g_source, "g_corner": g_corner,
                    "raw_share": r, "gap_parts": {"r_other": r_other, "classes": parts,
                                                  "rule": "gap = 100 x [r_other |g| + sum_c r_c b_c] (1117 / 1119 / 1128 / 1129)"},
                    "low_pt": lo, "high_pt": hi, "extensions": ext_notes,
                    "loo_coverage": cal.get("loo_coverage"), "loo_coverage_unwidened": unwidened_loo(cal), "n": cal.get("n"),
                    "median_residual_pt": cal.get("median_residual_pt")})
        out[t] = row
    c = types_cal.get("C")
    if c and c.get("uncalibrated"):
        out["C"] = {"calibrated": False, "uncalibrated": True, "note": f"UNCALIBRATED {family} / C (bands v6 rule (5)): {c.get('reason')}"}
    elif c:
        # DESIGN 5.5: C gets the M0 band (coverage_calibration.py fits C with M0 only); the band printed IS the band
        # validated: beta0 (the median) +- H x widened. A C entry of another model is a calibration-file error.
        if c.get("model") != "M0":
            raise ValueError(f"the C band must be M0 (DESIGN 5.5); the band file carries {c.get('model')}")
        beta0 = c.get("coefficients", {}).get("beta0", 0.0)
        half = c.get("H_pt", 0.0) * c.get("widened", 1.0)
        out["C"] = {"calibrated": True, "model": c.get("model"), "bias_pt": beta0, "H_pt": c.get("H_pt"),
                    "widened": c.get("widened", 1.0), "loo_coverage": c.get("loo_coverage"), "loo_coverage_unwidened": unwidened_loo(c),
                    "n": c.get("n"), "low_pt": beta0 - half, "high_pt": beta0 + half,
                    "note": "C is printed beside; it never enters the label (DESIGN 5.5)"}
    if (marked or exposure.get("whole")) and (out.get("C") or {}).get("calibrated"):
        # decision 1875: a marked cell of the evaluated source marks its corrected C (ERRATUM-1829 E-1): no C band
        out["C"] = {"calibrated": True, "not_applied": True, "note": f"NOT-APPLIED {family} / C: no band: the evaluated solve holds "
                    f"a marked corrected value ({', '.join(marked) or 'the normalization'}; Coverage.Policy MarkNotApplied)"}
    return out


def unwidened_loo(cal):
    """The selected model's LOO coverage BEFORE the post-hoc widening (the candidates' record), when widened."""
    if cal.get("widened", 1.0) <= 1.0:
        return None
    return ((cal.get("candidates") or {}).get(cal.get("model")) or {}).get("loo_coverage")


def label_run(energy, lengths, ladder_types, residuals, flags, bands_family, proxy, ma_reading, marked=(), q3=()):
    """HIGH / MEDIUM / LOW with the list of reasons (DESIGN 1.3; PLAN section 4 item 3 + MINOR-7)."""
    census = (bands_family or {}).get("class_census") or {}
    reasons_low = []
    reasons_not_high = []
    types_cal = (bands_family or {}).get("types") or {}
    for t, acc in energy["types"].items():
        column = acc["classes_share"] if not proxy else lengths["types"].get(t, {}).get("classes_share", {})
        exact = acc["exact_share"] if not proxy else lengths["types"].get(t, {}).get("models_share", {}).get("Exact", 0.0)
        if exact < HIGH_EXACT_SHARE:
            reasons_not_high.append(f"{t}: Exact share {fmt_pct(exact)} < 95 %")
        if (types_cal.get(t) or {}).get("uncalibrated"):
            # bands v6 rule (5) (DESIGN-v3 s7; decision 1233 (6)): a Type whose LOO coverage stayed below 0.85 is UNCALIBRATED
            reasons_low.append(f"{t}: UNCALIBRATED Type (the band file's LOO coverage < {types_cal[t].get('uncalibrated_below')}: "
                               f"{types_cal[t].get('reason')})")
        for cls, share in column.items():
            if share > CLASS_MATERIAL_SHARE and census.get(cls, 0) < CALIBRATED_MIN_WINDOWS:
                reasons_low.append(f"{t}: UNCALIBRATED class {cls} {fmt_pct(share)} > 5 % (n_c = {census.get(cls, 0)})")
        for row_name, share in acc["raw_share"].items():
            if share > RAW_CLASS_LOW_BAR:
                reasons_low.append(f"{t}: RAW {row_name} {fmt_pct(share)} > 10 %")
            elif share > RAW_CLASS_HIGH_BAR:
                reasons_not_high.append(f"{t}: RAW {row_name} {fmt_pct(share)} > 1 %")
        if acc["raw_share_total"] > RAW_CLASS_LOW_BAR:
            reasons_low.append(f"{t}: RAW total {fmt_pct(acc['raw_share_total'])} > 10 %")
        credit_share = (acc.get("scp_owner_credit") or {}).get("share", 0.0)
        if credit_share > SCP_OWNER_CREDIT_MEDIUM_BAR:
            reasons_not_high.append(f"{t}: SCP owner credit {fmt_pct(credit_share)} > 1 % of W_t (premise unmeasured; decision 1133): "
                                    "capped at MEDIUM")
        lad = ladder_types.get(t, {})
        if t in marked and lad.get("status") != LADDER_NOT_APPLIED:
            reasons_low.append(f"{t}: NOT-APPLIED: the evaluated solve's corrected value is marked (no band)")
        if t in q3:
            reasons_low.append(f"{t}: {cm.FLAG_Q3}: the kept value's normalization is marked (decision 1914; USER 1867 Q3)")
        if lad.get("status") == LADDER_NOT_APPLIED:
            reasons_low.append(f"{t}: NOT-APPLIED: the ladder holds a marked corrected value (no DEPTH reading, no band)")
        elif lad.get("status") == "DEPTH-UNBOUNDED":
            reasons_low.append(f"{t}: DEPTH-UNBOUNDED (step ratio {lad.get('step_ratio')})")
        elif lad.get("status") == "DEPTH":
            reasons_not_high.append(f"{t}: not quotable (last step {fmt_pt(lad.get('last_step_pt'))})")
        elif lad.get("status") == "ladder: not in this run":
            reasons_not_high.append(f"{t}: ladder not in this run")
    for name in lengths.get("fallback_locations", []):
        if name.get("What") == "run":
            reasons_low.append(f"GeometryFallback What = run ({name.get('Class')}): 100 % raw")
    if ma_reading == "raw" and "MA" in energy["types"]:
        reasons_low.append("MA read raw where the band is the sharp one (the MA_sharp transformation not supplied)")
    if flags.get("inductive"):
        reasons_not_high.append("INDUCTIVE (OPERATOR, 950): confidence capped at MEDIUM")
    if proxy:
        reasons_not_high.append("ENERGY = PROXY (by length; PatchEnergy off): capped at MEDIUM")
    label = "LOW" if reasons_low else ("MEDIUM" if reasons_not_high else "HIGH")
    return {"label": label, "reasons_low": reasons_low, "reasons_not_high": reasons_not_high}


# --------------------------------------------------------------------------------------------------
# Assembly
# --------------------------------------------------------------------------------------------------


def build_report(postpro, manifest_path, bands=None, discovery_path=None, ladder_dir=None, reference_order=None,
                 ma_reading="raw", label=None, port_form=None, near_pairs_path=None, source=None, all_sources=True, palace_json=None):
    """The full report (dict) for one run. Raises MissingInput when a required input is absent. `palace_json`: a substitute for
    postpro/palace.json (the ModelCatalog + Problem.DegreesOfFreedom extracted from a run whose palace.json was not kept locally).
    `source` (v2; decision 1209): the ES source whose rows the report's blocks read (default the FIRST source = the single-
    source form of record). With `all_sources` an ES run of several sources also carries `sources` (every source's block
    A ENERGY / block C / label) and `source_union` (the per-Type ranges and the FAIL-CLOSED band: every source in band)."""
    if ladder_dir is not None:
        check_ladder_dir(ladder_dir)  # decision 1966: validate first (a refusal is the only output)
    config = read_json(os.path.join(postpro, "config_resolved.json"))
    palace = read_json(palace_json or os.path.join(postpro, "palace.json"))
    kind = solver_kind(config)
    family = "ES" if kind == "ES" else "Maxwell"
    interfaces = load_interfaces(config)
    targets, rc = target_interfaces(config, kind)
    targets = targets or sorted(interfaces)
    types = [t for t in TYPES if any(interfaces[i]["Type"] == t for i in targets if i in interfaces)]
    untargeted = sorted(i for i in interfaces if i not in targets)
    signals = cm.tree_signals(postpro, config, palace)  # decision 1914: a MarkNotApplied tree by ANY signal
    energies = load_surface_energies(postpro, kind, source, bool(signals))
    source = energies.get("source") if kind == "ES" else None
    edges = load_edge_energies(postpro, source)
    W = within_r_by_type(interfaces, targets, energies, edges)
    marked, q3, whole = evaluated_marks(energies, W)  # decision 1914: the explicit marks (no band; Q3 keep + flag)
    catalog = load_catalog(palace)
    loaded = load_manifest(manifest_path)
    discovery = read_json(discovery_path) if discovery_path else None
    lengths = length_partition(loaded, types, discovery)
    energy = energy_partition(postpro, interfaces, targets, kind, catalog, loaded["models"], W, lengths, loaded["by_topology"],
                              loaded["scp_dropped"], source)
    proxy = energy["mode"] == "PROXY"
    lad = ladder(postpro, interfaces, targets, kind, ladder_dir, source, None if ladder_dir else bool(signals))
    flags = maxwell_flags(postpro, config, energies, port_form) if kind == "Maxwell" else {}
    if kind == "Maxwell":
        flags["indicator_falls"] = indicator_falls(ladder_dir or postpro)
    conductor = conductor_consistency_summary(palace, postpro, config)
    near_pairs = near_pairs_rows(lengths["geometric_near_pairs"], read_json(near_pairs_path) if near_pairs_path else None)
    residuals = named_residuals(kind, energy, lengths, lad["types"], flags, reference_order, ma_reading == "sharp",
                               loaded["models"], conductor, near_pairs)
    localize = any(v["LocalizeEdgeEnergy"] for v in interfaces.values())
    magnetic = magnetic_electric_only(loaded["manifest"], model_energies(postpro, interfaces, targets, source), types)
    sources = es_sources(postpro) if kind == "ES" else []
    report = {
        "tool": TOOL_VERSION, "label_name": label or os.path.basename(os.path.dirname(postpro.rstrip("/"))) or postpro,
        "postpro": os.path.abspath(postpro), "manifest": {"path": os.path.abspath(manifest_path), "sha256": loaded["sha256"]},
        "solver": kind, "family": family, "dofs": (palace.get("Problem") or {}).get("DegreesOfFreedom"),
        "source": source, "sources_in_run": sources,
        "interfaces": {str(i): v for i, v in interfaces.items()}, "targets": targets, "untargeted": untargeted,
        "types": types, "energy_mode": energy["mode"], "localize_edge_energy": localize,
        "W": {t: {"W_J": w["W"], "E_raw_J": w["E_raw"], "E_out_J": w["E_out"], "ft_J": w["ft"], "ff_J": w["ff"],
                  "interfaces": w["interfaces"]} for t, w in W.items()},
        "E_elec_raw_J": energies.get("E_elec_raw"), "E_elec_ft_J": energies.get("E_elec_ft"),
        "block_A": {"energy": energy["types"], "length": lengths["types"], "energy_locations": energy["locations"],
                    "anchor_mapped_models": energy["anchor_mapped_models"],
                    "mapped_models_share": {t: acc.get("mapped_models_share", 0.0) for t, acc in energy["types"].items()},
                    "length_bookkeeping_miss_um": lengths["bookkeeping_miss_um"], "assigned_length_um": lengths["assigned_length"],
                    "exclusions": lengths["exclusions"], "fallback_locations": lengths["fallback_locations"],
                    "uncovered_by_type": lengths["uncovered_by_type"], "counts": lengths["counts"],
                    "named_records": lengths["named_records"], "unpatched_pairs": lengths["unpatched_pairs"],
                    "identification_raw_exclusions": lengths["identification_raw_exclusions"],
                    "exclusion_energy_export": energy.get("exclusion_export"),
                    "scp_dropped": loaded["scp_dropped"],
                    "scp_owner_credit": {t: acc.get("scp_owner_credit") for t, acc in energy["types"].items()},
                    "conductor_consistency": conductor, "geometric_near_pairs": near_pairs, "magnetic": magnetic},
        "block_B": residuals, "block_D": {"ladder": lad, "closure": energies.get("closure"), "flags": flags,
                                          "ff_vs_ft": {t: ((w["ff"] - w["ft"]) / w["ft"] if (w["ft"] and w["ff"] is not None) else None)
                                                       for t, w in W.items()}},
        "ma_reading": ma_reading, "reference_order": reference_order, "port_form": port_form,
    }
    if bands is not None:
        fam = (bands.get("families") or {}).get(family) or {}
        exposure = {"types": q3, "share": (energies.get("marks") or {}).get("exposure_share"), "whole": whole} if whole else None
        report["block_C"] = band_table(bands, family, energy, lengths, lad["types"], residuals, proxy, marked, exposure)
        if "C" in report["block_C"] and kind == "Maxwell":
            # DESIGN 1.2: the C column labelled by class (R-50 / junction) and FORM (a P-embedded R2a port)
            report["block_C"]["C"]["c_class"] = flags.get("c_class")
            report["block_C"]["C"]["form"] = bool(flags.get("form"))
        report["bands"] = {"path": bands["_path"], "sha256": bands["_sha256"], "version": bands.get("version"),
                           "fit_date": bands.get("fit_date"), "provenance": bands.get("provenance"),
                           "dev_set_caveat": bands.get("dev_set_caveat")}
        report["label"] = label_run(energy, lengths, lad["types"], residuals, flags, fam, proxy, ma_reading, marked, q3)
    else:
        report["block_C"] = None
        report["label"] = {"label": "n/a (no band file)", "reasons_low": [], "reasons_not_high": []}
    if marked:
        report["not_applied_types"] = marked
    if q3:
        report["q3_flagged_types"] = q3
    if signals:
        report["mark_not_applied_signals"] = signals
    if all_sources and len(sources) > 1:
        report["sources"], report["source_union"] = multi_source_blocks(
            postpro, manifest_path, sources, report, bands=bands, discovery_path=discovery_path, ladder_dir=ladder_dir,
            reference_order=reference_order, ma_reading=ma_reading, label=label, port_form=port_form, near_pairs_path=near_pairs_path,
            palace_json=palace_json)
    return report


LABEL_ORDER = {"LOW": 0, "MEDIUM": 1, "HIGH": 2}


def multi_source_blocks(postpro, manifest_path, sources, first_report, **kwargs):
    """v2 (OI-COVERAGE-READER-MULTI-SOURCE-LAST-WINS, decision 1209): every source's own block A ENERGY shares, block C and
    label (the per-source reports of build_report(source=s, all_sources=False)); the UNION per Type = the ranges of the
    exact / raw shares over the sources and the FAIL-CLOSED band verdict (in band only if every source is), the union label
    = the lowest label over the sources (1210 (a): fail-closed over sources)."""
    per_source = {}
    for s in sources:
        rep = first_report if s == first_report.get("source") else build_report(postpro, manifest_path, source=s, all_sources=False, **kwargs)
        per_source[str(s)] = {"energy": {t: {k: rep["block_A"]["energy"][t].get(k) for k in ("exact_share", "raw_share_total", "raw_share",
                                                                                                   "models_share", "classes_share", "scp_owner_credit")}
                                         for t in rep["types"]},
                              "block_C": rep.get("block_C"), "label": rep.get("label"),
                              "ladder_types": rep["block_D"]["ladder"]["types"]}
        if rep.get("not_applied_types"):
            per_source[str(s)]["not_applied_types"] = rep["not_applied_types"]
        if rep.get("q3_flagged_types"):
            per_source[str(s)]["q3_flagged_types"] = rep["q3_flagged_types"]
    union = {"rule": "fail-closed over sources (decision 1210 (a)): a cell is in band only if EVERY source's deviation lies in that "
                     "source's own band (band_by_source; the grader's check); the label = the lowest over the sources", "types": {}}
    for t in first_report["types"] + ["C"]:
        rows = {s: ((v["block_C"] or {}).get(t) or {}) for s, v in per_source.items()}
        entry = {"n_sources": len(per_source)}
        if t != "C":
            exact = [v["energy"][t]["exact_share"] for v in per_source.values()]
            raw = [v["energy"][t]["raw_share_total"] for v in per_source.values()]
            entry.update({"exact_share_range": [min(exact), max(exact)], "raw_share_total_range": [min(raw), max(raw)]})
        if all("low_pt" in r for r in rows.values()) and rows:
            entry["band_by_source"] = {s: [r["low_pt"], r["high_pt"]] for s, r in rows.items()}
            entry["band_union_pt"] = [min(r["low_pt"] for r in rows.values()), max(r["high_pt"] for r in rows.values())]
            entry["band_intersection_pt"] = [max(r["low_pt"] for r in rows.values()), min(r["high_pt"] for r in rows.values())]
        union["types"][t] = entry
    labels = [v["label"]["label"] for v in per_source.values()]
    known = [l for l in labels if l in LABEL_ORDER]
    union["label"] = min(known, key=lambda l: LABEL_ORDER[l]) if known and len(known) == len(labels) else "n/a"
    union["labels_by_source"] = {s: v["label"]["label"] for s, v in per_source.items()}
    return per_source, union


def build_preflight_report(manifest_path, palace_path=None, discovery_path=None, label=None):
    """The preflight-only form (the full chips): block A LENGTH only; the READY criterion-1 reading by length
    (<= 5 % uncorrected within-R share per Type: Missing + fallback + SCP outside + DomainBoundary; PLAN A.8)."""
    loaded = load_manifest(manifest_path)
    discovery = read_json(discovery_path) if discovery_path else None
    manifest = loaded["manifest"]
    types = sorted({i.get("Type") for r in manifest.get("Requirements", []) for i in r.get("Interfaces", []) if i.get("Type")}) or list(TYPES)
    lengths = length_partition(loaded, types, discovery)
    ready = {}
    for t in types:
        share = lengths["types"][t]["raw_share_total"]
        ready[t] = {"uncorrected_share_by_length": share, "ready": share <= CLASS_MATERIAL_SHARE}
    report = {"tool": TOOL_VERSION, "form": "preflight", "label_name": label or os.path.basename(os.path.dirname(manifest_path)),
              "manifest": {"path": os.path.abspath(manifest_path), "sha256": loaded["sha256"]}, "types": types,
              "block_A": {"length": lengths["types"], "length_bookkeeping_miss_um": lengths["bookkeeping_miss_um"],
                          "assigned_length_um": lengths["assigned_length"], "exclusions": lengths["exclusions"],
                          "fallback_locations": lengths["fallback_locations"], "uncovered_by_type": lengths["uncovered_by_type"],
                          "counts": lengths["counts"], "named_records": lengths["named_records"],
                          "unpatched_pairs": lengths["unpatched_pairs"],
                          "identification_raw_exclusions": lengths["identification_raw_exclusions"],
                          "geometric_near_pairs": lengths["geometric_near_pairs"]},
              "block_B": "not available on a preflight", "block_C": "not available on a preflight (coverage only; no band)",
              "block_D": "not available on a preflight", "ready_criterion_1": ready,
              "label": {"label": "READY" if all(v["ready"] for v in ready.values()) else "NOT READY",
                        "reasons_low": [f"{t}: uncorrected {fmt_pct(v['uncorrected_share_by_length'])} by length > 5 %"
                                        for t, v in ready.items() if not v["ready"]], "reasons_not_high": []}}
    if palace_path and os.path.isfile(palace_path):
        pj = read_json(palace_path)
        report["dofs"] = (pj.get("Problem") or {}).get("DegreesOfFreedom")
        gf = ((pj.get("SurfaceResponse") or {}).get("Diagnostics") or {}).get("GeometryFallbacks")
        if gf:
            report["block_A"]["geometry_fallbacks_record"] = {"Classes": gf.get("Classes"), "Count": gf.get("Count"),
                                                              "RawShareByLength": gf.get("RawShareByLength")}
    return report


# --------------------------------------------------------------------------------------------------
# Output: coverage-report.{json,md} and the one-line summary
# --------------------------------------------------------------------------------------------------


def _row_names(energy_t, length_t):
    names = list(MODEL_STATUSES)
    for k in list(energy_t.get("models", {})) + list(length_t.get("models", {})):
        if k not in names:
            names.append(k)
    raw = []
    for k in list(energy_t.get("raw", {})) + list(length_t.get("raw", {})):
        if k not in raw:
            raw.append(k)
    if "Unclaimed" in raw:
        raw.remove("Unclaimed")
        raw.append("Unclaimed")
    return names, raw


def render_markdown(report):
    lines = [f"# COVERAGE REPORT — {report['label_name']}", ""]
    lab = report["label"]
    lines.append(f"**LABEL: {lab['label']}**")
    for r in lab.get("reasons_low", []):
        lines.append(f"- LOW: {r}")
    for r in lab.get("reasons_not_high", []):
        lines.append(f"- not HIGH: {r}")
    lines.append("")
    if report.get("form") == "preflight":
        lines += ["Preflight form: block A LENGTH only; blocks B / C / D not available on a preflight (coverage only; no band).", ""]
        lines.append("| Type | uncorrected by length | READY (<= 5 %) |")
        lines.append("|---|---|---|")
        for t, v in report["ready_criterion_1"].items():
            lines.append(f"| {t} | {fmt_pct(v['uncorrected_share_by_length'])} | {'yes' if v['ready'] else 'NO'} |")
        lines.append("")
    else:
        lines.append(f"Solver {report['solver']}; DOFs {report.get('dofs')}; ENERGY = {report['energy_mode']}"
                     + (" (by length; PatchEnergy off): the label is capped at MEDIUM" if report["energy_mode"] == "PROXY" else "")
                     + ("; OI-LOCALEDGE: uncovered energy may be low under AMR" if report.get("localize_edge_energy") else ""))
        if report.get("bands"):
            b = report["bands"]
            lines.append(f"Bands: {os.path.basename(b['path'])} version {b.get('version')} fit {b.get('fit_date')} sha256 {b['sha256'][:16]}…"
                         f" — {b.get('dev_set_caveat') or ''}")
        lines.append("")
    lines.append("## A. COVERAGE by Type (ENERGY | LENGTH)")
    A = report["block_A"]
    for t in report["types"]:
        e = (A.get("energy") or {}).get(t, {})
        L = A["length"].get(t, {})
        lines.append("")
        W = e.get("W")
        lines.append(f"### {t}" + (f" — W_t = {W:.4e} J (beyond-R E_out {e.get('E_out', 0.0):.3e} J)" if W is not None else "")
                     + f"; assigned length {L.get('total', 0.0):.2f} um")
        lines.append("| row | ENERGY share | LENGTH share |")
        lines.append("|---|---|---|")
        model_rows, raw_rows = _row_names(e, L)
        for k in model_rows:
            lines.append(f"| corrected by {k} models | {fmt_pct(e.get('models_share', {}).get(k, 0.0)) if e else 'n/a'} | {fmt_pct(L.get('models_share', {}).get(k, 0.0))} |")
        for k in raw_rows:
            # a RAW row the run exports no energy for (UnpatchedPairs, the identification-decided exclusions) carries the
            # reader's ESTIMATE (2A (iii)) when the unattributed remainder is > 0, else sits inside the Unclaimed energy
            if e and k in (e.get("raw") or {}):
                energy_cell = fmt_pct(e["raw_share"].get(k, 0.0)) + (" (ESTIMATE)" if k in (e.get("raw_estimated") or {}) else "")
            else:
                energy_cell = "(in Unclaimed)" if e else "n/a"
            name = "Unclaimed (unattributed)" if k == "Unclaimed" else k
            lines.append(f"| RAW: {name} | {energy_cell} | {fmt_pct(L.get('raw_share', {}).get(k, 0.0))} |")
        if e:
            lines.append(f"| RAW total | {fmt_pct(e.get('raw_share_total'))} | {fmt_pct(L.get('raw_share_total', 0.0))} |")
            miss = e.get("bookkeeping_miss_rel", 0.0)
            if abs(miss) > ENERGY_BOOKKEEPING_REL_TOL and report["energy_mode"] == "ENERGY":
                lines.append(f"| BOOKKEEPING MISS (energy) | {miss:+.3e} rel | |")
        sub = L.get("missing_sub", {})
        if any(sub.values()):
            lines.append(f"| Missing sub-classes (length) | | Unboxable {sub.get('Unboxable', 0):.2f} / Unbuildable {sub.get('Unbuildable', 0):.2f} / buildable {sub.get('buildable', 0):.2f} um |")
        for name, v in (L.get("named") or {}).items():
            # the NAMED residual rows (corrected length whose correction is an approximation; decisions 1069 / 1078 / 1081 / 1077)
            lines.append(f"| NAMED: {name}{' (' + str(v['Treatment']) + ')' if v.get('Treatment') else ''} | | {fmt_pct(v['Share'])} ({v['Length']:.2f} um, {v.get('Count')}) |")
        lines.append("")
        lines.append("classes (ENERGY | LENGTH): " + "; ".join(
            f"{c} {fmt_pct(e.get('classes_share', {}).get(c, 0.0)) if e else 'n/a'} | {fmt_pct(L.get('classes_share', {}).get(c, 0.0))}"
            for c in sorted(set(list(L.get("classes_share", {})) + list((e or {}).get("classes_share", {}))))))
    if A.get("length_bookkeeping_miss_um") is not None and abs(A["length_bookkeeping_miss_um"]) > LENGTH_BOOKKEEPING_TOL_UM:
        lines.append(f"\nBOOKKEEPING MISS (length): requirements - AssignedLength = {A['length_bookkeeping_miss_um']:+.4f} um")
    export = A.get("exclusion_energy_export") or {}
    lines.append("\nExclusions (length by class" + ("; the per-class ENERGY export read: Excluded:* rows above (DESIGN section 8; classes "
                 + ", ".join(export.get("classes", [])) + "); " + export.get("reading", "") if export.get("present")
                 else "; no per-class energy export in this run: OI-COVERAGE-EXCLUSION-ENERGY, Diagnostics.ExclusionEnergy off") + "): "
                 + "; ".join(f"{x['Class']} {x['Count']} x {x['Length']:.1f} um" for x in A.get("exclusions", [])))
    if export.get("present") and any(export.get("applied_unprobed_J") or {}):
        lines.append("UnprobedModels (the export's class of APPLIED patches the gate cannot probe; decision 1123): corrected energy, "
                     "in no RAW row: " + "; ".join(f"{t} {v:.3e} J" for t, v in export["applied_unprobed_J"].items()))
    credits = {t: c for t, c in (A.get("scp_owner_credit") or {}).items() if c}
    if A.get("scp_dropped") or credits:
        dropped = A.get("scp_dropped") or []
        lines.append(f"SpatialClusterPriority dropped {len(dropped)} vertex coupon(s), in-box window "
                     f"{sum(d['in_box_length_um'] for d in dropped):.2f} um, outside {sum(d['outside_length_um'] for d in dropped):.2f} um "
                     "(the OutsideLength part = the SCP RAW row). F2 OWNER CREDIT (decisions 1124 / 1125 / 1126 (2) / 1128): the Unclaimed "
                     "remainder credited to the owner clusters by in-box length: "
                     + ("; ".join(f"{t} {fmt_pct(c.get('share', 0.0))} -> " + ", ".join(
                         f"{o['model'][-12:]} {o['status']} / {o['class']} {fmt_pct(o['energy'] / A['energy'][t]['W']) if A['energy'][t].get('W') else ''}"
                         for o in c["owners"]) for t, c in credits.items() if c.get("owners")) or "none (no remainder or no owner)")
                     + ". PREMISE: " + next((c["premise"] for c in credits.values()), "the owner corrects its in-box region (not separately measured)"))
    if A.get("identification_raw_exclusions"):
        lines.append("Identification-decided RAW exclusions (not in AssignedLength; RAW rows above): "
                     + "; ".join(f"{k} {v:.2f} um" for k, v in A["identification_raw_exclusions"].items()))
    if A.get("unpatched_pairs"):
        lines.append("UnpatchedPairs (decisions 1075 Q3 / 1077 Q3; OI-PAIR-SEPARATION-MISMATCH: matched, never placed, RAW): "
                     + "; ".join(f"feature {u['Id']} {u['Type']} {u['Length']:.2f} um ({u['Status']})" for u in A["unpatched_pairs"]))
    for name, v in (A.get("named_records") or {}).items():
        lines.append(f"NAMED record {name}: count {v.get('Count')}, length {v['Length']:.2f} um" + (f", treatment {v['Treatment']}" if v.get("Treatment") else "") + f" - {v['What']}")
    magnetic = A.get("magnetic") or {}
    if magnetic.get("present"):
        rules = magnetic.get("rules") or {}
        lines.append("MagneticElectricOnly (ENERGY share of the fabricated total by Type, models without a magnetic term): "
                     + "; ".join(f"{t} {fmt_pct(v['electric_only_energy_share'])} (models {v['models_without_term']})"
                                 for t, v in (magnetic.get("by_type") or {}).items())
                     + f"; leaves: " + ", ".join(f"{m.get('Name')} {m.get('Status')}{' ' + str(m.get('Rule')) if m.get('Rule') else ''}"
                                                  for m in magnetic.get("models") or [])
                     + f"; rules SameMeshTolerance {rules.get('SameMeshTolerance')}, PsdFindingRatio {rules.get('PsdFindingRatio')}, "
                       f"PsdRefusalRatio {rules.get('PsdRefusalRatio')}")
    cc = A.get("conductor_consistency") or {}
    if cc.get("present"):
        lines.append(f"ConductorConsistency (palace.json): tested {cc.get('tested')}, excluded {cc.get('excluded')}, FloorAppliedPatches {cc.get('floor_applied')}, "
                     f"SelfConsistentPreGate records {cc.get('pre_gate_records')}, UnprobedModels {cc.get('unprobed_models')}, "
                     f"Records from {cc.get('records_source')}")
    if A.get("fallback_locations"):
        lines.append("GeometryFallbacks: " + "; ".join(f"{f['Class']} ({f['What']}) at {f['ExampleOrigin']} {f.get('Length', 0.0):.2f} um"
                                                      for f in A["fallback_locations"]))
    if A.get("anchor_mapped_models"):
        shares = A.get("mapped_models_share") or {}
        lines.append("Manifest-absent catalog models (the first-order curvature node models; decision 1052 ANCHOR rule): "
                     + "; ".join(f"m{m['model']} {m['name']} -> {m['status']} / {m['class']} via {m['via']}"
                                 + (f" (anchor m{m['anchor_model']} {m['anchor_name']})" if m['via'] == 'anchor' else f" ({m['mapped_to']})")
                                 for m in A["anchor_mapped_models"])
                     + "; energy share they carry: " + ", ".join(f"{t} {fmt_pct(s)}" for t, s in shares.items()))
    if report.get("form") == "preflight":
        return "\n".join(lines) + "\n"
    lines += ["", "## B. NAMED RESIDUALS"]
    lines.append("| term | decisions | bound of record | fired | detail |")
    lines.append("|---|---|---|---|---|")
    for r in report["block_B"]:
        lines.append(f"| {r['term']} | {r['decisions']} | {r['bound']} | {'YES' if r['fired'] else 'no (' + r['trigger'] + ')'} | {r['detail']} |")
    lines += ["", "## C. PREDICTED ERROR BAND per Type (predicted (thin + library - thick) / thick, pt)"]
    C = report.get("block_C")
    if C:
        lines.append("| Type | model | bias | H (x widened) | gap (r_other|g| + sum r_c b_c) | band | LOO coverage (n) | extensions |")
        lines.append("|---|---|---|---|---|---|---|---|")
        form = (report.get("block_D") or {}).get("flags", {}).get("form")
        for t, row in C.items():
            if not row.get("calibrated") or row.get("not_applied"):
                lines.append(f"| {t} | — | | | | {row.get('note')} | | |")
                continue
            loo = row.get("loo_coverage") or {}
            widened = row.get("widened", 1.0)
            widen_txt = f"{row.get('H_pt', 0.0):.2f}" + (f" x {widened:.4f} WIDENED" if widened > 1.0 else " x 1 (not widened)")
            loo_txt = f"{loo.get('coverage', 'n/a')} CI {loo.get('ci90')} (n {row.get('n')})"
            if row.get("loo_coverage_unwidened") is not None:
                loo_txt += f"; unwidened {row['loo_coverage_unwidened']:.3f}: the >= 90 % is reached by the widening"
            ext = list(row.get("extensions", []))
            if row.get("exposure"):
                ext.append(row["exposure"])
            if t == "C" and form:
                ext.append("Maxwell FORM (P-embedded R2a port): the C column is FORM")
            lines.append(f"| {t} | {row.get('model')} | {fmt_pt(row.get('bias_pt'))} | {widen_txt} | "
                         f"{row.get('gap_pt', 0.0):.2f} | [{row['low_pt']:+.2f}, {row['high_pt']:+.2f}] | {loo_txt} | {'; '.join(ext)} |")
    else:
        lines.append("no band file")
    lines += ["", "## D. QUOTABILITY"]
    D = report["block_D"]
    for t, v in D["ladder"]["types"].items():
        lines.append(f"- {t}: {v['solves']} solves; steps (pt of the final ft) {', '.join(f'{s:+.3f}' for s in v['steps_pt'])}; "
                     f"last {fmt_pt(v['last_step_pt'], 3)}; ratio {v['step_ratio']}; {v['status']}; tail {fmt_pt(v['tail_pt'], 3)}")
    if D["ladder"].get("borrowed"):
        lines.append(f"- ladder borrowed from {D['ladder']['source']}")
    lines.append(f"- closure: {D.get('closure')}")
    lines.append(f"- ff vs ft: " + "; ".join(f"{t} {fmt_pct(v, 3)}" for t, v in D["ff_vs_ft"].items()))
    if D.get("flags"):
        lines.append(f"- Maxwell flags: {D['flags']}")
    return "\n".join(lines) + "\n"


def summary_line(report):
    parts = []
    A = report["block_A"]
    for t in report["types"]:
        if report.get("form") == "preflight":
            parts.append(f"{t} uncorrected {fmt_pct(report['ready_criterion_1'][t]['uncorrected_share_by_length'])} by length")
            continue
        e = A["energy"].get(t, {})
        band = (report.get("block_C") or {}).get(t, {})
        b = f" band [{band['low_pt']:+.2f}, {band['high_pt']:+.2f}]" if band.get("calibrated") and not band.get("not_applied") else ""
        if band.get("not_applied"):
            b = " band NOT-APPLIED"
        elif band.get("flag") and b:
            b += f" [{band['flag']}]"
        parts.append(f"{t} exact {fmt_pct(e.get('exact_share'))} / raw {fmt_pct(e.get('raw_share_total'))}{b}")
    fired = [r["term"] for r in report.get("block_B", []) if isinstance(r, dict) and r.get("fired")]
    return f"COVERAGE {report['label']['label']}: " + "; ".join(parts) + (f"; flags {', '.join(fired)}" if fired else "")


def write_report(report, out_dir, stem="coverage-report"):
    """The JSON carries this writer's provenance (decision 1934 R-1; the markdown and stdout do not)."""
    os.makedirs(out_dir, exist_ok=True)
    jpath = os.path.join(out_dir, stem + ".json")
    with open(jpath, "w") as f:
        json.dump(dict(report, **{cm.PROVENANCE_KEY: cm.provenance(os.path.abspath(__file__))}), f, indent=1, sort_keys=True)
        f.write("\n")
    with open(os.path.join(out_dir, stem + ".md"), "w") as f:
        f.write(render_markdown(report))
    return jpath


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("postpro", nargs="?", help="the run's postpro directory (omit with --preflight)")
    parser.add_argument("--manifest", required=True, help="the preflight manifest surface-response-requirements.json")
    parser.add_argument("--bands", default=DEFAULT_BANDS, help="the calibration band file (default: data/coverage_bands_v6.json)")
    parser.add_argument("--no-bands", action="store_true", help="coverage only (blocks A / B / D; no band, no label)")
    parser.add_argument("--discovery", help="the discovery closure manifest (UnbuildableRequirements keys)")
    parser.add_argument("--ladder-run", help="a follower borrows the AMR ladder of this run's POSTPRO directory (refused when it holds "
                                             "no surface-Q-corrected.csv at its root or in an iterationNN/: decision 1966)")
    parser.add_argument("--reference-order", type=int,
                        help="3 = the MA_sharp reading is graded against a p3 reference (p3-REFERENCE: u_p added to the MA band; DESIGN 5.1)")
    parser.add_argument("--port-form", choices=PORT_FORMS,
                        help="r2a-pembed = a P-embedded R2a port (Maxwell FORM: the C column labelled FORM; decision 929 item D)")
    parser.add_argument("--ma-reading", choices=("raw", "sharp"), default="raw",
                        help="sharp = the MA_sharp transformation (thin_ma_sharp) is applied to this run's reading")
    parser.add_argument("--preflight", action="store_true", help="the preflight-only form (manifest + palace.json)")
    parser.add_argument("--palace-json", help="palace.json of the preflight (optional with --preflight), or a substitute for postpro/palace.json "
                                              "(the ModelCatalog + Problem.DegreesOfFreedom) on the full form")
    parser.add_argument("--near-pairs", help="the geometric_near_pairs.py record of the run's library (CorrectionDifference per in-band pair; the pairs over the 2 %% bar named)")
    parser.add_argument("--label", help="the run's name in the report")
    parser.add_argument("--source", type=int, help="ES: the source whose rows the report's blocks read (default: the first source)")
    parser.add_argument("--single-source", action="store_true",
                        help="ES: no per-source blocks on a multi-source run (the selected source only; the v1 form with the source keyed)")
    parser.add_argument("--output", help="output directory (default: beside the postpro)")
    args = parser.parse_args(argv)
    try:
        if args.preflight:
            report = build_preflight_report(args.manifest, args.palace_json, args.discovery, args.label)
            out_dir = args.output or os.path.dirname(os.path.abspath(args.manifest))
        else:
            if not args.postpro:
                parser.error("postpro is required without --preflight")
            bands = None if args.no_bands else load_bands(args.bands)
            report = build_report(args.postpro, args.manifest, bands, args.discovery, args.ladder_run, args.reference_order,
                                  args.ma_reading, args.label, args.port_form, args.near_pairs, source=args.source,
                                  all_sources=not args.single_source, palace_json=args.palace_json)
            out_dir = args.output or args.postpro
    except MissingInput as exc:
        print(f"coverage_report: MISSING INPUT {exc}", file=sys.stderr)
        return 2
    except cm.Refusal as exc:
        print(f"coverage_report: {exc}")
        return cm.REFUSAL_EXIT
    write_report(report, out_dir)
    print(summary_line(report))
    return 0


if __name__ == "__main__":
    sys.exit(main())
