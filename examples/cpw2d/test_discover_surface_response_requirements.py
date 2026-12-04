#!/usr/bin/env python3

import contextlib
import io
import json
import os
import stat
import sys
import tempfile
import textwrap
import unittest
import unittest.mock
from pathlib import Path

CPW2D = Path(__file__).parent
SPATIAL = CPW2D.parent / "cpw3d_surface" / "spatial_coupon"
sys.path.insert(0, str(CPW2D))
sys.path.insert(0, str(SPATIAL))
import cluster_signature_geometry  # noqa: E402
import device_coupons  # noqa: E402
import discover_surface_response_requirements as DISCOVERY  # noqa: E402
import generate_spatial_response as SPATIAL_RESPONSE  # noqa: E402
import signature_library  # noqa: E402  (surface_response_identification, on sys.path through DISCOVERY)

# The PRODUCTION MirrorFormedContract requirement records of the rerun-3 R3 registration jobs'
# pass-01 closures (designe-O3 d7c875318447, designb-S2p 613e6f656498; the M7 binary of record on
# main c95769cd28, library s2-r1p9-v3-c, R = 1.9 um): the keys whose closure stalled at pass-02
# on the signature-only placeholder (decision 599).
MIRROR_FORMED_FIXTURE = CPW2D / "testdata" / "mirror-formed-contract-requirements.json"
# The operator's fail-closed Note on a signature-only model (surfaceresponseoperator.cpp, the
# mirror-formed status loop; decision 557 (4)).
SIGNATURE_ONLY_MODEL_NOTE = ("mirror-formed cluster configuration matched by a model without Signature-keyed Edges: "
                             "the real / image split cannot be mapped onto its Edges (fail closed to the raw reading, "
                             "decision 557)")


def mirror_formed_fixture():
    fixture = json.loads(MIRROR_FORMED_FIXTURE.read_text())
    return float(fixture["MatchingRadius"]), fixture["Requirements"]


class DiscoverSurfaceResponseRequirementsTest(unittest.TestCase):
    def requirement(self, topology, geometry, edges=None):
        if edges is not None:
            geometry = {**geometry, "Edges": edges}
        return {
            "Topology": topology,
            "Geometry": geometry,
            "BoundaryCondition": {"Type": "PEC"},
            "Interfaces": [
                {"Slot": 0, "Target": 1, "Type": "SA"},
                {"Slot": 0, "Target": 2, "Type": "MS"},
            ],
        }

    def test_single_and_multiple_conductor_placeholders(self):
        single = self.requirement(
            "SpatialEdgeCluster",
            {"EdgeCount": 2},
            [
                {
                    "Conductor": 1,
                    "Point": [0.0, 0.0, 0.0],
                    "GapDirection": [1.0, 0.0, 0.0],
                    "ProcessNormal": [0.0, 1.0, 0.0],
                    "Interval": [-1.0, 1.0],
                    "InterfaceSlot": 0,
                    "BoundaryCondition": {"Type": "PEC"},
                },
                {
                    "Conductor": 1,
                    "Point": [1.0, 0.0, 0.0],
                    "GapDirection": [-1.0, 0.0, 0.0],
                    "ProcessNormal": [0.0, 1.0, 0.0],
                    "Interval": [-1.0, 1.0],
                    "InterfaceSlot": 0,
                    "BoundaryCondition": {"Type": "PEC"},
                },
            ],
        )
        single["Geometry"]["PlanViewBoundary"] = [
            {
                "Conductor": 1,
                "Segments": [[[0, 0, 0], [1, 0, 0]]],
                "ContinuationSegments": [],
            }
        ]
        single["Geometry"]["MaskRegularization"] = {"Version": 1}
        _, model = DISCOVERY.placeholder_model(
            single,
            2.0,
            {"MetalThickness": 0.1, "OveretchDepth": 0.05},
        )
        self.assertIn("Reference", model)
        self.assertNotIn("ConductorReferences", model)
        self.assertEqual(
            model["PlanViewBoundary"], single["Geometry"]["PlanViewBoundary"]
        )
        self.assertEqual(
            model["MaskRegularization"], single["Geometry"]["MaskRegularization"]
        )
        self.assertEqual(len(model["SupportPoints"]), 8)

        different = self.requirement(
            "DifferentConductorGap", {"EdgeCount": 2, "Separation": 1.0}
        )
        _, model = DISCOVERY.placeholder_model(different, 2.0)
        self.assertEqual(len(model["ConductorReferences"]), 2)
        self.assertNotIn("Reference", model)

    def test_virtual_and_production_spatial_support_are_identical(self):
        direction = 2.0**-0.5
        geometry = {
            "EdgeCount": 2,
            "Edges": [
                {
                    "Conductor": 1,
                    "Point": [0.123456789, 0.0, -0.987654321],
                    "GapDirection": [direction, 0.0, direction],
                    "ProcessNormal": [0.0, 1.0, 0.0],
                    "Interval": [-2.0, 0.0],
                    "InterfaceSlot": 0,
                    "BoundaryCondition": {"Type": "PEC"},
                },
                {
                    "Conductor": 1,
                    "Point": [1.234567891, 0.0, 0.345678912],
                    "GapDirection": [-direction, 0.0, -direction],
                    "ProcessNormal": [0.0, 1.0, 0.0],
                    "Interval": [0.0, 2.0],
                    "InterfaceSlot": 0,
                    "BoundaryCondition": {"Type": "PEC"},
                },
            ],
        }
        fabrication = {"MetalThickness": 0.1, "OveretchDepth": 0.05}
        virtual = DISCOVERY.spatial_support_points(geometry, 2.0, fabrication)
        coupon = {
            "Topology": "SpatialEdgeCluster",
            "Geometry": geometry,
            "BoundaryCondition": {"Type": "PEC"},
        }
        frame, edges, _ = SPATIAL_RESPONSE.normalize_geometry(coupon, 2.0)
        lower, upper = SPATIAL_RESPONSE.coupon_bounds(edges, 2.0, 0.1, 0.05)
        production = SPATIAL_RESPONSE.matching_support_points(
            lower, upper, frame, 2.0
        )
        self.assertEqual(virtual, production)

    # Two version-2 Missing requirements of a fake device: an IsolatedEdge (Hash aaaa...) and a
    # 3-edge ParallelEdgeCluster (Hash bbbb...); the fake Palace below reads every pass's
    # library and reports a requirement Exact once a placeholder named after its Hash exists.
    FAKE_REQUIREMENTS = [
        {"Topology": "IsolatedEdge", "Hash": "a" * 64, "Count": 4, "Instances": 2, "TotalEdgeLength": 10.0,
         "BoundaryCondition": {"Type": "PEC"}, "Interfaces": [{"Slot": 0, "Target": 1, "Type": "SA"}],
         "Signature": {"Type": "IsolatedEdge", "Interfaces": ["SA"], "Law": "{\"Type\":\"PEC\"}"}},
        {"Topology": "ParallelEdgeCluster", "Hash": "b" * 64, "Count": 7, "Instances": 2, "TotalEdgeLength": 8.2,
         "BoundaryCondition": {"Type": "PEC"}, "Interfaces": [{"Slot": 0, "Target": 1, "Type": "SA"}],
         "Geometry": {"EdgeCount": 3},
         "Signature": {"Type": "ParallelEdgeCluster", "Edges": [
             {"Conductor": 1, "GapSide": -1, "Interfaces": ["SA"], "Law": "{\"Type\":\"PEC\"}", "OffsetOverR": 0.0},
             {"Conductor": 1, "GapSide": 1, "Interfaces": ["SA"], "Law": "{\"Type\":\"PEC\"}", "OffsetOverR": 1.052632},
             {"Conductor": 1, "GapSide": -1, "Interfaces": ["SA"], "Law": "{\"Type\":\"PEC\"}", "OffsetOverR": 2.105263}]}},
    ]

    def fake_device(self, tmp, geometry_fallback=False):
        """A device config + source library + an executable fake Palace (geometry preflight only).
        The fake asserts the explicit RecordRaw leaf of decision 1001 Q2 on every pass config;
        with geometry_fallback it writes one KeyMismatch GeometryFallbacks record into the
        manifest (the form the binary writes when a converted site fires)."""
        requirements = tmp / "fake-requirements.json"
        requirements.write_text(json.dumps(self.FAKE_REQUIREMENTS))
        library = tmp / "process-library.json"
        library.write_text(json.dumps({"Version": 3, "Name": "fake-seed", "MatchingRadius": 1.9, "Models": []}))
        config = tmp / "device.json"
        config.write_text(json.dumps({
            "Problem": {"Type": "Electrostatic", "Output": str(tmp / "postpro")},
            "Solver": {"Electrostatic": {"ResponseCorrection": {"Library": str(library), "UnmatchedPolicy": "Warn"}}}}))
        palace = tmp / "fake-palace.py"
        palace.write_text(textwrap.dedent(f"""\
            #!{sys.executable}
            import json, pathlib, sys
            assert sys.argv[1] == "--surface-response-preflight"
            config = json.load(open(sys.argv[2]))
            response = config["Solver"]["Electrostatic"]["ResponseCorrection"]
            assert response.get("GeometryFailurePolicy") == "RecordRaw", response
            library = json.load(open(response["Library"]))
            names = {{model["Name"] for model in library["Models"]}}
            requirements = json.load(open({str(requirements)!r}))
            counts = {{"Exact": 0, "Interpolated": 0, "Missing": 0}}
            lengths = {{"Exact": 0.0, "Interpolated": 0.0, "Missing": 0.0}}
            for requirement in requirements:
                placeholder = "__preflight_placeholder_" + requirement["Hash"][:16]
                if placeholder in names:
                    requirement["Status"] = "Exact"
                    requirement["SelectedModels"] = [{{"Name": placeholder, "Weight": 1.0}}]
                else:
                    requirement["Status"] = "Missing"
                counts[requirement["Status"]] += requirement["Count"]
                lengths[requirement["Status"]] += requirement["TotalEdgeLength"]
            output = pathlib.Path(config["Problem"]["Output"]); output.mkdir(parents=True, exist_ok=True)
            manifest = {{"Version": 2, "Complete": counts["Missing"] == 0, "Requirements": requirements,
                        "Library": {{"Name": library["Name"], "Path": response["Library"],
                                    "MatchingRadius": library["MatchingRadius"]}},
                        "Summary": {{"Counts": counts, "TotalEdgeLengths": lengths}}}}
            if {geometry_fallback!r}:
                record = {{"Version": 1, "Policy": "RecordRaw", "Run": "Preflight", "Count": 1,
                          "Classes": {{"KeyMismatch": 1}},
                          "Entries": [{{"Class": "KeyMismatch", "Site": "H7a/ResolveLegacyContractAlias:context-digest",
                                       "Reason": "fake alias digest mismatch", "What": "feature", "Features": [7],
                                       "Patches": [], "Models": ["legacy-model", "a" * 64], "Length": 3.5,
                                       "ExampleOrigin": [0.0, 0.0, 0.0], "Interfaces": [4], "Topology": "SpatialEdgeCluster"}}],
                          "RawShareByLength": {{"SA": {{"FallbackLength": 3.5, "TypeLength": 70.0, "Share": 0.05}}}}}}
                manifest["Identification"] = {{"Diagnostics": {{"GeometryFallbacks": record}}}}
                manifest["Summary"]["GeometryFallbacks"] = {{"Count": 1, "Classes": record["Classes"],
                                                            "RawShareByLength": record["RawShareByLength"]}}
            (output / "surface-response-requirements.json").write_text(json.dumps(manifest))
            """))
        palace.chmod(palace.stat().st_mode | stat.S_IXUSR)
        return config, palace

    def test_omitted_requirement_gets_no_placeholder_and_stays_missing(self):
        """`--omit-requirement HASH_PREFIX`: the matching Missing requirement gets no placeholder in
        any pass, does not stall the closure, stays Missing in the final manifest (counted in Summary.Missing, Complete false) and is listed under
        OmittedRequirements of the manifest and the closure history; the other requirement
        closes as before. A prefix matching nothing fails closed."""
        with tempfile.TemporaryDirectory(prefix="discover-omit-") as tmp:
            tmp = Path(tmp)
            config, palace = self.fake_device(tmp)
            # Without an omission the fake device closes in two passes with two placeholders.
            manifest = DISCOVERY.discover(config, tmp / "full", palace)
            self.assertEqual(manifest["Summary"]["Counts"], {"Exact": 0, "Interpolated": 0, "Missing": 11})
            self.assertEqual(manifest["OmittedRequirements"], [])
            history = json.loads((tmp / "full" / "closure-history.json").read_text())
            self.assertEqual(history["PlaceholderCount"], 2)
            self.assertEqual(len(history["Passes"]), 2)
            self.assertEqual(sorted(p["Topology"] for p in history["Passes"][0]["AddedPlaceholders"]),
                             ["IsolatedEdge", "ParallelEdgeCluster"])
            # The 3-edge cluster omitted: one placeholder, the omitted requirement Missing throughout.
            manifest = DISCOVERY.discover(config, tmp / "omit", palace, omit_requirements=["bbbbbbbbbbbb"])
            self.assertFalse(manifest["Complete"])
            self.assertEqual(manifest["Summary"]["Counts"], {"Exact": 0, "Interpolated": 0, "Missing": 11})
            by_hash = {requirement["Hash"]: requirement for requirement in manifest["Requirements"]}
            self.assertEqual(by_hash["a" * 64]["Status"], "Missing")   # the restored placeholder
            self.assertEqual(by_hash["a" * 64]["Reason"], "Missing from source library after exhaustive geometry discovery")
            self.assertEqual(by_hash["b" * 64]["Status"], "Missing")   # never had a placeholder
            self.assertNotIn("Reason", by_hash["b" * 64])
            self.assertEqual(manifest["OmittedRequirements"],
                             [{"Hash": "b" * 64, "Prefix": "bbbbbbbbbbbb", "Topology": "ParallelEdgeCluster", "Count": 7,
                               "Instances": 2, "TotalEdgeLength": 8.2}])
            history = json.loads((tmp / "omit" / "closure-history.json").read_text())
            self.assertEqual(history["PlaceholderCount"], 1)
            self.assertEqual(history["OmittedRequirements"], manifest["OmittedRequirements"])
            self.assertEqual(len(history["Passes"]), 2)
            self.assertEqual([p["Topology"] for p in history["Passes"][0]["AddedPlaceholders"]], ["IsolatedEdge"])
            self.assertEqual(history["Passes"][1]["AddedPlaceholders"], [])
            for pass_dir in ("pass-01", "pass-02"):
                library = json.loads((tmp / "omit" / pass_dir / "process-library.json").read_text())
                self.assertNotIn("__preflight_placeholder_" + "b" * 16, {m["Name"] for m in library["Models"]})
            # A prefix that matches no Missing requirement is a mistake, not a no-op.
            with self.assertRaisesRegex(RuntimeError, "matching no Missing requirement.*cccccccc"):
                DISCOVERY.discover(config, tmp / "typo", palace, omit_requirements=["cccccccc"])
            with self.assertRaises(ValueError):
                DISCOVERY.discover(config, tmp / "empty", palace, omit_requirements=[""])

    def test_geometry_fallbacks_are_carried_into_the_closure_and_listed(self):
        """Decision 1001 Q2: every pass config carries GeometryFailurePolicy RecordRaw (the fake
        asserts it); a manifest with a GeometryFallbacks record closes (no stall), the record reaches
        closure-history.json (per pass and at the top) and the final manifest, and the RAW-BY-FALLBACK
        listing names the feature with its class; without a record nothing is added (the normal case)."""
        with tempfile.TemporaryDirectory(prefix="discover-fallback-") as tmp:
            tmp = Path(tmp)
            config, palace = self.fake_device(tmp, geometry_fallback=True)
            manifest = DISCOVERY.discover(config, tmp / "fallback", palace)
            record = manifest["Identification"]["Diagnostics"]["GeometryFallbacks"]
            self.assertEqual(record["Count"], 1)
            self.assertEqual(manifest["Summary"]["GeometryFallbacks"]["Classes"], {"KeyMismatch": 1})
            history = json.loads((tmp / "fallback" / "closure-history.json").read_text())
            self.assertEqual(history["GeometryFallbacks"]["Classes"], {"KeyMismatch": 1})
            self.assertEqual(history["GeometryFallbacks"]["Entries"][0]["Features"], [7])
            for entry in history["Passes"]:
                self.assertEqual(entry["GeometryFallbacks"]["Count"], 1)
            listing = DISCOVERY.describe_geometry_fallbacks(history["GeometryFallbacks"])
            self.assertIn("GEOMETRY FALLBACKS (RecordRaw): 1 recorded", listing)
            self.assertIn("KeyMismatch (feature; features [7]; models ['legacy-model'", listing)
            self.assertIn("RAW-BY-FALLBACK", listing)
            self.assertIn("raw share by length SA: 5.000 %", listing)
            # The normal case: no record anywhere, the leaf on every pass config.
            plain = tmp / "plain"
            plain.mkdir()
            config, palace = self.fake_device(plain, geometry_fallback=False)
            manifest = DISCOVERY.discover(config, plain / "out", palace)
            self.assertNotIn("Identification", manifest)
            self.assertNotIn("GeometryFallbacks", manifest["Summary"])
            history = json.loads((plain / "out" / "closure-history.json").read_text())
            self.assertNotIn("GeometryFallbacks", history)
            self.assertIsNone(history["Passes"][0]["GeometryFallbacks"])
            self.assertIsNone(DISCOVERY.geometry_fallbacks_record(manifest))
            for pass_dir in ("pass-01", "pass-02"):
                for name in ("config.json", "production-config.json"):
                    pass_config = json.loads((plain / "out" / pass_dir / name).read_text())
                    self.assertEqual(pass_config["Solver"]["Electrostatic"]["ResponseCorrection"]["GeometryFailurePolicy"], "RecordRaw")

    def test_restore_source_status_marks_only_placeholders_missing(self):
        manifest = {
            "Complete": True,
            "Library": {"Name": "closure", "Path": "/tmp/closure.json"},
            "Summary": {},
            "Requirements": [
                {
                    "Status": "Exact",
                    "Count": 2,
                    "TotalEdgeLength": 3.0,
                    "SelectedModels": [{"Name": "real", "Weight": 1.0}],
                },
                {
                    "Status": "Exact",
                    "Count": 4,
                    "TotalEdgeLength": 5.0,
                    "SelectedModels": [
                        {"Name": "__preflight_placeholder_deadbeef", "Weight": 1.0}
                    ],
                    "NormalizedLibraryDistance": 0.0,
                },
            ],
        }
        source = {"Name": "source", "__SourcePath": Path("/tmp/source.json")}
        result = DISCOVERY.restore_source_status(
            manifest,
            source,
            {
                "__preflight_placeholder_deadbeef": {
                    "Topology": "IsolatedEdge",
                    "Geometry": {"EdgeCount": 1},
                    "BoundaryCondition": {"Type": "PEC"},
                    "Interfaces": [],
                }
            },
        )
        self.assertFalse(result["Complete"])
        self.assertEqual(
            result["Summary"],
            {
                "Counts": {"Exact": 2, "Interpolated": 0, "Missing": 4},
                "TotalEdgeLengths": {
                    "Exact": 3.0,
                    "Interpolated": 0.0,
                    "Missing": 5.0,
                },
            },
        )
        missing = result["Requirements"][1]
        self.assertEqual(missing["Status"], "Missing")
        self.assertNotIn("SelectedModels", missing)
        self.assertNotIn("NormalizedLibraryDistance", missing)


class MirrorFormedContractPlaceholderTest(unittest.TestCase):
    """Decision 599: the discovery placeholder of a SpatialEdgeCluster requirement carrying a
    MirrorFormedContract carries Signature-keyed Edges with the contract's per-Edge Weight and
    the ENTRY MirrorFormed stamp, built by the generator's own functions (the
    device_coupons.stamp_signature_model path), so the M7 operator places it like the real
    coupon's entry and the closure converges; a requirement without a contract keeps the
    signature-only placeholder; an inconsistent contract fails closed by name."""

    def plain_placeholder(self, requirement, radius):
        """The signature-only placeholder of main (decision 599 predecessor): signature_model +
        the BoundaryLawQualification block, nothing else for a SpatialEdgeCluster."""
        model = signature_library.signature_model(
            requirement["Topology"], requirement["Signature"], radius,
            f"__preflight_placeholder_{requirement['Hash'][:16]}", "__preflight_dummy")
        model["BoundaryLawQualification"] = {"Version": 1, "Status": "Unqualified",
                                             "Calibration": "GeometryDiscoveryOnly", "FrequencyUniversal": False}
        return model

    def test_fixture_records_are_production_contract_requirements(self):
        radius, requirements = mirror_formed_fixture()
        self.assertEqual(radius, 1.9)
        self.assertEqual(sorted(requirements), ["o3-f45-d7c875318447", "s2p-f11-613e6f656498"])
        for name, requirement in requirements.items():
            self.assertEqual(requirement["Status"], "Missing")
            self.assertEqual(requirement["Topology"], "SpatialEdgeCluster")
            self.assertIs(requirement["MirrorFormed"], True)
            self.assertTrue(requirement["Hash"].startswith(name.rsplit("-", 1)[1]))
            self.assertEqual(requirement["Hash"], device_coupons.signature_key_hash(requirement["Signature"]))
            self.assertEqual(requirement["MirrorFormedContract"]["Frame"]["Chirality"], 1)
        self.assertEqual(requirements["o3-f45-d7c875318447"]["MirrorFormedContract"]["RealPortions"], [0, 3])
        self.assertEqual(requirements["s2p-f11-613e6f656498"]["MirrorFormedContract"]["RealPortions"], [0, 1])

    def test_contract_placeholder_carries_the_generator_stamp(self):
        """The placeholder's Edges / MirrorFormed record are the real coupon's entry (R3 dry runs
        of record: O3 18 Edges, Weight 1 x 15 (the arc's chords) / 0 / 0 / 1, RealLengthFraction
        0.49976768508632746; S2p 4 Edges, 1 / 1 / 0 / 0, 0.4999999574369773)."""
        radius, requirements = mirror_formed_fixture()
        expected = {"o3-f45-d7c875318447": ([1.0] * 15 + [0.0, 0.0, 1.0], 0.49976768508632746),
                    "s2p-f11-613e6f656498": ([1.0, 1.0, 0.0, 0.0], 0.4999999574369773)}
        for name, requirement in requirements.items():
            with self.subTest(name=name):
                digest, model = DISCOVERY.placeholder_model(requirement, radius, {"MetalThickness": 0.1})
                self.assertEqual(digest, requirement["Hash"][:16])
                self.assertEqual(model["Name"], f"__preflight_placeholder_{digest}")
                self.assertEqual(model["Topology"], "SpatialEdgeCluster")
                self.assertEqual(model["Signature"], requirement["Signature"])
                weights, fraction = expected[name]
                self.assertEqual([edge["Weight"] for edge in model["Edges"]], weights)
                self.assertEqual(model["MirrorFormed"]["RealLengthFraction"], fraction)
                # The generator's functions: the Edges are model_edges with the Weight of their
                # portion (portions_from_signature order = EdgePortions), the record the ENTRY stamp.
                contract = device_coupons.validate_mirror_formed_contract(requirement)
                portions = [p["Portion"] for p in
                            cluster_signature_geometry.portions_from_signature(requirement["Signature"], radius)]
                record, entry_weights = device_coupons.mirror_formed_entry(contract, portions, radius)
                self.assertEqual(model["MirrorFormed"], record)
                self.assertEqual(model["MirrorFormed"]["EdgePortions"], portions)
                self.assertEqual(model["MirrorFormed"]["RealPortions"], requirement["MirrorFormedContract"]["RealPortions"])
                edges = cluster_signature_geometry.model_edges(requirement, radius)
                self.assertEqual(len(edges), len(model["Edges"]))
                for edge, weight, portion, model_edge in zip(edges, entry_weights, portions, model["Edges"]):
                    self.assertEqual({**edge, "Weight": weight}, model_edge)
                    self.assertEqual(weight, 1.0 if portion in contract["RealPortions"] else 0.0)
                # The interface mappings the Edges' InterfaceSlots bind (every slot used), with
                # the dummy surface matrices the discovery declares beside Interfaces.
                self.assertEqual(model["Interfaces"], DISCOVERY.unique_interfaces(requirement))
                self.assertEqual({edge["InterfaceSlot"] for edge in model["Edges"]},
                                 {entry["Slot"] for entry in model["Interfaces"]})
                self.assertEqual(model["FabricatedSurfaceMatrix"], "__preflight_dummy_fabricated_surface.csv")
                self.assertEqual(model["ThinSurfaceMatrix"], "__preflight_dummy_thin_surface.csv")
                # Nothing else differs from the signature-only placeholder.
                plain = self.plain_placeholder(requirement, radius)
                stamped_keys = {"Edges", "MirrorFormed", "Interfaces", "FabricatedSurfaceMatrix", "ThinSurfaceMatrix"}
                self.assertEqual({k: v for k, v in model.items() if k not in stamped_keys}, plain)

    def test_contract_placeholder_equals_stamp_signature_model(self):
        """One spelling: the B5 stamp (device_coupons.stamp_signature_model on the generator's
        one-model library) writes the same Edges and MirrorFormed record."""
        radius, requirements = mirror_formed_fixture()
        with tempfile.TemporaryDirectory(prefix="discover-stamp-") as tmp:
            for name, requirement in requirements.items():
                with self.subTest(name=name):
                    _, model = DISCOVERY.placeholder_model(requirement, radius)
                    library = Path(tmp) / f"{name}-process-library.json"
                    library.write_text(json.dumps({"Models": [{"Name": "generated", "Topology": "SpatialEdgeCluster"}]}))
                    coupon = {"Id": name, **requirement}
                    contract = device_coupons.validate_mirror_formed_contract(coupon)
                    self.assertTrue(device_coupons.stamp_signature_model(library, coupon, radius, mirror_formed=contract))
                    stamped = json.loads(library.read_text())["Models"][0]
                    self.assertEqual(stamped["Edges"], model["Edges"])
                    self.assertEqual(stamped["MirrorFormed"], model["MirrorFormed"])
                    self.assertEqual(stamped["Signature"], model["Signature"])

    def test_requirement_without_contract_keeps_the_signature_only_placeholder(self):
        """Today's placeholder, byte-identical: no contract (the ordinary key), the flag without
        a contract (a REAL key touched by a plane, decision 562), and a CurvedEdge carrying a
        contract (the 2D family's consumer: no SpatialEdgeCluster Edges exist for it)."""
        radius, requirements = mirror_formed_fixture()
        for name, requirement in requirements.items():
            plain = json.dumps(self.plain_placeholder(requirement, radius), sort_keys=True)
            unflagged = {k: v for k, v in requirement.items() if k not in ("MirrorFormed", "MirrorFormedContract")}
            flag_only = {k: v for k, v in requirement.items() if k != "MirrorFormedContract"}
            for label, record in (("unflagged", unflagged), ("flag-only", flag_only)):
                with self.subTest(name=name, case=label):
                    digest, model = DISCOVERY.placeholder_model(record, radius, {"MetalThickness": 0.1})
                    self.assertEqual(digest, requirement["Hash"][:16])
                    self.assertEqual(json.dumps(model, sort_keys=True), plain)
                    for key in ("Edges", "MirrorFormed", "Interfaces", "FabricatedSurfaceMatrix"):
                        self.assertNotIn(key, model)
        curved = {"Topology": "CurvedEdge", "Hash": "c" * 64, "MirrorFormed": True,
                  "MirrorFormedContract": {"Version": 1, "RealPortions": [], "Planes": [0]},
                  "BoundaryCondition": {"Type": "PEC"}, "Interfaces": [{"Slot": 0, "Target": 1, "Type": "SA"}],
                  "Signature": {"Type": "CurvedEdge", "RadiusOverR": 2.0, "Convexity": 1, "Interfaces": ["SA"],
                                "Law": "{\"Type\":\"PEC\"}"}}
        _, model = DISCOVERY.placeholder_model(curved, radius)
        self.assertNotIn("Edges", model)
        self.assertNotIn("MirrorFormed", model)
        self.assertEqual(model["Interfaces"], DISCOVERY.unique_interfaces(curved))

    def test_inconsistent_contract_fails_closed_by_name(self):
        radius, requirements = mirror_formed_fixture()
        base = requirements["s2p-f11-613e6f656498"]

        def mutated(**changes):
            record = json.loads(json.dumps(base))
            for key, value in changes.items():
                target = record["MirrorFormedContract"] if key.startswith("contract.") else record
                field = key.split(".", 1)[1] if key.startswith("contract.") else key
                if value is None:
                    target.pop(field)
                else:
                    target[field] = value
            return record

        cases = [
            ("names every portion", mutated(**{"contract.RealPortions": [0, 1, 2, 3]})),
            ("must be a non-empty sorted list", mutated(**{"contract.RealPortions": []})),
            ("index outside", mutated(**{"contract.RealPortions": [0, 7]})),
            ("RealLengthOverR .* disagrees", mutated(**{"contract.RealLengthOverR": base["MirrorFormedContract"]["RealLengthOverR"] + 0.1})),
            ("Frame.Chirality", mutated(**{"contract.Frame": {k: v for k, v in base["MirrorFormedContract"]["Frame"].items()
                                                              if k != "Chirality"}})),
            ("Version", mutated(**{"contract.Version": 2})),
            ("Hash .* is not sha256", mutated(Hash="0" * 64)),
            ("needs MirrorFormed: true", mutated(MirrorFormed=None)),
            ("is not an object", mutated(MirrorFormedContract="refused")),
        ]
        for text, record in cases:
            with self.subTest(text=text):
                with self.assertRaisesRegex(device_coupons.DeviceAdapterError, text):
                    DISCOVERY.placeholder_model(record, radius)

    def fake_device(self, tmp, requirements):
        """A device of the given Missing requirements, a seed library and an executable fake Palace
        applying the M7 operator's mirror-formed rule: a contract-bearing requirement is placed
        (Exact) only by a model carrying its Signature AND Edges whose Weights follow the ENTRY
        record (1.0 on the RealPortions' edges, 0.0 elsewhere); a signature-only placeholder
        leaves it Missing with the operator's Note (the pass-02 stall of decision 599)."""
        requirements_path = tmp / "fake-requirements.json"
        requirements_path.write_text(json.dumps(requirements))
        library = tmp / "process-library.json"
        library.write_text(json.dumps({"Version": 3, "Name": "fake-seed", "MatchingRadius": 1.9, "Models": []}))
        config = tmp / "device.json"
        config.write_text(json.dumps({
            "Problem": {"Type": "Electrostatic", "Output": str(tmp / "postpro")},
            "Solver": {"Electrostatic": {"ResponseCorrection": {"Library": str(library), "UnmatchedPolicy": "Warn"}}}}))
        palace = tmp / "fake-palace.py"
        palace.write_text(textwrap.dedent(f"""\
            #!{sys.executable}
            import json, pathlib, sys
            assert sys.argv[1] == "--surface-response-preflight"
            config = json.load(open(sys.argv[2]))
            response = config["Solver"]["Electrostatic"]["ResponseCorrection"]
            library = json.load(open(response["Library"]))
            models = {{model["Name"]: model for model in library["Models"]}}
            requirements = json.load(open({str(requirements_path)!r}))
            counts = {{"Exact": 0, "Interpolated": 0, "Missing": 0}}
            lengths = {{"Exact": 0.0, "Interpolated": 0.0, "Missing": 0.0}}
            for requirement in requirements:
                model = models.get("__preflight_placeholder_" + requirement["Hash"][:16])
                requirement["Status"] = "Missing"
                if model is not None and "MirrorFormedContract" in requirement:
                    if not model.get("Signature") or not model.get("Edges"):
                        requirement["Notes"] = [{SIGNATURE_ONLY_MODEL_NOTE!r}]
                    else:
                        entry = model["MirrorFormed"]
                        assert len(entry["EdgePortions"]) == len(model["Edges"])
                        for edge, portion in zip(model["Edges"], entry["EdgePortions"]):
                            assert edge["Weight"] == (1.0 if portion in entry["RealPortions"] else 0.0), "mis-stamped"
                        requirement["Status"] = "Exact"
                elif model is not None:
                    requirement["Status"] = "Exact"
                if requirement["Status"] == "Exact":
                    requirement["SelectedModels"] = [{{"Name": model["Name"], "Weight": 1.0}}]
                counts[requirement["Status"]] += requirement["Count"]
                lengths[requirement["Status"]] += requirement["TotalEdgeLength"]
            output = pathlib.Path(config["Problem"]["Output"]); output.mkdir(parents=True, exist_ok=True)
            manifest = {{"Version": 2, "Complete": counts["Missing"] == 0, "Requirements": requirements,
                        "Library": {{"Name": library["Name"], "Path": response["Library"],
                                    "MatchingRadius": library["MatchingRadius"]}},
                        "Summary": {{"Counts": counts, "TotalEdgeLengths": lengths}}}}
            (output / "surface-response-requirements.json").write_text(json.dumps(manifest))
            """))
        palace.chmod(palace.stat().st_mode | stat.S_IXUSR)
        return config, palace

    def test_contract_bearing_requirements_close(self):
        """The closure of decision 599's stall: the two production contract keys (plus an ordinary
        key) converge in two passes with Signature-keyed placeholders, the final manifest restores
        them Missing with their contract for the planner. FAILS on main ("Geometry closure
        stalled with missing requirements" at pass-02)."""
        radius, fixture = mirror_formed_fixture()
        ordinary = {"Topology": "IsolatedEdge", "Hash": "a" * 64, "Count": 4, "Instances": 2, "TotalEdgeLength": 10.0,
                    "BoundaryCondition": {"Type": "PEC"}, "Interfaces": [{"Slot": 0, "Target": 1, "Type": "SA"}],
                    "Signature": {"Type": "IsolatedEdge", "Interfaces": ["SA"], "Law": "{\"Type\":\"PEC\"}"}}
        requirements = [fixture["o3-f45-d7c875318447"], fixture["s2p-f11-613e6f656498"], ordinary]
        with tempfile.TemporaryDirectory(prefix="discover-contract-") as tmp:
            tmp = Path(tmp)
            config, palace = self.fake_device(tmp, requirements)
            manifest = DISCOVERY.discover(config, tmp / "closure", palace)
            history = json.loads((tmp / "closure" / "closure-history.json").read_text())
            self.assertEqual(len(history["Passes"]), 2)
            self.assertEqual(history["PlaceholderCount"], 3)
            self.assertEqual(history["Passes"][1]["AddedPlaceholders"], [])
            self.assertEqual(history["Passes"][1]["ProductionSummary"]["Counts"]["Missing"], 0)
            self.assertFalse(manifest["Complete"])
            self.assertEqual(manifest["Summary"]["Counts"]["Missing"], 6)
            by_hash = {requirement["Hash"]: requirement for requirement in manifest["Requirements"]}
            for requirement in requirements[:2]:
                restored = by_hash[requirement["Hash"]]
                self.assertEqual(restored["Status"], "Missing")
                self.assertEqual(restored["Reason"], "Missing from source library after exhaustive geometry discovery")
                self.assertEqual(restored["MirrorFormedContract"], requirement["MirrorFormedContract"])
                self.assertIs(restored["MirrorFormed"], True)
                self.assertEqual(restored["Signature"], requirement["Signature"])
                self.assertNotIn("SelectedModels", restored)
            library = json.loads((tmp / "closure" / "pass-02" / "process-library.json").read_text())
            placeholders = {model["Name"]: model for model in library["Models"]}
            for requirement in requirements[:2]:
                model = placeholders[f"__preflight_placeholder_{requirement['Hash'][:16]}"]
                self.assertEqual(model["MirrorFormed"]["RealPortions"], requirement["MirrorFormedContract"]["RealPortions"])
                self.assertEqual([edge["Weight"] for edge in model["Edges"]],
                                 [1.0 if p in requirement["MirrorFormedContract"]["RealPortions"] else 0.0
                                  for p in model["MirrorFormed"]["EdgePortions"]])
            self.assertNotIn("Edges", placeholders["__preflight_placeholder_" + "a" * 16])

    def test_signature_only_placeholder_stalls_the_fake_operator(self):
        """The fake Palace reproduces the stall of record on a signature-only placeholder (the
        rule the closure test depends on)."""
        radius, fixture = mirror_formed_fixture()
        requirement = fixture["s2p-f11-613e6f656498"]
        with tempfile.TemporaryDirectory(prefix="discover-stall-") as tmp:
            tmp = Path(tmp)
            config, palace = self.fake_device(tmp, [requirement])
            library = tmp / "signature-only.json"
            plain = self.plain_placeholder(requirement, radius)
            library.write_text(json.dumps({"Version": 3, "Name": "signature-only", "MatchingRadius": radius, "Models": [plain]}))
            pass_config = json.loads(config.read_text())
            pass_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] = str(library)
            pass_config["Problem"]["Output"] = str(tmp / "stall")
            (tmp / "stall.json").write_text(json.dumps(pass_config))
            DISCOVERY.run_preflight(palace, tmp / "stall.json", tmp / "stall.log")
            manifest = json.loads((tmp / "stall" / "surface-response-requirements.json").read_text())
            self.assertEqual(manifest["Requirements"][0]["Status"], "Missing")
            self.assertEqual(manifest["Requirements"][0]["Notes"], [SIGNATURE_ONLY_MODEL_NOTE])


# The PRODUCTION requirement records of the R4 39e4806d547d attempt-2 discovery (PBS 61317; the
# binary of record on main 9f11d3341c, library s2-r1p9-v3-c, R = 1.9 um; decision 664): the 4
# mirror-formed CurvedEdge keys the binary declares unplaceable and the coupon's own key.
UNPLACEABLE_FIXTURE = CPW2D / "testdata" / "unplaceable-mirror-formed-curvededge-requirements.json"
# The binary's declaration (surfaceresponseoperator.cpp, the mirror-formed status loop,
# decision 557), verbatim as recorded on the 4 keys.
UNPLACEABLE_NOTE = ("mirror-formed CurvedEdge configuration: no mirror placement in this version (the 2D curvature "
                    "family's consumer, decision 557); the DomainBoundary raw fallback stays")


def unplaceable_fixture():
    fixture = json.loads(UNPLACEABLE_FIXTURE.read_text())
    return fixture, float(fixture["MatchingRadius"]), fixture["Requirements"]


class UnplaceableRequirementTest(unittest.TestCase):
    """Decisions 664 / 669 (3) (c): a requirement the binary DECLARES UNPLACEABLE ("no mirror
    placement in this version") stays Missing whatever placeholder the closure adds; the
    discovery records it under UnplaceableRequirements (OutOfScope UnplaceableInThisVersion, the
    declaration quoted) instead of stalling. Generic: the rule reads the binary's Note, never a
    key by name; a key that closes through its placeholder (a real instance beside the
    unplaceable one) is not touched; a stall without the declaration still raises."""

    CURVED = ("curvededge-8db2fa2f416f", "curvededge-6a3fa6203046", "curvededge-f2d2bc6d2552", "curvededge-16d5f621389b")

    def test_fixture_records_are_the_attempt2_stall_of_record(self):
        fixture, radius, requirements = unplaceable_fixture()
        self.assertEqual(radius, 1.9)
        self.assertEqual(sorted(requirements), sorted(self.CURVED + ("cluster-39e4806d547d",)))
        for name in self.CURVED:
            requirement = requirements[name]
            self.assertEqual(requirement["Status"], "Missing")
            self.assertEqual(requirement["Topology"], "CurvedEdge")
            self.assertIs(requirement["MirrorFormed"], True)
            self.assertEqual(requirement["MirrorFormedContract"]["RealPortions"], [])
            self.assertTrue(requirement["Hash"].startswith(name.rsplit("-", 1)[1]))
            self.assertEqual(requirement["Notes"], [UNPLACEABLE_NOTE])
            self.assertEqual(DISCOVERY.unplaceable_declaration(requirement), UNPLACEABLE_NOTE)
            self.assertIn(DISCOVERY.UNPLACEABLE_DECLARATION, UNPLACEABLE_NOTE)
            # pass-02 of record: the placeholder present, the key still Missing with the Note.
            status = fixture["Pass02Status"][name.rsplit("-", 1)[1]]
            self.assertEqual((status["Status"], status["Notes"]), ("Missing", [UNPLACEABLE_NOTE]))
            self.assertIn(f"__preflight_placeholder_{requirement['Hash'][:16]}", fixture["Pass02Placeholders"])
        cluster = requirements["cluster-39e4806d547d"]
        self.assertEqual(cluster["Topology"], "SpatialEdgeCluster")
        self.assertNotIn("MirrorFormedContract", cluster)
        self.assertIsNone(DISCOVERY.unplaceable_declaration(cluster))
        self.assertEqual(fixture["Pass02Status"]["39e4806d547d"]["Status"], "Exact")
        self.assertEqual(fixture["Pass01Counts"]["Missing"] - fixture["Pass02Counts"]["Missing"], cluster["Count"])
        self.assertEqual(sum(requirements[name]["Count"] for name in self.CURVED), 7)

    def fake_device(self, tmp, requirements, mixed=(), stalling=()):
        """A device of the given Missing requirements, a seed library and an executable fake Palace
        applying the operator's mirror-formed status rule (surfaceresponseoperator.cpp :8286-
        :8301 on the binary of record): a mirror-formed configuration of a topology other than
        SpatialEdgeCluster (a CurvedEdge carrying a MirrorFormedContract) is Missing with the
        declaration whatever the library carries; every other requirement is Exact once a
        placeholder named after its Hash exists. `mixed`: Hashes whose key also has a real
        instance (the declaration in pass 1, Exact through the placeholder); `stalling`: Hashes
        that stay Missing with a placeholder present WITHOUT the declaration (another note)."""
        requirements_path = tmp / "fake-requirements.json"
        requirements_path.write_text(json.dumps({"Requirements": requirements, "Mixed": list(mixed), "Stalling": list(stalling)}))
        library = tmp / "process-library.json"
        library.write_text(json.dumps({"Version": 3, "Name": "fake-seed", "MatchingRadius": 1.9, "Models": []}))
        config = tmp / "device.json"
        config.write_text(json.dumps({
            "Problem": {"Type": "Electrostatic", "Output": str(tmp / "postpro")},
            "Solver": {"Electrostatic": {"ResponseCorrection": {"Library": str(library), "UnmatchedPolicy": "Warn"}}}}))
        palace = tmp / "fake-palace.py"
        palace.write_text(textwrap.dedent(f"""\
            #!{sys.executable}
            import json, pathlib, sys
            assert sys.argv[1] == "--surface-response-preflight"
            config = json.load(open(sys.argv[2]))
            response = config["Solver"]["Electrostatic"]["ResponseCorrection"]
            library = json.load(open(response["Library"]))
            names = {{model["Name"] for model in library["Models"]}}
            device = json.load(open({str(requirements_path)!r}))
            requirements, mixed, stalling = device["Requirements"], set(device["Mixed"]), set(device["Stalling"])
            counts = {{"Exact": 0, "Interpolated": 0, "Missing": 0}}
            lengths = {{"Exact": 0.0, "Interpolated": 0.0, "Missing": 0.0}}
            for requirement in requirements:
                placeholder = "__preflight_placeholder_" + requirement["Hash"][:16]
                unplaceable = requirement["Topology"] != "SpatialEdgeCluster" and "MirrorFormedContract" in requirement
                requirement.pop("Notes", None)
                if unplaceable:
                    requirement["Notes"] = [{UNPLACEABLE_NOTE!r}]
                if placeholder in names and requirement["Hash"] in stalling:
                    requirement["Status"] = "Missing"
                    requirement["Notes"] = [{SIGNATURE_ONLY_MODEL_NOTE!r}]
                elif placeholder in names and (not unplaceable or requirement["Hash"] in mixed):
                    requirement["Status"] = "Exact"
                    requirement["SelectedModels"] = [{{"Name": placeholder, "Weight": 1.0}}]
                else:
                    requirement["Status"] = "Missing"
                counts[requirement["Status"]] += requirement["Count"]
                lengths[requirement["Status"]] += requirement["TotalEdgeLength"]
            output = pathlib.Path(config["Problem"]["Output"]); output.mkdir(parents=True, exist_ok=True)
            manifest = {{"Version": 2, "Complete": counts["Missing"] == 0, "Requirements": requirements,
                        "Library": {{"Name": library["Name"], "Path": response["Library"],
                                    "MatchingRadius": library["MatchingRadius"]}},
                        "Summary": {{"Counts": counts, "TotalEdgeLengths": lengths}}}}
            (output / "surface-response-requirements.json").write_text(json.dumps(manifest))
            """))
        palace.chmod(palace.stat().st_mode | stat.S_IXUSR)
        return config, palace

    def test_fake_operator_reproduces_the_stall_of_record(self):
        """The fake Palace keeps a mirror-formed CurvedEdge Missing with the declaration while
        its placeholder is in the library (the pass-02 reading of record)."""
        fixture, radius, requirements = unplaceable_fixture()
        requirement = requirements[self.CURVED[0]]
        with tempfile.TemporaryDirectory(prefix="discover-unplaceable-stall-") as tmp:
            tmp = Path(tmp)
            config, palace = self.fake_device(tmp, [requirement])
            _, placeholder = DISCOVERY.placeholder_model(requirement, radius)
            library = tmp / "with-placeholder.json"
            library.write_text(json.dumps({"Version": 3, "Name": "with-placeholder", "MatchingRadius": radius, "Models": [placeholder]}))
            pass_config = json.loads(config.read_text())
            pass_config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] = str(library)
            pass_config["Problem"]["Output"] = str(tmp / "stall")
            (tmp / "stall.json").write_text(json.dumps(pass_config))
            DISCOVERY.run_preflight(palace, tmp / "stall.json", tmp / "stall.log")
            manifest = json.loads((tmp / "stall" / "surface-response-requirements.json").read_text())
            self.assertEqual(manifest["Requirements"][0]["Status"], "Missing")
            self.assertEqual(manifest["Requirements"][0]["Notes"], [UNPLACEABLE_NOTE])
            self.assertEqual(placeholder["Name"], fixture["Pass02Placeholders"][3])

    def test_declared_unplaceable_keys_are_recorded_and_do_not_stall(self):
        """The 39e4 attempt-2 closure (decision 664): the 4 unplaceable keys + the coupon's key
        converge in two passes with the 5 placeholders of record (pass 1), the 4 keys recorded
        under UnplaceableRequirements at pass 2 and restored Missing with OutOfScope
        UnplaceableInThisVersion; the coupon's key restored Missing for the planner as any
        other. FAILS on main e9a8f5977f ("Geometry closure stalled with missing requirements"
        at pass-02, the stall of record)."""
        fixture, radius, requirements = unplaceable_fixture()
        records = [requirements[name] for name in self.CURVED] + [requirements["cluster-39e4806d547d"]]
        with tempfile.TemporaryDirectory(prefix="discover-unplaceable-") as tmp:
            tmp = Path(tmp)
            config, palace = self.fake_device(tmp, records)
            manifest = DISCOVERY.discover(config, tmp / "closure", palace)
            history = json.loads((tmp / "closure" / "closure-history.json").read_text())
            self.assertEqual(len(history["Passes"]), 2)
            self.assertEqual(history["PlaceholderCount"], 5)
            self.assertEqual(sorted(f"__preflight_placeholder_{p['Id']}" for p in history["Passes"][0]["AddedPlaceholders"]),
                             fixture["Pass02Placeholders"])
            self.assertEqual(history["Passes"][1]["AddedPlaceholders"], [])
            self.assertEqual(history["Passes"][1]["ProductionSummary"]["Counts"], {"Exact": 1, "Interpolated": 0, "Missing": 7})
            library = json.loads((tmp / "closure" / "pass-02" / "process-library.json").read_text())
            self.assertEqual(sorted(m["Name"] for m in library["Models"]), fixture["Pass02Placeholders"])
            # The record: the 4 keys by Hash order, declared at pass 2 with their placeholder.
            self.assertFalse(manifest["Complete"])
            self.assertEqual(manifest["Summary"]["Counts"], {"Exact": 0, "Interpolated": 0, "Missing": 8})
            unplaceable = manifest["UnplaceableRequirements"]
            self.assertEqual([r["Hash"] for r in unplaceable], sorted(requirements[name]["Hash"] for name in self.CURVED))
            for record in unplaceable:
                source = next(requirements[name] for name in self.CURVED if requirements[name]["Hash"] == record["Hash"])
                self.assertEqual(record, {"Hash": source["Hash"], "Topology": "CurvedEdge", "Count": source["Count"],
                                          "Instances": source["Instances"], "TotalEdgeLength": source["TotalEdgeLength"],
                                          "MirrorFormed": True, "OutOfScope": device_coupons.UNPLACEABLE_METHOD,
                                          "Declaration": UNPLACEABLE_NOTE,
                                          "Placeholder": f"__preflight_placeholder_{source['Hash'][:16]}", "Pass": 2})
            self.assertEqual(history["UnplaceableRequirements"], unplaceable)
            self.assertEqual(manifest["OmittedRequirements"], [])
            by_hash = {requirement["Hash"]: requirement for requirement in manifest["Requirements"]}
            for name in self.CURVED:
                restored = by_hash[requirements[name]["Hash"]]
                self.assertEqual(restored["Status"], "Missing")
                self.assertEqual(restored["OutOfScope"], device_coupons.UNPLACEABLE_METHOD)
                self.assertTrue(restored["Reason"].startswith(f"{device_coupons.UNPLACEABLE_METHOD}: declared by the binary"))
                self.assertIn(UNPLACEABLE_NOTE, restored["Reason"])
                self.assertEqual(restored["Notes"], [UNPLACEABLE_NOTE])
                self.assertEqual(restored["MirrorFormedContract"], requirements[name]["MirrorFormedContract"])
                self.assertNotIn("SelectedModels", restored)
            cluster = by_hash[requirements["cluster-39e4806d547d"]["Hash"]]
            self.assertEqual(cluster["Status"], "Missing")
            self.assertEqual(cluster["Reason"], "Missing from source library after exhaustive geometry discovery")
            self.assertNotIn("OutOfScope", cluster)
            self.assertEqual(cluster["Signature"], requirements["cluster-39e4806d547d"]["Signature"])
            # The running lanes' PLAN form (669 (3) (c) omits by name) is unchanged: an omitted key
            # gets no placeholder and is recorded omitted, never unplaceable.
            prefixes = [requirements[name]["Hash"][:12] for name in self.CURVED]
            manifest = DISCOVERY.discover(config, tmp / "omitted", palace, omit_requirements=prefixes)
            self.assertEqual(sorted(r["Prefix"] for r in manifest["OmittedRequirements"]), sorted(prefixes))
            self.assertEqual(manifest["UnplaceableRequirements"], [])
            history = json.loads((tmp / "omitted" / "closure-history.json").read_text())
            self.assertEqual(history["PlaceholderCount"], 1)
            self.assertEqual(history["UnplaceableRequirements"], [])

    def test_a_mixed_key_closes_and_an_undeclared_stall_still_raises(self):
        fixture, radius, requirements = unplaceable_fixture()
        declared, other = requirements[self.CURVED[0]], requirements[self.CURVED[1]]
        with tempfile.TemporaryDirectory(prefix="discover-unplaceable-mixed-") as tmp:
            tmp = Path(tmp)
            # A key carrying the declaration in pass 1 whose placeholder closes it (a real
            # instance of the same key beside the unplaceable one): restored Missing as any other.
            config, palace = self.fake_device(tmp, [declared, other], mixed=[declared["Hash"]])
            manifest = DISCOVERY.discover(config, tmp / "mixed", palace)
            self.assertEqual([r["Hash"] for r in manifest["UnplaceableRequirements"]], [other["Hash"]])
            by_hash = {requirement["Hash"]: requirement for requirement in manifest["Requirements"]}
            self.assertEqual(by_hash[declared["Hash"]]["Reason"], "Missing from source library after exhaustive geometry discovery")
            self.assertNotIn("OutOfScope", by_hash[declared["Hash"]])
            self.assertEqual(by_hash[other["Hash"]]["OutOfScope"], device_coupons.UNPLACEABLE_METHOD)
            # A key Missing with its placeholder present and NO declaration (another note) is the
            # stall of decision 599: it still raises.
            (tmp / "stall").mkdir()
            config, palace = self.fake_device(tmp / "stall", [declared, other], stalling=[other["Hash"]])
            with self.assertRaisesRegex(RuntimeError, "Geometry closure stalled with missing requirements"):
                DISCOVERY.discover(config, tmp / "stall" / "closure", palace)



class DiscoveryFallbackRecordTest(unittest.TestCase):
    """The readiness hardening-2 discovery records (USER decision 1000 (b); decisions 1012 / 1013
    F-2 / F-3 / F-4a; 1018 Q2 / Q3): a Missing requirement the discovery can give NO placeholder
    (an Unboxable key; a key the generator refuses by name) is recorded under
    UnboxableRequirements / UnbuildableRequirements of the manifest and the history, listed
    RAW-BY-FALLBACK, and the closure continues; a mirror-formed placeholder's conductor references
    follow the library reader's rule (its Edges), not the signature's Context."""

    fake_device = MirrorFormedContractPlaceholderTest.fake_device

    ORDINARY = {"Topology": "IsolatedEdge", "Hash": "a" * 64, "Count": 4, "Instances": 2, "TotalEdgeLength": 10.0,
                "BoundaryCondition": {"Type": "PEC"}, "Interfaces": [{"Slot": 0, "Target": 1, "Type": "SA"}],
                "Signature": {"Type": "IsolatedEdge", "Interfaces": ["SA"], "Law": "{\"Type\":\"PEC\"}"}}
    # The census F-2 form (DESIGN-G t0_0 pass-01: a mirror-formed SpatialEdgeCluster key with
    # "Unboxable": true and no Box; decision 282): the reader refuses a placeholder for it.
    UNBOXABLE = {"Topology": "SpatialEdgeCluster", "Hash": "d" * 64, "Count": 1, "Instances": 1,
                 "TotalEdgeLength": 71.6325510289, "MirrorFormed": True, "Dimension": 3,
                 "BoundaryCondition": {"Type": "PEC"},
                 "Interfaces": [{"Slot": 0, "Target": 1, "Type": "SA"}, {"Slot": 1, "Target": 2, "Type": "MS"}],
                 "Signature": {"Type": "SpatialEdgeCluster", "Unboxable": True, "EdgeCount": 2, "Portions": [
                     {"Conductor": 1, "Gap": [0.0, -1.0], "Interfaces": ["MS", "SA"], "Law": "{\"Type\":\"PEC\"}",
                      "P": [-3.0, 0.0, 0.0, 0.0]},
                     {"Conductor": 1, "Gap": [-1.0, 0.0], "Interfaces": ["MS", "SA"], "Law": "{\"Type\":\"PEC\"}",
                      "P": [0.0, 0.0, 0.0, 3.0]}],
                     "Vertices": [{"P": [0.0, 0.0], "TurnDegrees": 90.0}]}}

    def test_unboxable_requirement_gets_no_placeholder_and_is_recorded(self):
        """F-2: the Unboxable key gets no placeholder in any pass (the reader would refuse it), the
        closure reaches its end on the other keys, the record is in the manifest (with
        Summary.UnboxableRequirements and the requirement's OutOfScope / Reason) and the history,
        and the RAW-BY-FALLBACK listing is printed. A device without such a key adds nothing.
        FAILS on the base (the key gets a placeholder; on the real binary the pass-2 preflight aborts
        in ReadProcessLibrary; the census ran it with --omit-requirement)."""
        radius, fixture = mirror_formed_fixture()
        requirements = [fixture["s2p-f11-613e6f656498"], self.ORDINARY, self.UNBOXABLE]
        with tempfile.TemporaryDirectory(prefix="discover-unboxable-") as tmp:
            tmp = Path(tmp)
            config, palace = self.fake_device(tmp, requirements)
            with contextlib.redirect_stdout(io.StringIO()) as stdout:
                manifest = DISCOVERY.discover(config, tmp / "closure", palace)
            history = json.loads((tmp / "closure" / "closure-history.json").read_text())
            self.assertEqual(len(history["Passes"]), 2)
            self.assertEqual(history["PlaceholderCount"], 2)
            for pass_dir in ("pass-01", "pass-02"):
                library = json.loads((tmp / "closure" / pass_dir / "process-library.json").read_text())
                self.assertNotIn("__preflight_placeholder_" + "d" * 16, {m["Name"] for m in library["Models"]})
            expected = {"Hash": "d" * 64, "Topology": "SpatialEdgeCluster", "Count": 1, "Instances": 1,
                        "TotalEdgeLength": 71.6325510289, "EdgeCount": 2, "MirrorFormed": True,
                        "OutOfScope": DISCOVERY.UNBOXABLE_METHOD, "Rule": DISCOVERY.UNBOXABLE_RULE, "Pass": 1}
            self.assertEqual(manifest["UnboxableRequirements"], [expected])
            self.assertEqual(manifest["Summary"]["UnboxableRequirements"], {"Count": 1, "TotalEdgeLength": 71.6325510289})
            self.assertEqual(history["UnboxableRequirements"], [expected])
            self.assertNotIn("UnbuildableRequirements", manifest)
            self.assertNotIn("UnbuildableRequirements", history)
            self.assertFalse(manifest["Complete"])
            by_hash = {requirement["Hash"]: requirement for requirement in manifest["Requirements"]}
            unboxable = by_hash["d" * 64]
            self.assertEqual(unboxable["Status"], "Missing")
            self.assertEqual(unboxable["OutOfScope"], "Unboxable")
            self.assertTrue(unboxable["Reason"].startswith("Unboxable: decision 282 / 1018"))
            self.assertIs(unboxable["Signature"]["Unboxable"], True)
            # The other keys close as before and are restored Missing for the planner.
            for requirement in requirements[:2]:
                restored = by_hash[requirement["Hash"]]
                self.assertEqual(restored["Status"], "Missing")
                self.assertEqual(restored["Reason"], "Missing from source library after exhaustive geometry discovery")
                self.assertNotIn("OutOfScope", restored)
            self.assertEqual(manifest["Summary"]["Counts"]["Missing"], 1 + 4 + 1)
            listing = stdout.getvalue()
            self.assertIn("DISCOVERY FALLBACKS: 1 Missing requirement(s) got NO placeholder and stay RAW-BY-FALLBACK", listing)
            self.assertIn("RAW-BY-FALLBACK Unboxable " + "d" * 64 + " (SpatialEdgeCluster; instances 1; length 7.163255e+01)", listing)
            self.assertEqual(DISCOVERY.describe_discovery_fallbacks([expected], []).splitlines()[1],
                             "  RAW-BY-FALLBACK Unboxable " + "d" * 64 + " (SpatialEdgeCluster; instances 1; length 7.163255e+01)")
            # The plain device: no record, no listing, nothing added to the manifest or the history.
            (tmp / "plain").mkdir()
            config, palace = self.fake_device(tmp / "plain", requirements[:2])
            with contextlib.redirect_stdout(io.StringIO()) as stdout:
                manifest = DISCOVERY.discover(config, tmp / "plain" / "closure", palace)
            history = json.loads((tmp / "plain" / "closure" / "closure-history.json").read_text())
            for record in (manifest, manifest["Summary"], history):
                self.assertNotIn("UnboxableRequirements", record)
                self.assertNotIn("UnbuildableRequirements", record)
            self.assertNotIn("RAW-BY-FALLBACK", stdout.getvalue())
            self.assertEqual(history["PlaceholderCount"], 2)

    def test_unbuildable_requirement_is_recorded_and_the_closure_continues(self):
        """F-4a / F-4b: the generator's SignatureGeometryError on a mirror-formed key (model_edges:
        a JointTurnGap joint) is caught in the closure loop: the key gets no placeholder, is recorded
        under UnbuildableRequirements with the message, the closure continues on the other keys and
        the listing names it. FAILS on the base (the traceback of DESIGN-G t0_1 discovery.log: the
        exception propagates out of discover and the discovery dies)."""
        radius, fixture = mirror_formed_fixture()
        refused = fixture["s2p-f11-613e6f656498"]
        placed = fixture["o3-f45-d7c875318447"]
        message = ("JointTurnGap: arc 0 end 1 turns by 7.000000e-05 rad on the built boundary "
                   "(signature turn 7.000000e-05 rad): in neither built range")
        real_model_edges = cluster_signature_geometry.model_edges

        def refusing_model_edges(record, radius_):
            if record["Hash"] == refused["Hash"]:
                raise cluster_signature_geometry.SignatureGeometryError(message)
            return real_model_edges(record, radius_)

        with tempfile.TemporaryDirectory(prefix="discover-unbuildable-") as tmp:
            tmp = Path(tmp)
            config, palace = self.fake_device(tmp, [placed, refused, self.ORDINARY])
            with unittest.mock.patch.object(cluster_signature_geometry, "model_edges", refusing_model_edges):
                with self.assertRaisesRegex(cluster_signature_geometry.SignatureGeometryError, "JointTurnGap"):
                    DISCOVERY.placeholder_model(refused, radius, {"MetalThickness": 0.1})
                with contextlib.redirect_stdout(io.StringIO()) as stdout:
                    manifest = DISCOVERY.discover(config, tmp / "closure", palace)
            history = json.loads((tmp / "closure" / "closure-history.json").read_text())
            self.assertEqual(len(history["Passes"]), 2)
            self.assertEqual(history["PlaceholderCount"], 2)
            self.assertEqual(sorted(p["Id"] for p in history["Passes"][0]["AddedPlaceholders"]),
                             sorted([placed["Hash"][:16], "a" * 16]))
            for pass_dir in ("pass-01", "pass-02"):
                library = json.loads((tmp / "closure" / pass_dir / "process-library.json").read_text())
                self.assertNotIn(f"__preflight_placeholder_{refused['Hash'][:16]}", {m["Name"] for m in library["Models"]})
            expected = {"Hash": refused["Hash"], "Topology": "SpatialEdgeCluster", "Count": refused["Count"],
                        "Instances": refused["Instances"], "TotalEdgeLength": refused["TotalEdgeLength"],
                        "MirrorFormed": True, "OutOfScope": DISCOVERY.UNBUILDABLE_METHOD, "Error": message,
                        "Rule": DISCOVERY.UNBUILDABLE_RULE, "Pass": 1}
            self.assertEqual(manifest["UnbuildableRequirements"], [expected])
            self.assertEqual(manifest["Summary"]["UnbuildableRequirements"],
                             {"Count": 1, "TotalEdgeLength": refused["TotalEdgeLength"]})
            self.assertEqual(history["UnbuildableRequirements"], [expected])
            self.assertNotIn("UnboxableRequirements", manifest)
            by_hash = {requirement["Hash"]: requirement for requirement in manifest["Requirements"]}
            self.assertEqual(by_hash[refused["Hash"]]["Status"], "Missing")
            self.assertEqual(by_hash[refused["Hash"]]["OutOfScope"], "UnbuildableJoint")
            self.assertEqual(by_hash[refused["Hash"]]["Reason"], f"UnbuildableJoint: {message}")
            self.assertEqual(by_hash[refused["Hash"]]["MirrorFormedContract"], refused["MirrorFormedContract"])
            self.assertEqual(by_hash[placed["Hash"]]["Reason"], "Missing from source library after exhaustive geometry discovery")
            self.assertNotIn("OutOfScope", by_hash[placed["Hash"]])
            listing = stdout.getvalue()
            self.assertIn("DISCOVERY FALLBACKS: 1 Missing requirement(s)", listing)
            self.assertIn(f"RAW-BY-FALLBACK UnbuildableJoint {refused['Hash']} (SpatialEdgeCluster; instances "
                          f"{refused['Instances']}; length {float(refused['TotalEdgeLength']):.6e}): {message}", listing)

    def test_mirror_formed_placeholder_references_follow_the_readers_rule(self):
        """F-3 (decision 1018 Q2): the mirror-formed placeholder's conductor references count the
        canonical conductors of its EDGES (the library reader's rule over Edges + PlanViewBoundary;
        the placeholder has no PlanViewBoundary), not the signature's Portions + Context: a
        requirement whose Context carries a second conductor gets a single-conductor placeholder
        (no ConductorReferences, no Reference, like signature_model's own single-conductor form),
        the Edges all conductor 1; a requirement whose CLAIMS carry two conductors keeps the two
        references at (0, 0, -R (k + 1)). FAILS on the base (DESIGN-G t1_0 pass-02: 2 references on
        22 conductor-1 Edges, refused by ReadProcessLibrary)."""
        radius, fixture = mirror_formed_fixture()
        base = fixture["s2p-f11-613e6f656498"]

        def rekeyed(**changes):
            record = json.loads(json.dumps(base))
            for path, value in changes.items():
                part, index = path.split(".")
                record["Signature"][part][int(index)]["Conductor"] = value
            record["Geometry"]["Signature"] = record["Signature"]
            record["Hash"] = device_coupons.signature_key_hash(record["Signature"])
            return record

        context_second = rekeyed(**{"Context.0": 2})
        self.assertEqual(signature_library.conductor_count({"Type": "SpatialEdgeCluster", "Signature": context_second["Signature"]}), 2)
        _, model = DISCOVERY.placeholder_model(context_second, radius, {"MetalThickness": 0.1})
        self.assertEqual({edge["Conductor"] for edge in model["Edges"]}, {1})
        self.assertNotIn("ConductorReferences", model)
        self.assertNotIn("Reference", model)
        self.assertEqual(len(model["Edges"]), 4)
        # The base's form, refused by the reader: signature_model references the Context conductor.
        plain = signature_library.signature_model(context_second["Topology"], context_second["Signature"], radius, "x", "y")
        self.assertEqual(plain["ConductorReferences"], [[0.0, 0.0, -radius], [0.0, 0.0, -2.0 * radius]])
        # Two conductors among the claims: two references, one per canonical conductor of the Edges.
        claims_second = rekeyed(**{"Portions.1": 2})
        _, model = DISCOVERY.placeholder_model(claims_second, radius, {"MetalThickness": 0.1})
        self.assertEqual({edge["Conductor"] for edge in model["Edges"]}, {1, 2})
        self.assertEqual(model["ConductorReferences"], [[0.0, 0.0, -radius], [0.0, 0.0, -2.0 * radius]])
        self.assertNotIn("Reference", model)
        # The fixture's own keys (Context conductors == Portions conductors): unchanged.
        for requirement in fixture.values():
            _, model = DISCOVERY.placeholder_model(requirement, radius, {"MetalThickness": 0.1})
            self.assertNotIn("ConductorReferences", model)
            self.assertNotIn("Reference", model)



if __name__ == "__main__":
    unittest.main()
