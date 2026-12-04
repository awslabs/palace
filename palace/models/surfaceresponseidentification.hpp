// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_SURFACE_RESPONSE_IDENTIFICATION_HPP
#define PALACE_MODELS_SURFACE_RESPONSE_IDENTIFICATION_HPP

#include <array>
#include <cstddef>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>
#include "utils/labels.hpp"
#include "utils/metaledge.hpp"

namespace palace
{

//
// Geometry identification for the surface-response correction: a pure function of the metal
// perimeter, the per-segment process frames and the matching radius R which produces the
// canonical per-segment contract of SURFACE-RESPONSE-IDENTIFICATION.md: every perimeter
// segment is assigned to feature portions or to exactly one exclusion record, every corner
// / endpoint / junction vertex to exactly one vertex feature or cluster, and every feature
// carries a translation-, rotation- and mirror-invariant signature with a stable hash. The
// library is not an input; matching is a separate lookup by signature.
//

struct IdentificationSegment
{
  std::array<double, 3> p0{};
  std::array<double, 3> p1{};
  std::array<std::size_t, 2> vertices{};
  int chain = -1;
  bool truncation = false;
  int conductor = 0;
  std::map<InterfaceDielectric, int> targets;
  std::array<double, 3> gap_direction{};
  std::array<double, 3> process_normal{};
  std::string boundary_law;

  // A segment excluded before identification (no target interface, ...) carries its class
  // and reason and takes no part in the geometry.
  std::optional<std::pair<std::string, std::string>> exclusion;

  // Mirror band (boundary-cut DESIGN 2.2.2; decisions 442 / 454): an IMAGE segment is the
  // reflection of the real segment `image_of` through the listed mirror planes (indices
  // into the plane list, ascending); -1 / empty for a real segment. Image segments take
  // part in the identification like real ones (the features formed with the images are
  // the mirrored geometry's) but are never placed, never counted as perimeter.
  int image_of = -1;
  std::vector<int> mirror_planes;
};

struct IdentificationVertex
{
  std::array<double, 3> coordinate{};
  std::vector<std::size_t> segments;
  std::optional<MetalEdgeVertexType> physical_type;
  bool on_truncation_boundary = false;
  // The vertex ends a port-bordering segment (a Port exclusion): a cut, never a feature.
  bool on_port_boundary = false;
  // Mirror band: the vertex ends an image chain where the band ends (ImageBandCut: a cut,
  // never a feature, like TruncationCut), or is a real truncation vertex JOINED to its
  // image chain on a mirror plane (MirrorJoint: an interior joint of the extended chain).
  bool image_band_cut = false;
  bool mirror_joint = false;
};

// A metal face of the whole model (deduplicated, replicated): the metal off a segment's own
// plane within 2R of it (a facing layer, a wall, a staple) excludes that part of the
// segment from the planar identification (decision 73(3), class CrossLayer).
struct IdentificationFace
{
  std::vector<std::array<double, 3>> vertices;
  std::array<double, 3> normal{};
};

// A per-case span-cap allowance (block (b) DESIGN section 3 (a) + A4, decision 303): the
// plan span cap of ONE approved closed feature that cannot be split (decision 244 (i)),
// keyed by the EMBEDDED claims-only signature of the feature (verbatim as the inventory
// exports it under SpatialSupport.ClaimsSignature), resolved by the quantum near-match
// (kClusterQuantumNearMatchMaxQuanta) on the cluster's claims-only signature BEFORE any
// box, so one entry serves every window instance of the feature. The Label is the recorded
// hash prefix the allowance was approved under, never compared.
struct ClusterSignatureDifference
{
  double max_delta_quanta = 0.0;
  std::vector<std::string> differing_paths;
};

struct SpanCapAllowance
{
  nlohmann::json claims_signature;
  double span_cap_over_R = 0.0;
  std::string label;
  std::string reason;
  std::string approval;
};

// A truncation plane: n . x = c with n the OUTWARD unit normal of the domain, fitted from
// the boundary faces of one truncation attribute (an exterior, nonmetal, non-interface
// attribute under no boundary condition: metaledge's simulation-cut surfaces). Status:
// "Natural" (planar, vertical: mirrors), "Unsupported" (not parallel to the process normal:
// a z cut would flip the metal's process side), "NonPlanar" (the attribute's faces are
// chords of a curved surface: two of its plane groups meet at a dihedral turn below the
// arc rule's joint cap, kArcMaxJointTurnDegrees).
struct MirrorPlane
{
  int attribute = 0;
  std::array<double, 3> normal{};
  double offset = 0.0;
  int faces = 0;
  double max_deviation = 0.0;
  std::string status;
  // The bounding box of the plane's faces: a plane acts only where a point's PROJECTION
  // onto it falls within its faces (a non-convex domain — a window with a re-entrant
  // outline, the symmetry fixture's chevron — has planes whose infinite extension passes
  // through the domain elsewhere).
  std::array<double, 3> box_min{}, box_max{};
  bool Mirrors() const { return status == "Natural"; }
  bool NearFaces(const std::array<double, 3> &p, double margin) const
  {
    const double d = Inside(p);
    for (int k = 0; k < 3; k++)
    {
      const double projected = p[k] + d * normal[k];
      if (projected < box_min[k] - margin || projected > box_max[k] + margin)
      {
        return false;
      }
    }
    return true;
  }
  // Signed distance of a point into the domain (>= 0 inside).
  double Inside(const std::array<double, 3> &p) const
  {
    return offset - (normal[0] * p[0] + normal[1] * p[1] + normal[2] * p[2]);
  }
  std::array<double, 3> Reflect(const std::array<double, 3> &p) const
  {
    const double d = Inside(p);
    return {p[0] + 2.0 * d * normal[0], p[1] + 2.0 * d * normal[1],
            p[2] + 2.0 * d * normal[2]};
  }
  // The linear part of the reflection on a direction.
  std::array<double, 3> ReflectDirection(const std::array<double, 3> &v) const
  {
    const double dot = normal[0] * v[0] + normal[1] * v[1] + normal[2] * v[2];
    return {v[0] - 2.0 * dot * normal[0], v[1] - 2.0 * dot * normal[1],
            v[2] - 2.0 * dot * normal[2]};
  }
};

struct IdentificationInput
{
  double radius = 0.0;
  std::vector<IdentificationSegment> segments;
  std::vector<IdentificationVertex> vertices;
  std::vector<IdentificationFace> faces;
  // Per-case span-cap allowances (SpatialSupport.SpanCapAllowances of the response
  // correction config); validated at the start of the identification: SpanCapOverR >=
  // kSupportSpanCapOverRadius and no two allowances within 2 x
  // kClusterQuantumNearMatchMaxQuanta quanta of each other (fail closed).
  std::vector<SpanCapAllowance> span_cap_allowances;
  // Mirror band (decision 732, F-M1): the truncation planes the input was extended across
  // (ExtendIdentificationInputAcrossMirrorPlanes; the segments' mirror_planes index this
  // list), empty on an unextended input. The spatial-support contract reads them: the plan
  // of a cluster's box on the image side of a mirroring plane is the REFLECTED real plan,
  // the band's image segments inside the band and the reflection of the un-imaged real
  // runs beyond it (Identifier::ClusterSupport).
  std::vector<MirrorPlane> mirror_planes;
  // Progress and per-stage timing lines (counts, wall time, fraction done of a long loop
  // every ~10 s) so that a chip-scale identification can be monitored; unset = silent. Pure
  // diagnostics: nothing in the result depends on it.
  std::function<void(const std::string &)> log;
  // The knife-edge census (Diagnostics.KnifeEdgeCensus: three extra identification passes
  // at the band radii; a preflight diagnostic the solve reads from the preflight). DESIGN
  // section 9 (i) (decision 1062): on by default for the preflight, off for a solve run,
  // overridden by the config's ResponseCorrection.KnifeEdgeCensus. Diagnostic only: no
  // feature, key or patch depends on it.
  bool knife_edge_census = true;
  // The knife-edge census's cluster-composition records at R (1 - band) (index 0) and
  // R (1 + band) (index 1) when another rank computes them (ClusterCompositionRecords on
  // this input; lane v1prefast C2): the census reads index 0, then index 1; unset = it
  // identifies the perimeter at those radii itself.
  std::function<std::string(int)> composition_records;
};

struct IdentifiedPortion
{
  std::size_t segment = 0;
  double s0 = 0.0;
  double s1 = 0.0;
  // Side of a pair / parallel cluster (0 = the lowest offset along the feature's lateral
  // axis, i.e. the signature's first edge for chirality +1 and its last for -1); 0
  // otherwise.
  int side = 0;
  // Signed turn of the portion toward its metal (radians): the integral of the chain's
  // signed windowed curvature over the portion (positive where the edge bends around its
  // metal — convex, a disk edge — negative around the gap — concave); zero on a straight
  // chain. Not hashed. The first-order curvature term of a straight-like feature is this
  // turn times the family's curvature derivative (design (b)7).
  double turn = 0.0;
  // The maximal contiguous stretch of this feature side along its chain that the portion
  // belongs to (index per feature, in chain order; the sliver rule's notion of a portion,
  // decision 222). Not hashed; the placement's ownership check tests whole stretches
  // (decision 224).
  int stretch = -1;
};

struct IdentifiedFeature
{
  int id = 0;
  std::string type;
  nlohmann::json signature;
  std::string signature_key;
  std::string hash;
  int chirality = 1;
  double length = 0.0;
  std::vector<IdentifiedPortion> portions;
  std::vector<std::size_t> vertices;
  std::array<double, 3> origin{};
  std::array<std::array<double, 3>, 3> axes{};

  // Curvature annotation (not hashed): the tightest windowed bend radius over the claimed
  // portions in units of R; absent when every portion lies on a straight chain.
  std::optional<double> bend_radius_over_R;
  // Provenance annotation (not hashed, decision 85(1)): every continuous parameter of the
  // signature is an exact geometric reading (parallel straight runs, concentric fitted
  // arcs, arm directions); false when a pair / stack separation had to be read off the
  // chords of a polyline (recorded discretisation ambiguity, absorbed by the library's
  // parameter tolerance).
  bool exact_parameters = true;

  // Filled by the matching pass: the model within the signature parameter tolerance and its
  // normalised deviation (max |difference| / tolerance over the parameters, <= 1).
  std::optional<std::string> matched_model;
  std::optional<double> match_deviation;
  // Matching note (not hashed): for a curved feature matched by its curvature family the
  // interpolation rule and kappa, for an unmatched curved feature the reason (never
  // silently straight); for a straight-like feature the first-order term's node status.
  std::optional<std::string> match_note;
  // Quantum near-match record (block (b) DESIGN section 4, decision 303; null unless a
  // SpatialEdgeCluster matched a library model within kClusterQuantumNearMatchMaxQuanta
  // quanta without an exact hash): {ModelKey, FeatureKey, MaxDeltaQuanta, DifferingNumbers,
  // Rule}. Manifest Features[].Match.QuantumNearMatch; the status stays Matched / Exact.
  nlohmann::json quantum_near_match;
  // Near-match record of a translational feature (identification fix round DESIGN section
  // 4, decision 1075 Q1; null unless a SameConductorStrip / SameConductorGap /
  // DifferentConductorGap matched a model within max(SeparationTolerance,
  // kGdsScatterOverRadius x R) without one within the signature tolerance):
  // {Model, SeparationDeviationOverR, BandOverR, Rule}. Manifest Features[].Match.Status
  // NearMatched + Match.NearMatch; the requirement record's Status NearMatched.
  nlohmann::json near_match;
  // TaperMeanKey record (OI-TAPER-MEAN-KEY, decision 1078; record-only; null unless a pair
  // / stack feature's offsets came from a taper link: a chord group whose piece means span
  // more than the pair tolerance, so the key is the link's mean separation, not a design
  // cross-section): {Links[{ChainA, ChainB, MeanOverR, MinOverR, MaxOverR, RangeOverMean}],
  // Rule} (the manifest adds the feature's final Length). Manifest Features[].TaperMeanKey;
  // Diagnostics.TaperMeanKeys; Summary.TaperMeanKeys. The keying and the placement are
  // unchanged.
  nlohmann::json taper_mean_key;
  // Geometric near-match record (F-B2, DESIGN section 5 / A.5 (b); decision 1079; null
  // unless a Missing SpatialEdgeCluster or ParallelEdgeCluster key matched a model within
  // the geometric bands without an exact / quantum / alias match): a cluster's {Model,
  // ClaimsDeviationOverR, ClaimsAngleDegrees, ContextDeviationOverR, ContextGapCosine,
  // ContextPermuted, Rule}; a parallel-edge cluster's {Model, MaxOffsetDeviationOverR,
  // BandOverR, Rule}. Manifest Features[].Match.Status GeometricNearMatched +
  // Match.GeometricNearMatch; the requirement record's Status GeometricNearMatched.
  nlohmann::json geometric_near_match;
  // I-1a / I-1b RECORD-ONLY (DESIGN sections 1 / 2, A.6; decision 1081; null unless a
  // corner arm's run lies on a fitted arc): {Class (CornerWithArcArm / ArcArm /
  // StraightLikeArm), Arms[2] in the frame's arm order ({ArmBendRadiusOverR,
  // TangentShiftDegrees, ResidualOverR, StraightLike, FarVertexTurnDegrees, FarVertexJoint,
  // BendSign} or null)}. Manifest Features[].CornerArmOnArc; Diagnostics.CornerArmOnArc;
  // Summary.CornerArmOnArc. The key and the placement are the terminal chord's
  // (OI-CORNER-ARM-CHORD, post-F).
  nlohmann::json corner_arm_on_arc;

  // Spatial-support record of a SpatialEdgeCluster (contract v3, USER decision 281 /
  // supervisor decision 282; null for every other feature): the claims-derived support box
  // in the canonical frame (units of R), the device-plan context clipped to it (own
  // continuation chains and foreign edges), the face-rule outcome (T1 snap, T2 clearance,
  // T3 growth) and the legacy-contract census of the same feature. Manifest
  // Features[].SpatialSupport. The hashed signature carries Box + Context only when the
  // context is non-empty or the box grew (Contract 3); otherwise the key is the claims-only
  // key (Contract 2) and the record is informative.
  nlohmann::json spatial_support;
  // The claims-only canonical frame of a SpatialEdgeCluster (origin, axes, chirality of
  // CanonicalClusterSignature over the claims alone): equal to origin / axes / chirality
  // for contract 2 and 0; for contract 3 the signature's frame minimises Box + Context and
  // may differ. A legacy model resolved through a legacy-contract alias (USER decision 283)
  // is PLACED in this frame (its Edges and basis points live in the claims-only frame), so
  // the matching pass swaps the feature's frame to it. Manifest Features[].ClaimsFrame.
  std::array<double, 3> claims_origin{};
  std::array<std::array<double, 3>, 3> claims_axes{};
  int claims_chirality = 1;
  // Legacy-contract alias record (USER decision 283; null unless the matching pass
  // resolved this feature's contract-3 key through an alias the library lists explicitly
  // for a legacy model): {Model, Key, ContextDigest, Reason, Context}. Manifest
  // Features[].Match.LegacyContract; never a fallback for any other key.
  nlohmann::json legacy_contract;
  // Corner-family blend records (null unless the feature is an angle-INTERPOLATED corner):
  // the applied blend's minimum eigenvalue of each blended response matrix on the free
  // knots relative to its largest |eigenvalue| (decision 376; the fabricated / thin domain
  // matrices tested, the per-interface surface matrices recorded) and, when the stencil's
  // blended fabricated or thin domain matrix was not PSD beyond roundoff, the fallback to
  // the convex linear blend of the two bracketing nodes (decision 374 (B)): {Stencil,
  // StencilRule, StencilWeights (the stencil rule's Lagrange weights, cubic or quadratic),
  // MinEigenvalueRelative, LinearNodes, LinearWeights, ...}.
  // Manifest Features[].Match.BlendEigenvalues / Features[].Match.InterpolationFallback.
  nlohmann::json blend_eigenvalues;
  nlohmann::json interpolation_fallback;
  // Mirror record (boundary-cut DESIGN 2.2.2; null unless the feature touches an image
  // across a natural truncation plane): {Planes[], RealLength, ImageLength, Status:
  // "Continued" (the band joined the chain to its image and formed no new feature: every
  // portion real and unchanged) | "Modelled" | "Missing" (a mirror-formed feature without /
  // with a library model) | "ImageOnly" (never placed, never counted)}. Manifest
  // Features[].Mirror.
  nlohmann::json mirror;
};

struct IdentifiedSegment
{
  // Canonical key: the two endpoints in lexicographic order (portions run from key[0]).
  std::array<std::array<double, 3>, 2> key{};
  double length = 0.0;
  int chain = -1;
  // The fitted arc (index into IdentificationResult::arcs) the segment is a chord of, or
  // -1.
  int arc = -1;
  std::vector<std::array<double, 3>> portions;  // {s0, s1, feature id}
  // Parts of a segment excluded analytically (CrossLayer zones within 2R of off-plane
  // metal): {s0, s1, index into IdentificationResult::exclusions}.
  std::vector<std::array<double, 3>> excluded_portions;
  // A whole-segment exclusion (truncation, non-planar, non-manifold, untargeted, ...).
  std::optional<std::pair<std::string, std::string>> exclusion;
};

struct IdentifiedVertex
{
  std::size_t vertex = 0;
  // Corner | Endpoint | Junction | RoundedCorner | TruncationCut | PortCut | ExclusionCut |
  // Excluded
  std::string type;
  double turn_degrees = 0.0;
  int feature = -1;
  // Metal of different edge-connected components meets at this vertex (a point contact,
  // degenerate geometry): reported, never silent.
  bool point_contact = false;
};

// A fitted arc of the perimeter path (design (b) 3, arc rule; option A): the circle every
// chord segment of the arc is evaluated on by the cluster machinery.
struct IdentifiedArc
{
  std::array<double, 3> center{};
  double radius = 0.0;
  double turn_degrees = 0.0;
  // The largest sagitta of the arc's chords on the fitted circle, over R: the
  // mesh-coarseness diagnostic (an arc at or above Conventions.SagittaOverR is listed in
  // the manifest's MeshCoarsenessWarning; membership is by concyclicity).
  double max_sagitta_over_R = 0.0;
  // RoundedCorner (radius below R, tangent arms: a vertex feature) or Bend (exact-radius
  // bend inside its chain).
  std::string kind;
  std::size_t joints = 0;
  std::size_t segments = 0;
};

struct IdentificationExclusion
{
  std::string cls;
  std::string reason;
  int count = 0;
  double length = 0.0;
};

struct IdentificationResult
{
  double radius = 0.0;
  std::array<double, 3> reference_process_normal{};
  std::vector<IdentifiedFeature> features;
  std::vector<IdentifiedSegment> segments;
  std::vector<IdentifiedVertex> vertices;
  std::vector<IdentifiedArc> arcs;
  std::vector<IdentificationExclusion> exclusions;
  double perimeter_length = 0.0;
  double assigned_length = 0.0;
  double excluded_length = 0.0;
  // Mirror band (boundary-cut DESIGN 2.2.2): the segments [real_segments, size) are IMAGE
  // segments (never placed, never counted, listed apart in the manifest); 0 = none.
  std::size_t real_segments = 0;
  std::string geometry_digest;
  // Claims of one priority by different features overlapping on a run (resolved by feature
  // id): the rules never produce one; reported under Diagnostics and gated by the audit.
  std::size_t same_priority_claim_overlaps = 0;
  // Stack assembly diagnostics: elementary intervals whose offsets took a geometric lateral
  // distance for want of a consecutive link, and those whose composition reached the cap.
  std::size_t stack_geometric_offsets = 0;
  std::size_t stack_composition_cap_hits = 0;
  // Stack-end images merged into an existing breakpoint within the tolerance (decision 93).
  std::size_t stack_images_merged = 0;
  // Sliver rule (decision 222): the portions shorter than the signature parameter tolerance
  // (maximal contiguous stretches of one feature side along a chain) that joined their
  // adjacent portion — count, total length and the longest, mesh units — and the stretches
  // with no adjacent portion on their chain, which stay (counted, never joined).
  struct SubTolerancePortions
  {
    std::size_t count = 0;
    double length = 0.0;
    double max_length = 0.0;
    std::size_t isolated = 0;
  };
  SubTolerancePortions sub_tolerance_portions;
  // I-4 RECORD-ONLY (identification fix round DESIGN section 4; decisions 1075 Q2 / 1077
  // Q1 (B)): the isolated-edge-class remainder stretches (IsolatedEdge / CurvedEdge) of
  // length in [the signature tolerance, kRemainderAbsorptionOverRadius x R), mesh units;
  // recorded as Diagnostics.RemainderBelowBar where any exists, never joined.
  struct RemainderBelowBar
  {
    int feature = -1;
    std::string type;
    int chain = -1;
    double length = 0.0;
  };
  std::vector<RemainderBelowBar> remainder_below_bar;
  // Cluster extension (decision 85(2)): passes to closure, absorbed single-edge portions
  // and length, vertex features that became clusters; the pair / stack length within 2R of
  // a cluster's claimed perimeter (the stack-end third body, not absorbed), mesh units.
  struct ClusterExtension
  {
    std::size_t passes = 0;
    std::size_t portions = 0;
    std::size_t sites = 0;
    double length = 0.0;
    double stack_end_third_body_length = 0.0;
    // Closure by the pass cap or by a repeated pass (decision 93) instead of a
    // sub-tolerance pass.
    bool cap_reached = false;
    bool repeat_detected = false;
    // Pair / stack stretches that exist only because a cluster's claim boundary cut them
    // (decision 224; the one exception to "pairs / stacks are never absorbed"), absorbed by
    // that cluster: count, length, longest, mesh units; the two-sided class (bounded at
    // both ends by claims of the same cluster) separately, the rest being stack-end
    // recomposition pieces (adjacent to the cluster at one end, continuing the larger stack
    // at the other). Both lie entirely within the cluster ball radius of the claims.
    std::size_t translational_pieces = 0;
    double translational_length = 0.0;
    double translational_max_length = 0.0;
    std::size_t translational_two_sided = 0;
    double translational_two_sided_length = 0.0;
  };
  ClusterExtension extension;
  // Knife-edge census (decision 82(4)): the perimeter length whose interaction distance
  // lies within a recorded band of every threshold of the rules (R, 2R, the 10R bend
  // radius, the 30 deg corner turn), in mesh units; serialised as JSON text.
  std::string knife_edge_census;
  // RAW zone records of the identification fix round (decisions 1062 section 3 / 1065 /
  // 1069): {UnclusterableComponents: {Count, Length, Cap, Components[{Chains, Length,
  // Intervals}]}, TaperCrossings: {Count, Length, Treatment, Rule, Crossings[{Run, Chain,
  // PartnerChain, Crossing, CrossingS, SeparationFarOverR, Interval, Length,
  // RemainderLength, Treatment}]}} in mesh units, serialised as JSON text; empty when no
  // zone fired (then no manifest leaf: the cases of record are bitwise). Manifest
  // Identification.Diagnostics.{UnclusterableComponents, TaperCrossings}; the
  // UnclusterableComponent zones are Exclusions of that class; the TaperCrossing stretches
  // are recorded only (nothing withdrawn: Treatment ApproximatedByIsolatedEdge).
  std::string raw_zone_records;
  // Spatial-support contract summary (decision 282): clusters keyed by the claims alone
  // (empty context, no growth), clusters keyed with Box + Context, clusters whose box grew
  // (T3), clusters no box satisfies the face rules (UnboxableFeature: a Missing
  // placeholder key), and the context lengths in mesh units.
  struct SpatialSupportSummary
  {
    std::size_t clusters = 0;
    std::size_t claims_keyed = 0;
    std::size_t context_keyed = 0;
    std::size_t grown = 0;
    std::size_t unboxable = 0;
    std::size_t exceeding_span_cap = 0;
    double chain_length = 0.0;
    double foreign_length = 0.0;
    double fictitious_continuation_length = 0.0;
    std::size_t threshold_band_hits = 0;
  };
  SpatialSupportSummary spatial_support;
  // The Labels of the span-cap allowances no cluster of this geometry resolved (a warning,
  // never an abort; manifest UnusedSpanCapAllowances).
  std::vector<std::string> unused_span_cap_allowances;

  // Manifest "Identification" object; the length scale converts mesh units for output.
  nlohmann::json ToJson(double length_scale) const;
};

IdentificationResult IdentifyMetalPerimeter(const IdentificationInput &input);

// The knife-edge census's cluster-composition records of `input`'s perimeter identified
// silently at R (1 - band) (index 0) or R (1 + band) (index 1), as bytes: what the census
// of IdentifyMetalPerimeter(input) reads at that radius (another rank's share of the
// census, IdentificationInput::composition_records; lane v1prefast C2).
std::string ClusterCompositionRecords(const IdentificationInput &input, int index);

// Compact binary form of a result for the broadcast from the root (the identification runs
// on the root only; every other rank receives the result it needs for the patches).
std::string SerializeIdentificationResult(const IdentificationResult &result);
IdentificationResult DeserializeIdentificationResult(const std::string &buffer);

// Canonical signature of a set of straight edge portions and vertices in a common frame,
// shared by the device features and the library models so that both sides are hashed by
// the same function. Every portion is {p0, p1, gap direction, process normal, conductor,
// interface types, law}; the result is the minimal serialisation over the candidate frames.
// A signature portion on a fitted circular arc (option A, decision 91(1)): the portion's
// end points are p0 = point(theta0), p1 = point(theta1) with point(theta) = center +
// radius (cos theta u + sin theta v); |theta1 - theta0| <= 2 pi (a closed circle has p0 =
// p1). The gap direction of an arc portion is radial: gap_radial = +1 away from the centre
// (metal inside the circle: a convex edge), -1 toward it (metal outside: concave).
struct SignatureArc
{
  std::array<double, 3> center{};
  double radius = 0.0;
  std::array<double, 3> u{};
  std::array<double, 3> v{};
  double theta0 = 0.0;
  double theta1 = 0.0;
  int gap_radial = 1;
};

struct SignaturePortion
{
  std::array<double, 3> p0{};
  std::array<double, 3> p1{};
  std::array<double, 3> gap_direction{};
  int conductor = 0;
  std::vector<std::string> interfaces;
  std::string boundary_law;
  // Set when the portion lies on a fitted arc: serialised as the arc (centre, radius,
  // angular range) in the frame; the library builder chords it at the canonical step.
  std::optional<SignatureArc> arc;
};

struct SignatureVertex
{
  std::array<double, 3> point{};
  std::string type;
  double turn_degrees = 0.0;
};

struct CanonicalSignature
{
  nlohmann::json signature;
  std::string key;
  std::string hash;
  int chirality = 1;
  std::array<double, 3> origin{};
  std::array<std::array<double, 3>, 3> axes{};
};

// The lexicographically smallest serialisation over the candidate frames (every portion
// direction and perpendicular, both signs and handedness); `progress(done, total)` reports
// the candidate frames visited (diagnostics only).
CanonicalSignature CanonicalClusterSignature(
    const std::vector<SignaturePortion> &portions,
    const std::vector<SignatureVertex> &vertices,
    const std::array<double, 3> &process_normal, double radius,
    const std::function<void(std::size_t, std::size_t)> &progress = {});

// Spatial-support contract v3 (USER decision 281, supervisor decision 282; design
// device-plan-coupons-20261003/DESIGN.md B1-B3, T1-T3): the coupon metal of a
// SpatialEdgeCluster is the DEVICE PLAN clipped to the claims-derived support box in the
// cluster's canonical frame. The box (rule B2, the coupon generator's `coupon_bounds` in
// the canonical frame): every claimed portion is a row along its own tangent, a claim-cut
// end (touching no vertex and no other portion end within kSupportEndCoincidenceOverRadius)
// is lengthened to at least R from the row's midpoint and every row end at or beyond R is
// continued by kSupportContinuationOverRadius x R, the rows are widened by R on both sides
// and the bounding box padded by kSupportPaddingOverRadius x R (so a claim cut is
// 3R from its face and the claims 2R from the lateral faces); an arc portion is chorded at
// the canonical step (ClusterArcChordStepDegrees / ClusterArcChordMaxLengthOverR) like the
// builder chords it. Face rules, dimensionless: T1 a device vertex or a piece end within
// kSupportFaceSnapOverRadius x R of a face is ON the face and a context piece shorter than
// that is dropped (the sliver quantum); T2 every device edge inside the box keeps
// kSupportFaceClearanceOverRadius x R from every face it does not cross, every interior
// device vertex the same from every face, every crossing is that far from the box corners
// and crosses at sin(theta) >= kSupportFaceClearanceOverRadius, two crossings of one face
// closer than that may bound metal (recorded, MinCrossSectionOverR) but not gap; every
// length threshold is read on the kSignatureLengthQuantumOverRadius grid (decision 287
// (b): a value within half a quantum of the threshold is at it and takes the rule's
// inclusive side, so an edge on a claims-box face reads exactly the clearance from the
// moved face and passes deterministically; the crossing sine is dimensionless and the span
// cap compares quantised box coordinates: left as they are) and an end made only by
// another cluster's claim cut is no vertex (exempt from the end tests); T3 every
// failing face moves outward by kSupportFaceGrowthStepOverRadius x R per step (all failing
// faces per step), at most kSupportFaceGrowthMaxSteps steps per face and never past the
// plan span cap kSupportSpanCapOverRadius x R; a cluster no box satisfies is an
// UnboxableFeature (the signature carries "Unboxable": true, a Missing placeholder no
// builder makes). The context = every run piece of the cluster's plane inside the box that
// is not a claim, in the portion encoding with "Chain": true on the pieces connected to the
// claims inside the box (own edges, rule B3) and false on foreign edges. On the image side
// of a mirroring plane (the mirror band's extended input, IdentificationInput::
// mirror_planes) the plan inside the box is the REFLECTED real plan (decision 732, F-M1):
// the band's image segments and, beyond the band, the reflection of the real runs the band
// did not image, clipped into the box (SpatialSupport.MirrorCompletion); an image chain's
// band cut is a continuing-edge split like a claim cut, never a device vertex; a band cut
// inside the box that no reflection continues (the plane does not act there) makes the
// cluster Unboxable by name (MirrorBandCutUncontinued). T4, the face-crossing TILT rule
// (decisions 762 / 766, S7 R2): on the T2-clean box (where the coupon mesher reads its
// face ends) every plan piece end ON a face crosses it at a tilt theta = acos|t . n| to
// the face normal; a tilt above kSupportFaceCrossingTiltBoundDegrees (strictly, with the
// mesher's 1e-9 relative slack) is a cut the THIN coupon kind refuses to build
// (mesh_spatial_coupon.jl THIN_FACE_END_TILT_BOUND, the largest built thin tilt; not a
// constant of this file: pinned to the mesher's by test), so the crossed face moves
// outward by the SHORTFALL + kSupportPaddingOverRadius x R, quantised - the shortfall
// being the largest outward excursion of the piece's own continuation (its line, or its
// fitted circle) from the crossing point until it first reaches the line of the adjacent
// face its outward tangent heads to (a circle that turns back first: its outward extreme),
// the largest over the face's firing ends - and T2 / T3 re-run on the widened box; an
// end whose continuation never leaves the face line (sin(theta) = 0) does not act. Every
// widening moves a face by at least the padding, so the span cap bounds the loop; a
// breach is Unboxable by name (SpanCapRefusedFaceCrossingTiltWidening). The rule reads
// the FRAME OF RECORD only (decision 772): the frame is chosen over the claims' candidate
// frames exactly as without the rule, then one support reading with the rule in that
// frame makes the record and the key (a rule inside every candidate would widen a
// candidate's box and could make its key text sort below the frame of record's, renaming
// a key whose own frame reads no steep crossing). Recorded only where it acted
// (SpatialSupport.FaceCrossingTilt), so every other record is unchanged. T5, the
// EXCLUDED-CORNER CONTAINMENT rule (OI-SCP-BOXGROW, decisions 958 / 960 / 961 / 969;
// boxgrow DESIGN sections 7-8): the placement drops a corner coupon whose basis box
// overlaps a cluster's (SpatialClusterPriority) and the part of the corner's claim window
// outside every cluster box then keeps the device's RAW energy (OI-SCP-HOLE), the corner's
// own correction missing there. On the T2 / T3 / T4-final box in the frame of record,
// evaluated ONCE per cluster against every boxable cluster's final contract box of the
// plane BEFORE any T5 growth (a single pass, order-independent): for every FREE corner
// site (ConvexCorner / ConcaveCorner with two incident runs, not owned by a cluster) whose
// claim window W(v) - the identification's claim window of the site (R along each arm,
// shortened to abut a feature vertex within 2R) plus the ApplyCornerArmTrim stretch
// [max(R, claim end), s) along the counter-clockwise arm, s = R / max(|cos A|, |sin A|),
// included whether or not a model is present - has a portion INSIDE this cluster's box
// AND a portion OUTSIDE EVERY cluster's box (the operator's own OutsideLength rule: the
// hole class), the box must contain the GEOMETRIC target = the AABB, in the frame of
// record, of the window's R-band (each claim segment offset
// kSupportCornerContainmentBandOverRadius x R to both sides between the perpendicular
// planes through its ends: no end caps, the segments' own end planes bound the band; a
// function of the device plan, R and the frame alone - mirror corners of mirror clusters
// give one key). Every face short of the target moves outward by its shortfall quantised
// UP to the T3 grid (n x kSupportFaceGrowthStepOverRadius x R), then T2 / T3 / T4 re-read
// the widened box (never past the span cap: a breach is Unboxable by name,
// SpanCapRefusedCornerContainment); `grown` puts Box + Context into the key as a T3 / T4
// growth does. The re-read is a fresh T2 / T3 / T4 loop whose per-call counters decide the
// caps; the final record carries ONE history (stage 1 then the re-read, record-only:
// Growth.Steps / AttemptedSteps summed, StepReasons / Passes / FaceCrossingTilt.Widenings
// concatenated with the re-read's pass indices offset, the FaceRules pass counters and the
// threshold band hits summed; Growth.Reread = the re-read's own counters and first pass),
// so Growth explains Box from ClaimsBox as on a T3 / T4 cluster. Junction / endpoint
// windows are not candidates (OI-T5-JUNCTION-WINDOWS).
// Recorded only where it acted (SpatialSupport.CornerContainment, carrying the UNGROWN
// signature / key for the placement's fallback: a library without an entry matching the
// grown key places the ungrown key's model exactly as before T5, decision 960 R4), so
// every other record is unchanged.
constexpr double kSupportContinuationOverRadius = 2.0;
constexpr double kSupportPaddingOverRadius = 1.0;
constexpr double kSupportEndCoincidenceOverRadius = 1.0e-5;
constexpr double kSupportFaceSnapOverRadius = 1.0e-3;
constexpr double kSupportFaceClearanceOverRadius = 0.25;
constexpr double kSupportFaceGrowthStepOverRadius = 0.25;
constexpr int kSupportFaceGrowthMaxSteps = 12;
constexpr double kSupportSpanCapOverRadius = 16.0;
constexpr double kSupportFaceCrossingTiltBoundDegrees = 70.0;
constexpr double kSupportCornerContainmentBandOverRadius = 1.0;

// Validates a list of span-cap allowances (fail closed: a cap below
// kSupportSpanCapOverRadius never lowers the cap; two allowances within 2 x
// kClusterQuantumNearMatchMaxQuanta quanta are "two allowances one geometry") and
// normalises every ClaimsSignature's Type.
void ValidateSpanCapAllowances(std::vector<SpanCapAllowance> &allowances);

// The allowance a claims-only signature resolves (the nearest within
// kClusterQuantumNearMatchMaxQuanta quanta; ties by Label) with its quantum difference, or
// nullopt.
struct ResolvedSpanCapAllowance
{
  std::size_t index = 0;
  ClusterSignatureDifference difference;
};
std::optional<ResolvedSpanCapAllowance>
ResolveSpanCapAllowance(const nlohmann::json &claims_signature,
                        const std::vector<SpanCapAllowance> &allowances);

// The claims-derived support box [x0, y0, x1, y1] in units of R of a serialised cluster
// signature {"Portions", "Vertices"} in its frame (rule B2 above; the same numbers the
// Python builder reads), quantised on the signature grid. Shared by the identification and
// the two-language identity test. With `band_hits`, the number of box-rule threshold
// readings inside the knife-edge band (end coincidence, the 2R continuation at R).
std::array<double, 4> SupportBoxFromSignature(const nlohmann::json &signature,
                                              std::size_t *band_hits = nullptr);

// The chords of one serialised portion / context entry of a cluster signature (units of R
// in the signature frame): P = [x0, y0, x1, y1] and the chord's gap direction; an arc is
// chorded at the builder's step (ClusterArcChordStepDegrees /
// ClusterArcChordMaxLengthOverR).
struct SerializedPortionChord
{
  std::array<double, 4> P{};
  std::array<double, 2> gap{};
};
std::vector<SerializedPortionChord> ChordSerializedPortion(const nlohmann::json &portion);

// The chorded Context pieces of a contract-3 signature with their class (Chain = the
// coupon's own continuation chain, rule B3) and canonical conductor label; empty without a
// Context. The placement reads them for the vertex ownership (rule B4) and the A10 check
// extended to the context.
struct ContextPieceChord
{
  std::array<double, 4> P{};
  bool chain = false;
  int conductor = 0;
};
std::vector<ContextPieceChord> ContextPieceChords(const nlohmann::json &signature);

// The context digest of a contract-3 signature: sha256 of the serialised {"Box", "Context"}
// of the signature (empty when the signature carries no Box). A legacy-contract alias (USER
// decision 283) names a v3 key AND this digest, and the matching pass fails closed when the
// feature's digest differs from the alias's.
std::string SpatialSupportContextDigest(const nlohmann::json &signature);

// A context piece of the v3 signature: a portion (p0, p1, gap, conductor, interfaces, law,
// arc) with its ownership class.
struct SupportContextPiece
{
  SignaturePortion portion;
  bool chain = false;
};

// The support of one candidate frame (origin, x, y): the (possibly grown) box in units of
// R and the context pieces; nullopt when the frame's box is unboxable.
struct FrameSupport
{
  std::array<double, 4> box{};
  std::vector<SupportContextPiece> context;
};

// The v3 canonical signature: the lexicographically smallest serialisation of
// {Box, Context, Portions, Vertices} over the candidate frames of the claims (the frame
// candidates are the PORTION tangents and perpendiculars, both signs and handedness, as in
// CanonicalClusterSignature; the context cannot rotate the frame away from the claims),
// `support(origin, x, y)` giving the frame's box and context (nullopt = unboxable in that
// frame; frames reaching a box are preferred). Conductor labels: by first appearance over
// the sorted Portions THEN the sorted Context. nullopt when every frame is unboxable.
std::optional<CanonicalSignature> CanonicalClusterSignatureWithSupport(
    const std::vector<SignaturePortion> &portions,
    const std::vector<SignatureVertex> &vertices,
    const std::array<double, 3> &process_normal, double radius,
    const std::function<std::optional<FrameSupport>(
        const std::array<double, 3> &, const std::array<double, 3> &,
        const std::array<double, 3> &)> &support,
    const std::function<void(std::size_t, std::size_t)> &progress = {});

// Canonical signature of parallel edges over a common longitudinal interval: offsets / R
// from the lowest edge, gap side (+1 toward increasing offset), conductor labels by first
// appearance, interface types and law; minimal over the two lateral orientations (mirror).
struct TranslationalEdge
{
  double offset = 0.0;
  int gap_sign = 1;
  int conductor = 0;
  std::vector<std::string> interfaces;
  std::string boundary_law;
};

struct TranslationalSignature
{
  nlohmann::json signature;
  int chirality = 1;
};

TranslationalSignature CanonicalTranslationalSignature(std::vector<TranslationalEdge> edges,
                                                       double radius);

// Signature grids. Signature coordinates (portion endpoints / R, offsets / R, corner
// radii / R) come from bisections at analytic region boundaries and from chip-scale mesh
// coordinates whose roundoff is ~ulp(|p|) (1e-12 um at 10 mm); the grid must be far above
// that roundoff so that translated / rotated copies of one feature hash identically, and
// far below any resolution the response can depend on (the response varies on the scale R).
// 1e-6 R (2 pm at R = 2 um) satisfies both; angles use the same relative grid in degrees.
constexpr double kSignatureLengthQuantumOverRadius = 1.0e-6;
constexpr double kSignatureAngleQuantumDegrees = 1.0e-6;

// Straight-like bend threshold (decision 75; the curved-edge chain rule in the .cpp): a
// chain point whose windowed bend radius is at or above this multiple of R is a straight
// edge; below it a CurvedEdge. The curvature families' first-order (linear) rule applies at
// kappa = R / rho <= 1 / kStraightBendRadiusOverRadius (recorded as
// StraightBendRadiusOverR).
constexpr double kStraightBendRadiusOverRadius = 10.0;

// Corner / junction signatures (without "Type"), shared by device features and library
// models so that one canonicalisation produces both keys.
nlohmann::json CanonicalCornerSignature(const std::vector<std::string> &interfaces,
                                        const std::string &boundary_law,
                                        double angle_degrees, double corner_radius_over_R);
// Junction arms in angular order: consecutive angle differences and the conductor of every
// arm (labelled by first appearance in the canonical order; all arms one conductor when
// arm_conductors is empty, the library-model convention). The canonical cyclic order starts
// at arm first_arm (index into the angular order given) and proceeds counterclockwise about
// the process normal unless reversed (the mirror orientation); it defines the junction's
// frame (x = the first arm, y = +-(n x x)) shared by the device feature and the library
// model.
struct JunctionCanonicalOrder
{
  std::size_t first_arm = 0;
  bool reversed = false;
};

nlohmann::json CanonicalJunctionSignature(const std::vector<std::string> &interfaces,
                                          const std::string &boundary_law,
                                          std::vector<double> arm_angles_degrees,
                                          std::vector<int> arm_conductors = {},
                                          JunctionCanonicalOrder *order = nullptr);

// Feature signature key and hash shared by device features and library models.
std::pair<std::string, std::string> SignatureKeyAndHash(nlohmann::json signature,
                                                        const std::string &type);

// Distance (units of R) from a point q of the canonical frame to a serialised cluster
// signature portion (`Signature.Portions[i]` / `Context[i]`): a straight portion is the
// segment P; an arc portion the arc from P[0] through the midpoint Arc[2..3] to P[1] on the
// circle about Arc[0..1] (a closed circle when the ends coincide). Shared by the library
// load (VerifySpatialEdgesInSignatureFrame: every model Edge lies on one portion) and the
// mirror-formed contract (MergeMirrorIdentification: every world portion of an unmerged
// configuration lies on one portion), so both sides read one geometry.
double DistanceToSerializedPortion(const nlohmann::json &portion,
                                   const std::array<double, 2> &q);

// The length (units of R) of a serialised cluster signature portion: a straight portion its
// chord |P[2..3] - P[0..1]|, an arc portion its arc length on the serialised circle (the
// |sweep| from P[0..1] to P[2..3] through the midpoint Arc[2..3] about Arc[0..1], times the
// radius |P[0..1] - Arc[0..1]|; 2 pi r for a closed circle) - the consumer's
// `signature_portion_lengths_over_R` reading (decision 585: ONE definition of the
// mirror-formed contract's RealLengthOverR / ImageLengthOverR, the serialised geometry's).
double SerializedPortionLengthOverR(const nlohmann::json &portion);

// The handedness of a feature frame: +1 when Axes[2] = Axes[0] x Axes[1], -1 when Axes[2] =
// -(Axes[0] x Axes[1]) (the canonical cluster frame is {x, y, n} with n the process normal
// for both handedness values). Equal to IdentifiedFeature::chirality for a chiral key; a
// mirror-symmetric key (chirality 0: both handedness values reach the minimal
// serialisation) records the first minimal frame, whose handedness this reads (the
// mirror-formed contract's Frame.Chirality, CONTRACT.md v3).
int FrameHandedness(const std::array<std::array<double, 3>, 3> &axes);

// The manifest form of a feature frame, exactly as Features[].Frame is written: Origin in
// the manifest's length units (`length_scale` x the identification's units) snapped to the
// 1e-10 R step of IdentificationResult::ToJson, Axes rounded to 1e-12.
nlohmann::json FrameToJson(const std::array<double, 3> &origin,
                           const std::array<std::array<double, 3>, 3> &axes, double radius,
                           double length_scale);

// Parameter tolerance of the signature contract (decision 85(1)). Every continuous
// parameter of a signature is an exact geometric reading where the geometry allows one
// (parallel straight runs, concentric fitted arcs, arm directions) and a chord reading with
// the recorded discretisation ambiguity otherwise; two signatures whose TOPOLOGY (the
// signature with every continuous parameter removed) is equal and whose parameters agree
// within these tolerances describe one design cross-section: the library groups such
// feature instances into ONE coupon at a representative value and the matcher accepts a
// model within the tolerance, the nearest one (order independent; ties by model name).
// Lengths (offsets, separations, radii in units of R): 1e-3 R — far above the chord
// ambiguity w (1 / cos(turn / 2) - 1) of sub-2-degree polyline joints (< 1e-4 R at 4R) and
// the signature grid (1e-6 R), far below any separation difference the response resolves
// (sensitivity O(1) per R: 1e-3 of the pair correction). Angles (corner, junction arms):
// 1e-2 deg (a displacement of 1.7e-4 R at distance R — below the length tolerance; the
// angles come from straight arm directions and are exact).
constexpr double kSignatureParameterToleranceOverRadius = 1.0e-3;
constexpr double kSignatureAngleToleranceDegrees = 1.0e-2;
// The GDS scatter band (identification fix round DESIGN section 4, decisions 1062 / 1075):
// the corpus's database unit / fracturing grid is 1-5 nm, so a strip or gap width read on
// one design scatters by several nm around its drawn value (DESIGN-C t6_2: two 2.95-um
// strips 6.6 nm apart). (i) A translational feature (SameConductorStrip / SameConductorGap
// / DifferentConductorGap) with no model within the signature tolerance matches the
// nearest model of its topology whose separation lies within max(the model's
// SeparationTolerance, kGdsScatterOverRadius x R): status NearMatched, the deviation
// recorded (Exact keeps precedence; a match-time rule: keys and hashes unchanged). (ii) An
// isolated-edge-class remainder (IsolatedEdge / CurvedEdge stretch) shorter than
// kRemainderAbsorptionOverRadius x R is absorbed into its neighbouring claim by the sliver
// rule (decision 222) where every other stretch keeps the signature tolerance; remainders
// between this bar and R stay features. (Decision 1077 Q1 (B): this round the remainders
// below the bar are RECORDED only — Diagnostics.RemainderBelowBar — and nothing is
// absorbed; kRemainderAbsorptionOverRadius is the record's bar.)
constexpr double kGdsScatterOverRadius = 5.0e-3;
constexpr double kRemainderAbsorptionOverRadius = kGdsScatterOverRadius;
// Arc rule (USER decisions 117(4) and 121 / 122, 2026-09-28 — the CONCYCLICITY form): a run
// of at least three consecutive joints of the perimeter path turning the same way (at most
// 180 deg in total) is ONE arc iff its vertices lie on one circle within
// kArcFitToleranceOverRadius x R (the signature parameter tolerance) AND every joint turns
// less than kArcMaxJointTurnDegrees, bends (radius >= R) and rounded corners (radius < R)
// alike, whatever the chord sagitta. The joint-turn cap keeps regular polygons corners (a
// square turns 90 deg per joint, a hexagon 60; an octagon at 45 deg per joint is a circle
// at the resolution of the correction) while a coarsely meshed design curve (the transmon's
// 19.4 R CPW bends at 11-16 deg per chord, sagitta 0.09-0.17 R) is the curve it discretises
// — "we do not want to artificially classify curves as corners". The largest chord sagitta
// rho (1 - cos(central angle / 2)) is RECORDED per arc (Arcs[].MaxChordSagittaOverR) and
// compared with kArcSagittaOverRadius x R = the geometric resolution of the correction
// (kJointNoiseSagittaOverRadius, metaledge.hpp): arcs above it are listed in the manifest's
// MeshCoarsenessWarning (count, length, worst) as a mesh-coarseness DIAGNOSTIC, not a
// membership test (the sagitta form of decision 117(4) made chord sagitta > 0.05 R a
// non-arc and read those bends as 387 corners of 164-175 deg). Recorded as
// Conventions.ArcFitToleranceOverR / ArcMaxJointTurnDegrees / SagittaOverR.
constexpr double kArcFitToleranceOverRadius = kSignatureParameterToleranceOverRadius;
constexpr double kArcMaxJointTurnDegrees = 50.0;
// The CornerArmOnArc record's joint reading (decision 1081): an arm's far vertex turning
// less than this is a joint of the chorded arc, else a polygon corner (the coarse-polygon
// arcs the fitter accepts up to kArcMaxJointTurnDegrees); the legacy corner turn class.
constexpr double kCornerArmOnArcJointTurnDegrees = 30.0;
constexpr double kArcSagittaOverRadius = kJointNoiseSagittaOverRadius;

struct SignatureParameters
{
  // The signature with every continuous parameter replaced by null (serialised): equal for
  // every instance of one design topology.
  std::string topology_key;
  std::vector<double> lengths_over_R;  // in the traversal order of the signature
  std::vector<double> angles_degrees;
  // SpatialEdgeCluster only (the quantum near-match below): the JSON path of every
  // parameter, parallel to lengths_over_R then angles_degrees.
  std::vector<std::string> length_paths;
  std::vector<std::string> angle_paths;
};

// Splits a canonical signature into its topology key and its continuous parameters. A
// SpatialEdgeCluster signature (a whole plan-view geometry in a canonical frame; block (b)
// DESIGN section 4, decision 303) has its topology key = the signature with every number of
// Portions[].P / Arc / Gap, Context[].P / Arc / Gap, Box and Vertices[].P / TurnDegrees
// replaced by null (entry ORDER preserved) and those numbers as its parameters in traversal
// order: lengths (units of R; the Gap components and the Box included: all quantised on the
// 1e-6 R grid) and angles (TurnDegrees, 1e-6 deg).
SignatureParameters SplitSignatureParameters(const nlohmann::json &signature);

// Quantum near-match of SpatialEdgeCluster keys (DESIGN section 4; decision 303 ruling: max
// quanta 4). Two cluster signatures of one topology key whose numbers agree within
// kClusterQuantumNearMatchMaxQuanta signature quanta (1e-6 R / 1e-6 deg) describe ONE
// geometry at the resolution of the grid: the same design cell at different chip positions
// rounds a few coordinates differently by sub-quantum float noise (the three stage-2
// loop-end keys differ by exactly one quantum in 8-17 of 290 numbers; the nearest real
// near-key is
// >= 2,000 quanta away). SignatureDeviation of two clusters = max |delta| / ((k + 1/2) q)
// (<= 1 matches: the half-quantum inclusive rule below); a permuted entry order is a
// different topology key (Missing: the residual knife-edge, recorded). Library models
// within 2 k (+ 1/2) quanta of each other are refused at load ("two models one geometry"),
// so no feature can be within k quanta of two models.
constexpr int kClusterQuantumNearMatchMaxQuanta = 4;

// Decision 287 (b) / 288 (2) half-quantum INCLUSIVE reading of every quantum threshold
// (decision 317 MINOR-1): an on-grid difference of k quanta computes to k +- 1e-9 in
// floating point, so a threshold at exactly k would refuse a 4-quantum difference read as
// 4.0000000006. A feature matches a model iff max |delta| <= k + 1/2 quanta; two models (or
// two span-cap allowances) are one geometry iff max |delta| <= 2 k + 1/2.
constexpr double kClusterQuantumInclusiveMargin = 0.5;

inline bool WithinClusterQuantumNearMatch(double max_delta_quanta)
{
  return max_delta_quanta <=
         kClusterQuantumNearMatchMaxQuanta + kClusterQuantumInclusiveMargin;
}

inline bool ClusterQuantumDuplicate(double max_delta_quanta)
{
  return max_delta_quanta <=
         2 * kClusterQuantumNearMatchMaxQuanta + kClusterQuantumInclusiveMargin;
}

// The quantum difference of two cluster signatures of one topology key: the largest
// |delta| in quanta over the parameters and the paths of every differing number; nullopt
// when the topology keys differ. (ClusterSignatureDifference is declared with the
// span-cap allowances above.) An ARC entry's two centre numbers (Portions[].Arc[0..1],
// Context[].Arc[0..1]) contribute the GEOMETRIC DEVIATION of the two circles over the piece
// (the larger of the two radial deviations, in quanta) in place of their raw differences
// (decision 904, DESIGN AMENDMENT 3 A3.1): the fitted centre of a near-straight arc moves
// by hundreds of quanta under the 1e-14 relative coordinate round trip of a saved mesh
// while the chord ends and the arc midpoint (mesh points on the arc, quantum-compared as
// every other number) stay on the grid. Two equal entries read 0; the key text is
// untouched.
std::optional<ClusterSignatureDifference>
ClusterSignatureQuantumDifference(const nlohmann::json &a, const nlohmann::json &b);

// The Context verification of a placed contract-3 model against the matched feature
// (decision 904, A3.1): the two Context arrays are EQUAL (exact, the bitwise path) or agree
// within the cluster quantum near-match of the Context arrays alone (one topology, every
// number within kClusterQuantumNearMatchMaxQuanta + 1/2 quanta, arc centres by their
// geometric deviation); anything else does not agree (fail closed).
struct ClusterContextAgreement
{
  bool agrees = false;
  bool exact = false;
  double max_delta_quanta = 0.0;
  std::vector<std::string> differing_paths;
};
ClusterContextAgreement CompareClusterContexts(const nlohmann::json &model_context,
                                               const nlohmann::json &feature_context);

// F-B2 (identification fix round DESIGN section 5 / A.4 / A.5 (b); decisions 1059 / 1079):
// the GEOMETRIC near-match of a Missing SpatialEdgeCluster key to a library model, a
// match-time rule (hash-time canonicalisation unchanged). The claims-only signatures (the
// signature without Context: Portions, Box, Vertices, EdgeCount, labels) share one topology
// key and their numbers agree within kGeometricNearMatchClaimsOverRadius (arc centres by
// the radial deviation, gap directions by the cosine, angles by
// kGeometricNearMatchAngleDegrees); the Contexts agree as SETS: equal entry counts per type
// ({Chain, Conductor, GapRadial, Interfaces, Law, straight / Arc}) and a one-to-one
// assignment of minimum total deviation whose every pair lies within
// kGeometricNearMatchContextOverRadius (gap cosines within kGeometricNearMatchGapCosine);
// Permuted = that assignment is not the identity. Exact keeps precedence; among several
// models the smallest claims deviation. Basis (A.4 (b) / (c)): on the in-library pairs of
// v3-j inside the band the within-R correction differs by <= 0.85 % (clusters) / 0.99 %
// (clusters of parallel edges) per interface Type against the 2 % bar; the quantum
// near-match (4 quanta) stays the float-noise absorber underneath.
constexpr double kGeometricNearMatchClaimsOverRadius = 1.0e-2;
constexpr double kGeometricNearMatchContextOverRadius = 1.0e-1;
constexpr double kGeometricNearMatchAngleDegrees = 0.1;
constexpr double kGeometricNearMatchGapCosine = 2.0e-2;
struct ClusterGeometricNearMatch
{
  bool in_band = false;  // false: another topology / counts, or a number beyond the band
  double claims_deviation_over_R = 0.0;   // the largest claims-side length deviation
  double claims_gap_cosine = 0.0;         // the largest claims-side gap cosine deviation
  double claims_angle_degrees = 0.0;      // the largest claims-side angle deviation
  double context_deviation_over_R = 0.0;  // the largest assigned context length deviation
  double context_gap_cosine = 0.0;        // the largest assigned context gap cosine
  bool context_permuted = false;
};
ClusterGeometricNearMatch ClusterGeometricNearDifference(const nlohmann::json &feature,
                                                         const nlohmann::json &model);

// The Match.QuantumNearMatch record of a feature matched to a model within the quantum
// near-match (null for an exact-hash match): {ModelKey, FeatureKey, MaxDeltaQuanta,
// DifferingNumbers {Count, Paths}, Rule}.
nlohmann::json QuantumNearMatchRecord(const std::string &model_key,
                                      const std::string &feature_key,
                                      const ClusterSignatureDifference &difference);

// Mirror image of a translational signature (an `Edges` list): the edge order reversed,
// gap sides negated, offsets taken from the top edge, conductors relabelled by first
// appearance; any other signature is returned unchanged. Two instances of one asymmetric
// stack can canonicalise to opposite orientations when their offsets differ by less than
// the tolerance, so a tolerance comparison tries both orientations.
nlohmann::json MirrorTranslationalSignature(const nlohmann::json &signature);

// Normalised deviation of two signatures of one type: the maximum over the parameters of
// |difference| / tolerance (both orientations of a translational signature; the smaller;
// a SpatialEdgeCluster: |difference| / ((kClusterQuantumNearMatchMaxQuanta + 1/2) x
// quantum), the half-quantum inclusive rule), or
// nullopt when the topology keys differ. Within tolerance iff the value is <= 1.
std::optional<double> SignatureDeviation(const nlohmann::json &a, const nlohmann::json &b);

// The signature with its continuous parameters replaced, in the traversal order of
// SplitSignatureParameters (rounded to the signature grids). A SpatialEdgeCluster is
// returned unchanged (the representative of a near-matching group is its lexicographically
// smallest member, never a midpoint: the group is one geometry at the grid).
nlohmann::json SubstituteSignatureParameters(const nlohmann::json &signature,
                                             const std::vector<double> &lengths_over_R,
                                             const std::vector<double> &angles_degrees);

// Representative of a set of signature instances of one topology (the library's coupon,
// decision 85(1)): the parameters of every instance in the orientation nearest to the
// lexicographically smallest instance, each parameter the midpoint of its range over the
// set, substituted into that smallest instance — a function of the set alone. With
// single-linkage grouping at the tolerance the representative lies within the tolerance
// of every member whenever the group's parameter range is within twice the tolerance (the
// range is reported by the caller).
nlohmann::json RepresentativeSignature(const std::vector<nlohmann::json> &signatures);

std::string Sha256Hex(const std::string &text);

// The magnitude (radians, in [0, pi]) of the turn between two unit tangents, the turn of a
// joint between two runs of a chain (decision 2286): atan2(|a x b|, a . b), well
// conditioned for every angle (the arc-cosine of the dot product alone reads
// 1.49e-8 sqrt(k) rad for collinear tangents that differ by k units in the last place). The
// operands are taken in a fixed order, so the result does not depend on which tangent comes
// first. Exposed for the unit tests.
double JointTurnMagnitude(const std::array<double, 3> &a, const std::array<double, 3> &b);

}  // namespace palace

#endif  // PALACE_MODELS_SURFACE_RESPONSE_IDENTIFICATION_HPP
