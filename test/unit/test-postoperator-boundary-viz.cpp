// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>
#include <mfem.hpp>
#include <mfem/general/binaryio.hpp>
#ifdef MFEM_USE_ZLIB
#include <zlib.h>
#endif
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "fem/boundary_physical_trace.hpp"
#include "fem/coefficient.hpp"
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "fem/mesh.hpp"
#include "fixtures.hpp"
#include "linalg/vector.hpp"
#include "models/curlcurloperator.hpp"
#include "models/postoperator.hpp"
#include "models/spaceoperator.hpp"
#include "utils/ceedparaviewdatacollection.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/labels.hpp"
#include "utils/permittivitymodel.hpp"
#include "utils/units.hpp"

namespace palace
{

namespace
{

namespace fs = std::filesystem;

std::unique_ptr<mfem::Mesh> MakeSmallTetInterfaceSerialMesh()
{
  // 2 x 2 x 2 cubes split into tetrahedra: small enough for a unit test, but it has
  // exterior boundaries, an interior material interface, and enough face orientations to
  // exercise boundary-normal conventions through PostOperator's boundary ParaView output.
  auto smesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON));
  for (int e = 0; e < smesh->GetNE(); e++)
  {
    mfem::Vector center(3);
    smesh->GetElementCenter(e, center);
    smesh->SetAttribute(e, (center(2) < 0.5) ? 1 : 2);
  }

  // Add boundary elements on the interior material interface z = 0.5. The public
  // PostOperator output path should preserve the legacy one-sided exterior and two-sided
  // interior boundary semantics when its internals are replaced by libCEED kernels.
  for (int f = 0; f < smesh->GetNumFaces(); f++)
  {
    int e1, e2;
    smesh->GetFaceElements(f, &e1, &e2);
    if (e1 >= 0 && e2 >= 0 && smesh->GetAttribute(e1) != smesh->GetAttribute(e2))
    {
      auto *face_elem = smesh->GetFace(f)->Duplicate(smesh.get());
      face_elem->SetAttribute(7);
      smesh->AddBdrElement(face_elem);
    }
  }
  smesh->FinalizeTopology();
  smesh->Finalize();
  smesh->SetAttributes();
  smesh->EnsureNodes();
  return smesh;
}

std::unique_ptr<mfem::Mesh> MakeSmallTriInterfaceSerialMesh()
{
  // 2D companion to MakeSmallTetInterfaceSerialMesh. It has exterior boundaries and an
  // interior material interface so boundary point fields exercise line-boundary kernels,
  // scalar out-of-plane B, and two-sided averaging through the public PostOperator path.
  auto smesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian2D(3, 2, mfem::Element::TRIANGLE, false, 1.0, 1.0));
  for (int e = 0; e < smesh->GetNE(); e++)
  {
    mfem::Vector center(2);
    smesh->GetElementCenter(e, center);
    smesh->SetAttribute(e, (center(1) < 0.5) ? 1 : 2);
  }

  for (int f = 0; f < smesh->GetNumFaces(); f++)
  {
    int e1, e2;
    smesh->GetFaceElements(f, &e1, &e2);
    if (e1 >= 0 && e2 >= 0 && smesh->GetAttribute(e1) != smesh->GetAttribute(e2))
    {
      auto *face_elem = smesh->GetFace(f)->Duplicate(smesh.get());
      face_elem->SetAttribute(7);
      smesh->AddBdrElement(face_elem);
    }
  }
  smesh->FinalizeTopology();
  smesh->Finalize();
  smesh->SetAttributes();
  smesh->EnsureNodes();
  return smesh;
}

std::vector<config::MaterialData> MakeTwoMaterials()
{
  config::MaterialData lower, upper;
  lower.attributes = {1};
  upper.attributes = {2};

  // Diagonal anisotropy and different values on each side exercise component ordering and
  // material lookup, not just identity/isotropic paths.
  lower.epsilon_r.s = {1.1, 1.2, 1.3};
  lower.mu_r.s = {0.9, 1.0, 1.1};
  upper.epsilon_r.s = {11.7, 3.1, 2.4};
  upper.mu_r.s = {1.4, 1.8, 2.2};
  // Different (and anisotropic) loss tangents on the two sides: the surface charge of a
  // complex field uses the complex permittivity ε_r (1 - i tan δ), so both the Im{ε} cross
  // terms and the interface jump between materials of different loss are exercised.
  lower.tandelta.s = {0.05, 0.05, 0.05};
  upper.tandelta.s = {0.2, 0.1, 0.3};

  return {lower, upper};
}

void ProjectTestFields3D(GridFunction &E, GridFunction &B)
{
  mfem::VectorFunctionCoefficient er(3,
                                     [](const mfem::Vector &x, mfem::Vector &v)
                                     {
                                       v(0) = std::sin(1.3 * x(1)) + x(2) * x(2) + 0.2;
                                       v(1) = std::cos(0.7 * x(2)) + 0.4 * x(0);
                                       v(2) = x(0) * x(1) - 0.3 * x(2) + 1.0;
                                     });
  mfem::VectorFunctionCoefficient ei(3,
                                     [](const mfem::Vector &x, mfem::Vector &v)
                                     {
                                       v(0) = x(1) * x(2) - 0.5;
                                       v(1) = std::sin(x(0)) - 0.25 * x(2);
                                       v(2) = std::cos(1.1 * x(1)) + x(0) * x(0);
                                     });
  mfem::VectorFunctionCoefficient br(3,
                                     [](const mfem::Vector &x, mfem::Vector &v)
                                     {
                                       v(0) = x(1) - 0.3 * x(2) + 0.4;
                                       v(1) = std::sin(0.9 * x(2)) + 0.5;
                                       v(2) = std::cos(x(0)) - x(1) * x(2);
                                     });
  mfem::VectorFunctionCoefficient bi(3,
                                     [](const mfem::Vector &x, mfem::Vector &v)
                                     {
                                       v(0) = std::cos(x(2)) - 0.2;
                                       v(1) = x(0) * x(2) + 0.1;
                                       v(2) = std::sin(x(1)) - 0.4 * x(0);
                                     });

  E.Real().ProjectCoefficient(er);
  E.Imag().ProjectCoefficient(ei);
  B.Real().ProjectCoefficient(br);
  B.Imag().ProjectCoefficient(bi);

  E.Real().ExchangeFaceNbrData();
  E.Imag().ExchangeFaceNbrData();
  B.Real().ExchangeFaceNbrData();
  B.Imag().ExchangeFaceNbrData();
}

void ProjectTestFields2D(GridFunction &E, GridFunction &B)
{
  mfem::VectorFunctionCoefficient er(2,
                                     [](const mfem::Vector &x, mfem::Vector &v)
                                     {
                                       v(0) = std::sin(1.7 * x(1)) + 0.25 * x(0) + 0.1;
                                       v(1) = std::cos(0.8 * x(0)) - 0.35 * x(1) + 0.2;
                                     });
  mfem::VectorFunctionCoefficient ei(2,
                                     [](const mfem::Vector &x, mfem::Vector &v)
                                     {
                                       v(0) = x(0) * x(1) - 0.15;
                                       v(1) = std::sin(0.9 * x(0)) + 0.4 * x(1);
                                     });
  mfem::FunctionCoefficient br([](const mfem::Vector &x)
                               { return std::cos(1.1 * x(0)) + 0.3 * x(1) + 0.5; });
  mfem::FunctionCoefficient bi([](const mfem::Vector &x)
                               { return std::sin(1.4 * x(1)) - 0.2 * x(0) + 0.25; });

  E.Real().ProjectCoefficient(er);
  E.Imag().ProjectCoefficient(ei);
  B.Real().ProjectCoefficient(br);
  B.Imag().ProjectCoefficient(bi);

  E.Real().ExchangeFaceNbrData();
  E.Imag().ExchangeFaceNbrData();
  B.Real().ExchangeFaceNbrData();
  B.Imag().ExchangeFaceNbrData();
}

void GetTrueDofs(const GridFunction &gf, ComplexVector &x)
{
  gf.Real().GetTrueDofs(x.Real());
  gf.Imag().GetTrueDofs(x.Imag());
}

void DimensionalizeForPostOperatorOutput(const Units &units, GridFunction &E,
                                         GridFunction &B)
{
  // Reproduce the temporary mesh and field scaling performed by WriteParaviewFields so
  // legacy coefficient references and emitted Points are compared in input coordinates.
  // That the mesh scaling preserves the physical field values is checked separately by
  // "Dimensional field output".
  auto &mesh = *E.ParFESpace()->GetParMesh();
  const double L = units.GetMeshLengthRelativeScale();
  mesh::DimensionalizeMesh(mesh, L);
  ScaleGridFunctions(L, {&E, &B});
  units.DimensionalizeInPlace<Units::ValueType::FIELD_E>(E);
  units.DimensionalizeInPlace<Units::ValueType::FIELD_B>(B);
}

struct ErrorStats
{
  long long count = 0;
  double max_abs = 0.0;
  double max_scaled = 0.0;
  double sum_sq = 0.0;

  void Add(double val, double ref, double rtol, double atol)
  {
    const double err = std::abs(val - ref);
    const double denom = atol + rtol * std::max(std::abs(val), std::abs(ref));
    max_abs = std::max(max_abs, err);
    max_scaled = std::max(max_scaled, err / denom);
    sum_sq += err * err;
    count++;
  }

  double Rms() const
  {
    return count ? std::sqrt(sum_sq / static_cast<double>(count)) : 0.0;
  }
};

void CheckStats(const std::string &name, const ErrorStats &stats)
{
  // Some processes can have no elements to compare, for example boundary elements.
  long long count = stats.count;
  Mpi::GlobalSum(1, &count, Mpi::World());
  INFO("field = " << name);
  INFO("count = " << stats.count);
  INFO("max_abs = " << stats.max_abs);
  INFO("max_scaled = " << stats.max_scaled);
  INFO("rms = " << stats.Rms());
  CHECK(count > 0);
  CHECK(stats.max_scaled <= 1.0);
}

std::string ReadFile(const fs::path &path)
{
  std::ifstream in(path, std::ios::binary);
  REQUIRE(in.good());
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

std::string RemoveWhitespace(std::string_view text)
{
  std::string out;
  out.reserve(text.size());
  for (char c : text)
  {
    if (!std::isspace(static_cast<unsigned char>(c)))
    {
      out.push_back(c);
    }
  }
  return out;
}

std::vector<char> DecodeBase64(std::string_view encoded)
{
  std::vector<char> decoded;
  const auto clean = RemoveWhitespace(encoded);
  mfem::bin_io::DecodeBase64(clean.c_str(), clean.size(), decoded);
  return decoded;
}

template <typename T>
T ReadLittleEndian(const char *bytes)
{
  T value;
  std::memcpy(&value, bytes, sizeof(T));
  return value;
}

std::vector<char> DecodeVtkBinaryPayload(std::string_view encoded, bool compressed)
{
  const auto clean = RemoveWhitespace(encoded);
  if (!compressed)
  {
    const auto decoded = DecodeBase64(clean);
    REQUIRE(decoded.size() >= sizeof(std::uint32_t));
    const auto nbytes = ReadLittleEndian<std::uint32_t>(decoded.data());
    REQUIRE(decoded.size() >= sizeof(std::uint32_t) + nbytes);
    return {decoded.begin() + sizeof(std::uint32_t),
            decoded.begin() + sizeof(std::uint32_t) + nbytes};
  }

  // MFEM writes one compressed VTK block with a 4 * uint32 header encoded separately
  // from the zlib payload: [num_blocks=1, uncompressed_size, partial_size=0,
  // compressed_size]. Decode the two base64 chunks independently because the header chunk
  // carries its own padding.
  constexpr std::size_t header_bytes = 4 * sizeof(std::uint32_t);
  const auto header_chars = mfem::bin_io::NumBase64Chars(header_bytes);
  REQUIRE(clean.size() >= header_chars);
  const auto header = DecodeBase64(std::string_view(clean).substr(0, header_chars));
  REQUIRE(header.size() == header_bytes);
  const auto num_blocks = ReadLittleEndian<std::uint32_t>(header.data());
  const auto uncompressed_size = ReadLittleEndian<std::uint32_t>(header.data() + 4);
  const auto partial_size = ReadLittleEndian<std::uint32_t>(header.data() + 8);
  const auto compressed_size = ReadLittleEndian<std::uint32_t>(header.data() + 12);
  REQUIRE(num_blocks == 1);
  REQUIRE(partial_size == 0);

  const auto compressed_payload =
      DecodeBase64(std::string_view(clean).substr(header_chars));
  REQUIRE(compressed_payload.size() >= compressed_size);
  std::vector<char> uncompressed(uncompressed_size);
#ifdef MFEM_USE_ZLIB
  uLongf dest_len = uncompressed_size;
  const int zret = uncompress(reinterpret_cast<Bytef *>(uncompressed.data()), &dest_len,
                              reinterpret_cast<const Bytef *>(compressed_payload.data()),
                              compressed_size);
  REQUIRE(zret == Z_OK);
  REQUIRE(dest_len == uncompressed_size);
#else
  MFEM_ABORT("Cannot decode compressed VTK output without zlib support!");
#endif
  return uncompressed;
}

std::string_view ExtractDataArrayTag(std::string_view xml, const std::string &name)
{
  const std::string needle = "Name=\"" + name + "\"";
  const auto name_pos = xml.find(needle);
  REQUIRE(name_pos != std::string_view::npos);
  const auto tag_begin = xml.rfind("<DataArray", name_pos);
  REQUIRE(tag_begin != std::string_view::npos);
  const auto tag_end = xml.find('>', name_pos);
  REQUIRE(tag_end != std::string_view::npos);
  return xml.substr(tag_begin, tag_end - tag_begin + 1);
}

std::string_view ExtractDataArrayPayload(std::string_view xml, const std::string &name)
{
  const std::string needle = "Name=\"" + name + "\"";
  const auto name_pos = xml.find(needle);
  REQUIRE(name_pos != std::string_view::npos);
  const auto tag_end = xml.find('>', name_pos);
  REQUIRE(tag_end != std::string_view::npos);
  const auto close = xml.find("</DataArray>", tag_end);
  REQUIRE(close != std::string_view::npos);
  return xml.substr(tag_end + 1, close - tag_end - 1);
}

std::uint64_t ExtractUnsignedAttribute(std::string_view tag, std::string_view attr)
{
  const std::string needle = std::string(attr) + "=\"";
  const auto begin = tag.find(needle);
  REQUIRE(begin != std::string_view::npos);
  const auto value_begin = begin + needle.size();
  const auto value_end = tag.find('"', value_begin);
  REQUIRE(value_end != std::string_view::npos);
  return std::stoull(std::string(tag.substr(value_begin, value_end - value_begin)));
}

std::vector<char> ExtractAppendedDataArrayPayload(std::string_view xml,
                                                  std::string_view tag)
{
  REQUIRE(tag.find("format=\"appended\"") != std::string_view::npos);
  const auto offset = ExtractUnsignedAttribute(tag, "offset");
  const auto appended_begin = xml.find("<AppendedData");
  REQUIRE(appended_begin != std::string_view::npos);
  const auto underscore = xml.find('_', appended_begin);
  REQUIRE(underscore != std::string_view::npos);
  const auto data_begin = underscore + 1 + offset;
  REQUIRE(data_begin + sizeof(std::uint32_t) <= xml.size());
  const auto nbytes = ReadLittleEndian<std::uint32_t>(xml.data() + data_begin);
  const auto payload_begin = data_begin + sizeof(std::uint32_t);
  REQUIRE(payload_begin + nbytes <= xml.size());
  return {xml.begin() + static_cast<std::ptrdiff_t>(payload_begin),
          xml.begin() + static_cast<std::ptrdiff_t>(payload_begin + nbytes)};
}

bool VtuUsesCompression(std::string_view xml)
{
  return xml.find("compressor=\"vtkZLibDataCompressor\"") != std::string_view::npos;
}

std::vector<char> ReadDataArrayBytes(std::string_view xml, const std::string &name)
{
  const auto tag = ExtractDataArrayTag(xml, name);
  if (tag.find("format=\"appended\"") != std::string_view::npos)
  {
    return ExtractAppendedDataArrayPayload(xml, tag);
  }
  return DecodeVtkBinaryPayload(ExtractDataArrayPayload(xml, name),
                                VtuUsesCompression(xml));
}

std::vector<double> DecodeFloatDataArray(std::string_view tag,
                                         const std::vector<char> &bytes)
{
  std::vector<double> values;
  if (tag.find("type=\"Float32\"") != std::string_view::npos)
  {
    REQUIRE(bytes.size() % sizeof(float) == 0);
    values.resize(bytes.size() / sizeof(float));
    for (std::size_t i = 0; i < values.size(); i++)
    {
      values[i] = ReadLittleEndian<float>(bytes.data() + i * sizeof(float));
    }
  }
  else
  {
    REQUIRE(tag.find("type=\"Float64\"") != std::string_view::npos);
    REQUIRE(bytes.size() % sizeof(double) == 0);
    values.resize(bytes.size() / sizeof(double));
    for (std::size_t i = 0; i < values.size(); i++)
    {
      values[i] = ReadLittleEndian<double>(bytes.data() + i * sizeof(double));
    }
  }
  return values;
}

std::vector<double> ReadFloatDataArray(std::string_view xml, const std::string &name)
{
  const auto tag = ExtractDataArrayTag(xml, name);
  return DecodeFloatDataArray(tag, ReadDataArrayBytes(xml, name));
}

std::vector<double> ReadPointsDataArray(std::string_view xml)
{
  const auto points_begin = xml.find("<Points>");
  REQUIRE(points_begin != std::string_view::npos);
  const auto tag_begin = xml.find("<DataArray", points_begin);
  REQUIRE(tag_begin != std::string_view::npos);
  const auto tag_end = xml.find('>', tag_begin);
  REQUIRE(tag_end != std::string_view::npos);
  const auto close = xml.find("</DataArray>", tag_end);
  REQUIRE(close != std::string_view::npos);
  const auto tag = xml.substr(tag_begin, tag_end - tag_begin + 1);
  REQUIRE(tag.find("format=\"appended\"") == std::string_view::npos);
  const auto payload = xml.substr(tag_end + 1, close - tag_end - 1);
  return DecodeFloatDataArray(tag,
                              DecodeVtkBinaryPayload(payload, VtuUsesCompression(xml)));
}

std::vector<int> ReadIntDataArray(std::string_view xml, const std::string &name)
{
  const auto bytes = ReadDataArrayBytes(xml, name);
  REQUIRE(bytes.size() % sizeof(std::int32_t) == 0);
  std::vector<int> values(bytes.size() / sizeof(std::int32_t));
  for (std::size_t i = 0; i < values.size(); i++)
  {
    values[i] = ReadLittleEndian<std::int32_t>(bytes.data() + i * sizeof(std::int32_t));
  }
  return values;
}

int CountBoundaryVisualizationPoints(const mfem::ParMesh &pmesh, int lod)
{
  int count = 0;
  for (int i = 0; i < pmesh.GetNBE(); i++)
  {
    const auto &RefG =
        *mfem::GlobGeometryRefiner.Refine(pmesh.GetBdrElementBaseGeometry(i), lod, 1);
    count += RefG.RefPts.GetNPoints();
  }
  return count;
}

int CountDomainVisualizationPoints(const mfem::ParMesh &pmesh, int lod)
{
  int count = 0;
  for (int i = 0; i < pmesh.GetNE(); i++)
  {
    const auto &RefG =
        *mfem::GlobGeometryRefiner.Refine(pmesh.GetElementBaseGeometry(i), lod, 1);
    count += RefG.RefPts.GetNPoints();
  }
  return count;
}

ErrorStats CompareMeshPoints(const std::vector<double> &values, mfem::ParMesh &pmesh,
                             int lod, bool boundary, double rtol, double atol)
{
  ErrorStats stats;
  int idx = 0;
  const int num_entity = boundary ? pmesh.GetNBE() : pmesh.GetNE();
  mfem::Vector x(pmesh.SpaceDimension());
  for (int i = 0; i < num_entity; i++)
  {
    const auto geom =
        boundary ? pmesh.GetBdrElementBaseGeometry(i) : pmesh.GetElementBaseGeometry(i);
    const auto &RefG = *mfem::GlobGeometryRefiner.Refine(geom, lod, 1);
    auto *T =
        boundary ? pmesh.GetBdrElementTransformation(i) : pmesh.GetElementTransformation(i);
    for (int j = 0; j < RefG.RefPts.GetNPoints(); j++)
    {
      T->Transform(RefG.RefPts.IntPoint(j), x);
      for (int c = 0; c < 3; c++, idx++)
      {
        stats.Add(values[idx], c < x.Size() ? x(c) : 0.0, rtol, atol);
      }
    }
  }
  REQUIRE(idx == static_cast<int>(values.size()));
  return stats;
}

ErrorStats CompareScalarField(const std::vector<double> &values, mfem::ParMesh &pmesh,
                              int lod, mfem::Coefficient &legacy, double rtol, double atol)
{
  ErrorStats stats;
  int idx = 0;
  for (int i = 0; i < pmesh.GetNBE(); i++)
  {
    const auto &RefG =
        *mfem::GlobGeometryRefiner.Refine(pmesh.GetBdrElementBaseGeometry(i), lod, 1);
    auto *T = pmesh.GetBdrElementTransformation(i);
    for (int j = 0; j < RefG.RefPts.GetNPoints(); j++, idx++)
    {
      const auto &ip = RefG.RefPts.IntPoint(j);
      T->SetIntPoint(&ip);
      stats.Add(values[idx], legacy.Eval(*T, ip), rtol, atol);
    }
  }
  REQUIRE(idx == static_cast<int>(values.size()));
  return stats;
}

ErrorStats CompareScalarDomainField(const std::vector<double> &values, mfem::ParMesh &pmesh,
                                    int lod, mfem::Coefficient &legacy, double rtol,
                                    double atol)
{
  ErrorStats stats;
  int idx = 0;
  for (int i = 0; i < pmesh.GetNE(); i++)
  {
    const auto &RefG =
        *mfem::GlobGeometryRefiner.Refine(pmesh.GetElementBaseGeometry(i), lod, 1);
    auto *T = pmesh.GetElementTransformation(i);
    for (int j = 0; j < RefG.RefPts.GetNPoints(); j++, idx++)
    {
      const auto &ip = RefG.RefPts.IntPoint(j);
      T->SetIntPoint(&ip);
      stats.Add(values[idx], legacy.Eval(*T, ip), rtol, atol);
    }
  }
  REQUIRE(idx == static_cast<int>(values.size()));
  return stats;
}

ErrorStats CompareVectorField(const std::vector<double> &values, mfem::ParMesh &pmesh,
                              int lod, mfem::VectorCoefficient &legacy, double rtol,
                              double atol)
{
  ErrorStats stats;
  int idx = 0;
  mfem::Vector ref(legacy.GetVDim());
  for (int i = 0; i < pmesh.GetNBE(); i++)
  {
    const auto &RefG =
        *mfem::GlobGeometryRefiner.Refine(pmesh.GetBdrElementBaseGeometry(i), lod, 1);
    auto *T = pmesh.GetBdrElementTransformation(i);
    for (int j = 0; j < RefG.RefPts.GetNPoints(); j++)
    {
      const auto &ip = RefG.RefPts.IntPoint(j);
      T->SetIntPoint(&ip);
      legacy.Eval(ref, *T, ip);
      for (int c = 0; c < legacy.GetVDim(); c++, idx++)
      {
        stats.Add(values[idx], ref(c), rtol, atol);
      }
    }
  }
  REQUIRE(idx == static_cast<int>(values.size()));
  return stats;
}

void RequireInteriorBoundaryWasWritten(std::string_view xml, const mfem::ParMesh &pmesh)
{
  const auto attributes = ReadIntDataArray(xml, "attribute");
  REQUIRE(attributes.size() == static_cast<std::size_t>(pmesh.GetNBE()));
  CHECK(std::ranges::find(attributes, 7) != attributes.end());
}

ErrorStats CompareVectorDomainField(const std::vector<double> &values, mfem::ParMesh &pmesh,
                                    int lod, mfem::VectorCoefficient &legacy, double rtol,
                                    double atol)
{
  ErrorStats stats;
  int idx = 0;
  mfem::Vector ref(legacy.GetVDim());
  for (int i = 0; i < pmesh.GetNE(); i++)
  {
    const auto &RefG =
        *mfem::GlobGeometryRefiner.Refine(pmesh.GetElementBaseGeometry(i), lod, 1);
    auto *T = pmesh.GetElementTransformation(i);
    for (int j = 0; j < RefG.RefPts.GetNPoints(); j++)
    {
      const auto &ip = RefG.RefPts.IntPoint(j);
      T->SetIntPoint(&ip);
      legacy.Eval(ref, *T, ip);
      for (int c = 0; c < legacy.GetVDim(); c++, idx++)
      {
        stats.Add(values[idx], ref(c), rtol, atol);
      }
    }
  }
  REQUIRE(idx == static_cast<int>(values.size()));
  return stats;
}

void RequirePointFieldUsesAppendedData(std::string_view xml, const std::string &name)
{
  const auto tag = ExtractDataArrayTag(xml, name);
  CHECK(tag.find("format=\"appended\"") != std::string_view::npos);
  CHECK(xml.find("<AppendedData encoding=\"raw\">") != std::string_view::npos);
}

// Cells of the two-sided boundary output of a process: every boundary element with the
// trace of its attached element FET.Elem1 (side 0), then the interior boundary elements
// with the trace of FET.Elem2 (side 1), in boundary element order.
struct BoundaryOutputCell
{
  int bdr_elem;
  int side;
};

std::vector<BoundaryOutputCell> TwoSidedBoundaryOutputCells(const mfem::ParMesh &pmesh)
{
  std::vector<BoundaryOutputCell> cells;
  for (int i = 0; i < pmesh.GetNBE(); i++)
  {
    cells.push_back({i, 0});
  }
  mfem::FaceElementTransformations FET;
  mfem::IsoparametricTransformation T1, T2;
  for (int i = 0; i < pmesh.GetNBE(); i++)
  {
    BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(i, pmesh, FET, T1, T2);
    if (FET.Elem2)
    {
      cells.push_back({i, 1});
    }
  }
  return cells;
}

// Compare the values of a two-sided boundary output field with eval(T, n, ref), which
// evaluates the reference at the integration point of the element transformation T of the
// side of the cell, with n the unit normal pointing into it.
template <typename Eval>
ErrorStats CompareTwoSidedField(const std::vector<double> &values, mfem::ParMesh &pmesh,
                                int lod, const std::vector<BoundaryOutputCell> &cells,
                                int vdim, Eval &&eval, double rtol, double atol)
{
  ErrorStats stats;
  std::size_t idx = 0;
  mfem::FaceElementTransformations FET;
  mfem::IsoparametricTransformation T1, T2, T;
  mfem::Vector n(pmesh.SpaceDimension()), ref(vdim);
  for (const auto &cell : cells)
  {
    const auto &RefG = *mfem::GlobGeometryRefiner.Refine(
        pmesh.GetBdrElementBaseGeometry(cell.bdr_elem), lod, 1);
    pmesh.GetBdrElementTransformation(cell.bdr_elem, &T);
    for (int j = 0; j < RefG.RefPts.GetNPoints(); j++)
    {
      const auto &ip = RefG.RefPts.IntPoint(j);
      const bool ori = BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(
          cell.bdr_elem, pmesh, FET, T1, T2, &ip);
      REQUIRE((cell.side == 0 || FET.Elem2));
      T.SetIntPoint(&ip);
      BdrGridFunctionCoefficient::GetNormal(T, n, ori);  // Into FET.Elem1
      if (cell.side == 1)
      {
        n.Neg();
      }
      eval(cell.side == 0 ? *FET.Elem1 : *FET.Elem2, n, ref);
      for (int c = 0; c < vdim; c++, idx++)
      {
        REQUIRE(idx < values.size());
        stats.Add(values[idx], ref(c), rtol, atol);
      }
    }
  }
  REQUIRE(idx == values.size());
  return stats;
}

}  // namespace

TEST_CASE_METHOD(test::SharedTempDir,
                 "CeedParaView boundary packed provider writes component-major slices",
                 "[postoperator][boundary-viz][Serial]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  REQUIRE(Mpi::Size(comm) == 1);

  auto serial_mesh = MakeSmallTetInterfaceSerialMesh();
  mfem::ParMesh pmesh(comm, *serial_mesh);
  CeedParaViewDataCollection collection(temp_dir / "packed_boundary_provider", &pmesh);
  collection.SetBoundaryOutput(true);
  collection.SetCycle(1);
  collection.SetDataFormat(mfem::VTKFormat::BINARY32);
  collection.SetCompressionLevel(0);
  collection.SetHighOrderOutput(true);
  collection.SetLevelsOfDetail(1);

  std::vector<int> bases;
  int num_points = 0;
  for (int i = 0; i < pmesh.GetNBE(); i++)
  {
    bases.push_back(num_points);
    num_points +=
        mfem::GlobGeometryRefiner.Refine(pmesh.GetBdrElementBaseGeometry(i), 1, 1)
            ->RefPts.GetNPoints();
  }

  Vector packed(15 * num_points);
  const auto FillSlice = [&](int offset, int num_comp, int value_base)
  {
    for (int c = 0; c < num_comp; c++)
    {
      for (int p = 0; p < num_points; p++)
      {
        packed(offset + c * num_points + p) = value_base + 100 * c + p;
      }
    }
  };
  FillSlice(0 * num_points, 3, 1000);
  FillSlice(3 * num_points, 3, 2000);
  FillSlice(6 * num_points, 1, 3000);
  FillSlice(7 * num_points, 3, 4000);
  FillSlice(10 * num_points, 1, 5000);
  FillSlice(11 * num_points, 1, 6000);
  FillSlice(12 * num_points, 3, 7000);

  const std::vector<CeedParaViewDataCollection::BoundaryPointFieldDescriptor> fields = {
      {"E", 0 * num_points, 3 * num_points, 3},  {"B", 3 * num_points, 3 * num_points, 3},
      {"Q_s", 6 * num_points, num_points, 1},    {"J_s", 7 * num_points, 3 * num_points, 3},
      {"U_e", 10 * num_points, num_points, 1},   {"U_m", 11 * num_points, num_points, 1},
      {"S", 12 * num_points, 3 * num_points, 3},
  };
  int callback_count = 0;
  collection.RegisterBoundaryPointFieldBatch(
      fields, bases,
      [&]() -> const Vector &
      {
        callback_count++;
        return packed;
      },
      packed.Size());

  const auto provider_calls_before = CeedParaViewDataCollection::ProviderCallCount();
  const auto views_before = CeedParaViewDataCollection::BatchViewFieldCount();
  const auto copies_before = CeedParaViewDataCollection::AvoidedSliceCopyCount();
  const auto copy_bytes_before = CeedParaViewDataCollection::AvoidedSliceCopyBytes();
  const auto individual_calls_before =
      CeedParaViewDataCollection::IndividualEvaluatorCallCount();
  collection.Save();

  const auto first_path =
      temp_dir / "packed_boundary_provider" / "Cycle000001" / "proc000000.vtu";
  const auto first_vtu = ReadFile(first_path);
  std::size_t previous_pos = 0;
  for (const auto &name : {"B", "E", "J_s", "Q_s", "S", "U_e", "U_m"})
  {
    const auto pos = first_vtu.find("Name=\"" + std::string(name) + "\"");
    REQUIRE(pos != std::string::npos);
    CHECK(pos > previous_pos);
    previous_pos = pos;
  }
  for (const auto &field : fields)
  {
    RequirePointFieldUsesAppendedData(first_vtu, field.name);
    const auto values = ReadFloatDataArray(first_vtu, field.name);
    REQUIRE(values.size() == static_cast<std::size_t>(field.size));
    for (int p = 0; p < num_points; p++)
    {
      for (int c = 0; c < field.num_comp; c++)
      {
        CHECK(values[p * field.num_comp + c] == packed(field.offset + c * num_points + p));
      }
    }
  }
  CHECK(callback_count == 1);
  CHECK(CeedParaViewDataCollection::ProviderCallCount() == provider_calls_before + 1);
  CHECK(CeedParaViewDataCollection::BatchViewFieldCount() == views_before + 7);
  CHECK(CeedParaViewDataCollection::AvoidedSliceCopyCount() == copies_before + 7);
  CHECK(CeedParaViewDataCollection::AvoidedSliceCopyBytes() ==
        copy_bytes_before + 15LL * num_points * static_cast<long long>(sizeof(double)));
  CHECK(CeedParaViewDataCollection::IndividualEvaluatorCallCount() ==
        individual_calls_before);

  // A new Save must discard the writer cache even though the provider returns the same
  // Vector object. The changed first scalar proves that the second payload reads its new
  // component-major value through an offset view.
  packed(0) = 9999.0;
  collection.SetCycle(2);
  collection.SetCompressionLevel(1);
  collection.Save();
  const auto second_vtu =
      ReadFile(temp_dir / "packed_boundary_provider" / "Cycle000002" / "proc000000.vtu");
  CHECK(VtuUsesCompression(second_vtu));
  CHECK(ExtractDataArrayTag(second_vtu, "E").find("format=\"appended\"") ==
        std::string_view::npos);
  CHECK(ReadFloatDataArray(second_vtu, "E").front() == 9999.0);
  CHECK(callback_count == 2);
  CHECK(CeedParaViewDataCollection::ProviderCallCount() == provider_calls_before + 2);
  CHECK(CeedParaViewDataCollection::BatchViewFieldCount() == views_before + 14);
  CHECK(CeedParaViewDataCollection::AvoidedSliceCopyCount() == copies_before + 14);
  CHECK(CeedParaViewDataCollection::AvoidedSliceCopyBytes() ==
        copy_bytes_before + 30LL * num_points * static_cast<long long>(sizeof(double)));
}

TEST_CASE_METHOD(test::SharedTempDir, "CeedParaView deregisters all domain point fields",
                 "[postoperator][boundary-viz][Serial]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  REQUIRE(Mpi::Size(comm) == 1);

  auto serial_mesh = MakeSmallTetInterfaceSerialMesh();
  mfem::ParMesh pmesh(comm, *serial_mesh);
  CeedParaViewDataCollection collection(temp_dir / "deregister_domain_point_fields",
                                        &pmesh);
  collection.SetCycle(1);
  collection.SetDataFormat(mfem::VTKFormat::BINARY32);
  collection.SetCompressionLevel(0);
  collection.SetHighOrderOutput(true);
  collection.SetLevelsOfDetail(1);

  std::vector<int> bases;
  int num_points = 0;
  for (int i = 0; i < pmesh.GetNE(); i++)
  {
    bases.push_back(num_points);
    num_points += mfem::GlobGeometryRefiner.Refine(pmesh.GetElementBaseGeometry(i), 1, 1)
                      ->RefPts.GetNPoints();
  }
  int callback_count = 0;
  auto evaluator = [&](Vector &values)
  {
    callback_count++;
    values = 0.0;
  };
  collection.RegisterDomainPointEvaluator("E", evaluator, bases, 3, 3 * num_points);
  collection.RegisterDomainPointEvaluator("U_e", evaluator, bases, 1, num_points);
  collection.DeregisterDomainPointFields();
  collection.Save();

  CHECK(callback_count == 0);
  const auto vtu = ReadFile(temp_dir / "deregister_domain_point_fields" / "Cycle000001" /
                            "proc000000.vtu");
  CHECK(vtu.find("Name=\"E\"") == std::string::npos);
  CHECK(vtu.find("Name=\"U_e\"") == std::string::npos);
}

TEST_CASE_METHOD(test::SharedTempDir,
                 "CeedParaView boundary packed provider accepts empty MPI pieces",
                 "[postoperator][boundary-viz][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  if (Mpi::Size(comm) != 2)
  {
    SKIP("Needs exactly two processes");
  }

  // Two disconnected tetrahedra are assigned one per rank, while the only boundary
  // element belongs to rank zero. This models a selected boundary surface which has no
  // local piece on one participating rank.
  mfem::Mesh serial_mesh(3, 8, 2, 1, 3);
  serial_mesh.AddVertex(0.0, 0.0, 0.0);
  serial_mesh.AddVertex(1.0, 0.0, 0.0);
  serial_mesh.AddVertex(0.0, 1.0, 0.0);
  serial_mesh.AddVertex(0.0, 0.0, 1.0);
  serial_mesh.AddVertex(3.0, 0.0, 0.0);
  serial_mesh.AddVertex(4.0, 0.0, 0.0);
  serial_mesh.AddVertex(3.0, 1.0, 0.0);
  serial_mesh.AddVertex(3.0, 0.0, 1.0);
  serial_mesh.AddTet(0, 1, 2, 3, 1);
  serial_mesh.AddTet(4, 5, 6, 7, 1);
  serial_mesh.AddBdrTriangle(1, 2, 3, 1);
  serial_mesh.FinalizeTopology();
  serial_mesh.Finalize(true, false);
  int partitioning[2] = {0, 1};
  mfem::ParMesh pmesh(comm, serial_mesh, partitioning);

  CeedParaViewDataCollection collection(temp_dir / "empty_boundary_piece", &pmesh);
  collection.SetBoundaryOutput(true);
  collection.SetCycle(1);
  collection.SetDataFormat(mfem::VTKFormat::BINARY32);
  collection.SetCompressionLevel(0);
  collection.SetHighOrderOutput(true);
  collection.SetLevelsOfDetail(1);

  std::vector<int> bases;
  int num_points = 0;
  for (int i = 0; i < pmesh.GetNBE(); i++)
  {
    bases.push_back(num_points);
    num_points +=
        mfem::GlobGeometryRefiner.Refine(pmesh.GetBdrElementBaseGeometry(i), 1, 1)
            ->RefPts.GetNPoints();
  }
  int min_points = num_points, max_points = num_points;
  Mpi::GlobalMin(1, &min_points, comm);
  Mpi::GlobalMax(1, &max_points, comm);
  CHECK(min_points == 0);
  CHECK(max_points > 0);

  Vector packed(15 * num_points);
  packed = 0.0;
  const std::vector<CeedParaViewDataCollection::BoundaryPointFieldDescriptor> fields = {
      {"E", 0 * num_points, 3 * num_points, 3},  {"B", 3 * num_points, 3 * num_points, 3},
      {"Q_s", 6 * num_points, num_points, 1},    {"J_s", 7 * num_points, 3 * num_points, 3},
      {"U_e", 10 * num_points, num_points, 1},   {"U_m", 11 * num_points, num_points, 1},
      {"S", 12 * num_points, 3 * num_points, 3},
  };
  int callback_count = 0;
  collection.RegisterBoundaryPointFieldBatch(
      fields, bases,
      [&]() -> const Vector &
      {
        callback_count++;
        return packed;
      },
      packed.Size());
  collection.Save();

  CHECK(callback_count == 1);
  const auto path = temp_dir / "empty_boundary_piece" / "Cycle000001" /
                    fmt::format("proc{:06d}.vtu", Mpi::Rank(comm));
  const auto vtu = ReadFile(path);
  for (const auto &field : fields)
  {
    CHECK(ReadFloatDataArray(vtu, field.name).size() ==
          static_cast<std::size_t>(field.size));
  }
}

TEST_CASE_METHOD(test::SharedTempDir,
                 "PostOperator boundary ParaView fields match legacy coefficients",
                 "[postoperator][boundary-viz][Serial][GPU]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  REQUIRE(Mpi::Size(comm) == 1);

  constexpr int order = 2;
  // PostOperator intentionally writes ParaView files as Float32, so tolerate single
  // precision roundoff in the file representation while still catching semantic errors.
  constexpr double rtol = 5.0e-5;
  constexpr double atol = 5.0e-7;

  auto serial_mesh = MakeSmallTetInterfaceSerialMesh();
  REQUIRE(serial_mesh->bdr_attributes.Find(7) >= 0);

  IoData iodata(Units(1.0e-4, 2.5e-4));
  iodata.problem.type = ProblemType::EIGENMODE;
  iodata.problem.verbose = 0;
  iodata.problem.output = temp_dir.string();
  iodata.problem.output_formats.paraview = true;
  iodata.problem.output_formats.gridfunction = false;
  iodata.model.L0 = 1.0e-4;
  iodata.model.Lc = 2.5;
  iodata.domains.materials = MakeTwoMaterials();
  iodata.boundaries.pec.attributes = {1, 2, 3, 4, 5, 6};
  iodata.solver.order = order;
  iodata.solver.eigenmode.n_post = 1;
  iodata.CheckConfiguration();
  iodata.NondimensionalizeInputs(serial_mesh);

  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
  auto &pmesh = mesh.front()->Get();
  REQUIRE(pmesh.bdr_attributes.Find(7) >= 0);

  SpaceOperator space_op(iodata, mesh);
  PostOperator<ProblemType::EIGENMODE> post_op(iodata, space_op);

  GridFunction E(space_op.GetNDSpace(), true), B(space_op.GetCurlSpace(), true);
  ProjectTestFields3D(E, B);
  ComplexVector e_true(space_op.GetNDSpace().GetTrueVSize());
  ComplexVector b_true(space_op.GetRTSpace().GetTrueVSize());
  GetTrueDofs(E, e_true);
  GetTrueDofs(B, b_true);

  // Public API under test: this is the same PostOperator entry point used by the solver.
  // On origin/main it writes boundary ParaView fields by evaluating legacy coefficients;
  // this branch replaces selected internals with libCEED buffers while preserving the API
  // and output contract.
  const auto provider_calls_before = CeedParaViewDataCollection::ProviderCallCount();
  const auto batch_views_before = CeedParaViewDataCollection::BatchViewFieldCount();
  const auto avoided_copies_before = CeedParaViewDataCollection::AvoidedSliceCopyCount();
  post_op.MeasureAndPrintAll(0, e_true, b_true, {1.0, 0.1}, 0.0, 0.0, 1);
  // Complex 3D E/B output has eight phase-resolved linear fields and three combined
  // quadratic fields. All eleven must share exactly one packed provider callback.
  CHECK(CeedParaViewDataCollection::ProviderCallCount() == provider_calls_before + 1);
  CHECK(CeedParaViewDataCollection::BatchViewFieldCount() == batch_views_before + 11);
  CHECK(CeedParaViewDataCollection::AvoidedSliceCopyCount() == avoided_copies_before + 11);
  // Eigenmode output uses the mode index as its cycle, so a repeated write replaces the
  // same file. Retain the first payload in memory before exercising the next generation.
  const auto domain_vtu = ReadFile(fs::path(iodata.problem.output) / "paraview" /
                                   "eigenmode" / "Cycle000001" / "proc000000.vtu");
  const auto boundary_vtu =
      ReadFile(fs::path(iodata.problem.output) / "paraview" / "eigenmode_boundary" /
               "Cycle000001" / "proc000000.vtu");
  const auto first_e_real = ReadFloatDataArray(boundary_vtu, "E_real");

  // Save-generation invalidation occurs before this synchronous write. Change the source
  // while retaining the same PostOperator-owned vector addresses: the second payload must
  // both invoke the provider again and reflect the new bundle generation.
  ComplexVector e_true_second(e_true);
  e_true_second.Real() *= 1.25;
  e_true_second.Imag() *= 0.75;
  post_op.MeasureAndPrintAll(0, e_true_second, b_true, {1.0, 0.1}, 0.0, 0.0, 2);
  CHECK(CeedParaViewDataCollection::ProviderCallCount() == provider_calls_before + 2);
  CHECK(CeedParaViewDataCollection::BatchViewFieldCount() == batch_views_before + 22);
  CHECK(CeedParaViewDataCollection::AvoidedSliceCopyCount() == avoided_copies_before + 22);

  const auto boundary_vtu_second =
      ReadFile(fs::path(iodata.problem.output) / "paraview" / "eigenmode_boundary" /
               "Cycle000001" / "proc000000.vtu");
  const auto second_e_real = ReadFloatDataArray(boundary_vtu_second, "E_real");
  REQUIRE(first_e_real.size() == second_e_real.size());
  CHECK(std::mismatch(first_e_real.begin(), first_e_real.end(), second_e_real.begin())
            .first != first_e_real.end());

  DimensionalizeForPostOperatorOutput(iodata.units, E, B);
  RequireInteriorBoundaryWasWritten(boundary_vtu, pmesh);
  for (const auto &name : {"E_real", "E_imag", "B_real", "B_imag", "Q_s_real", "Q_s_imag",
                           "J_s_real", "J_s_imag", "U_e", "U_m", "S"})
  {
    RequirePointFieldUsesAppendedData(boundary_vtu, name);
  }
  RequirePointFieldUsesAppendedData(domain_vtu, "U_e");

  const int lod = order;
  const int n_bdr_pts = CountBoundaryVisualizationPoints(pmesh, lod);
  const int n_domain_pts = CountDomainVisualizationPoints(pmesh, lod);
  auto ReadBoundaryChecked = [&](const std::string &name, int components)
  {
    auto values = ReadFloatDataArray(boundary_vtu, name);
    REQUIRE(values.size() == static_cast<std::size_t>(n_bdr_pts * components));
    return values;
  };
  auto ReadDomainChecked = [&](const std::string &name, int components)
  {
    auto values = ReadFloatDataArray(domain_vtu, name);
    REQUIRE(values.size() == static_cast<std::size_t>(n_domain_pts * components));
    return values;
  };

  const auto &mat_op = space_op.GetMaterialOp();
  const double eps_scaling = iodata.units.Dimensionalize<Units::ValueType::FIELD_D>(1.0) /
                             iodata.units.Dimensionalize<Units::ValueType::FIELD_E>(1.0);
  const double invmu_scaling = iodata.units.Dimensionalize<Units::ValueType::FIELD_H>(1.0) /
                               iodata.units.Dimensionalize<Units::ValueType::FIELD_B>(1.0);

  CheckStats("domain mesh points", CompareMeshPoints(ReadPointsDataArray(domain_vtu), pmesh,
                                                     lod, false, rtol, atol));
  CheckStats("boundary mesh points", CompareMeshPoints(ReadPointsDataArray(boundary_vtu),
                                                       pmesh, lod, true, rtol, atol));

  BdrFieldVectorCoefficient E_real_legacy(E.Real()), E_imag_legacy(E.Imag());
  BdrFieldVectorCoefficient B_real_legacy(B.Real()), B_imag_legacy(B.Imag());
  CheckStats("E_real", CompareVectorField(ReadBoundaryChecked("E_real", 3), pmesh, lod,
                                          E_real_legacy, rtol, atol));
  CheckStats("E_imag", CompareVectorField(ReadBoundaryChecked("E_imag", 3), pmesh, lod,
                                          E_imag_legacy, rtol, atol));
  CheckStats("B_real", CompareVectorField(ReadBoundaryChecked("B_real", 3), pmesh, lod,
                                          B_real_legacy, rtol, atol));
  CheckStats("B_imag", CompareVectorField(ReadBoundaryChecked("B_imag", 3), pmesh, lod,
                                          B_imag_legacy, rtol, atol));

  // Surface charge of the complex field with the complex permittivity, from the legacy
  // coefficient evaluated with Re{ε} and Im{ε}: Q_r = Re{ε} E_r ⋅ n - Im{ε} E_i ⋅ n,
  // Q_i = Re{ε} E_i ⋅ n + Im{ε} E_r ⋅ n.
  mfem::Vector unused_x0;
  BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC> Q_real_re(&E.Real(), nullptr, mat_op,
                                                             true, unused_x0, eps_scaling);
  BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC> Q_imag_re(&E.Imag(), nullptr, mat_op,
                                                             true, unused_x0, eps_scaling);
  BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC> Q_real_im(&E.Real(), nullptr, mat_op,
                                                             true, unused_x0, eps_scaling,
                                                             &mat_op.GetPermittivityImag());
  BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC> Q_imag_im(&E.Imag(), nullptr, mat_op,
                                                             true, unused_x0, eps_scaling,
                                                             &mat_op.GetPermittivityImag());
  mfem::SumCoefficient Q_real_legacy(Q_real_re, Q_imag_im, 1.0, -1.0);
  mfem::SumCoefficient Q_imag_legacy(Q_imag_re, Q_real_im, 1.0, 1.0);
  BdrSurfaceCurrentVectorCoefficient J_real_legacy(B.Real(), mat_op, invmu_scaling);
  BdrSurfaceCurrentVectorCoefficient J_imag_legacy(B.Imag(), mat_op, invmu_scaling);
  // Q_s carries the factor eps_scaling relative to the E fields atol was sized for.
  const double q_atol = atol * eps_scaling;
  CheckStats("Q_s_real", CompareScalarField(ReadBoundaryChecked("Q_s_real", 1), pmesh, lod,
                                            Q_real_legacy, rtol, q_atol));
  CheckStats("Q_s_imag", CompareScalarField(ReadBoundaryChecked("Q_s_imag", 1), pmesh, lod,
                                            Q_imag_legacy, rtol, q_atol));
  CheckStats("J_s_real", CompareVectorField(ReadBoundaryChecked("J_s_real", 3), pmesh, lod,
                                            J_real_legacy, rtol, atol));
  CheckStats("J_s_imag", CompareVectorField(ReadBoundaryChecked("J_s_imag", 3), pmesh, lod,
                                            J_imag_legacy, rtol, atol));

  // The written energy densities and Poynting vector are the time averages for the complex
  // eigenmode fields: 1/2 of the raw same-phase coefficient sums, on top of the unit
  // scaling.
  constexpr double time_average = 0.5;
  EnergyDensityCoefficient<EnergyDensityType::ELECTRIC> Ue_legacy(
      E, mat_op, time_average * eps_scaling);
  EnergyDensityCoefficient<EnergyDensityType::MAGNETIC> Um_legacy(
      B, mat_op, time_average * invmu_scaling);
  PoyntingVectorCoefficient S_legacy(E, B, mat_op, time_average * invmu_scaling);
  CheckStats("U_e boundary", CompareScalarField(ReadBoundaryChecked("U_e", 1), pmesh, lod,
                                                Ue_legacy, rtol, atol));
  CheckStats("U_m boundary", CompareScalarField(ReadBoundaryChecked("U_m", 1), pmesh, lod,
                                                Um_legacy, rtol, atol));
  CheckStats("S boundary", CompareVectorField(ReadBoundaryChecked("S", 3), pmesh, lod,
                                              S_legacy, rtol, atol));
  CheckStats("U_e domain", CompareScalarDomainField(ReadDomainChecked("U_e", 1), pmesh, lod,
                                                    Ue_legacy, rtol, atol));
  CheckStats("U_m domain", CompareScalarDomainField(ReadDomainChecked("U_m", 1), pmesh, lod,
                                                    Um_legacy, rtol, atol));
  CheckStats("S domain", CompareVectorDomainField(ReadDomainChecked("S", 3), pmesh, lod,
                                                  S_legacy, rtol, atol));
}

TEST_CASE_METHOD(test::SharedTempDir,
                 "PostOperator 2D boundary ParaView fields match legacy coefficients",
                 "[postoperator][boundary-viz][Serial][GPU]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  REQUIRE(Mpi::Size(comm) == 1);

  constexpr int order = 2;
  constexpr double rtol = 5.0e-5;
  constexpr double atol = 5.0e-7;

  auto serial_mesh = MakeSmallTriInterfaceSerialMesh();
  REQUIRE(serial_mesh->Dimension() == 2);
  REQUIRE(serial_mesh->SpaceDimension() == 2);
  REQUIRE(serial_mesh->bdr_attributes.Find(7) >= 0);

  IoData iodata(Units(1.0e-4, 2.5e-4));
  iodata.problem.type = ProblemType::EIGENMODE;
  iodata.problem.verbose = 0;
  iodata.problem.output = temp_dir.string();
  iodata.problem.output_formats.paraview = true;
  iodata.problem.output_formats.gridfunction = false;
  iodata.model.L0 = 1.0e-4;
  iodata.model.Lc = 2.5;
  iodata.domains.materials = MakeTwoMaterials();
  iodata.boundaries.pec.attributes = {1, 2, 3, 4};
  iodata.solver.order = order;
  iodata.solver.eigenmode.n_post = 1;
  iodata.CheckConfiguration();
  iodata.NondimensionalizeInputs(serial_mesh);

  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
  auto &pmesh = mesh.front()->Get();
  REQUIRE(pmesh.bdr_attributes.Find(7) >= 0);

  SpaceOperator space_op(iodata, mesh);
  PostOperator<ProblemType::EIGENMODE> post_op(iodata, space_op);

  GridFunction E(space_op.GetNDSpace(), true), B(space_op.GetCurlSpace(), true);
  REQUIRE(E.VectorDim() == 2);
  REQUIRE(B.VectorDim() == 1);
  ProjectTestFields2D(E, B);
  ComplexVector e_true(space_op.GetNDSpace().GetTrueVSize());
  ComplexVector b_true(space_op.GetCurlSpace().GetTrueVSize());
  GetTrueDofs(E, e_true);
  GetTrueDofs(B, b_true);

  const auto provider_calls_before = CeedParaViewDataCollection::ProviderCallCount();
  const auto individual_calls_before =
      CeedParaViewDataCollection::IndividualEvaluatorCallCount();
  post_op.MeasureAndPrintAll(0, e_true, b_true, {1.0, 0.1}, 0.0, 0.0, 1);
  // The scalar-B 2D route is intentionally outside the 3D E/B bundle contract.
  CHECK(CeedParaViewDataCollection::ProviderCallCount() == provider_calls_before);
  CHECK(CeedParaViewDataCollection::IndividualEvaluatorCallCount() >
        individual_calls_before);

  DimensionalizeForPostOperatorOutput(iodata.units, E, B);

  const auto domain_vtu = ReadFile(fs::path(iodata.problem.output) / "paraview" /
                                   "eigenmode" / "Cycle000001" / "proc000000.vtu");
  const auto boundary_vtu =
      ReadFile(fs::path(iodata.problem.output) / "paraview" / "eigenmode_boundary" /
               "Cycle000001" / "proc000000.vtu");
  RequireInteriorBoundaryWasWritten(boundary_vtu, pmesh);
  RequirePointFieldUsesAppendedData(boundary_vtu, "E_real");
  RequirePointFieldUsesAppendedData(boundary_vtu, "J_s_real");
  RequirePointFieldUsesAppendedData(boundary_vtu, "U_m");
  RequirePointFieldUsesAppendedData(domain_vtu, "B_real");

  const int lod = order;
  const int n_bdr_pts = CountBoundaryVisualizationPoints(pmesh, lod);
  const int n_domain_pts = CountDomainVisualizationPoints(pmesh, lod);
  auto ReadBoundaryChecked = [&](const std::string &name, int components)
  {
    auto values = ReadFloatDataArray(boundary_vtu, name);
    REQUIRE(values.size() == static_cast<std::size_t>(n_bdr_pts * components));
    return values;
  };
  auto ReadDomainChecked = [&](const std::string &name, int components)
  {
    auto values = ReadFloatDataArray(domain_vtu, name);
    REQUIRE(values.size() == static_cast<std::size_t>(n_domain_pts * components));
    return values;
  };

  const auto &mat_op = space_op.GetMaterialOp();
  const double eps_scaling = iodata.units.Dimensionalize<Units::ValueType::FIELD_D>(1.0) /
                             iodata.units.Dimensionalize<Units::ValueType::FIELD_E>(1.0);
  const double invmu_scaling = iodata.units.Dimensionalize<Units::ValueType::FIELD_H>(1.0) /
                               iodata.units.Dimensionalize<Units::ValueType::FIELD_B>(1.0);

  CheckStats("domain mesh points 2D", CompareMeshPoints(ReadPointsDataArray(domain_vtu),
                                                        pmesh, lod, false, rtol, atol));
  CheckStats("boundary mesh points 2D", CompareMeshPoints(ReadPointsDataArray(boundary_vtu),
                                                          pmesh, lod, true, rtol, atol));

  BdrFieldVectorCoefficient E_real_legacy(E.Real()), E_imag_legacy(E.Imag());
  CheckStats("E_real boundary 2D",
             CompareVectorField(ReadBoundaryChecked("E_real", 2), pmesh, lod, E_real_legacy,
                                rtol, atol));
  CheckStats("E_imag boundary 2D",
             CompareVectorField(ReadBoundaryChecked("E_imag", 2), pmesh, lod, E_imag_legacy,
                                rtol, atol));

  // Same complex-permittivity surface charge reference as in 3D.
  mfem::Vector unused_x0;
  BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC> Q_real_re(&E.Real(), nullptr, mat_op,
                                                             true, unused_x0, eps_scaling);
  BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC> Q_imag_re(&E.Imag(), nullptr, mat_op,
                                                             true, unused_x0, eps_scaling);
  BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC> Q_real_im(&E.Real(), nullptr, mat_op,
                                                             true, unused_x0, eps_scaling,
                                                             &mat_op.GetPermittivityImag());
  BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC> Q_imag_im(&E.Imag(), nullptr, mat_op,
                                                             true, unused_x0, eps_scaling,
                                                             &mat_op.GetPermittivityImag());
  mfem::SumCoefficient Q_real_legacy(Q_real_re, Q_imag_im, 1.0, -1.0);
  mfem::SumCoefficient Q_imag_legacy(Q_imag_re, Q_real_im, 1.0, 1.0);
  // Q_s carries the factor eps_scaling relative to the E fields atol was sized for.
  const double q_atol = atol * eps_scaling;
  CheckStats("Q_s_real boundary 2D",
             CompareScalarField(ReadBoundaryChecked("Q_s_real", 1), pmesh, lod,
                                Q_real_legacy, rtol, q_atol));
  CheckStats("Q_s_imag boundary 2D",
             CompareScalarField(ReadBoundaryChecked("Q_s_imag", 1), pmesh, lod,
                                Q_imag_legacy, rtol, q_atol));

  BdrSurfaceCurrentVectorCoefficient J_real_legacy(B.Real(), mat_op, invmu_scaling);
  BdrSurfaceCurrentVectorCoefficient J_imag_legacy(B.Imag(), mat_op, invmu_scaling);
  CheckStats("J_s_real boundary 2D",
             CompareVectorField(ReadBoundaryChecked("J_s_real", 2), pmesh, lod,
                                J_real_legacy, rtol, atol));
  CheckStats("J_s_imag boundary 2D",
             CompareVectorField(ReadBoundaryChecked("J_s_imag", 2), pmesh, lod,
                                J_imag_legacy, rtol, atol));

  // The written energy densities and Poynting vector are the time averages for the complex
  // eigenmode fields: 1/2 of the raw same-phase coefficient sums, on top of the unit
  // scaling.
  constexpr double time_average = 0.5;
  EnergyDensityCoefficient<EnergyDensityType::ELECTRIC> Ue_legacy(
      E, mat_op, time_average * eps_scaling);
  EnergyDensityCoefficient<EnergyDensityType::MAGNETIC> Um_legacy(
      B, mat_op, time_average * invmu_scaling);
  PoyntingVectorCoefficient S_legacy(E, B, mat_op, time_average * invmu_scaling);
  CheckStats("U_e boundary 2D", CompareScalarField(ReadBoundaryChecked("U_e", 1), pmesh,
                                                   lod, Ue_legacy, rtol, atol));
  CheckStats("U_m boundary 2D", CompareScalarField(ReadBoundaryChecked("U_m", 1), pmesh,
                                                   lod, Um_legacy, rtol, atol));
  CheckStats("S boundary 2D", CompareVectorField(ReadBoundaryChecked("S", 2), pmesh, lod,
                                                 S_legacy, rtol, atol));

  mfem::VectorGridFunctionCoefficient E_real_domain(&E.Real());
  mfem::VectorGridFunctionCoefficient E_imag_domain(&E.Imag());
  mfem::GridFunctionCoefficient B_real_domain(&B.Real());
  mfem::GridFunctionCoefficient B_imag_domain(&B.Imag());
  CheckStats("E_real domain 2D",
             CompareVectorDomainField(ReadDomainChecked("E_real", 2), pmesh, lod,
                                      E_real_domain, rtol, atol));
  CheckStats("E_imag domain 2D",
             CompareVectorDomainField(ReadDomainChecked("E_imag", 2), pmesh, lod,
                                      E_imag_domain, rtol, atol));
  CheckStats("B_real domain 2D",
             CompareScalarDomainField(ReadDomainChecked("B_real", 1), pmesh, lod,
                                      B_real_domain, rtol, atol));
  CheckStats("B_imag domain 2D",
             CompareScalarDomainField(ReadDomainChecked("B_imag", 1), pmesh, lod,
                                      B_imag_domain, rtol, atol));
  CheckStats("U_e domain 2D", CompareScalarDomainField(ReadDomainChecked("U_e", 1), pmesh,
                                                       lod, Ue_legacy, rtol, atol));
  CheckStats("U_m domain 2D", CompareScalarDomainField(ReadDomainChecked("U_m", 1), pmesh,
                                                       lod, Um_legacy, rtol, atol));
  CheckStats("S domain 2D", CompareVectorDomainField(ReadDomainChecked("S", 2), pmesh, lod,
                                                     S_legacy, rtol, atol));
}

TEST_CASE_METHOD(test::SharedTempDir, "PostOperator two-sided boundary ParaView fields",
                 "[postoperator][boundary-viz][Serial][Parallel]")
{
  // With "InteriorBoundaries": "TwoSided", every interior boundary element is written once
  // for each side, with the fields of that side: the traces of E and B, the surface charge
  // and current with the normal into that side, and the energy densities and Poynting
  // vector of that side, tagged by the attribute of the element on that side and the unit
  // normal into it. Exterior boundary elements are written once. Each process checks its
  // own piece, including the sides of interior boundary elements on a face shared with
  // another process, and the coarse sides of nonconforming interface faces.
  MPI_Comm comm = MPI_COMM_WORLD;
  const int dim = GENERATE(3, 2);
  const bool nonconforming = GENERATE(false, true);
  CAPTURE(dim, nonconforming);
  constexpr int order = 2;
  constexpr double rtol = 5.0e-5;
  constexpr double atol = 5.0e-7;

  auto serial_mesh =
      (dim == 3) ? MakeSmallTetInterfaceSerialMesh() : MakeSmallTriInterfaceSerialMesh();
  if (nonconforming)
  {
    // Refine an element below the interface and one above it, on interface faces which
    // share no element, nonconformingly: the faces of the refined elements on the
    // interface are then boundary elements whose other side is a coarse element.
    serial_mesh->EnsureNCMesh(true);
    std::vector<std::pair<int, int>> interface;  // Lower and upper element of each face
    for (int i = 0; i < serial_mesh->GetNBE(); i++)
    {
      if (serial_mesh->GetBdrAttribute(i) == 7)
      {
        int f, o, e1, e2;
        serial_mesh->GetBdrElementFace(i, &f, &o);
        serial_mesh->GetFaceElements(f, &e1, &e2);
        REQUIRE((e1 >= 0 && e2 >= 0));
        interface.emplace_back((serial_mesh->GetAttribute(e1) == 1) ? e1 : e2,
                               (serial_mesh->GetAttribute(e1) == 1) ? e2 : e1);
      }
    }
    REQUIRE(interface.size() >= 2);
    const int lower = interface.front().first, upper = interface.front().second;
    const auto other =
        std::find_if(interface.rbegin(), interface.rend(), [&](const auto &elems)
                     { return elems.first != lower && elems.second != upper; });
    REQUIRE(other != interface.rend());
    mfem::Array<int> refs;
    refs.Append(lower);
    refs.Append(other->second);
    serial_mesh->GeneralRefinement(refs, 1);
  }
  IoData iodata(Units(1.0e-4, 2.5e-4));
  iodata.problem.type = ProblemType::EIGENMODE;
  iodata.problem.verbose = 0;
  iodata.problem.output = temp_dir.string();
  iodata.problem.output_formats.paraview = true;
  iodata.problem.output_formats.gridfunction = false;
  iodata.problem.output_formats.interior_boundaries = InteriorBoundaryOutput::TWO_SIDED;
  iodata.model.L0 = 1.0e-4;
  iodata.model.Lc = 2.5;
  iodata.domains.materials = MakeTwoMaterials();
  iodata.boundaries.pec.attributes =
      (dim == 3) ? std::vector<int>{1, 2, 3, 4, 5, 6} : std::vector<int>{1, 2, 3, 4};
  iodata.solver.order = order;
  iodata.solver.eigenmode.n_post = 1;
  iodata.CheckConfiguration();
  iodata.NondimensionalizeInputs(serial_mesh);

  // In parallel, partition the mesh across the material interface, so that the elements
  // on its two sides are on different processes.
  const int num_procs = Mpi::Size(comm);
  std::vector<int> partitioning;
  if (num_procs > 1 && num_procs <= 4)
  {
    partitioning.resize(serial_mesh->GetNE());
    mfem::Vector bbmin, bbmax, center(dim);
    serial_mesh->GetBoundingBox(bbmin, bbmax);
    for (int e = 0; e < serial_mesh->GetNE(); e++)
    {
      serial_mesh->GetElementCenter(e, center);
      const bool upper = center(dim - 1) > 0.5 * (bbmin(dim - 1) + bbmax(dim - 1));
      const bool right = center(0) > 0.5 * (bbmin(0) + bbmax(0));
      partitioning[e] = (upper + 2 * right) % num_procs;
    }
  }
  auto par_mesh = std::make_unique<mfem::ParMesh>(
      comm, *serial_mesh, partitioning.empty() ? nullptr : partitioning.data());
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
  auto &pmesh = mesh.front()->Get();

  const long long local_unions_before = BoundaryPhysicalTraceCache::LocalUnionGroupCount();
  const long long ghost_unions_before = BoundaryPhysicalTraceCache::GhostUnionGroupCount();
  SpaceOperator space_op(iodata, mesh);
  PostOperator<ProblemType::EIGENMODE> post_op(iodata, space_op);
  GridFunction E(space_op.GetNDSpace(), true), B(space_op.GetCurlSpace(), true);
  (dim == 3) ? ProjectTestFields3D(E, B) : ProjectTestFields2D(E, B);
  ComplexVector e_true(space_op.GetNDSpace().GetTrueVSize());
  ComplexVector b_true(space_op.GetCurlSpace().GetTrueVSize());
  GetTrueDofs(E, e_true);
  GetTrueDofs(B, b_true);
  // The written fields are those of the true dofs, which on a nonconforming mesh constrain
  // the projected values on the fine side of a nonconforming face: compare with them.
  for (auto [gf, x] : {std::pair{&E, &e_true}, std::pair{&B, &b_true}})
  {
    gf->Real().SetFromTrueDofs(x->Real());
    gf->Imag().SetFromTrueDofs(x->Imag());
    gf->Real().ExchangeFaceNbrData();
    gf->Imag().ExchangeFaceNbrData();
  }
  post_op.MeasureAndPrintAll(0, e_true, b_true, {1.0, 0.1}, 0.0, 0.0, 1);
  const auto boundary_vtu =
      ReadFile(fs::path(iodata.problem.output) / "paraview" / "eigenmode_boundary" /
               "Cycle000001" / fmt::format("proc{:06d}.vtu", Mpi::Rank(comm)));
  if (nonconforming)
  {
    // The coarse sides of the interface faces of the refined elements are evaluated once
    // for the fine faces which share them (coarse-face unions), on another process in
    // parallel.
    long long unions[2] = {
        BoundaryPhysicalTraceCache::LocalUnionGroupCount() - local_unions_before,
        BoundaryPhysicalTraceCache::GhostUnionGroupCount() - ghost_unions_before};
    Mpi::GlobalSum(2, unions, comm);
    CHECK(unions[0] + unions[1] > 0);
    CHECK((partitioning.empty() || unions[1] > 0));
  }
  RequirePointFieldUsesAppendedData(boundary_vtu, "Normal");

  // The cells: one for every boundary element and one more for every interior one, with
  // the interior material interface, attribute 7, on both sides on some process.
  const auto cells = TwoSidedBoundaryOutputCells(pmesh);
  const auto attributes = ReadIntDataArray(boundary_vtu, "attribute");
  const auto domain_attributes = ReadIntDataArray(boundary_vtu, "DomainAttribute");
  REQUIRE(attributes.size() == cells.size());
  REQUIRE(domain_attributes.size() == cells.size());
  int num_side_b = 0, num_ghost_side_b = 0, num_interface_sides[2] = {0, 0};
  mfem::FaceElementTransformations FET;
  mfem::IsoparametricTransformation T1, T2;
  for (std::size_t k = 0; k < cells.size(); k++)
  {
    BdrGridFunctionCoefficient::GetBdrElementNeighborTransformations(cells[k].bdr_elem,
                                                                     pmesh, FET, T1, T2);
    const int side_attr =
        (cells[k].side == 0) ? FET.Elem1->Attribute : FET.Elem2->Attribute;
    CHECK(attributes[k] == pmesh.GetBdrAttribute(cells[k].bdr_elem));
    CHECK(domain_attributes[k] == side_attr);
    num_side_b += cells[k].side;
    num_ghost_side_b += (cells[k].side == 1 && FET.Elem2No >= pmesh.GetNE());
    if (attributes[k] == 7)
    {
      num_interface_sides[side_attr - 1]++;
    }
  }
  Mpi::GlobalSum(1, &num_side_b, comm);
  Mpi::GlobalSum(1, &num_ghost_side_b, comm);
  Mpi::GlobalSum(2, num_interface_sides, comm);
  CHECK(num_side_b > 0);
  CHECK((partitioning.empty() || num_ghost_side_b > 0));
  CHECK(num_interface_sides[0] > 0);
  CHECK(num_interface_sides[0] == num_interface_sides[1]);

  // The points of each cell are those of its boundary element, in output coordinates.
  const double L = iodata.units.GetMeshLengthRelativeScale();
  {
    const auto points = ReadPointsDataArray(boundary_vtu);
    ErrorStats stats;
    std::size_t idx = 0;
    mfem::Vector x(pmesh.SpaceDimension());
    for (const auto &cell : cells)
    {
      const auto &RefG = *mfem::GlobGeometryRefiner.Refine(
          pmesh.GetBdrElementBaseGeometry(cell.bdr_elem), order, 1);
      auto *T = pmesh.GetBdrElementTransformation(cell.bdr_elem);
      for (int j = 0; j < RefG.RefPts.GetNPoints(); j++)
      {
        T->Transform(RefG.RefPts.IntPoint(j), x);
        for (int c = 0; c < 3; c++, idx++)
        {
          REQUIRE(idx < points.size());
          stats.Add(points[idx], (c < x.Size()) ? L * x(c) : 0.0, rtol, atol);
        }
      }
    }
    REQUIRE(idx == points.size());
    CheckStats("two-sided boundary mesh points", stats);
  }

  // The fields are evaluated from the nondimensional fields on the nondimensional mesh,
  // where they have the same values as the dimensional fields on the dimensional mesh up
  // to their units.
  const auto &mat_op = space_op.GetMaterialOp();
  const auto &units = iodata.units;
  const double e_unit = units.Dimensionalize<Units::ValueType::FIELD_E>(1.0);
  const double b_unit = units.Dimensionalize<Units::ValueType::FIELD_B>(1.0);
  const double eps_scaling = units.Dimensionalize<Units::ValueType::FIELD_D>(1.0) / e_unit;
  const double invmu_scaling =
      units.Dimensionalize<Units::ValueType::FIELD_H>(1.0) / b_unit;
  constexpr double time_average = 0.5;
  const int sdim = pmesh.SpaceDimension();
  auto Read = [&](const std::string &name, int vdim)
  {
    auto values = ReadFloatDataArray(boundary_vtu, name);
    REQUIRE(values.size() % static_cast<std::size_t>(vdim) == 0);
    return values;
  };
  CheckStats("Normal",
             CompareTwoSidedField(
                 Read("Normal", sdim), pmesh, order, cells, sdim,
                 [](mfem::ElementTransformation &, const mfem::Vector &n, mfem::Vector &ref)
                 { ref = n; }, rtol, atol));
  for (const bool imag : {false, true})
  {
    const std::string suffix = imag ? "_imag" : "_real";
    const auto &e = imag ? E.Imag() : E.Real();
    const auto &e_other = imag ? E.Real() : E.Imag();
    const auto &b = imag ? B.Imag() : B.Real();
    CheckStats("E" + suffix, CompareTwoSidedField(
                                 Read("E" + suffix, sdim), pmesh, order, cells, sdim,
                                 [&](mfem::ElementTransformation &T, const mfem::Vector &,
                                     mfem::Vector &ref)
                                 {
                                   e.GetVectorValue(T, T.GetIntPoint(), ref);
                                   ref *= e_unit;
                                 },
                                 rtol, atol));
    if (dim == 3)
    {
      CheckStats("B" + suffix, CompareTwoSidedField(
                                   Read("B" + suffix, 3), pmesh, order, cells, 3,
                                   [&](mfem::ElementTransformation &T, const mfem::Vector &,
                                       mfem::Vector &ref)
                                   {
                                     b.GetVectorValue(T, T.GetIntPoint(), ref);
                                     ref *= b_unit;
                                   },
                                   rtol, atol));
    }

    // Surface charge D ⋅ n of the side, with the complex permittivity of its material:
    // Q_r = Re{ε} E_r ⋅ n - Im{ε} E_i ⋅ n and Q_i = Re{ε} E_i ⋅ n + Im{ε} E_r ⋅ n.
    CheckStats("Q_s" + suffix, CompareTwoSidedField(
                                   Read("Q_s" + suffix, 1), pmesh, order, cells, 1,
                                   [&](mfem::ElementTransformation &T,
                                       const mfem::Vector &n, mfem::Vector &ref)
                                   {
                                     mfem::Vector u(sdim), v(sdim), D(sdim), W(sdim);
                                     e.GetVectorValue(T, T.GetIntPoint(), u);
                                     e_other.GetVectorValue(T, T.GetIntPoint(), v);
                                     mat_op.GetPermittivityReal(T.Attribute).Mult(u, D);
                                     mat_op.GetPermittivityImag(T.Attribute).Mult(v, W);
                                     D.Add(imag ? 1.0 : -1.0, W);
                                     ref(0) = eps_scaling * e_unit * (D * n);
                                   },
                                   rtol, atol * eps_scaling));

    // Surface current n x H of the side (H = H_z ẑ in 2D).
    CheckStats(
        "J_s" + suffix,
        CompareTwoSidedField(
            Read("J_s" + suffix, sdim), pmesh, order, cells, sdim,
            [&](mfem::ElementTransformation &T, const mfem::Vector &n, mfem::Vector &ref)
            {
              if (dim == 2)
              {
                const double Hz = b.GetValue(T, T.GetIntPoint()) *
                                  mat_op.GetInvPermeabilityZZ(T.Attribute);
                ref(0) = Hz * n(1);
                ref(1) = -Hz * n(0);
              }
              else
              {
                mfem::Vector u(3), H(3);
                b.GetVectorValue(T, T.GetIntPoint(), u);
                mat_op.GetInvPermeability(T.Attribute).Mult(u, H);
                linalg::Cross3(n, H, ref);
              }
              ref *= invmu_scaling * b_unit;
            },
            rtol, atol));
  }

  // Time-averaged energy densities and Poynting vector of the side.
  EnergyDensityCoefficient<EnergyDensityType::ELECTRIC> Ue(E, mat_op,
                                                           time_average * eps_scaling);
  EnergyDensityCoefficient<EnergyDensityType::MAGNETIC> Um(B, mat_op,
                                                           time_average * invmu_scaling);
  PoyntingVectorCoefficient S(E, B, mat_op, time_average * invmu_scaling);
  CheckStats(
      "U_e",
      CompareTwoSidedField(
          Read("U_e", 1), pmesh, order, cells, 1,
          [&](mfem::ElementTransformation &T, const mfem::Vector &, mfem::Vector &ref)
          { ref(0) = e_unit * e_unit * Ue.Eval(T, T.GetIntPoint()); }, rtol, atol));
  CheckStats(
      "U_m",
      CompareTwoSidedField(
          Read("U_m", 1), pmesh, order, cells, 1,
          [&](mfem::ElementTransformation &T, const mfem::Vector &, mfem::Vector &ref)
          { ref(0) = b_unit * b_unit * Um.Eval(T, T.GetIntPoint()); }, rtol, atol));
  CheckStats(
      "S", CompareTwoSidedField(
               Read("S", sdim), pmesh, order, cells, sdim,
               [&](mfem::ElementTransformation &T, const mfem::Vector &, mfem::Vector &ref)
               {
                 S.Eval(ref, T, T.GetIntPoint());
                 ref *= e_unit * b_unit;
               },
               rtol, atol));
}

TEST_CASE_METHOD(test::SharedTempDir,
                 "2D magnetostatic ParaView fields match the mesh point lattice",
                 "[postoperator][boundary-viz][Serial][GPU]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  REQUIRE(Mpi::Size(comm) == 1);

  constexpr int order = 2;
  auto serial_mesh = MakeSmallTriInterfaceSerialMesh();
  IoData iodata(Units(1.0e-4, 2.5e-4));
  iodata.problem.type = ProblemType::MAGNETOSTATIC;
  iodata.problem.verbose = 0;
  iodata.problem.output = temp_dir.string();
  iodata.problem.output_formats.paraview = true;
  iodata.problem.output_formats.gridfunction = false;
  iodata.model.L0 = 1.0e-4;
  iodata.model.Lc = 2.5;
  iodata.domains.materials = MakeTwoMaterials();
  iodata.boundaries.pec.attributes = {1, 2, 3, 4};
  iodata.solver.order = order;
  iodata.solver.magnetostatic.n_post = 1;
  iodata.CheckConfiguration();
  iodata.NondimensionalizeInputs(serial_mesh);

  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
  auto &pmesh = mesh.front()->Get();

  CurlCurlOperator curlcurl_op(iodata, mesh);
  PostOperator<ProblemType::MAGNETOSTATIC> post_op(iodata, curlcurl_op);
  const auto &Curl = curlcurl_op.GetCurlMatrix();
  Vector A(Curl.Width()), B(Curl.Height());
  A = 0.0;
  B = 0.0;
  post_op.MeasureAndPrintAll(0, A, B, 0);

  const auto domain_vtu = ReadFile(fs::path(iodata.problem.output) / "paraview" /
                                   "magnetostatic" / "Cycle000000" / "proc000000.vtu");
  const int num_points = CountDomainVisualizationPoints(pmesh, order);
  CHECK(ReadPointsDataArray(domain_vtu).size() == static_cast<std::size_t>(3 * num_points));
  CHECK(ReadFloatDataArray(domain_vtu, "A").size() ==
        static_cast<std::size_t>(2 * num_points));
  CHECK(ReadFloatDataArray(domain_vtu, "B").size() == static_cast<std::size_t>(num_points));
  CHECK(ReadFloatDataArray(domain_vtu, "U_m").size() ==
        static_cast<std::size_t>(num_points));
}

TEST_CASE_METHOD(test::SharedTempDir,
                 "PostOperator field output of a frequency-dependent material follows the "
                 "frequency",
                 "[postoperator][boundary-viz][frequencydependent][Serial]")
{
  // Fixed fields written at Re ω_a, Re ω_b, Re ω_a by the solver entry point: Q_s and U_e
  // on the boundary (3D fused bundle, 2D independent kernels), U_e in the domain (ParaView
  // and grid function) use ε(iω) and the stored-energy permittivity W(ω) of the damped
  // Lorentz upper material at each write, next to the constant lossy lower material. The
  // same Lorentz written as RAW PoleResidue terms has the same response, but PoleResidue
  // terms specify no stored electric energy, as for a negative relaxation compensated by
  // a typed Debye term: U_e is omitted, at every frequency, while Q_s is written as
  // before.
  MPI_Comm comm = MPI_COMM_WORLD;
  REQUIRE(Mpi::Size(comm) == 1);
  const int dim = GENERATE(3, 2);
  enum class Model
  {
    TYPED,
    RAW,
    COMPENSATED
  };
  const auto model = GENERATE(Model::TYPED, Model::RAW, Model::COMPENSATED);
  CAPTURE(dim, static_cast<int>(model));
  constexpr int order = 2;
  constexpr double rtol = 5.0e-5;
  constexpr double atol = 5.0e-7;

  auto serial_mesh =
      (dim == 3) ? MakeSmallTetInterfaceSerialMesh() : MakeSmallTriInterfaceSerialMesh();
  IoData iodata(Units(1.0e-4, 2.5e-4));
  iodata.problem.type = ProblemType::EIGENMODE;
  iodata.problem.verbose = 0;
  iodata.problem.output = temp_dir.string();
  iodata.problem.output_formats.paraview = true;
  iodata.problem.output_formats.gridfunction = true;
  iodata.model.L0 = 1.0e-4;
  iodata.model.Lc = 2.5;
  iodata.domains.materials = MakeTwoMaterials();
  auto &upper = iodata.domains.materials[1];
  upper.epsilon_r.s = {2.5, 2.5, 2.5};
  upper.tandelta.s = {0.0, 0.0, 0.0};
  upper.permittivity_terms = {config::LorentzData{1.5, 1.0e12, 0.2e12}};
  iodata.boundaries.pec.attributes =
      (dim == 3) ? std::vector<int>{1, 2, 3, 4, 5, 6} : std::vector<int>{1, 2, 3, 4};
  iodata.solver.order = order;
  iodata.solver.eigenmode.n_post = 1;
  iodata.CheckConfiguration();
  iodata.NondimensionalizeInputs(serial_mesh);
  // Nondimensional Lorentz ω₀ = 1, γ = 0.2, so the frequencies below lie on either side
  // of the resonance, its RAW pole-residue form, or a Debye 1/(1 + s) with a RAW
  // −0.5/(s + 1).
  const std::vector<config::PermittivityTermData> lorentz = {
      config::LorentzData{1.5, 1.0, 0.2}};
  switch (model)
  {
    case Model::TYPED:
      upper.permittivity_terms = lorentz;
      break;
    case Model::RAW:
      upper.permittivity_terms.clear();
      for (const auto &t : permittivity::PoleTerms(lorentz))
      {
        upper.permittivity_terms.push_back(t);
      }
      break;
    case Model::COMPENSATED:
      upper.permittivity_terms = {config::DebyeData{1.0, 1.0},
                                  config::PermittivityPoleData{-1.0, -0.5}};
      break;
  }
  const bool stored = (model == Model::TYPED);

  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
  auto &pmesh = mesh.front()->Get();
  SpaceOperator space_op(iodata, mesh);
  PostOperator<ProblemType::EIGENMODE> post_op(iodata, space_op);
  const auto &mat_op = space_op.GetMaterialOp();
  REQUIRE(mat_op.HasFrequencyDependentPermittivityModel(1));
  REQUIRE(mat_op.HasStoredElectricEnergy(1) == stored);

  GridFunction E(space_op.GetNDSpace(), true), B(space_op.GetCurlSpace(), true);
  auto Project = [&]()
  { (dim == 3) ? ProjectTestFields3D(E, B) : ProjectTestFields2D(E, B); };
  Project();
  ComplexVector e_true(space_op.GetNDSpace().GetTrueVSize());
  ComplexVector b_true(space_op.GetCurlSpace().GetTrueVSize());
  GetTrueDofs(E, e_true);
  GetTrueDofs(B, b_true);

  const double eps_scaling = iodata.units.Dimensionalize<Units::ValueType::FIELD_D>(1.0) /
                             iodata.units.Dimensionalize<Units::ValueType::FIELD_E>(1.0);
  const double q_atol = atol * eps_scaling;
  const int lod = order;
  const auto out = fs::path(iodata.problem.output);
  std::vector<double> Ue_first, Q_first;
  for (std::complex<double> omega :
       {std::complex<double>(0.4, 0.05), {3.0, 0.1}, {0.4, 0.05}})
  {
    CAPTURE(omega);
    const auto total = post_op.MeasureAndPrintAll(0, e_true, b_true, omega, 0.0, 0.0, 1);
    CHECK(total.has_value() == stored);
    const auto domain_vtu =
        ReadFile(out / "paraview" / "eigenmode" / "Cycle000001" / "proc000000.vtu");
    const auto boundary_vtu = ReadFile(out / "paraview" / "eigenmode_boundary" /
                                       "Cycle000001" / "proc000000.vtu");

    // References from the legacy coefficients with the material tables at Re ω.
    const double w = omega.real();
    if (model == Model::TYPED)
    {
      const double w2 = w * w;
      CHECK_THAT(mat_op.GetFrequencyDependentStoredEnergyPermittivity(1, w),
                 Catch::Matchers::WithinRel(2.5 + 1.5 * (w2 + 1.0) /
                                                      ((1.0 - w2) * (1.0 - w2) + 0.04 * w2),
                                            1.0e-10));
    }
    const auto eps_r = mat_op.EvaluatePermittivityReal(w);
    const auto eps_i = mat_op.EvaluatePermittivityImag(w);
    DimensionalizeForPostOperatorOutput(iodata.units, E, B);
    mfem::Vector unused_x0;
    BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC> Q_real_re(
        &E.Real(), nullptr, mat_op, true, unused_x0, eps_scaling, &eps_r);
    BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC> Q_imag_re(
        &E.Imag(), nullptr, mat_op, true, unused_x0, eps_scaling, &eps_r);
    BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC> Q_real_im(
        &E.Real(), nullptr, mat_op, true, unused_x0, eps_scaling, &eps_i);
    BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC> Q_imag_im(
        &E.Imag(), nullptr, mat_op, true, unused_x0, eps_scaling, &eps_i);
    mfem::SumCoefficient Q_real_legacy(Q_real_re, Q_imag_im, 1.0, -1.0);
    mfem::SumCoefficient Q_imag_legacy(Q_imag_re, Q_real_im, 1.0, 1.0);
    const auto Q_real = ReadFloatDataArray(boundary_vtu, "Q_s_real");
    CheckStats("Q_s_real",
               CompareScalarField(Q_real, pmesh, lod, Q_real_legacy, rtol, q_atol));
    CheckStats("Q_s_imag", CompareScalarField(ReadFloatDataArray(boundary_vtu, "Q_s_imag"),
                                              pmesh, lod, Q_imag_legacy, rtol, q_atol));
    if (Q_first.empty())
    {
      Q_first = Q_real;
    }
    else
    {
      double diff = 0.0, ref = 0.0;
      for (std::size_t i = 0; i < Q_real.size(); i++)
      {
        diff = std::max(diff, std::abs(Q_real[i] - Q_first[i]));
        ref = std::max(ref, std::abs(Q_first[i]));
      }
      CHECK((w == 0.4) == (diff <= rtol * ref));
    }

    const auto Ue_gf_path = out / "gridfunction" / "eigenmode" / "U_e_000001.gf.000000";
    if (!stored)
    {
      // Omitted, not a placeholder: no U_e array in either collection, nor a grid function.
      CHECK(domain_vtu.find("Name=\"U_e\"") == std::string::npos);
      CHECK(boundary_vtu.find("Name=\"U_e\"") == std::string::npos);
      CHECK_FALSE(fs::exists(Ue_gf_path));
      CHECK_THROWS(mat_op.EvaluateStoredEnergyPermittivity(w));
    }
    else
    {
      // The written energy density is the time average for the complex eigenmode fields:
      // 1/2 of the raw coefficient, on top of the unit scaling.
      constexpr double time_average = 0.5;
      EnergyDensityCoefficient<EnergyDensityType::ELECTRIC> Ue_legacy(
          E, mat_op, time_average * eps_scaling);
      Ue_legacy.SetStoredEnergyPermittivity(mat_op.EvaluateStoredEnergyPermittivity(w));
      CheckStats("U_e boundary", CompareScalarField(ReadFloatDataArray(boundary_vtu, "U_e"),
                                                    pmesh, lod, Ue_legacy, rtol, atol));
      const auto Ue_domain = ReadFloatDataArray(domain_vtu, "U_e");
      CheckStats("U_e domain",
                 CompareScalarDomainField(Ue_domain, pmesh, lod, Ue_legacy, rtol, atol));
      {
        // The grid function output on its own (nodal L2) space, written as text with the
        // default stream precision.
        std::ifstream file(Ue_gf_path);
        REQUIRE(file.good());
        mfem::GridFunction Ue_gf(&pmesh, file);
        mfem::GridFunction Ue_ref(Ue_gf.FESpace());
        Ue_ref.ProjectCoefficient(Ue_legacy);
        ErrorStats stats;
        const double ref_atol = rtol * Ue_ref.Normlinf();
        const auto *gf = Ue_gf.HostRead();
        const auto *ref = Ue_ref.HostRead();
        for (int i = 0; i < Ue_gf.Size(); i++)
        {
          stats.Add(gf[i], ref[i], rtol, ref_atol);
        }
        CheckStats("U_e grid function", stats);
      }
      // The outputs change with the frequency and return with it.
      if (Ue_first.empty())
      {
        Ue_first = Ue_domain;
      }
      else
      {
        double diff = 0.0, ref = 0.0;
        for (std::size_t i = 0; i < Ue_domain.size(); i++)
        {
          diff = std::max(diff, std::abs(Ue_domain[i] - Ue_first[i]));
          ref = std::max(ref, std::abs(Ue_first[i]));
        }
        CHECK((w == 0.4) == (diff <= rtol * ref));
      }
    }

    // Restore the nondimensional mesh and fields for the next write.
    mesh::NondimensionalizeMesh(pmesh, iodata.units.GetMeshLengthRelativeScale());
    Project();
  }
}

}  // namespace palace
