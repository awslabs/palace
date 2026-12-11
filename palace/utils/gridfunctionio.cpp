// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "gridfunctionio.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <limits>
#include <regex>
#include <sstream>
#include <unordered_map>
#include "fem/fespace.hpp"
#include "fem/mesh.hpp"

namespace palace::fieldio
{

namespace
{

std::string Trim(const std::string &s)
{
  const auto b = s.find_first_not_of(" \t\r\n");
  const auto e = s.find_last_not_of(" \t\r\n");
  return (b == std::string::npos) ? std::string() : s.substr(b, e - b + 1);
}

std::string Unquote(const std::string &s)
{
  std::string t = Trim(s);
  if (t.size() >= 2 && t.front() == '"' && t.back() == '"')
  {
    t = t.substr(1, t.size() - 2);
  }
  return t;
}

FieldData ReadGmsh(std::istream &in, const std::string &filename, const std::string &name)
{
  std::string line;
  double version;
  int binary, data_size;
  MFEM_VERIFY(std::getline(in, line) && Trim(line) == "$MeshFormat" &&
                  (in >> version >> binary >> data_size) && version == 2.2 && binary == 0 &&
                  data_size == 8,
              "Field file '" << filename << "' must use ASCII Gmsh 2.2!");
  auto expect = [&](const char *section)
  {
    MFEM_VERIFY((in >> line) && line == section,
                "Expected " << section << " in field file '" << filename << "'!");
  };
  expect("$EndMeshFormat");
  std::unordered_map<long long, std::array<double, 3>> coords;
  std::unordered_map<long long, double> values;
  while (std::getline(in, line))
  {
    line = Trim(line);
    if (line == "$Nodes")
    {
      long long count;
      MFEM_VERIFY((in >> count) && count > 0,
                  "Invalid node count in field file '" << filename << "'!");
      for (long long i = 0; i < count; i++)
      {
        long long tag;
        std::array<double, 3> x;
        MFEM_VERIFY((in >> tag >> x[0] >> x[1] >> x[2]) &&
                        std::ranges::all_of(x, [](double v) { return std::isfinite(v); }) &&
                        coords.emplace(tag, x).second,
                    "Invalid or duplicate node in field file '" << filename << "'!");
      }
      expect("$EndNodes");
    }
    else if (line == "$NodeData" && values.empty())
    {
      int num_string, num_real, num_int;
      MFEM_VERIFY((in >> num_string) && num_string > 0,
                  "Invalid NodeData string tags in '" << filename << "'!");
      in.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
      std::string field_name;
      for (int i = 0; i < num_string; i++)
      {
        MFEM_VERIFY(std::getline(in, line), "Incomplete NodeData string tags!");
        if (i == 0)
        {
          field_name = Unquote(line);
        }
      }
      MFEM_VERIFY((in >> num_real) && num_real >= 0, "Invalid NodeData real tags!");
      for (int i = 0; i < num_real; i++)
      {
        double tag;
        MFEM_VERIFY(in >> tag, "Incomplete NodeData real tags!");
      }
      long long time_step, components, count;
      MFEM_VERIFY((in >> num_int >> time_step >> components >> count) && num_int == 3 &&
                      components > 0 && count > 0,
                  "Expected NodeData time step, component count and node count in '"
                      << filename << "'!");
      const bool match = name.empty() || name == field_name;
      MFEM_VERIFY(!match || components == 1,
                  "NodeData field '" << field_name << "' must be scalar!");
      in.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
      for (long long i = 0; i < count; i++)
      {
        MFEM_VERIFY(std::getline(in, line), "Incomplete NodeData entries!");
        if (match)
        {
          std::istringstream entry(line);
          long long tag;
          double value;
          MFEM_VERIFY((entry >> tag >> value) && std::isfinite(value) &&
                          (entry >> std::ws).eof(),
                      "Invalid scalar NodeData entry!");
          MFEM_VERIFY(values.emplace(tag, value).second, "Duplicate NodeData node tag!");
        }
      }
      expect("$EndNodeData");
    }
  }
  MFEM_VERIFY(!values.empty(),
              "Field \"" << name << "\" not found in \"" << filename << "\"!");
  FieldData data;
  data.points.reserve(values.size());
  data.values.reserve(values.size());
  for (const auto &[tag, value] : values)
  {
    auto it = coords.find(tag);
    MFEM_VERIFY(it != coords.end(),
                "Missing node " << tag << " in field file \"" << filename << "\"!");
    data.points.push_back(it->second);
    data.values.push_back(value);
  }
  return data;
}

std::string VtuAttribute(const std::string &tag, const std::string &key)
{
  const std::regex attribute("\\s" + key + R"xml(\s*=\s*(?:"([^"]*)"|'([^']*)'))xml",
                             std::regex::ECMAScript);
  std::smatch match;
  return std::regex_search(tag, match, attribute)
             ? (match[1].matched ? match[1].str() : match[2].str())
             : std::string{};
}

// Extract the first (or named) ASCII <DataArray> in the XML substring [begin, end).
std::vector<double> ExtractVtuArray(const std::string &xml, std::size_t begin,
                                    std::size_t end, const std::string &name,
                                    int components)
{
  std::size_t pos = begin;
  while (true)
  {
    pos = xml.find("<DataArray", pos);
    if (pos == std::string::npos || pos >= end)
    {
      break;
    }
    const std::size_t tag_end = xml.find('>', pos);
    MFEM_VERIFY(tag_end != std::string::npos && tag_end < end,
                "Malformed VTU DataArray tag!");
    const std::string tag = xml.substr(pos, tag_end - pos);
    if (name.empty() || name == VtuAttribute(tag, "Name"))
    {
      MFEM_VERIFY(VtuAttribute(tag, "format") == "ascii",
                  "Only ASCII VTU field data is supported!");
      const auto component_tag = VtuAttribute(tag, "NumberOfComponents");
      int actual_components = 1;
      if (!component_tag.empty())
      {
        std::istringstream component_value(component_tag);
        MFEM_VERIFY((component_value >> actual_components) &&
                        (component_value >> std::ws).eof(),
                    "Invalid VTU component count!");
      }
      MFEM_VERIFY(actual_components == components, "Unexpected VTU component count!");
      const std::size_t close = xml.find("</DataArray>", tag_end);
      MFEM_VERIFY(close != std::string::npos && close < end, "Malformed VTU DataArray!");
      std::istringstream ss(xml.substr(tag_end + 1, close - (tag_end + 1)));
      std::vector<double> vals;
      double v;
      while (ss >> v)
      {
        MFEM_VERIFY(std::isfinite(v), "Nonfinite VTU field data!");
        vals.push_back(v);
      }
      MFEM_VERIFY(ss.eof(), "Malformed VTU numeric data!");
      return vals;
    }
    pos = tag_end;
  }
  return {};
}

FieldData ReadVtu(const std::string &filename, const std::string &name)
{
  std::ifstream in(filename);
  MFEM_VERIFY(in.good(), "Unable to open field file \"" << filename << "\"!");
  const std::string xml((std::istreambuf_iterator<char>(in)),
                        std::istreambuf_iterator<char>());

  const auto piece = xml.find("<Piece");
  MFEM_VERIFY(piece != std::string::npos &&
                  xml.find("<Piece", piece + 1) == std::string::npos,
              "Material field VTU must contain a single Piece!");
  const std::size_t points_begin = xml.find("<Points");
  const std::size_t points_end = xml.find("</Points>");
  MFEM_VERIFY(points_begin != std::string::npos && points_end != std::string::npos,
              "Missing <Points> in VTU file \"" << filename << "\"!");
  const std::vector<double> coords = ExtractVtuArray(xml, points_begin, points_end, "", 3);
  MFEM_VERIFY(coords.size() % 3 == 0, "Malformed VTU point coordinates!");

  const std::size_t data_begin = xml.find("<PointData");
  const std::size_t data_end = xml.find("</PointData>");
  MFEM_VERIFY(data_begin != std::string::npos && data_end != std::string::npos,
              "Missing <PointData> in VTU file \"" << filename << "\"!");
  const std::vector<double> values = ExtractVtuArray(xml, data_begin, data_end, name, 1);
  MFEM_VERIFY(!values.empty(),
              "Field \"" << name << "\" not found in \"" << filename << "\"!");
  MFEM_VERIFY(values.size() == coords.size() / 3,
              "VTU field \"" << name << "\" size does not match the point count!");

  FieldData data;
  data.points.reserve(values.size());
  data.values = values;
  for (std::size_t i = 0; i < values.size(); i++)
  {
    data.points.push_back({coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]});
  }
  return data;
}

}  // namespace

FieldData ReadFieldFile(const std::string &filename, const std::string &name)
{
  const auto dot = filename.find_last_of('.');
  const std::string ext = (dot == std::string::npos) ? std::string() : filename.substr(dot);
  if (ext == ".msh")
  {
    std::ifstream in(filename);
    MFEM_VERIFY(in.good(), "Unable to open field file \"" << filename << "\"!");
    return ReadGmsh(in, filename, name);
  }
  if (ext == ".vtu")
  {
    return ReadVtu(filename, name);
  }
  MFEM_ABORT("Unsupported field file format \"" << filename
                                                << "\" (expected .msh or .vtu)!");
  return {};
}

std::vector<double> MatchVertices(const mfem::Mesh &mesh, const FieldData &data,
                                  const std::vector<int> &attributes)
{
  MFEM_VERIFY(!data.points.empty() && data.points.size() == data.values.size(),
              "Expected one value per field point!");
  // The value outside the field's support is unused by the material integrators.
  std::vector<double> matched(mesh.GetNV(), 1.0);
  std::vector<bool> active(mesh.GetNV(), attributes.empty());
  for (int attr : attributes)
  {
    MFEM_VERIFY(std::find(mesh.attributes.begin(), mesh.attributes.end(), attr) !=
                    mesh.attributes.end(),
                "Material field attribute " << attr << " is missing from the input mesh!");
  }
  if (!attributes.empty())
  {
    mfem::Array<int> vertices;
    for (int e = 0; e < mesh.GetNE(); e++)
    {
      if (std::ranges::find(attributes, mesh.GetAttribute(e)) != attributes.end())
      {
        mesh.GetElementVertices(e, vertices);
        for (int v : vertices)
        {
          active[v] = true;
        }
      }
    }
  }
  std::array<double, 3> low = data.points.front(), high = low;
  for (const auto &point : data.points)
  {
    for (int d = 0; d < 3; d++)
    {
      low[d] = std::min(low[d], point[d]);
      high[d] = std::max(high[d], point[d]);
    }
  }
  double scale = 0.0;
  for (int d = 0; d < 3; d++)
  {
    scale = std::max({scale, std::abs(high[d]), std::abs(low[d])});
  }

  // A cell spans the largest possible tolerance radius. Only its immediate neighbors
  // can intersect a vertex's search ball, even on a rectilinear mesh.
  const double cell_size = std::max(5.0e-11 * scale, std::numeric_limits<double>::min());
  using Cell = std::array<std::int64_t, 3>;
  const auto cell_of = [cell_size](const std::array<double, 3> &point)
  {
    Cell cell;
    for (int d = 0; d < 3; ++d)
    {
      cell[d] = static_cast<std::int64_t>(std::floor(point[d] / cell_size));
    }
    return cell;
  };
  const auto cell_hash = [](const Cell &cell)
  {
    std::size_t hash = 0;
    for (auto x : cell)
    {
      hash ^= std::hash<std::int64_t>{}(x) + 0x9e3779b9 + (hash << 6) + (hash >> 2);
    }
    return hash;
  };
  std::unordered_multimap<Cell, std::size_t, decltype(cell_hash)> points(0, cell_hash);
  points.reserve(data.points.size());
  for (std::size_t i = 0; i < data.points.size(); ++i)
  {
    points.emplace(cell_of(data.points[i]), i);
  }

  // Cap the tolerance at each vertex by its shortest incident edge.
  std::vector<double> tolerance(mesh.GetNV(), cell_size);
  mfem::Array<int> edge;
  for (int e = 0; e < mesh.GetNEdges(); e++)
  {
    mesh.GetEdgeVertices(e, edge);
    double length = 0.0;
    for (int d = 0; d < mesh.SpaceDimension(); d++)
    {
      length = std::hypot(length, mesh.GetVertex(edge[0])[d] - mesh.GetVertex(edge[1])[d]);
    }
    for (int v : edge)
    {
      tolerance[v] = std::min(tolerance[v], 0.01 * length);
    }
  }
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    if (!active[v])
    {
      continue;
    }
    std::array<double, 3> point{};
    std::copy_n(mesh.GetVertex(v), mesh.SpaceDimension(), point.begin());
    const double radius = tolerance[v];
    std::size_t match = data.points.size();
    // Reject distant mesh vertices before converting coordinates to cell indices.
    if (point[0] >= low[0] - radius && point[0] <= high[0] + radius &&
        point[1] >= low[1] - radius && point[1] <= high[1] + radius &&
        point[2] >= low[2] - radius && point[2] <= high[2] + radius)
    {
      std::array<double, 3> lower, upper;
      for (int d = 0; d < 3; ++d)
      {
        lower[d] = std::max(low[d], point[d] - radius);
        upper[d] = std::min(high[d], point[d] + radius);
      }
      const auto first = cell_of(lower), last = cell_of(upper);
      for (auto i = first[0]; i <= last[0]; ++i)
      {
        for (auto j = first[1]; j <= last[1]; ++j)
        {
          for (auto k = first[2]; k <= last[2]; ++k)
          {
            const auto [begin, end] = points.equal_range({i, j, k});
            for (auto it = begin; it != end; ++it)
            {
              const auto &x = data.points[it->second];
              if (std::hypot(x[0] - point[0], x[1] - point[1], x[2] - point[2]) <= radius)
              {
                MFEM_VERIFY(match == data.points.size(),
                            "Material field has ambiguous points for mesh vertex " << v
                                                                                   << "!");
                match = it->second;
              }
            }
          }
        }
      }
    }
    MFEM_VERIFY(match < data.points.size(), "Material field has no point for mesh vertex "
                                                << v << " at (" << point[0] << ", "
                                                << point[1] << ", " << point[2]
                                                << ") within tolerance " << radius << "!");
    // Vertices duplicated along a cracked boundary share the input field value.
    matched[v] = data.values[match];
  }
  return matched;
}

FieldGridFunction BuildGridFunction(const Mesh &mesh, const FieldData &data)
{
  return BuildGridFunction(mesh, MatchVertices(mesh.Get(), data));
}

FieldGridFunction BuildGridFunction(const Mesh &mesh, const std::vector<double> &values)
{
  MFEM_VERIFY(values.size() == static_cast<std::size_t>(mesh.Get().GetNV()),
              "Material field vertex count does not match partitioned mesh!");
  FieldGridFunction out;
  out.fec = std::make_unique<mfem::H1_FECollection>(1, mesh.Dimension());
  auto &pmesh = const_cast<mfem::ParMesh &>(mesh.Get());
  out.fes = std::make_unique<mfem::ParFiniteElementSpace>(&pmesh, out.fec.get());
  out.gf = std::make_unique<mfem::ParGridFunction>(out.fes.get());
  mfem::Array<int> dofs;
  for (int v = 0; v < pmesh.GetNV(); v++)
  {
    out.fes->GetVertexDofs(v, dofs);
    MFEM_VERIFY(dofs.Size() == 1, "Unexpected vertex dof count in field grid function!");
    (*out.gf)(dofs[0]) = values[v];
  }
  out.gf->ExchangeFaceNbrData();
  return out;
}

}  // namespace palace::fieldio
