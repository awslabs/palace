// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "nodalfields.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <fmt/format.h>
#include "utils/communication.hpp"

namespace palace::mesh
{

namespace
{

// Points indexed by the cells of a grid much coarser than the tolerance of a match: a point
// within the tolerance of an indexed point, in each coordinate, is in its cell, or in a
// neighbor across a face it is within the tolerance of.
class PointIndex
{
private:
  const double *x;
  int sdim;
  double tol, h;
  std::uint64_t mask;
  std::vector<std::uint64_t> keys;
  std::vector<int> ids;

  std::uint64_t Key(const std::array<std::int64_t, 3> &cell) const
  {
    std::uint64_t key = 0;
    for (int d = 0; d < sdim; d++)
    {
      key ^= static_cast<std::uint64_t>(cell[d]);
      key += 0x9e3779b97f4a7c15ULL;
      key = (key ^ (key >> 30)) * 0xbf58476d1ce4e5b9ULL;
      key = (key ^ (key >> 27)) * 0x94d049bb133111ebULL;
      key ^= key >> 31;
    }
    return key;
  }

public:
  // The n points x, with sdim coordinates each, matched within tol.
  PointIndex(const double *x, std::size_t n, int sdim, double tol)
    : x(x), sdim(sdim), tol(tol), h(1024.0 * tol)
  {
    std::size_t capacity = 1;
    while (capacity < 2 * n + 1)
    {
      capacity <<= 1;
    }
    mask = capacity - 1;
    keys.assign(capacity, 0);
    ids.assign(capacity, -1);
    for (std::size_t i = 0; i < n; i++)
    {
      std::array<std::int64_t, 3> cell = {0, 0, 0};
      for (int d = 0; d < sdim; d++)
      {
        cell[d] = static_cast<std::int64_t>(std::floor(x[sdim * i + d] / h));
      }
      const auto key = Key(cell);
      auto s = key & mask;
      while (ids[s] >= 0)
      {
        s = (s + 1) & mask;
      }
      keys[s] = key;
      ids[s] = static_cast<int>(i);
    }
  }

  // The indexed points within the tolerance of y in each coordinate.
  void Find(const double *y, std::vector<int> &found) const
  {
    found.clear();
    std::array<std::int64_t, 3> lo = {0, 0, 0}, hi = {0, 0, 0};
    for (int d = 0; d < sdim; d++)
    {
      if (!(std::abs(y[d] / h) < 1.0e15))
      {
        return;
      }
      const auto c = static_cast<std::int64_t>(std::floor(y[d] / h));
      const double r = y[d] - static_cast<double>(c) * h;
      lo[d] = (r <= tol) ? c - 1 : c;
      hi[d] = (h - r <= tol) ? c + 1 : c;
    }
    auto cell = lo;
    while (true)
    {
      const auto key = Key(cell);
      for (auto s = key & mask; ids[s] >= 0; s = (s + 1) & mask)
      {
        const int i = ids[s];
        bool near = (keys[s] == key);
        for (int d = 0; near && d < sdim; d++)
        {
          near = std::abs(x[sdim * static_cast<std::size_t>(i) + d] - y[d]) <= tol;
        }
        if (near && std::ranges::find(found, i) == found.end())
        {
          found.push_back(i);
        }
      }
      int d = 0;
      for (; d < sdim && cell[d] == hi[d]; d++)
      {
        cell[d] = lo[d];
      }
      if (d == sdim)
      {
        return;
      }
      cell[d]++;
    }
  }
};

// The tolerance of a match of n positions, relative to their extent.
double Tolerance(const double *x, std::size_t n, int sdim, double rel_tol)
{
  double extent = 0.0;
  for (int d = 0; d < sdim; d++)
  {
    double lo = std::numeric_limits<double>::max();
    double hi = std::numeric_limits<double>::lowest();
    for (std::size_t i = 0; i < n; i++)
    {
      lo = std::min(lo, x[sdim * i + d]);
      hi = std::max(hi, x[sdim * i + d]);
    }
    extent = std::max(extent, hi - lo);
  }
  return std::max(rel_tol * extent, std::numeric_limits<double>::min());
}

// The positions of the DOFs of a nodal space, point by point: the nodes of the mesh, for a
// space like theirs, or its vertices, for one of first order on a mesh without nodes.
std::vector<double> DofPositions(const mfem::FiniteElementSpace &fespace)
{
  const auto &mesh = *fespace.GetMesh();
  const int sdim = mesh.SpaceDimension();
  std::vector<double> x(static_cast<std::size_t>(sdim) * fespace.GetNDofs(), 0.0);
  if (const auto *nodes = mesh.GetNodes();
      nodes && std::string(nodes->FESpace()->FEColl()->Name()) == fespace.FEColl()->Name())
  {
    const auto &nodal_fespace = *nodes->FESpace();
    const auto *h_nodes = nodes->HostRead();
    for (int i = 0; i < fespace.GetNDofs(); i++)
    {
      for (int d = 0; d < sdim; d++)
      {
        x[static_cast<std::size_t>(sdim) * i + d] = h_nodes[nodal_fespace.DofToVDof(i, d)];
      }
    }
    return x;
  }
  if (!mesh.GetNodes() && fespace.FEColl()->GetOrder() == 1)
  {
    mfem::Array<int> dofs;
    for (int v = 0; v < mesh.GetNV(); v++)
    {
      fespace.GetVertexDofs(v, dofs);
      for (int d = 0; d < sdim; d++)
      {
        x[static_cast<std::size_t>(sdim) * dofs[0] + d] = mesh.GetVertex(v)[d];
      }
    }
    return x;
  }
  mfem::IsoparametricTransformation T;
  mfem::Array<int> dofs;
  mfem::Vector p(sdim);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementTransformation(e, &T);
    const auto &nodes = fespace.GetFE(e)->GetNodes();
    fespace.GetElementDofs(e, dofs);
    for (int j = 0; j < dofs.Size(); j++)
    {
      T.Transform(nodes.IntPoint(j), p);
      const int i = (dofs[j] >= 0) ? dofs[j] : -1 - dofs[j];
      for (int d = 0; d < sdim; d++)
      {
        x[static_cast<std::size_t>(sdim) * i + d] = p(d);
      }
    }
  }
  return x;
}

// Interpolate a field into another nodal space on the same mesh, element by element, with
// the interpolation matrix of each geometry, which does not depend on the element.
void Interpolate(const mfem::GridFunction &src, mfem::GridFunction &dst)
{
  const auto &sfespace = *src.FESpace(), &dfespace = *dst.FESpace();
  const auto &mesh = *dfespace.GetMesh();
  const int vdim = dfespace.GetVDim();
  mfem::IsoparametricTransformation T;
  std::array<mfem::DenseMatrix, mfem::Geometry::NumGeom> matrices;
  mfem::Array<int> svdofs, dvdofs;
  mfem::Vector sv, dv;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    const auto &sfe = *sfespace.GetFE(e), &dfe = *dfespace.GetFE(e);
    auto &I = matrices[sfe.GetGeomType()];
    if (I.Height() == 0)
    {
      mesh.GetElementTransformation(e, &T);
      dfe.Project(sfe, T, I);
    }
    sfespace.GetElementVDofs(e, svdofs);
    src.GetSubVector(svdofs, sv);
    const int sn = sfe.GetDof(), dn = dfe.GetDof();
    dv.SetSize(dn * vdim);
    for (int c = 0; c < vdim; c++)
    {
      const mfem::Vector svc(sv.GetData() + c * sn, sn);
      mfem::Vector dvc(dv.GetData() + c * dn, dn);
      I.Mult(svc, dvc);
    }
    dfespace.GetElementVDofs(e, dvdofs);
    dst.SetSubVector(dvdofs, dv);
  }
}

// The fields of a header of the table, trimmed.
std::vector<std::string> SplitHeader(const std::string &line)
{
  std::vector<std::string> fields;
  std::size_t start = 0;
  while (start <= line.size())
  {
    auto end = line.find(',', start);
    if (end == std::string::npos)
    {
      end = line.size();
    }
    auto field = line.substr(start, end - start);
    const auto first = field.find_first_not_of(" \t\r\"");
    const auto last = field.find_last_not_of(" \t\r\"");
    fields.push_back((first == std::string::npos) ? ""
                                                  : field.substr(first, last - first + 1));
    start = end + 1;
  }
  return fields;
}

// The names of the parameters, from the header of the table.
std::vector<std::string> ParseNames(const std::vector<std::string> &header,
                                    const std::string &path)
{
  const auto n_cols = header.size();
  MFEM_VERIFY(n_cols >= 6 && n_cols % 3 == 0,
              "The design velocity table "
                  << path
                  << " must have the columns x, y, z, then <name>.x, <name>.y, <name>.z "
                     "for each design parameter!");
  constexpr std::array<const char *, 3> axes = {"x", "y", "z"};
  for (int c = 0; c < 3; c++)
  {
    MFEM_VERIFY(header[c] == axes[c], "Column " << c + 1 << " of the design velocity table "
                                                << path << " must be \"" << axes[c]
                                                << "\", not \"" << header[c] << "\"!");
  }
  std::vector<std::string> names;
  for (std::size_t j = 3; j < n_cols; j += 3)
  {
    const auto name =
        header[j].substr(0, (header[j].size() > 2) ? header[j].size() - 2 : 0);
    for (int c = 0; c < 3; c++)
    {
      MFEM_VERIFY(!name.empty() && header[j + c] == fmt::format("{}.{}", name, axes[c]),
                  "Column " << j + c + 1 << " of the design velocity table " << path
                            << " must be the " << axes[c]
                            << " component of the velocity of a design parameter, as \""
                            << (name.empty() ? "<name>" : name) << "." << axes[c]
                            << "\", not \"" << header[j + c] << "\"!");
    }
    MFEM_VERIFY(std::ranges::find(names, name) == names.end(),
                "Design parameter \"" << name << "\" appears twice in the design velocity "
                                      << "table " << path << "!");
    names.push_back(name);
  }
  return names;
}

// Parse a row [s, e) of n comma-separated finite numbers, which ends at an end of line or a
// null character.
bool ParseRow(const char *s, const char *e, int n, double *row)
{
  auto Skip = [&s, e]()
  {
    while (s < e && (*s == ' ' || *s == '\t' || *s == '\r'))
    {
      s++;
    }
  };
  for (int k = 0; k < n; k++)
  {
    Skip();
    if (s < e && *s == '+')
    {
      s++;
      if (s < e && (*s == '+' || *s == '-'))
      {
        return false;
      }
    }
#if defined(__cpp_lib_to_chars)
    // std::from_chars where the standard library has it for floating point, about 3 times
    // faster than strtod with libstdc++.
    const auto [end, ec] = std::from_chars(s, e, row[k]);
    if (ec != std::errc())
    {
      return false;
    }
    s = end;
#else
    // libc++ has std::from_chars for floating point only from LLVM 20. strtod skips the
    // whitespace before a number, past the end of the row: as std::from_chars, allow none.
    if (s == e || std::isspace(static_cast<unsigned char>(*s)))
    {
      return false;
    }
    char *end;
    row[k] = std::strtod(s, &end);
    if (end == s || end > e)
    {
      return false;
    }
    s = end;
#endif
    // A NaN or an infinity would give derivatives of null, as for undefined ones.
    if (!std::isfinite(row[k]))
    {
      return false;
    }
    Skip();
    if (k + 1 < n)
    {
      if (s == e || *s != ',')
      {
        return false;
      }
      s++;
    }
  }
  return s == e;
}

}  // namespace

NodalFields::NodalFields() = default;

NodalFields::~NodalFields() = default;

void NodalFields::Reset(mfem::Mesh &mesh)
{
  // On a serial mesh, the fields have a space of their own: MFEM changes the nodes of the
  // serial mesh without an update operator.
  MFEM_ASSERT(!dynamic_cast<mfem::ParMesh *>(&mesh),
              "The design velocities of a parallel mesh are on its nodal space!");
  values.reset();
  fespace = std::make_unique<mfem::FiniteElementSpace>(&mesh, fec.get(), VDim(),
                                                       mfem::Ordering::byNODES);
  values = std::make_unique<mfem::GridFunction>(fespace.get());
  *values = 0.0;
}

void NodalFields::ResetNodal(mfem::ParMesh &pmesh)
{
  values.reset();
  fespace.reset();
  nodal.clear();
  pmesh.EnsureNodes();
  auto *nodal_fespace =
      dynamic_cast<mfem::ParFiniteElementSpace *>(pmesh.GetNodes()->FESpace());
  MFEM_VERIFY(nodal_fespace && nodal_fespace->GetVDim() == sdim &&
                  std::string(nodal_fespace->FEColl()->Name()) == fec->Name(),
              "The design velocities are not on the nodal space of the mesh!");
  for (std::size_t p = 0; p < names.size(); p++)
  {
    nodal.push_back(std::make_unique<mfem::ParGridFunction>(nodal_fespace));
    *nodal.back() = 0.0;
  }
}

void NodalFields::Read(const std::string &path, const std::string &mesh_file,
                       mfem::Mesh &mesh)
{
  mfem::named_ifgzstream fi(path);
  MFEM_VERIFY(fi.good(), "Unable to open the design velocity table " << path << "!");
  std::string line;
  MFEM_VERIFY(std::getline(fi, line), "The design velocity table " << path << " is empty!");
  names = ParseNames(SplitHeader(line), path);
  mesh.EnsureNodes();
  sdim = mesh.SpaceDimension();
  const int n_cols = 3 * (static_cast<int>(names.size()) + 1), vdim = VDim();

  // The nodes of the file, point by point, indexed by position: those of the mesh, unless
  // MFEM moved them.
  const auto file_nodes =
      MovedFileNodes(mesh, mesh_file) ? FileNodes(mesh, mesh_file) : nullptr;
  const auto mesh_x =
      file_nodes ? std::vector<double>() : DofPositions(*mesh.GetNodes()->FESpace());
  const int n = file_nodes ? file_nodes->FESpace()->GetNDofs()
                           : mesh.GetNodes()->FESpace()->GetNDofs();
  MFEM_VERIFY(static_cast<long long>(n) * vdim <= std::numeric_limits<int>::max(),
              "The " << names.size() << " design velocities at the " << n
                     << " nodes of the mesh are too many values for an MFEM vector!");
  const auto *x = file_nodes ? file_nodes->HostRead() : mesh_x.data();
  const PointIndex index(x, n, sdim, Tolerance(x, n, sdim, 1.0e-9));

  // The fields on the nodal space of the mesh, read at the nodes of the file, on their own
  // space if MFEM moved them.
  fec.reset(
      mfem::FiniteElementCollection::New(mesh.GetNodes()->FESpace()->FEColl()->Name()));
  Reset(mesh);
  const bool moved = static_cast<bool>(file_nodes);
  std::unique_ptr<mfem::FiniteElementSpace> vfespace;
  std::unique_ptr<mfem::GridFunction> v;
  if (moved)
  {
    vfespace = std::make_unique<mfem::FiniteElementSpace>(
        &mesh, file_nodes->FESpace()->FEColl(), vdim, mfem::Ordering::byNODES);
    v = std::make_unique<mfem::GridFunction>(vfespace.get());
    *v = 0.0;
  }
  auto &target = moved ? *v : *values;
  const auto &tfespace = *target.FESpace();
  auto *h_target = target.HostReadWrite();
  std::vector<double> row(n_cols);
  std::vector<int> found;
  long long rows = 0, unmatched = 0, l = 1;
  std::string first_unmatched;
  auto Row = [&](const char *s, const char *e)
  {
    l++;
    const char *t = s;
    while (t < e && (*t == ' ' || *t == '\t' || *t == '\r'))
    {
      t++;
    }
    if (t == e)
    {
      return;
    }
    MFEM_VERIFY(ParseRow(s, e, n_cols, row.data()),
                "Line " << l << " of the design velocity table " << path
                        << " is not a row of " << n_cols << " finite numbers!");
    rows++;
    index.Find(row.data(), found);
    if (found.empty() && unmatched++ == 0)
    {
      first_unmatched = fmt::format("({:.9e}, {:.9e}, {:.9e})", row[0], row[1], row[2]);
    }
    for (const int i : found)
    {
      for (std::size_t p = 0; p < names.size(); p++)
      {
        for (int c = 0; c < sdim; c++)
        {
          h_target[tfespace.DofToVDof(i, sdim * static_cast<int>(p) + c)] =
              row[3 * (p + 1) + c];
        }
      }
    }
  };

  // The rows, read in blocks.
  std::vector<char> buf(std::size_t(1) << 24);
  std::size_t have = 0;
  while (true)
  {
    fi.read(buf.data() + have, static_cast<std::streamsize>(buf.size() - have));
    const auto got = static_cast<std::size_t>(fi.gcount());
    have += got;
    const char *p = buf.data(), *end = buf.data() + have;
    for (const char *nl; (nl = static_cast<const char *>(std::memchr(p, '\n', end - p)));
         p = nl + 1)
    {
      Row(p, nl);
    }
    have = static_cast<std::size_t>(end - p);
    std::memmove(buf.data(), p, have);
    if (got == 0)
    {
      if (have > 0)
      {
        // The last row, without an end of line, ends at a null character.
        if (have == buf.size())
        {
          buf.push_back('\0');
        }
        buf[have] = '\0';
        Row(buf.data(), buf.data() + have);
      }
      break;
    }
    if (have == buf.size())
    {
      buf.resize(2 * buf.size());
    }
  }
  MFEM_VERIFY(
      unmatched == 0,
      unmatched << " of the " << rows << " rows of " << path
                << " are not nodes of the mesh file, the first at " << first_unmatched
                << ": the table must be at the nodes of the mesh file, in its length "
                   "units, with full precision!");
  if (moved)
  {
    Interpolate(*v, *values);
  }

  // The hanging nodes of a nonconforming mesh are constrained.
  if (const auto *P = fespace->GetConformingProlongation())
  {
    mfem::Vector t(P->Width());
    fespace->GetConformingRestriction()->Mult(*values, t);
    P->Mult(t, *values);
  }
  Mpi::Print(
      "\nRead the design velocities of {:d} parameter{} at {:d} of the {:d} nodes of "
      "the mesh file\n",
      names.size(), (names.size() > 1) ? "s" : "", rows, n);
}

void NodalFields::RemoveCurvature(mfem::Mesh &mesh)
{
  // The mesh without its curvature moves with its vertices.
  auto old_fec = std::move(fec);
  auto old_fespace = std::move(fespace);
  auto old_values = std::move(values);
  fec = std::make_unique<mfem::H1_FECollection>(1, mesh.Dimension());
  Reset(mesh);
  const auto *h_old = old_values->HostRead();
  auto *h_values = values->HostReadWrite();
  mfem::Array<int> old_dofs, dofs;
  for (int vtx = 0; vtx < mesh.GetNV(); vtx++)
  {
    old_fespace->GetVertexDofs(vtx, old_dofs);
    fespace->GetVertexDofs(vtx, dofs);
    for (int c = 0; c < VDim(); c++)
    {
      h_values[fespace->DofToVDof(dofs[0], c)] =
          h_old[old_fespace->DofToVDof(old_dofs[0], c)];
    }
  }
}

void NodalFields::TransferElements(mfem::Mesh &new_mesh, const std::vector<int> *map)
{
  auto old_fespace = std::move(fespace);
  auto old_values = std::move(values);
  Reset(new_mesh);
  const auto &old_mesh = *old_fespace->GetMesh();
  mfem::Array<int> vdofs;
  mfem::Vector v;
  for (int e = 0; e < old_mesh.GetNE(); e++)
  {
    const int k = map ? (*map)[e] : e;
    if (k < 0)
    {
      continue;
    }
    old_fespace->GetElementVDofs(e, vdofs);
    old_values->GetSubVector(vdofs, v);
    fespace->GetElementVDofs(k, vdofs);
    values->SetSubVector(vdofs, v);
  }
}

void NodalFields::TransferToChildren(mfem::Mesh &new_mesh, const mfem::Array<int> &parents)
{
  // Evaluate the fields of each parent element at the nodes of its children.
  auto old_fespace = std::move(fespace);
  auto old_values = std::move(values);
  Reset(new_mesh);
  const auto &old_mesh = *old_fespace->GetMesh();
  const int vdim = VDim();
  mfem::IsoparametricTransformation T, T_parent;
  mfem::InverseElementTransformation inverse;
  mfem::IntegrationPoint ip;
  mfem::Array<int> vdofs;
  mfem::Vector p(sdim), v(vdim);
  auto *h_values = values->HostReadWrite();
  for (int k = 0; k < new_mesh.GetNE(); k++)
  {
    new_mesh.GetElementTransformation(k, &T);
    old_mesh.GetElementTransformation(parents[k], &T_parent);
    inverse.SetTransformation(T_parent);
    const auto &fe = *fespace->GetFE(k);
    const int nd = fe.GetDof();
    fespace->GetElementVDofs(k, vdofs);
    for (int j = 0; j < nd; j++)
    {
      T.Transform(fe.GetNodes().IntPoint(j), p);
      MFEM_VERIFY(inverse.Transform(p, ip) != mfem::InverseElementTransformation::Unknown,
                  "A node of a split element is not in its parent element!");
      old_values->GetVectorValue(parents[k], ip, v);
      for (int c = 0; c < vdim; c++)
      {
        h_values[vdofs[c * nd + j]] = v(c);
      }
    }
  }
}

void NodalFields::Update()
{
  // On a parallel mesh, the nodal space was updated with the mesh.
  for (auto &gf : nodal)
  {
    gf->Update();
  }
  if (!values)
  {
    return;
  }
  fespace->Update();
  values->Update();
  fespace->UpdatesFinished();
}

NodalFields::Record NodalFields::TakeRecord()
{
  // The space orders the values by component (byNODES).
  Record record;
  if (!nodal.empty())
  {
    const auto &nodal_fespace = *nodal[0]->FESpace();
    const int n = nodal_fespace.GetNDofs();
    record.x = DofPositions(nodal_fespace);
    record.v.SetSize(VDim() * n);
    auto *h_v = record.v.HostWrite();
    for (std::size_t p = 0; p < nodal.size(); p++)
    {
      const auto *h_gf = nodal[p]->HostRead();
      for (int d = 0; d < sdim; d++)
      {
        const std::size_t c = sdim * p + d;
        for (int i = 0; i < n; i++)
        {
          h_v[c * n + i] = h_gf[nodal_fespace.DofToVDof(i, d)];
        }
      }
    }
    Release();
    return record;
  }
  record.x = DofPositions(*fespace);
  record.v.Swap(*values);
  Release();
  return record;
}

void NodalFields::Reassign(mfem::Mesh &mesh, const Record &record)
{
  // The positions are computed from the same nodes, up to rounding.
  const std::size_t n = record.x.size() / sdim;
  const PointIndex index(record.x.data(), n, sdim,
                         Tolerance(record.x.data(), n, sdim, 1.0e-12));
  const int vdim = VDim();
  const auto *h_v = record.v.HostRead();
  if (auto *pmesh = dynamic_cast<mfem::ParMesh *>(&mesh))
  {
    ResetNodal(*pmesh);
    const auto &nodal_fespace = *nodal[0]->FESpace();
    const auto x = DofPositions(nodal_fespace);
    std::vector<double *> h_nodal;
    for (auto &gf : nodal)
    {
      h_nodal.push_back(gf->HostReadWrite());
    }
    std::vector<int> found;
    for (int i = 0; i < nodal_fespace.GetNDofs(); i++)
    {
      index.Find(&x[static_cast<std::size_t>(sdim) * i], found);
      MFEM_VERIFY(!found.empty(),
                  "A node of the mesh is not at a node of the mesh before its change!");
      for (std::size_t p = 0; p < nodal.size(); p++)
      {
        for (int d = 0; d < sdim; d++)
        {
          h_nodal[p][nodal_fespace.DofToVDof(i, d)] = h_v[(sdim * p + d) * n + found[0]];
        }
      }
    }
    return;
  }
  Reset(mesh);
  const auto x = DofPositions(*fespace);
  auto *h_values = values->HostReadWrite();
  std::vector<int> found;
  for (int i = 0; i < fespace->GetNDofs(); i++)
  {
    index.Find(&x[static_cast<std::size_t>(sdim) * i], found);
    MFEM_VERIFY(!found.empty(),
                "A node of the mesh is not at a node of the mesh before its change!");
    for (int c = 0; c < vdim; c++)
    {
      h_values[fespace->DofToVDof(i, c)] = h_v[c * n + found[0]];
    }
  }
}

void NodalFields::EnsurePositions()
{
  if (positions.empty())
  {
    positions = DofPositions(*fespace);
  }
}

std::vector<double> NodalFields::ExtractPart(const std::vector<int> &elements)
{
  EnsurePositions();
  std::vector<int> dofs;
  in_part.resize(fespace->GetNDofs(), 0);
  mfem::Array<int> element_dofs;
  for (const int e : elements)
  {
    fespace->GetElementDofs(e, element_dofs);
    for (const int i : element_dofs)
    {
      if (!in_part[i])
      {
        in_part[i] = 1;
        dofs.push_back(i);
      }
    }
  }
  for (const int i : dofs)
  {
    in_part[i] = 0;
  }
  const std::size_t n = dofs.size();
  const int vdim = VDim();
  std::vector<double> data(n * (sdim + vdim));
  const auto *h_v = values->HostRead();
  for (std::size_t k = 0; k < n; k++)
  {
    for (int c = 0; c < sdim; c++)
    {
      data[sdim * k + c] = positions[static_cast<std::size_t>(sdim) * dofs[k] + c];
    }
    for (int c = 0; c < vdim; c++)
    {
      data[(sdim + c) * n + k] = h_v[fespace->DofToVDof(dofs[k], c)];
    }
  }
  return data;
}

void NodalFields::SetPart(mfem::ParMesh &pmesh, const std::vector<double> &part)
{
  const auto n_x = part.size() / (sdim + VDim()) * sdim;
  Record record;
  record.x.assign(part.begin(), part.begin() + n_x);
  record.v.SetSize(static_cast<int>(part.size() - n_x));
  std::copy(part.begin() + n_x, part.end(), record.v.HostWrite());
  Reassign(pmesh, record);
}

NodalFields::Record NodalFields::GatherRecord()
{
  MFEM_VERIFY(!nodal.empty(), "The design velocities are not on a parallel mesh!");
  const auto &nodal_fespace = *nodal[0]->ParFESpace();
  MPI_Comm comm = nodal_fespace.GetComm();
  const int vdim = VDim(), stride = sdim + vdim;

  // The positions and values of the DOFs which each process owns, point by point.
  std::vector<double> local;
  const auto *h_X = nodal_fespace.GetParMesh()->GetNodes()->HostRead();
  std::vector<const double *> h_nodal;
  for (const auto &gf : nodal)
  {
    h_nodal.push_back(gf->HostRead());
  }
  for (int i = 0; i < nodal_fespace.GetNDofs(); i++)
  {
    if (nodal_fespace.GetLocalTDofNumber(nodal_fespace.DofToVDof(i, 0)) < 0)
    {
      continue;
    }
    for (int d = 0; d < sdim; d++)
    {
      local.push_back(h_X[nodal_fespace.DofToVDof(i, d)]);
    }
    for (std::size_t p = 0; p < nodal.size(); p++)
    {
      for (int d = 0; d < sdim; d++)
      {
        local.push_back(h_nodal[p][nodal_fespace.DofToVDof(i, d)]);
      }
    }
  }
  Release();
  const int count = static_cast<int>(local.size());
  MFEM_VERIFY(local.size() == static_cast<std::size_t>(count),
              "Overflow error gathering the design velocities!");
  const bool root = Mpi::Root(comm);
  std::vector<int> counts(root ? Mpi::Size(comm) : 0), displs(counts.size(), 0);
  MPI_Gather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);
  long long total = 0;
  for (std::size_t r = 0; r < counts.size(); r++)
  {
    MFEM_VERIFY(total <= std::numeric_limits<int>::max(),
                "Overflow error gathering the design velocities!");
    displs[r] = static_cast<int>(total);
    total += counts[r];
  }
  std::vector<double> all(root ? total : 0);
  MPI_Gatherv(local.data(), count, MPI_DOUBLE, all.data(), counts.data(), displs.data(),
              MPI_DOUBLE, 0, comm);
  std::vector<double>().swap(local);

  // The record: the positions point by point, the values component by component.
  Record record;
  if (root)
  {
    const std::size_t n = all.size() / stride;
    record.x.resize(n * sdim);
    record.v.SetSize(static_cast<int>(n * vdim));
    auto *h_v = record.v.HostWrite();
    for (std::size_t j = 0; j < n; j++)
    {
      for (int d = 0; d < sdim; d++)
      {
        record.x[j * sdim + d] = all[j * stride + d];
      }
      for (int c = 0; c < vdim; c++)
      {
        h_v[c * n + j] = all[j * stride + sdim + c];
      }
    }
  }
  return record;
}

void NodalFields::Copy(mfem::Mesh &mesh)
{
  auto old = std::move(nodal);
  ResetNodal(dynamic_cast<mfem::ParMesh &>(mesh));
  for (std::size_t p = 0; p < nodal.size(); p++)
  {
    MFEM_VERIFY(nodal[p]->Size() == old[p]->Size(),
                "The copy of the mesh of the design velocities has other nodes!");
    nodal[p]->Swap(*old[p]);
  }
}

void NodalFields::Release()
{
  std::vector<char>().swap(in_part);
  std::vector<double>().swap(positions);
  nodal.clear();
  values.reset();
  fespace.reset();
}

void NodalFields::Broadcast(MPI_Comm comm)
{
  int n = static_cast<int>(names.size());
  Mpi::Broadcast(1, &n, 0, comm);
  names.resize(n);
  for (auto &name : names)
  {
    int length = static_cast<int>(name.size());
    Mpi::Broadcast(1, &length, 0, comm);
    name.resize(length);
    Mpi::Broadcast(length, name.data(), 0, comm);
  }
  Mpi::Broadcast(1, &sdim, 0, comm);
  std::string fec_name = fec ? fec->Name() : "";
  int length = static_cast<int>(fec_name.size());
  Mpi::Broadcast(1, &length, 0, comm);
  fec_name.resize(length);
  Mpi::Broadcast(length, fec_name.data(), 0, comm);
  if (!fec)
  {
    fec.reset(mfem::FiniteElementCollection::New(fec_name.c_str()));
  }
}

bool MovedFileNodes(const mfem::Mesh &mesh, const std::string &mesh_file)
{
  const auto *nodes = mesh.GetNodes();
  MFEM_VERIFY(nodes, "The nodes of a mesh file need the nodes of its mesh!");
  if (nodes->FESpace()->GetMaxElementOrder() < 3)
  {
    return false;
  }
  mfem::named_ifgzstream fi(mesh_file);
  std::string header;
  fi >> header;
  return header == "$MeshFormat";
}

std::unique_ptr<mfem::GridFunction> FileNodes(const mfem::Mesh &mesh,
                                              const std::string &mesh_file)
{
  const auto *nodes = mesh.GetNodes();
  const bool uniform = MovedFileNodes(mesh, mesh_file);
  const auto &fespace = *nodes->FESpace();
  const int order = fespace.GetMaxElementOrder();

  // The positions, point by point.
  const int sdim = mesh.SpaceDimension();
  auto *fec = uniform ? new mfem::H1_FECollection(order, mesh.Dimension(),
                                                  mfem::BasisType::ClosedUniform)
                      : mfem::FiniteElementCollection::New(fespace.FEColl()->Name());
  auto *file_fespace = new mfem::FiniteElementSpace(const_cast<mfem::Mesh *>(&mesh), fec,
                                                    sdim, mfem::Ordering::byVDIM);
  auto x = std::make_unique<mfem::GridFunction>(file_fespace);
  x->MakeOwner(fec);
  if (uniform)
  {
    Interpolate(*nodes, *x);
  }
  else
  {
    const auto *h_nodes = nodes->HostRead();
    auto *h_x = x->HostWrite();
    for (int i = 0; i < fespace.GetNDofs(); i++)
    {
      for (int d = 0; d < sdim; d++)
      {
        h_x[file_fespace->DofToVDof(i, d)] = h_nodes[fespace.DofToVDof(i, d)];
      }
    }
  }
  return x;
}

}  // namespace palace::mesh
