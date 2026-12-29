// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The location of the placed stored walls in the device mesh (design note 19.4 (1), 19.8
// (6), 19.9) and the device field's values at their vertices (19.5, 19.7): the part of the
// mesh side (identificationv2field.hpp) that calls the surface-response locator. This unit
// is compiled as the operator's unit is (contraction on, not among Identification v2's
// contraction-off units): the locator's inline class bodies then have one compiled form in
// every binary that links both.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <span>
#include <vector>
#include <mfem.hpp>
#include "models/identificationv2field.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2walk.hpp"
#include "models/surfaceresponselocator.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"

namespace palace::identv2
{

namespace
{

// The second pass's answer a point (design note 19.8 (6)): the distance to the nearest
// boundary face, that face's canonical vertices (x y z of the three, sorted by x, then y,
// then z) and the answering rank; +inf throughout for none. Ordered lexicographically: the
// smallest over the ranks is a property of the mesh (a boundary face has one cell).
constexpr int kNearestValues = 11;

void NearestMin(void *in, void *inout, int *len, MPI_Datatype *)
{
  const auto *a = static_cast<const double *>(in);
  auto *b = static_cast<double *>(inout);
  for (int i = 0; i < *len; i++)
  {
    const double *x = a + kNearestValues * i;
    double *y = b + kNearestValues * i;
    if (std::lexicographical_compare(x, x + kNearestValues, y, y + kNearestValues))
    {
      std::copy_n(x, kNearestValues, y);
    }
  }
}

}  // namespace

// The reference coordinates of `point` in `element`, the cell's map extended beyond it: a
// straight-sided tetrahedron by its affine map (its vertices in the element's order), else
// MFEM's Newton iteration without the projection onto the reference cell. (Declared in
// identificationv2walk.hpp: the ruled form's walk evaluates its rule points by it.)
mfem::IntegrationPoint ExtendedReference(mfem::ParMesh &mesh, int element,
                                         const std::array<double, 3> &point)
{
  mfem::IntegrationPoint ip;
  const bool linear =
      !mesh.GetNodes() || mesh.GetNodes()->FESpace()->GetMaxElementOrder() == 1;
  if (linear && mesh.GetElement(element)->GetGeometryType() == mfem::Geometry::TETRAHEDRON)
  {
    // Its corners from the nodes (WalkVertex) hold for continuous Nodes only: on
    // discontinuous (periodic) Nodes WalkVertex would read MFEM's vertex array.
    MFEM_VERIFY(!mesh.GetNodes() || !mesh.GetNodes()->FESpace()->IsDGSpace(),
                "ExtendedReference reads continuous Nodes only: a mesh with discontinuous "
                "(periodic) Nodes is not extended (ruling P7-R58)!");
    const int *v = mesh.GetElement(element)->GetVertices();
    const auto v0 = WalkVertex(mesh, v[0]);  // the walk's vertex read (ruling P7-R47)
    std::array<std::array<double, 3>, 4> e;  // the three edges from v0, then the point
    for (int k = 0; k < 3; k++)
    {
      const auto vk = WalkVertex(mesh, v[k + 1]);
      for (int d = 0; d < 3; d++)
      {
        e[k][d] = vk[d] - v0[d];
      }
    }
    for (int d = 0; d < 3; d++)
    {
      e[3][d] = point[d] - v0[d];
    }
    const auto det = [](const auto &x, const auto &y, const auto &z)
    {
      return x[0] * (y[1] * z[2] - y[2] * z[1]) - x[1] * (y[0] * z[2] - y[2] * z[0]) +
             x[2] * (y[0] * z[1] - y[1] * z[0]);
    };
    const double J = det(e[0], e[1], e[2]);
    ip.Set3(det(e[3], e[1], e[2]) / J, det(e[0], e[3], e[2]) / J,
            det(e[0], e[1], e[3]) / J);
    return ip;
  }
  auto &T = *mesh.GetElementTransformation(element);
  mfem::InverseElementTransformation inverse(&T);
  inverse.SetSolverType(mfem::InverseElementTransformation::Newton);
  inverse.SetInitialGuessType(mfem::InverseElementTransformation::Center);
  mfem::Vector x(const_cast<double *>(point.data()), 3);
  inverse.Transform(x, ip);
  return ip;
}

namespace
{

// This rank's answer for one second-pass point: over the cells whose boxes expanded by
// delta_out hold it, their faces on the mesh's boundary (the domain's wall or a crack side;
// not a face shared with another rank), the nearest by the distance from the point to the
// triangle of the face's canonical vertices, ties by those vertices; `element` its cell.
void LocalNearest(mfem::ParMesh &mesh, ElementPointLocator &cells,
                  const std::set<int> &shared_faces, const std::array<double, 3> &point,
                  double delta_out, int rank, double *best, int &element)
{
  std::fill_n(best, kNearestValues, std::numeric_limits<double>::infinity());
  element = -1;
  int found = -1;
  mfem::IntegrationPoint ip;
  std::vector<int> candidates;
  cells.Find(point, delta_out, found, ip, candidates);  // the candidates alone are read
  mfem::Array<int> faces, orientations, vertices;
  for (const int cell : candidates)
  {
    mesh.GetElementFaces(cell, faces, orientations);
    for (const int face : faces)
    {
      mesh.GetFaceVertices(face, vertices);
      if (!mesh.GetFaceInformation(face).IsBoundary() || shared_faces.contains(face) ||
          vertices.Size() != 3)
      {
        continue;
      }
      // The face's vertices from the nodes: one vertex, one value on every rank (the vertex
      // array holds a rank's average over its local cells where the mesh has Nodes:
      // P7-R48).
      std::array<std::array<double, 3>, 3> t;
      for (int k = 0; k < 3; k++)
      {
        t[k] = mesh::GetVertexCoordinates(mesh, vertices[k]);
      }
      std::sort(t.begin(), t.end());
      const auto q = ClosestPointOnTriangle(point, t[0], t[1], t[2]);
      std::array<double, kNearestValues> answer;
      answer[0] = std::sqrt((point[0] - q[0]) * (point[0] - q[0]) +
                            (point[1] - q[1]) * (point[1] - q[1]) +
                            (point[2] - q[2]) * (point[2] - q[2]));
      for (int k = 0; k < 3; k++)
      {
        std::copy_n(t[k].begin(), 3, answer.begin() + 1 + 3 * k);
      }
      answer[10] = rank;
      if (std::lexicographical_compare(answer.begin(), answer.end(), best,
                                       best + kNearestValues))
      {
        std::copy(answer.begin(), answer.end(), best);
        element = cell;
      }
    }
  }
}

// THE SECOND PASS (design note 19.8 (6)) over the vertices the locator found in no cell (by
// their index in `walls`): every rank answers for every such vertex of every rank (they
// are gathered: a vertex beyond the domain's wall is rare), the smallest answer over the
// ranks decides, and the deciding rank sends the cell and the extended reference
// coordinates to the vertex's rank when the distance is at most delta_out.
void SecondPass(mfem::ParMesh &mesh, LocatedWalls &walls,
                const std::vector<std::size_t> &unresolved, double delta_out)
{
  MPI_Comm comm = mesh.GetComm();
  const int size = Mpi::Size(comm), me = Mpi::Rank(comm);
  const int count = static_cast<int>(unresolved.size());
  std::vector<int> counts(size), displs(size + 1, 0), counts3(size), displs3(size);
  Mpi::Allgather(1, &count, counts.data(), comm);
  for (int r = 0; r < size; r++)
  {
    displs[r + 1] = displs[r] + counts[r];
    counts3[r] = 3 * counts[r];
    displs3[r] = 3 * displs[r];
  }
  const int total = displs[size];
  if (total == 0)
  {
    return;
  }
  std::vector<double> mine, all(3 * static_cast<std::size_t>(total));
  for (const auto v : unresolved)
  {
    mine.insert(mine.end(), walls.points.begin() + 3 * v, walls.points.begin() + 3 * v + 3);
  }
  Mpi::Allgatherv(3 * count, mine.data(), all.data(), counts3.data(), displs3.data(), comm);
  std::set<int> shared_faces;
  for (int i = 0; i < mesh.GetNSharedFaces(); i++)
  {
    shared_faces.insert(mesh.GetSharedFace(i));
  }
  ElementPointLocator cells(mesh, 3);
  std::vector<double> best(kNearestValues * static_cast<std::size_t>(total));
  std::vector<int> element(total, -1);
  for (int j = 0; j < total; j++)
  {
    const std::array<double, 3> x = {all[3 * j], all[3 * j + 1], all[3 * j + 2]};
    LocalNearest(mesh, cells, shared_faces, x, delta_out, me,
                 best.data() + kNearestValues * j, element[j]);
  }
  MPI_Datatype answer;
  MPI_Type_contiguous(kNearestValues, MPI_DOUBLE, &answer);
  MPI_Type_commit(&answer);
  MPI_Op nearest;
  MPI_Op_create(&NearestMin, 1, &nearest);
  MPI_Allreduce(MPI_IN_PLACE, best.data(), total, answer, nearest, comm);
  MPI_Op_free(&nearest);
  MPI_Type_free(&answer);

  // The deciding rank's cell and reference coordinates, to the vertex's rank: (its index in
  // that rank's list, the cell, the three reference coordinates).
  constexpr int kAnswer = 5;
  std::vector<std::vector<double>> to(size);
  for (int j = 0; j < total; j++)
  {
    const double *b = best.data() + kNearestValues * j;
    if (b[0] <= delta_out && b[10] == me)
    {
      const int origin =
          static_cast<int>(std::upper_bound(displs.begin(), displs.end(), j) -
                           displs.begin()) -
          1;
      const std::array<double, 3> x = {all[3 * j], all[3 * j + 1], all[3 * j + 2]};
      const auto ip = ExtendedReference(mesh, element[j], x);
      to[origin].insert(to[origin].end(),
                        {double(j - displs[origin]), double(element[j]), ip.x, ip.y, ip.z});
    }
  }
  std::vector<int> send(size), recv(size), sdispl(size + 1, 0), rdispl(size + 1, 0);
  std::vector<double> packed;
  for (int r = 0; r < size; r++)
  {
    send[r] = static_cast<int>(to[r].size());
    sdispl[r + 1] = sdispl[r] + send[r];
    packed.insert(packed.end(), to[r].begin(), to[r].end());
  }
  Mpi::Alltoall(1, send.data(), recv.data(), comm);
  for (int r = 0; r < size; r++)
  {
    rdispl[r + 1] = rdispl[r] + recv[r];
  }
  std::vector<double> got(rdispl[size]);
  Mpi::Alltoallv(packed.data(), send.data(), sdispl.data(), got.data(), recv.data(),
                 rdispl.data(), comm);
  for (int k = 0; k < count; k++)
  {
    walls.outside[unresolved[k]] = best[kNearestValues * (displs[me] + k)];
  }
  for (int r = 0; r < size; r++)
  {
    for (int at = rdispl[r]; at < rdispl[r + 1]; at += kAnswer)
    {
      const auto v = unresolved[static_cast<std::size_t>(got[at])];
      walls.rank[v] = r;
      walls.element[v] = static_cast<int>(got[at + 1]);
      std::copy_n(got.begin() + at + 2, 3, walls.reference.begin() + 3 * v);
    }
  }
}

}  // namespace

LocatedWalls LocatePlacedWalls(mfem::ParMesh &mesh, const std::vector<Placement> &block,
                               const HeldEntries &held, double length_scale,
                               double delta_out)
{
  MFEM_VERIFY(mesh.Dimension() == 3 && mesh.SpaceDimension() == 3,
              "Stored 3D walls are placed in a three-dimensional device mesh!");
  LocatedWalls walls;
  walls.offsets.push_back(0);
  for (const auto &p : block)
  {
    const auto it = p.build.empty() ? held.builds.end() : held.builds.find(p.build);
    MFEM_VERIFY(p.build.empty() || it != held.builds.end(),
                "A placement's build " << p.build << " is not held!");
    // Only a BUILT build is placed (the page's R10 STATE): a NOT-BUILT or WALL build, one
    // refused, without arrays or not a 3D wall is not, nor one whose reading pair composes
    // no frame (H2: READING), nor a placement no candidate serves; each is the fallback's.
    std::optional<PlacedFrame> frame;
    if (it != held.builds.end())
    {
      const auto &b = it->second;
      frame = (b.row.state == "BUILT" && b.has_arrays && !b.refusal &&
               b.stored.wall_dimension == 2)
                  ? ComposePlacedFrame(p, p.reading, b)
                  : std::nullopt;
    }
    walls.unplaced.push_back(!frame);
    if (frame)
    {
      const auto &X = it->second.stored.X;
      for (std::size_t v = 0; v < X.size() / 3; v++)
      {
        const auto u = PlacedPoint(*frame, X.data() + 3 * v);  // um, then the mesh's unit
        walls.points.insert(walls.points.end(), {u[0] * length_scale, u[1] * length_scale,
                                                 u[2] * length_scale});
      }
    }
    walls.offsets.push_back(walls.points.size() / 3);
  }
  // The first pass: the locator (coordinates by nodes; no gslib fallback: a vertex in no
  // cell is decided by the second pass alone).
  const std::size_t n = walls.points.size() / 3;
  walls.rank.assign(n, -1);
  walls.element.assign(n, -1);
  walls.reference.assign(3 * n, 0.0);
  walls.outside.assign(n, 0.0);
  mfem::Vector xyz(static_cast<int>(3 * n));
  for (std::size_t v = 0; v < n; v++)
  {
    for (int d = 0; d < 3; d++)
    {
      xyz(static_cast<int>(d * n + v)) = walls.points[3 * v + d];
    }
  }
  // Its parts by rank (log only): the locator; the second pass; the vertices' counts.
  const auto since = [](std::chrono::steady_clock::time_point t)
  { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); };
  auto part_started = std::chrono::steady_clock::now();
  // the candidates by cell, the cell's length taken from the mesh
  DistributedPointLocator locator(mesh, 3, 0, kLocatorReceiveBarBytes, 0.0);
  const auto found = locator.Locate(xyz, nullptr, false);
  {
    const auto &st = locator.Stats();  // log only
    ServingLocatorParts(st.scan, st.calls, st.answers, static_cast<double>(st.rounds),
                        static_cast<double>(st.sent), static_cast<double>(st.received));
    ServingPartAdd("the point locator's points (count)", static_cast<double>(st.points));
    ServingPartAdd("the point locator's first points of a cell (count)",
                   static_cast<double>(st.firsts));
    ServingPartAdd("the point locator's cells learned (count)",
                   static_cast<double>(st.cells));
    // each locator's largest, added over the stage's locators (the parts add): with
    // the locators' count the reader has the mean of the largest
    ServingPartAdd("the point locator's largest receive of a round, added over the "
                   "locators (count)",
                   static_cast<double>(st.most_received));
    ServingPartAdd("the point locator's largest message to one rank, added over the "
                   "locators (count)",
                   static_cast<double>(st.largest_message));
    ServingPartAdd("the point locator's locators (count)", 1.0);
    ServingPartAdd("the point locator's counts' call", st.calls_counts);
    ServingPartAdd("the point locator's coordinates' call", st.calls_coordinates);
    ServingPartAdd("the point locator's answers' call", st.calls_answers);
    ServingPartAdd("the point locator's declined attempts (count)",
                   static_cast<double>(st.declined));
    ServingPartAdd("the point locator's ranks sent to, added over the rounds (count)",
                   static_cast<double>(st.destinations));
  }
  ServingPartAdd("of the walls located: the locator", since(part_started));
  ServingPartAdd("the walls' vertices located (count)", static_cast<double>(n));
  const int size = Mpi::Size(mesh.GetComm());
  std::vector<std::size_t> unresolved;
  for (std::size_t v = 0; v < n; v++)
  {
    if (found.owners[v] < size)
    {
      walls.rank[v] = found.owners[v];
      walls.element[v] = found.elements[v];
      std::copy_n(found.references.begin() + 3 * v, 3, walls.reference.begin() + 3 * v);
    }
    else
    {
      unresolved.push_back(v);
    }
  }
  part_started = std::chrono::steady_clock::now();
  SecondPass(mesh, walls, unresolved, delta_out);
  ServingPartAdd("of the walls located: the second pass", since(part_started));
  ServingPartAdd("the walls' vertices no cell held at the first pass (count)",
                 static_cast<double>(unresolved.size()));
  for (std::size_t p = 0; p < block.size(); p++)
  {
    walls.drive.push_back(static_cast<std::size_t>(
        std::count(walls.rank.begin() + walls.offsets[p],
                   walls.rank.begin() + walls.offsets[p + 1], -1)));
  }
  return walls;
}

std::vector<std::vector<double>>
EvaluatePlacedVertices(const LocatedWalls &walls,
                       std::span<const mfem::ParGridFunction *const> fields, MPI_Comm comm)
{
  const int size = Mpi::Size(comm);
  const std::size_t n = walls.rank.size(), F = fields.size();
  // The requests, in vertex order a cell rank: the cell, then its three reference
  // coordinates.
  std::vector<int> send(size, 0), recv(size), sdispl(size + 1, 0), rdispl(size + 1, 0);
  for (const int r : walls.rank)
  {
    if (r >= 0)
    {
      send[r] += 4;
    }
  }
  for (int r = 0; r < size; r++)
  {
    sdispl[r + 1] = sdispl[r] + send[r];
  }
  std::vector<double> requests(sdispl[size]);
  std::vector<int> cursor(sdispl.begin(), sdispl.end() - 1);
  for (std::size_t v = 0; v < n; v++)
  {
    if (const int r = walls.rank[v]; r >= 0)
    {
      requests[cursor[r]++] = walls.element[v];
      std::copy_n(walls.reference.begin() + 3 * v, 3, requests.begin() + cursor[r]);
      cursor[r] += 3;
    }
  }
  Mpi::Alltoall(1, send.data(), recv.data(), comm);
  for (int r = 0; r < size; r++)
  {
    rdispl[r + 1] = rdispl[r] + recv[r];
  }
  std::vector<double> asked(rdispl[size]);
  Mpi::Alltoallv(requests.data(), send.data(), sdispl.data(), asked.data(), recv.data(),
                 rdispl.data(), comm);
  // The cell rank's values from its local dofs, F a request, in the requests' order.
  std::vector<double> answers;
  answers.reserve(asked.size() / 4 * F);
  mfem::IntegrationPoint ip;
  for (std::size_t at = 0; at < asked.size(); at += 4)
  {
    ip.Set3(asked[at + 1], asked[at + 2], asked[at + 3]);
    for (const auto *field : fields)
    {
      answers.push_back(field->GetValue(static_cast<int>(asked[at]), ip));
    }
  }
  std::vector<int> back(size), got(size), bdispl(size + 1, 0), gdispl(size + 1, 0);
  for (int r = 0; r < size; r++)
  {
    back[r] = recv[r] / 4 * static_cast<int>(F);
    got[r] = send[r] / 4 * static_cast<int>(F);
    bdispl[r + 1] = bdispl[r] + back[r];
    gdispl[r + 1] = gdispl[r] + got[r];
  }
  std::vector<double> values_back(gdispl[size]);
  Mpi::Alltoallv(answers.data(), back.data(), bdispl.data(), values_back.data(), got.data(),
                 gdispl.data(), comm);
  std::vector<std::vector<double>> values(
      F, std::vector<double>(n, std::numeric_limits<double>::quiet_NaN()));
  std::vector<int> next(gdispl.begin(), gdispl.end() - 1);
  for (std::size_t v = 0; v < n; v++)
  {
    if (const int r = walls.rank[v]; r >= 0)
    {
      for (std::size_t f = 0; f < F; f++)
      {
        values[f][v] = values_back[next[r]++];
      }
    }
  }
  return values;
}

}  // namespace palace::identv2
