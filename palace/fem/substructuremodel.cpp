// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "substructuremodel.hpp"

#include <algorithm>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <fmt/format.h>
#include "fem/substructure.hpp"
#include "linalg/lowertriangle.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/outputdir.hpp"
#include "utils/outputfile.hpp"

namespace palace::substructuring
{

std::string SaveModelPath(const IoData &iodata)
{
  const auto &sub = iodata.solver.substructuring;
  if (!sub || sub->Online() || !sub->save_model)
  {
    return {};
  }
  return (std::filesystem::path(iodata.problem.output) / "environment.model").string();
}

namespace
{

// The tag and the size of a record.
constexpr long long kRecordHead = sizeof(std::uint32_t) + sizeof(long long);

}  // namespace

ModelFile ModelFile::Read(const std::string &path, MPI_Comm comm)
{
  int head[2] = {-1, 0};        // version, incomplete
  std::vector<long long> flat;  // tag, position and size of each record
  if (Mpi::Root(comm))
  {
    std::ifstream f(path, std::ios::binary | std::ios::ate);
    if (f)
    {
      const long long end = static_cast<long long>(f.tellg());
      f.seekg(0);
      std::uint32_t mv[2] = {0, 0};
      head[0] = 0;
      if (f.read(reinterpret_cast<char *>(mv), sizeof(mv)) && mv[0] == kMagic)
      {
        head[0] = static_cast<int>(mv[1]);
        long long pos = sizeof(mv);
        while (pos < end)
        {
          std::uint32_t tag = 0;
          long long size = -1;
          f.seekg(pos);
          f.read(reinterpret_cast<char *>(&tag), sizeof(tag));
          f.read(reinterpret_cast<char *>(&size), sizeof(size));
          if (!f || size < 0 || size > end - pos - kRecordHead)
          {
            head[1] = 1;
            break;
          }
          flat.insert(flat.end(), {static_cast<long long>(tag), pos + kRecordHead, size});
          pos += kRecordHead + size;
        }
      }
    }
  }
  Mpi::Broadcast(2, head, 0, comm);
  int n = static_cast<int>(flat.size());
  Mpi::Broadcast(1, &n, 0, comm);
  flat.resize(n);
  Mpi::Broadcast(n, flat.data(), 0, comm);
  ModelFile file;
  file.version = head[0];
  file.incomplete = head[1];
  for (int i = 0; i < n; i += 3)
  {
    file.records.push_back({static_cast<std::uint32_t>(flat[i]), flat[i + 1], flat[i + 2]});
  }
  return file;
}

const ModelFile::Record *ModelFile::Find(std::uint32_t tag) const
{
  for (auto r = records.rbegin(); r != records.rend(); ++r)
  {
    if (r->tag == tag)
    {
      return &*r;
    }
  }
  return nullptr;
}

std::vector<char> ModelFile::ReadPayload(const std::string &path, const Record &r,
                                         MPI_Comm comm)
{
  std::vector<char> payload;
  long long size = 0;
  if (Mpi::Root(comm))
  {
    std::ifstream f(path, std::ios::binary);
    payload.resize(r.size);
    f.seekg(r.pos);
    f.read(payload.data(), r.size);
    size = f ? r.size : 0;
  }
  Mpi::Broadcast(1, &size, 0, comm);
  payload.resize(size);
  for (long long i = 0; i < size; i += std::numeric_limits<int>::max())
  {
    const int m =
        static_cast<int>(std::min<long long>(std::numeric_limits<int>::max(), size - i));
    MPI_Bcast(payload.data() + i, m, MPI_BYTE, 0, comm);
  }
  return payload;
}

void ModelFile::Create(const std::string &path, MPI_Comm comm)
{
  ApplyOnRootFilesystem(comm, fmt::format("Writing the substructuring model \"{}\"", path),
                        [&]()
                        {
                          internal::ReplaceFile(
                              path,
                              [](std::ostream &f)
                              {
                                const std::uint32_t mv[2] = {kMagic, kVersion};
                                f.write(reinterpret_cast<const char *>(mv), sizeof(mv));
                              });
                        });
}

void ModelFile::CheckWritable(const std::string &path, MPI_Comm comm)
{
  ApplyOnRootFilesystem(
      comm, fmt::format("Writing the substructuring model \"{}\"", path),
      [&]() { internal::WriteFile(path, [](std::ostream &) {}, std::ios::app); });
}

void ModelFile::Append(const std::string &path, MPI_Comm comm, std::uint32_t tag,
                       long long size, const std::function<void(std::ostream &)> &write,
                       const std::function<void()> &others)
{
  if (!Mpi::Root(comm) && others)
  {
    others();
  }
  ApplyOnRootFilesystem(
      comm, fmt::format("Writing the substructuring model \"{}\"", path),
      [&]()
      {
        long long written = 0;
        internal::WriteFile(
            path,
            [&](std::ostream &f)
            {
              f.write(reinterpret_cast<const char *>(&tag), sizeof(tag));
              f.write(reinterpret_cast<const char *>(&size), sizeof(size));
              const long long start = static_cast<long long>(f.tellp());
              write(f);
              written = static_cast<long long>(f.tellp()) - start;
            },
            std::ios::app);
        if (written != size)
        {
          throw std::runtime_error(fmt::format(
              "A record of the model holds {:d} bytes instead of {:d}", written, size));
        }
      });
}

void ModelFile::AppendBytes(const std::string &path, MPI_Comm comm, std::uint32_t tag,
                            const std::string &bytes)
{
  Append(path, comm, tag, static_cast<long long>(bytes.size()), [&](std::ostream &f)
         { f.write(bytes.data(), static_cast<std::streamsize>(bytes.size())); });
}

std::optional<std::string> ModelFile::ReadBytes(const std::string &path, std::uint32_t tag,
                                                MPI_Comm comm)
{
  const ModelFile file = Read(path, comm);
  const Record *r = (file.version == static_cast<int>(kVersion)) ? file.Find(tag) : nullptr;
  if (!r)
  {
    return std::nullopt;
  }
  const std::vector<char> p = ReadPayload(path, *r, comm);
  if (p.size() != static_cast<std::size_t>(r->size))
  {
    return std::nullopt;
  }
  return std::string(p.begin(), p.end());
}

void InterfaceRecords::Append(const std::string &path, MPI_Comm comm) const
{
  MFEM_VERIFY(signatures.size() == static_cast<std::size_t>(n) * width,
              "Invalid interface records of a substructuring model!");
  const int head[2] = {n, width};
  ModelFile::Append(
      path, comm, kSignaturesTag,
      static_cast<long long>(sizeof(head) + sizeof(double) * signatures.size()),
      [&](std::ostream &f)
      {
        f.write(reinterpret_cast<const char *>(head), sizeof(head));
        f.write(reinterpret_cast<const char *>(signatures.data()),
                static_cast<std::streamsize>(sizeof(double) * signatures.size()));
      });
  ModelFile::Append(path, comm, kLengthTag, sizeof(double), [&](std::ostream &f)
                    { f.write(reinterpret_cast<const char *>(&length), sizeof(double)); });
}

bool InterfaceRecords::Read(const std::string &path, const ModelFile &file, MPI_Comm comm)
{
  const auto *s = file.Find(kSignaturesTag), *l = file.Find(kLengthTag);
  int head[2] = {0, 0};
  if (!s || !l || s->size < static_cast<long long>(sizeof(head)) ||
      l->size != static_cast<long long>(sizeof(double)))
  {
    return false;
  }
  const std::vector<char> p = ModelFile::ReadPayload(path, *s, comm),
                          q = ModelFile::ReadPayload(path, *l, comm);
  if (p.size() < sizeof(head) || q.size() != sizeof(double))
  {
    return false;
  }
  std::memcpy(head, p.data(), sizeof(head));
  // The sizes, in floating point, against the record before anything is allocated.
  if (head[0] < 0 || head[1] <= 0 ||
      static_cast<double>(head[0]) * head[1] * sizeof(double) !=
          static_cast<double>(p.size() - sizeof(head)))
  {
    return false;
  }
  n = head[0];
  width = head[1];
  signatures.resize(static_cast<std::size_t>(n) * width);
  std::memcpy(signatures.data(), p.data() + sizeof(head),
              sizeof(double) * signatures.size());
  std::memcpy(&length, q.data(), sizeof(double));
  return true;
}

ClusterRecord ClusterRecord::Make(double tol, const std::vector<double> &signatures,
                                  int width)
{
  if (!(tol > 0.0))
  {
    return {};
  }
  const int n = static_cast<int>(signatures.size() / width);
  return {tol, BisectPoints(SignaturePoints(signatures, width),
                            std::clamp(n / 16, kMinLeaf, kMaxLeaf))};
}

std::shared_ptr<const BlrLayout> ClusterRecord::Layout(MPI_Comm comm) const
{
  return std::make_shared<const BlrLayout>(comm, PointClusters(clusters));
}

void ClusterRecord::Append(const std::string &path, MPI_Comm comm) const
{
  const int nc = clusters.Size();
  const auto &off = clusters.offset, &perm = clusters.perm;
  ModelFile::Append(
      path, comm, kTag,
      static_cast<long long>(sizeof(double) + sizeof(int) * (1 + off.size() + perm.size())),
      [&](std::ostream &f)
      {
        f.write(reinterpret_cast<const char *>(&tol), sizeof(double));
        f.write(reinterpret_cast<const char *>(&nc), sizeof(int));
        f.write(reinterpret_cast<const char *>(off.data()),
                static_cast<std::streamsize>(sizeof(int) * off.size()));
        f.write(reinterpret_cast<const char *>(perm.data()),
                static_cast<std::streamsize>(sizeof(int) * perm.size()));
      });
}

bool ClusterRecord::Read(const std::string &path, const ModelFile &file, int n,
                         MPI_Comm comm)
{
  const auto *r = file.Find(kTag);
  if (!r)
  {
    return false;
  }
  const std::vector<char> p = ModelFile::ReadPayload(path, *r, comm);
  int nc = -1;
  double t = 0.0;
  if (p.size() >= sizeof(double) + sizeof(int))
  {
    std::memcpy(&t, p.data(), sizeof(double));
    std::memcpy(&nc, p.data() + sizeof(double), sizeof(int));
  }
  if (nc < 0 || !(t > 0.0) ||
      p.size() != sizeof(double) + sizeof(int) * (2 + static_cast<std::size_t>(nc) + n))
  {
    return false;
  }
  std::vector<int> off(nc + 1), perm(n);
  const char *q = p.data() + sizeof(double) + sizeof(int);
  std::memcpy(off.data(), q, sizeof(int) * off.size());
  std::memcpy(perm.data(), q + sizeof(int) * off.size(), sizeof(int) * perm.size());
  if (!PointClusters::Valid(perm, off))
  {
    return false;
  }
  tol = t;
  clusters = PointClusters(std::move(perm), std::move(off));
  return true;
}

std::size_t CompressedBytes(const PointClusters &clusters, const std::vector<int> &ranks,
                            std::size_t scalar_bytes)
{
  const int nc = clusters.Size();
  MFEM_VERIFY(static_cast<long long>(ranks.size()) == TriangleSize(nc),
              "The blocks of a compressed record are not those of its clusters!");
  std::size_t entries = 0, b = 0;
  for (int j = 0; j < nc; j++)
  {
    for (int i = j; i < nc; i++)
    {
      entries += BlrSymmetric<double>::BlockEntries(clusters.Length(i), clusters.Length(j),
                                                    ranks[b++]);
    }
  }
  return sizeof(long long) + sizeof(int) * ranks.size() + scalar_bytes * entries;
}

template <typename T>
void AppendCompressed(const std::string &path, std::uint32_t tag, const BlrSymmetric<T> &B,
                      long long tail_bytes, const std::function<void(std::ostream &)> &tail)
{
  // The ranks of all the blocks on rank 0, and the blocks of each process in a piece.
  const BlrLayout &layout = B.Layout();
  MPI_Comm comm = layout.GetComm();
  std::vector<int> ranks;
  std::vector<T> data;
  data.reserve(B.Entries());
  for (const auto &blk : B.Blocks())
  {
    ranks.push_back(blk.rank);
    data.insert(data.end(), blk.data.begin(), blk.data.end());
  }
  const int nprocs = Mpi::Size(comm);
  std::vector<int> counts(nprocs), displs(nprocs);
  for (int q = 0; q < nprocs; q++)
  {
    counts[q] = static_cast<int>(layout.First(q + 1) - layout.First(q));
    displs[q] = static_cast<int>(layout.First(q));
  }
  const bool root = Mpi::Root(comm);
  std::vector<int> all(root ? layout.NumBlocks() : 0);
  MPI_Gatherv(ranks.data(), static_cast<int>(ranks.size()), MPI_INT, all.data(),
              counts.data(), displs.data(), MPI_INT, 0, comm);
  long long n_data = static_cast<long long>(data.size());
  std::vector<long long> sizes(nprocs);
  MPI_Allgather(&n_data, 1, MPI_LONG_LONG, sizes.data(), 1, MPI_LONG_LONG, comm);
  const long long bytes =
      root ? static_cast<long long>(CompressedBytes(layout.Clusters(), all, sizeof(T))) +
                 tail_bytes
           : 0;
  ModelFile::Append(
      path, comm, tag, bytes,
      [&](std::ostream &f)
      {
        const long long nb = layout.NumBlocks();
        f.write(reinterpret_cast<const char *>(&nb), sizeof(nb));
        f.write(reinterpret_cast<const char *>(all.data()),
                static_cast<std::streamsize>(sizeof(int) * all.size()));
        ToRoot<T>(comm, data, sizes, kTriangleChunk,
                  [&](const T *x, std::size_t n)
                  {
                    f.write(reinterpret_cast<const char *>(x),
                            static_cast<std::streamsize>(sizeof(T) * n));
                  });
        if (tail)
        {
          tail(f);
        }
      },
      [&]() { ToRoot<T>(comm, data, sizes, kTriangleChunk, {}); });
}

std::optional<std::vector<int>> ReadCompressedRanks(const std::string &path,
                                                    const ModelFile::Record &r,
                                                    const PointClusters &clusters,
                                                    MPI_Comm comm)
{
  const long long nb = TriangleSize(clusters.Size());
  std::vector<int> ranks(nb);
  int ok = 1;
  if (Mpi::Root(comm))
  {
    long long m = -1;
    std::ifstream f(path, std::ios::binary);
    f.seekg(r.pos);
    f.read(reinterpret_cast<char *>(&m), sizeof(m));
    f.read(reinterpret_cast<char *>(ranks.data()),
           static_cast<std::streamsize>(sizeof(int) * ranks.size()));
    ok = f && m == nb && std::ranges::none_of(ranks, [](int k) { return k < -1; });
  }
  Mpi::Broadcast(1, &ok, 0, comm);
  if (!ok)
  {
    return std::nullopt;
  }
  Mpi::Broadcast(static_cast<int>(nb), ranks.data(), 0, comm);
  return ranks;
}

template <typename T>
BlrSymmetric<T> ReadCompressedBlocks(const std::string &path, long long pos,
                                     std::shared_ptr<const BlrLayout> layout,
                                     const std::vector<int> &ranks)
{
  const auto &cl = layout->Clusters();
  auto entries = [&](long long b)
  {
    const auto [i, j] = layout->Block(b);
    return BlrSymmetric<T>::BlockEntries(cl.Length(i), cl.Length(j), ranks[b]);
  };
  std::size_t before = 0;
  for (long long b = 0; b < layout->LocalFirst(); b++)
  {
    before += entries(b);
  }
  std::vector<typename BlrSymmetric<T>::Block> blocks;
  std::ifstream f(path, std::ios::binary);
  f.seekg(pos + static_cast<std::streamoff>(sizeof(long long) + sizeof(int) * ranks.size() +
                                            sizeof(T) * before));
  for (long long b = layout->LocalFirst(); b < layout->LocalEnd(); b++)
  {
    auto &blk = blocks.emplace_back();
    blk.rank = ranks[b];
    blk.data.resize(entries(b));
    f.read(reinterpret_cast<char *>(blk.data.data()),
           static_cast<std::streamsize>(sizeof(T) * blk.data.size()));
  }
  int ok = f.good() || blocks.empty();
  Mpi::GlobalMin(1, &ok, layout->GetComm());
  MFEM_VERIFY(ok, "Truncated substructuring model \"" << path << "\"!");
  return BlrSymmetric<T>(std::move(layout), std::move(blocks));
}

template void AppendCompressed(const std::string &, std::uint32_t,
                               const BlrSymmetric<double> &, long long,
                               const std::function<void(std::ostream &)> &);
template void AppendCompressed(const std::string &, std::uint32_t,
                               const BlrSymmetric<std::complex<double>> &, long long,
                               const std::function<void(std::ostream &)> &);
template BlrSymmetric<double> ReadCompressedBlocks(const std::string &, long long,
                                                   std::shared_ptr<const BlrLayout>,
                                                   const std::vector<int> &);
template BlrSymmetric<std::complex<double>>
ReadCompressedBlocks(const std::string &, long long, std::shared_ptr<const BlrLayout>,
                     const std::vector<int> &);

double InterfaceRecords::ReadLength(const std::string &path, MPI_Comm comm)
{
  const auto file = ModelFile::Read(path, comm);
  const auto *l = file.Find(kLengthTag);
  double length = 0.0;
  if (l && l->size == static_cast<long long>(sizeof(double)))
  {
    const std::vector<char> q = ModelFile::ReadPayload(path, *l, comm);
    if (q.size() == sizeof(double))
    {
      std::memcpy(&length, q.data(), sizeof(double));
    }
  }
  return length;
}

}  // namespace palace::substructuring
