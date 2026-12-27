// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_FEM_SUBSTRUCTURE_MODEL_HPP
#define PALACE_FEM_SUBSTRUCTURE_MODEL_HPP

#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <ostream>
#include <string>
#include <vector>
#include <mpi.h>
#include "linalg/blrsymmetric.hpp"

namespace palace
{

class IoData;

}  // namespace palace

namespace palace::substructuring
{

// The model which an offline substructuring run saves, environment.model in its output
// directory, or empty: an online run, or an offline one with "SaveModel": false.
std::string SaveModelPath(const IoData &iodata);

// The file of a saved substructuring model: a magic number and the version of the
// container, then records [tag][size][payload], with a tag of four characters and the size
// of the payload in bytes. The records are appended as the model is computed. A record that
// runs past the end of the file, as one being written when a run stopped, is incomplete,
// and is dropped with the rest of the file. A later record with a tag supersedes an earlier
// one, and a reader skips the tags it does not know. Rank 0 reads and writes the file.
struct ModelFile
{
  static constexpr std::uint32_t kMagic = 0x42555350;  // "PSUB"
  static constexpr std::uint32_t kVersion = 1;

  // The tag of four characters.
  static constexpr std::uint32_t Tag(const char (&s)[5])
  {
    return static_cast<std::uint32_t>(static_cast<unsigned char>(s[0])) |
           static_cast<std::uint32_t>(static_cast<unsigned char>(s[1])) << 8 |
           static_cast<std::uint32_t>(static_cast<unsigned char>(s[2])) << 16 |
           static_cast<std::uint32_t>(static_cast<unsigned char>(s[3])) << 24;
  }

  struct Record
  {
    std::uint32_t tag = 0;
    long long pos = 0, size = 0;  // of the payload, in bytes
  };

  // The version of the container of the file (-1: the file cannot be read, 0: it is not a
  // model), whether it ends in an incomplete record, and its complete records.
  int version = -1;
  bool incomplete = false;
  std::vector<Record> records;

  // The records of a file, read on rank 0 and broadcast. Collective.
  static ModelFile Read(const std::string &path, MPI_Comm comm);

  // The last record with the tag, or null.
  const Record *Find(std::uint32_t tag) const;

  // The payload of a record, read on rank 0 and broadcast (empty if the read fails).
  // Collective.
  static std::vector<char> ReadPayload(const std::string &path, const Record &r,
                                       MPI_Comm comm);

  // A new file with only the magic number and the version. Collective.
  static void Create(const std::string &path, MPI_Comm comm);

  // Stop every rank unless rank 0 can write the file, which it opens for appending (an
  // existing file is kept). Collective.
  static void CheckWritable(const std::string &path, MPI_Comm comm);

  // Append a record of the given size: rank 0 writes its tag and size, then its payload
  // with write, while the other ranks run others (sending rank 0 their parts of the
  // payload, for example). A stream that fails writes nothing, so write still receives
  // them. Stops every rank if rank 0 cannot write the record or write does not write size
  // bytes. Collective.
  static void Append(const std::string &path, MPI_Comm comm, std::uint32_t tag,
                     long long size, const std::function<void(std::ostream &)> &write,
                     const std::function<void()> &others = {});

  // Append a record of the bytes of rank 0, and read the bytes of the last record with the
  // tag (nullopt if the file holds none, or cannot be read). Collective.
  static void AppendBytes(const std::string &path, MPI_Comm comm, std::uint32_t tag,
                          const std::string &bytes);
  static std::optional<std::string> ReadBytes(const std::string &path, std::uint32_t tag,
                                              MPI_Comm comm);
};

// The records every kind of model holds of its mesh of the region, for online runs on a
// mesh of the region alone (see RegionMeshRecords): Γ, as the text of the interface file,
// and the collar.
inline constexpr std::uint32_t kModelInterfaceTag = ModelFile::Tag("GAMA"),
                               kModelCollarTag = ModelFile::Tag("COLR");

// The record of the environment every kind of model holds (see EnvironmentRecord), the last
// one superseding the others.
inline constexpr std::uint32_t kEnvironmentRecordTag = ModelFile::Tag("ENVR");

// The records of the interface every substructuring model holds: the signatures of its DOFs
// (n x width, row-major, see TrueDofSignatures) and the characteristic length of the run
// that saved it (model.Lc, which an online run takes, see BaseSolver::Preprocess).
struct InterfaceRecords
{
  static constexpr std::uint32_t kSignaturesTag = ModelFile::Tag("SIGS"),
                                 kLengthTag = ModelFile::Tag("LENC");
  int n = 0, width = 0;
  std::vector<double> signatures;
  double length = 0.0;

  // Append them to a model file (see ModelFile::Append). Collective.
  void Append(const std::string &path, MPI_Comm comm) const;

  // Read them from the records of a file: false if one is missing or does not hold its
  // sizes. Collective.
  bool Read(const std::string &path, const ModelFile &file, MPI_Comm comm);

  // The characteristic length of a model file, from its length record alone (0 if it holds
  // none). Collective.
  static double ReadLength(const std::string &path, MPI_Comm comm);
};

// The record of a model whose interface operators (symmetric, |Γ| x |Γ|) are in block
// low-rank form (see BlrSymmetric), each within tol times its 2-norm, on the clusters of
// the points of the interface's DOFs: BLKC [tol, then int32: the number of clusters, their
// offsets and the permutation].
struct ClusterRecord
{
  static constexpr std::uint32_t kTag = ModelFile::Tag("BLKC");
  // The most points of a cluster: a sixteenth of the interface, within kMinLeaf and
  // kMaxLeaf.
  static constexpr int kMinLeaf = 64, kMaxLeaf = 1024;
  double tol = 0.0;
  PointClusters clusters;

  // The clusters of the points of the signatures of an interface (n x width, see
  // SignaturePoints), none unless tol > 0.
  static ClusterRecord Make(double tol, const std::vector<double> &signatures, int width);

  // The blocks of a matrix on the clusters over the processes of comm.
  std::shared_ptr<const BlrLayout> Layout(MPI_Comm comm) const;

  // Append it to a model file (see ModelFile::Append), and read it from the records of a
  // file: false if it is missing or not of an interface of n DOFs. Collective.
  void Append(const std::string &path, MPI_Comm comm) const;
  bool Read(const std::string &path, const ModelFile &file, int n, MPI_Comm comm);
};

// A record of an interface operator in block low-rank form on the clusters of the model's
// ClusterRecord: the number of its blocks (int64) and their ranks (int32), then the blocks
// in their order (see BlrSymmetric::Block), and after them what the kind of model adds. The
// bytes of the record before that, of entries of scalar_bytes.
std::size_t CompressedBytes(const PointClusters &clusters, const std::vector<int> &ranks,
                            std::size_t scalar_bytes);

// Append the record of B to a model file: the processes' blocks reach rank 0 in rank order,
// which writes the tail of tail_bytes after them. Collective.
template <typename T>
void AppendCompressed(const std::string &path, std::uint32_t tag, const BlrSymmetric<T> &B,
                      long long tail_bytes = 0,
                      const std::function<void(std::ostream &)> &tail = {});

// The ranks of the blocks of a record of a model file, read on rank 0: absent if they are
// not those of the clusters' blocks or cannot be read. Collective.
std::optional<std::vector<int>> ReadCompressedRanks(const std::string &path,
                                                    const ModelFile::Record &r,
                                                    const PointClusters &clusters,
                                                    MPI_Comm comm);

// The blocks of this process of the record at byte pos of a model file, whose blocks have
// those ranks: each process reads its own, which follow one another. Collective.
template <typename T>
BlrSymmetric<T> ReadCompressedBlocks(const std::string &path, long long pos,
                                     std::shared_ptr<const BlrLayout> layout,
                                     const std::vector<int> &ranks);

}  // namespace palace::substructuring

#endif  // PALACE_FEM_SUBSTRUCTURE_MODEL_HPP
