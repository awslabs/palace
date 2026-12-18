// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "utils/hdf5file.hpp"

#include <algorithm>
#include <limits>
#include <type_traits>
#include <mfem.hpp>
#include "utils/communication.hpp"

#if defined(PALACE_WITH_HDF5)
#include <hdf5.h>
#endif

namespace palace
{

#if defined(PALACE_WITH_HDF5)

namespace
{

template <typename T>
hid_t NativeType()
{
  if constexpr (std::is_same_v<T, float>)
  {
    return H5T_NATIVE_FLOAT;
  }
  else if constexpr (std::is_same_v<T, double>)
  {
    return H5T_NATIVE_DOUBLE;
  }
  else if constexpr (std::is_same_v<T, std::int32_t>)
  {
    return H5T_NATIVE_INT32;
  }
  else if constexpr (std::is_same_v<T, std::int64_t>)
  {
    return H5T_NATIVE_INT64;
  }
  else
  {
    static_assert(std::is_same_v<T, std::uint8_t>, "Unsupported HDF5 data type!");
    return H5T_NATIVE_UINT8;
  }
}

// Link creation property list which creates the missing parent groups of a new object.
hid_t CreateParentsProperty()
{
  hid_t lcpl = H5Pcreate(H5P_LINK_CREATE);
  MFEM_VERIFY(lcpl >= 0 && H5Pset_create_intermediate_group(lcpl, 1) >= 0,
              "Failed to create an HDF5 link creation property list!");
  return lcpl;
}

// Open the dataset at the path, or create it empty if it does not exist, and return it
// with its number of rows.
template <typename T>
hid_t OpenDataset(hid_t file, bool exists, const std::string &path, int num_comp,
                  hsize_t first_rows, hsize_t &rows)
{
  const int rank = (num_comp > 1) ? 2 : 1;
  hsize_t dims[2] = {0, static_cast<hsize_t>(num_comp)};
  hid_t dset;
  if (exists)
  {
    dset = H5Dopen2(file, path.c_str(), H5P_DEFAULT);
    MFEM_VERIFY(dset >= 0, "Failed to open HDF5 dataset " << path << "!");
    const hid_t space = H5Dget_space(dset);
    hsize_t old_dims[2] = {0, 1};
    const bool same_comp = H5Sget_simple_extent_ndims(space) == rank &&
                           H5Sget_simple_extent_dims(space, old_dims, nullptr) == rank &&
                           (rank == 1 || old_dims[1] == dims[1]);
    H5Sclose(space);
    MFEM_VERIFY(same_comp,
                "HDF5 dataset " << path << " has a different number of components!");
    rows = old_dims[0];
    return dset;
  }
  // Chunks of up to 1 MiB, sized to the first append, which is about as large as the later
  // ones: the data of one process, or one value per time step.
  const hsize_t row_bytes = sizeof(T) * dims[1];
  const hsize_t chunk_bytes =
      std::clamp<hsize_t>(first_rows * row_bytes, hsize_t{4096}, hsize_t{1} << 20);
  const hsize_t chunk[2] = {std::max<hsize_t>(chunk_bytes / row_bytes, 1), dims[1]};
  const hsize_t max_dims[2] = {H5S_UNLIMITED, dims[1]};
  const hid_t space = H5Screate_simple(rank, dims, max_dims);
  const hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
  H5Pset_chunk(dcpl, rank, chunk);
  const hid_t lcpl = CreateParentsProperty();
  dset = H5Dcreate2(file, path.c_str(), NativeType<T>(), space, lcpl, dcpl, H5P_DEFAULT);
  H5Pclose(lcpl);
  H5Pclose(dcpl);
  H5Sclose(space);
  MFEM_VERIFY(dset >= 0, "Failed to create HDF5 dataset " << path << "!");
  rows = 0;
  return dset;
}

// Write rows of the dataset, from row start, which the dataset extent must include.
template <typename T>
void WriteRows(hid_t dset, const std::string &path, hsize_t start, const T *data,
               hsize_t rows, int num_comp)
{
  if (rows == 0)
  {
    return;
  }
  const int rank = (num_comp > 1) ? 2 : 1;
  const hsize_t offset[2] = {start, 0}, count[2] = {rows, static_cast<hsize_t>(num_comp)};
  const hid_t file_space = H5Dget_space(dset);
  const hid_t mem_space = H5Screate_simple(rank, count, nullptr);
  const bool ok =
      H5Sselect_hyperslab(file_space, H5S_SELECT_SET, offset, nullptr, count, nullptr) >=
          0 &&
      H5Dwrite(dset, NativeType<T>(), mem_space, file_space, H5P_DEFAULT, data) >= 0;
  H5Sclose(mem_space);
  H5Sclose(file_space);
  MFEM_VERIFY(ok, "Failed to write HDF5 dataset " << path << "!");
}

void Extend(hid_t dset, const std::string &path, hsize_t rows, int num_comp)
{
  const hsize_t dims[2] = {rows, static_cast<hsize_t>(num_comp)};
  MFEM_VERIFY(H5Dset_extent(dset, dims) >= 0,
              "Failed to extend HDF5 dataset " << path << "!");
}

hid_t OpenGroup(hid_t file, bool exists, const std::string &path)
{
  hid_t group;
  if (exists)
  {
    group = H5Gopen2(file, path.c_str(), H5P_DEFAULT);
  }
  else
  {
    const hid_t lcpl = CreateParentsProperty();
    group = H5Gcreate2(file, path.c_str(), lcpl, H5P_DEFAULT, H5P_DEFAULT);
    H5Pclose(lcpl);
  }
  MFEM_VERIFY(group >= 0, "Failed to open HDF5 group " << path << "!");
  return group;
}

void WriteAttribute(hid_t group, const std::string &name, hid_t type, hid_t space,
                    const void *data)
{
  if (H5Aexists(group, name.c_str()) > 0)
  {
    H5Adelete(group, name.c_str());
  }
  const hid_t attr = H5Acreate2(group, name.c_str(), type, space, H5P_DEFAULT, H5P_DEFAULT);
  const bool ok = attr >= 0 && H5Awrite(attr, type, data) >= 0;
  if (attr >= 0)
  {
    H5Aclose(attr);
  }
  MFEM_VERIFY(ok, "Failed to write HDF5 attribute " << name << "!");
}

}  // namespace

HDF5File::HDF5File(const std::string &path, bool create, MPI_Comm comm) : comm(comm)
{
  if (!Mpi::Root(comm))
  {
    return;
  }
  // Without file locking, the file can be written while a reader such as ParaView holds it
  // open, and on file systems which do not support locks.
  const hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
  MFEM_VERIFY(fapl >= 0 && H5Pset_file_locking(fapl, false, true) >= 0,
              "Failed to create an HDF5 file access property list!");
  file = create ? H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, fapl)
                : H5Fopen(path.c_str(), H5F_ACC_RDWR, fapl);
  H5Pclose(fapl);
  MFEM_VERIFY(file >= 0,
              "Failed to " << (create ? "create" : "open") << " HDF5 file " << path << "!");
}

HDF5File::~HDF5File()
{
  if (file >= 0)
  {
    H5Fclose(file);
  }
}

bool HDF5File::Exists(const std::string &path) const
{
  // H5Lexists requires the parent groups to exist, so check each path component in turn.
  for (std::size_t pos = path.find('/', 1);; pos = path.find('/', pos + 1))
  {
    const std::string sub = path.substr(0, pos);
    const htri_t found = H5Lexists(file, sub.c_str(), H5P_DEFAULT);
    MFEM_VERIFY(found >= 0, "Failed to look up HDF5 object " << sub << "!");
    if (found == 0)
    {
      return false;
    }
    if (pos == std::string::npos)
    {
      return true;
    }
  }
}

template <typename T>
void HDF5File::AppendRows(const std::string &path, const T *data, std::size_t rows,
                          int num_comp)
{
  hsize_t start;
  const hid_t dset = OpenDataset<T>(file, Exists(path), path, num_comp, rows, start);
  Extend(dset, path, start + rows, num_comp);
  WriteRows(dset, path, start, data, rows, num_comp);
  H5Dclose(dset);
}

template <typename T>
void HDF5File::Append(const std::string &path, const std::vector<T> &data, int num_comp)
{
  MFEM_VERIFY(num_comp > 0 && data.size() % num_comp == 0,
              "HDF5 dataset " << path << " data size is not divisible by its components!");
  // shortcut: the root process receives and writes the part of each process in turn,
  // holding one part at a time; upgrade to collective MPI-IO writes of parallel HDF5 if the
  // root becomes the bottleneck at large process counts.
  constexpr int tag = 4243;
  std::uint64_t rows = data.size() / num_comp;
  const int size = Mpi::Size(comm);
  std::vector<std::uint64_t> counts(Mpi::Root(comm) ? size : 0);
  MPI_Gather(&rows, 1, MPI_UINT64_T, counts.data(), 1, MPI_UINT64_T, 0, comm);
  if (!Mpi::Root(comm))
  {
    if (rows > 0)
    {
      const std::size_t bytes = data.size() * sizeof(T);
      MFEM_VERIFY(bytes <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
                  "HDF5 dataset " << path << " part is too large to send!");
      MPI_Send(data.data(), static_cast<int>(bytes), MPI_BYTE, 0, tag, comm);
    }
    return;
  }
  hsize_t total = 0, start;
  for (const auto count : counts)
  {
    total += count;
  }
  const hid_t dset = OpenDataset<T>(file, Exists(path), path, num_comp,
                                    *std::max_element(counts.begin(), counts.end()), start);
  Extend(dset, path, start + total, num_comp);
  std::vector<T> part;
  for (int r = 0; r < size; r++)
  {
    const T *part_data = data.data();
    if (r > 0 && counts[r] > 0)
    {
      part.resize(counts[r] * num_comp);
      MPI_Recv(part.data(), static_cast<int>(part.size() * sizeof(T)), MPI_BYTE, r, tag,
               comm, MPI_STATUS_IGNORE);
      part_data = part.data();
    }
    WriteRows(dset, path, start, part_data, counts[r], num_comp);
    start += counts[r];
  }
  H5Dclose(dset);
}

template <typename T>
void HDF5File::AppendValue(const std::string &path, T value)
{
  if (Mpi::Root(comm))
  {
    AppendRows(path, &value, 1, 1);
  }
}

void HDF5File::SetAttribute(const std::string &group, const std::string &name,
                            const std::vector<std::int64_t> &values)
{
  if (!Mpi::Root(comm))
  {
    return;
  }
  const hid_t g = OpenGroup(file, Exists(group), group);
  const hsize_t size = values.size();
  const hid_t space = H5Screate_simple(1, &size, nullptr);
  WriteAttribute(g, name, H5T_NATIVE_INT64, space, values.data());
  H5Sclose(space);
  H5Gclose(g);
}

void HDF5File::SetAttribute(const std::string &group, const std::string &name,
                            const std::string &value)
{
  if (!Mpi::Root(comm))
  {
    return;
  }
  const hid_t g = OpenGroup(file, Exists(group), group);
  // A fixed-length string without the null terminator, which some VTKHDF readers would
  // take as part of the string.
  const hid_t type = H5Tcopy(H5T_C_S1);
  H5Tset_size(type, value.size());
  H5Tset_strpad(type, H5T_STR_NULLPAD);
  const hid_t space = H5Screate(H5S_SCALAR);
  WriteAttribute(g, name, type, space, value.data());
  H5Sclose(space);
  H5Tclose(type);
  H5Gclose(g);
}

#else

HDF5File::HDF5File(const std::string &path, bool, MPI_Comm comm) : comm(comm)
{
  MFEM_ABORT("Writing HDF5 file " << path << " requires Palace built with HDF5 "
                                  << "(PALACE_WITH_HDF5)!");
}

HDF5File::~HDF5File() = default;

template <typename T>
void HDF5File::Append(const std::string &, const std::vector<T> &, int)
{
}

template <typename T>
void HDF5File::AppendValue(const std::string &, T)
{
}

void HDF5File::SetAttribute(const std::string &, const std::string &,
                            const std::vector<std::int64_t> &)
{
}

void HDF5File::SetAttribute(const std::string &, const std::string &, const std::string &)
{
}

#endif

#define PALACE_HDF5FILE_INSTANTIATE(T)                                              \
  template void HDF5File::Append(const std::string &, const std::vector<T> &, int); \
  template void HDF5File::AppendValue(const std::string &, T);

PALACE_HDF5FILE_INSTANTIATE(float)
PALACE_HDF5FILE_INSTANTIATE(double)
PALACE_HDF5FILE_INSTANTIATE(std::int32_t)
PALACE_HDF5FILE_INSTANTIATE(std::int64_t)
PALACE_HDF5FILE_INSTANTIATE(std::uint8_t)

#undef PALACE_HDF5FILE_INSTANTIATE

}  // namespace palace
