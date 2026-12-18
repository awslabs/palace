// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_HDF5_FILE_HPP
#define PALACE_UTILS_HDF5_FILE_HPP

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>
#include <mpi.h>

namespace palace
{

// An HDF5 file, written by the root process of a communicator, whose datasets grow along
// their first dimension. The processes append their data to a dataset together, in rank
// order, as needed for the parts of a VTKHDF file. Works with serial and parallel HDF5
// libraries. Requires Palace built with HDF5 (PALACE_WITH_HDF5); otherwise the
// constructor aborts.
class HDF5File
{
private:
  MPI_Comm comm;
  std::int64_t file = -1;  // hid_t, on the root process only

  bool Exists(const std::string &path) const;
  template <typename T>
  void AppendRows(const std::string &path, const T *data, std::size_t rows, int num_comp);

public:
  // Create the file (truncating an existing one) or open it for writing. Collective.
  HDF5File(const std::string &path, bool create, MPI_Comm comm);
  ~HDF5File();
  HDF5File(const HDF5File &) = delete;
  HDF5File &operator=(const HDF5File &) = delete;

  // Append the rows of num_comp values each of all processes, in rank order, to the
  // dataset at the absolute path, and create the dataset (and its parent groups) if
  // needed. A dataset with num_comp = 1 is one-dimensional. Collective.
  template <typename T>
  void Append(const std::string &path, const std::vector<T> &data, int num_comp = 1);

  // Append one value to the dataset at the absolute path, as Append. Only the value of
  // the root process is used, and the other processes do nothing.
  template <typename T>
  void AppendValue(const std::string &path, T value);

  // Write an attribute of the group at the absolute path, creating the group if needed.
  // Only the values of the root process are used, and the other processes do nothing.
  void SetAttribute(const std::string &group, const std::string &name,
                    const std::vector<std::int64_t> &values);
  void SetAttribute(const std::string &group, const std::string &name,
                    const std::string &value);
};

}  // namespace palace

#endif  // PALACE_UTILS_HDF5_FILE_HPP
