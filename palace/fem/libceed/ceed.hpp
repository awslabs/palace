// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LIBCEED_CEED_HPP
#define PALACE_LIBCEED_CEED_HPP

#include <string>
#include <type_traits>
#include <unordered_map>
#include <vector>
#include <ceed.h>
#include <mfem.hpp>

// Palace passes MFEM vector data to libCEED without conversion.
static_assert(std::is_same_v<CeedScalar, mfem::real_t>,
              "libCEED CeedScalar does not match MFEM real_t (check PALACE_PRECISION)");

#define PalaceCeedCall(ceed, ...)      \
  do                                   \
  {                                    \
    int ierr_ = __VA_ARGS__;           \
    if (ierr_ != CEED_ERROR_SUCCESS)   \
    {                                  \
      const char *msg;                 \
      CeedGetErrorMessage(ceed, &msg); \
      MFEM_ABORT(msg);                 \
    }                                  \
  } while (0)

#define PalaceCeedCallBackend(...)                      \
  do                                                    \
  {                                                     \
    int ierr_ = __VA_ARGS__;                            \
    if (ierr_ != CEED_ERROR_SUCCESS)                    \
    {                                                   \
      MFEM_ABORT("libCEED encountered a fatal error!"); \
    }                                                   \
  } while (0)

#define PalaceQFunctionRelativePath(path) strstr(path, "qfunctions")

namespace palace::ceed
{

// Useful alias templates for libCEED objects specific to a specific Ceed context and
// element geometry type.
template <typename T>
using GeometryObjectMap = std::unordered_map<mfem::Geometry::Type, T>;
template <typename T>
using CeedObjectMap = std::unordered_map<Ceed, GeometryObjectMap<T>>;

// Call libCEED's CeedInit for the given resource. The specific device to use is set prior
// to this using mfem::Device.
void Initialize(const char *resource, const char *jit_source_dir);

// Finalize libCEED with CeedDestroy.
void Finalize();

// Get the configured libCEED backend.
std::string Print();

// Initialize a CeedVector from an mfem::Vector. When init is false, expects an existing
// CeedVector of exactly the same length and only replaces its borrowed data pointer.
void InitCeedVector(const mfem::Vector &v, Ceed ceed, CeedVector *cv, bool init = true,
                    bool take_array = true);

// Preferred memory type of the Ceed backend, falling back to host memory when MFEM is not
// using a device.
CeedMemType GetUsableMemType(Ceed ceed);

// Create a line basis with one node and num_qpts points that evaluates to one everywhere,
// used to carry per-element data such as attributes at quadrature points.
void InitConstantLineBasis(Ceed ceed, CeedInt num_comp, CeedInt num_qpts, CeedBasis *basis);

// Convert an MFEM geometry type to a libCEED one.
CeedElemTopology GetCeedTopology(mfem::Geometry::Type geom);

// Convert a libCEED geometry type to an MFEM one.
mfem::Geometry::Type GetMfemTopology(CeedElemTopology geom);

// Holds libCEED object references created during operator assembly for destruction once
// the assembled operator owns them.
struct CeedAssemblyScratch
{
  Ceed ceed;
  std::vector<CeedVector> vectors;
  std::vector<CeedElemRestriction> restrictions;
  std::vector<CeedBasis> bases;

  explicit CeedAssemblyScratch(Ceed ceed_);
  CeedAssemblyScratch(const CeedAssemblyScratch &) = delete;
  CeedAssemblyScratch &operator=(const CeedAssemblyScratch &) = delete;
  ~CeedAssemblyScratch();
};

namespace internal
{

// Access the Ceed objects initialized by CeedInit.
const std::vector<Ceed> &GetCeedObjects();

// Convenience method for number of ceeds.
std::size_t NumCeeds();

}  // namespace internal

}  // namespace palace::ceed

#endif  // PALACE_LIBCEED_CEED_HPP
