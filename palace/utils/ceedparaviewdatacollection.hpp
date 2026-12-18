// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_CEED_PARAVIEW_DATA_COLLECTION_HPP
#define PALACE_UTILS_CEED_PARAVIEW_DATA_COLLECTION_HPP

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include <mfem.hpp>
#include "linalg/vector.hpp"
#include "utils/labels.hpp"

namespace palace
{

// ParaView data collection with extra registration paths for point data ordered exactly
// as MFEM's VTU writer emits refined points. The data can be precomputed or evaluated
// lazily during Save(). This avoids pretending libCEED output is an mfem::Coefficient
// and, more importantly, avoids recovering point identity from floating-point reference
// coordinates during Save().
class CeedParaViewDataCollection : public mfem::ParaViewDataCollection
{
public:
  // A component-major scalar subrange of a packed boundary point-field result. The
  // descriptor is intentionally narrow: batches are only supported for boundary output,
  // where every member shares one fixed sampling lattice.
  struct BoundaryPointFieldDescriptor
  {
    std::string name;
    int offset = 0;
    int size = 0;
    int num_comp = 0;
  };

private:
  struct PointFieldProvider
  {
    std::function<const Vector &()> evaluator;
    const Vector *cached_values = nullptr;
    int expected_size = 0;
  };
  struct PointField
  {
    const Vector *values = nullptr;
    std::function<void(Vector &)> evaluator;
    const std::vector<int> *bases = nullptr;
    int num_comp = 0;
    int buffer_size = 0;
    bool point_major = false;
    std::shared_ptr<PointFieldProvider> provider;
    int provider_offset = 0;
  };
  struct CellField
  {
    const Vector *values = nullptr;
    int num_comp = 0;
  };

  std::string pvd_datasets;  // the <DataSet> lines of the collection file
  // Cells of the boundary output, when not one per boundary element: the boundary element
  // and the domain attribute (cell field DomainAttribute) of each cell.
  bool bdr_output_cells_set = false;
  std::vector<int> bdr_output_cells, bdr_output_domain_attrs;
  std::map<std::string, PointField> boundary_point_fields;
  std::map<std::string, PointField> domain_point_fields;
  std::map<std::string, CellField> domain_cell_fields;
  std::string cached_mesh_vtu, cached_point_headers_vtu;
  int cached_mesh_vtu_ref = -1, cached_point_headers_vtu_ref = -1;
  bool cached_mesh_vtu_bdr_output = false;
  bool cached_point_headers_vtu_bdr_output = false;

  // VTKHDF output: the file, the number of saved steps, and the number of points of the
  // mesh written at the first step on this process. The point and cell data arrays keep
  // the offset of their data at the last step, the size of their dataset, and the number of
  // steps with an offset.
  bool write_vtu = true;
  std::string vtkhdf_file;
  std::int64_t vtkhdf_steps = 0, vtkhdf_local_points = -1;
  struct VTKHDFArray
  {
    std::int64_t offset = 0, size = 0, steps = 0;
  };
  std::map<std::string, VTKHDFArray> vtkhdf_point_data, vtkhdf_cell_data;

  std::map<std::string, PointField> &PointFields(MeshEntityType location);
  const std::map<std::string, PointField> &PointFields(MeshEntityType location) const;
  int NumPointFieldEntities(MeshEntityType location) const;
  mfem::Geometry::Type PointFieldBaseGeometry(MeshEntityType location, int i) const;
  static const char *PointFieldLocationName(MeshEntityType location);
  static const char *PointFieldEntityName(MeshEntityType location);
  bool LocationMatchesOutput(MeshEntityType location) const;
  bool UseBoundaryOutputCells() const { return bdr_output && bdr_output_cells_set; }

  // The mesh of the boundary output cells, as mfem::Mesh::PrintVTU writes that of the
  // boundary elements, with the extra cell field DomainAttribute, and the fields of
  // coefficients registered with RegisterCoeffField or RegisterVCoeffField on these cells.
  void PrintBoundaryCellsVTU(std::ostream &os, int ref) const;
  void SaveBoundaryCellsCoeffFieldVTU(std::ostream &os, int ref, const std::string &name,
                                      mfem::Coefficient *coeff,
                                      mfem::VectorCoefficient *vcoeff);

  void RegisterPointField(MeshEntityType location, const std::string &field_name,
                          const Vector &values, const std::vector<int> &bases,
                          int num_comp);
  void RegisterPointEvaluator(MeshEntityType location, const std::string &field_name,
                              std::function<void(Vector &)> evaluator,
                              const std::vector<int> &bases, int num_comp, int buffer_size,
                              bool point_major = false);
  void DeregisterPointField(MeshEntityType location, const std::string &field_name);
  void WriteCellFieldVTU(std::ostream &os, const std::string &name,
                         const CellField &field) const;
  void ResetPointFieldProviders();
  const Vector &GetPointFieldValues(MeshEntityType location, const PointField &field,
                                    Vector &view, Vector *scratch) const;

  bool UseAppendedPointFields(MeshEntityType location) const;
  int MaxPointFieldBufferSize(const std::map<std::string, PointField> &fields) const;
  std::uint64_t PointFieldPayloadSize(MeshEntityType location,
                                      const PointField &field) const;
  // The values of a point field as written to the VTU file: one tuple for each point, in
  // the order of the points of the output cells.
  template <typename T>
  std::vector<T> PackPointFieldValues(MeshEntityType location, int ref,
                                      const std::string &name, const PointField &field,
                                      const Vector &values) const;
  void WritePointFieldValues(MeshEntityType location, std::ostream &os, int ref,
                             const std::string &name, const PointField &field,
                             const Vector &values) const;

  void SaveDataVTU(std::ostream &os, int ref);
  template <typename T>
  void SaveVTKHDF();
  void SavePointFieldVTU(MeshEntityType location, std::ostream &os, int ref,
                         const std::string &name, const PointField &field, Vector *scratch);
  void SavePointFieldVTUAppendedHeader(MeshEntityType location, std::ostream &os, int ref,
                                       const std::string &name, const PointField &field,
                                       std::uint64_t offset);
  void SavePointFieldVTUAppendedPayload(MeshEntityType location, std::ostream &os, int ref,
                                        const std::string &name, const PointField &field,
                                        Vector *scratch);

public:
  using mfem::ParaViewDataCollection::ParaViewDataCollection;

  // Write the boundary output on the given cells instead of one cell per boundary element:
  // cell i is a copy of boundary element bdr_elems[i] with the cell field DomainAttribute
  // domain_attrs[i], such as the two copies of an interior boundary element of the
  // two-sided output (see FaceSamplingPlan). Boundary point fields then have one point
  // base per cell.
  void SetBoundaryOutputCells(std::vector<int> bdr_elems, std::vector<int> domain_attrs);

  // Formats written by Save: the VTU files of ParaViewDataCollection, the default, and, if
  // the file path is not empty, one time step of a VTKHDF file. The VTKHDF file holds all
  // saves of the collection, with the data of each process as one part. It has the same
  // mesh, which can not change between saves, and data arrays as the VTU files. A data
  // array not written at a save, such as the domain cell fields of the final save, shows
  // its data of the closest save which has it.
  void SetOutputFormats(bool vtu, const std::string &vtkhdf_path);

  void RegisterBoundaryPointField(const std::string &field_name, const Vector &values,
                                  const std::vector<int> &bases, int num_comp);
  void RegisterBoundaryPointEvaluator(const std::string &field_name,
                                      std::function<void(Vector &)> evaluator,
                                      const std::vector<int> &bases, int num_comp,
                                      int buffer_size);
  // Register views into one packed, component-major boundary result. The provider is
  // called at most once per SaveDataVTU invocation and its returned Vector must retain
  // its storage until that synchronous save completes.
  void
  RegisterBoundaryPointFieldBatch(const std::vector<BoundaryPointFieldDescriptor> &fields,
                                  const std::vector<int> &bases,
                                  std::function<const Vector &()> provider,
                                  int expected_packed_size);
  void RegisterDomainPointEvaluator(const std::string &field_name,
                                    std::function<void(Vector &)> evaluator,
                                    const std::vector<int> &bases, int num_comp,
                                    int buffer_size, bool point_major = false);
  void RegisterDomainCellField(const std::string &field_name, const Vector &values,
                               int num_comp = 1);
  void DeregisterBoundaryPointField(const std::string &field_name);
  void DeregisterDomainPointField(const std::string &field_name);
  void DeregisterDomainPointFields();
  void DeregisterDomainCellField(const std::string &field_name);

  // Cumulative direct-VTU writer counters. They distinguish ordinary evaluator calls
  // from shared provider calls and account exactly for non-owning packed slice views.
  static long long IndividualEvaluatorCallCount();
  static long long ProviderCallCount();
  static long long BatchViewFieldCount();
  static long long AvoidedSliceCopyCount();
  static long long AvoidedSliceCopyBytes();

  void Save() override;

private:
  static std::atomic<long long> individual_evaluator_calls;
  static std::atomic<long long> provider_calls;
  static std::atomic<long long> batch_view_fields;
  static std::atomic<long long> avoided_slice_copies;
  static std::atomic<long long> avoided_slice_copy_bytes;
};

}  // namespace palace

#endif  // PALACE_UTILS_CEED_PARAVIEW_DATA_COLLECTION_HPP
