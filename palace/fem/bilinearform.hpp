// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_FEM_BILINEARFORM_HPP
#define PALACE_FEM_BILINEARFORM_HPP

#include <memory>
#include <optional>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "fem/integrator.hpp"
#include "fem/libceed/operator.hpp"
#include "linalg/hypre.hpp"

namespace palace
{

class FiniteElementSpace;
class FiniteElementSpaceHierarchy;

//
// This class implements bilinear and mixed bilinear forms based on integrators assembled
// using the libCEED library. Assembly in the form of a partially assembled operator or
// fully assembled sparse matrix is available.
//
class BilinearForm
{
protected:
  // Domain and range finite element spaces.
  const FiniteElementSpace &trial_fespace, &test_fespace;

  // List of domain and boundary integrators making up the bilinear form.
  std::vector<std::unique_ptr<BilinearFormIntegrator>> domain_integs, boundary_integs;

  // For each domain integrator, the (global, sorted) domain attributes of the elements to
  // which its assembly is restricted (all elements if empty).
  std::vector<std::vector<int>> domain_integ_attr;

  // Assemble eligible integrators over shared support unions which omit elements where
  // their coefficients are identically zero (see SkipZeroCoefficientElements).
  bool skip_zero_coeff_elems = false;

  // Domain attributes to which the assembly is restricted (see SetAssemblyDomains).
  std::optional<std::vector<int>> assembly_domains;

  std::unique_ptr<ceed::Operator> PartialAssemble(const FiniteElementSpace &trial_fespace,
                                                  const FiniteElementSpace &test_fespace,
                                                  bool skip_zero_coeff_elems,
                                                  bool assemble_transpose) const;

public:
  // Order above which to use partial assembly vs. full.
  inline static int pa_order_threshold = 1;

public:
  BilinearForm(const FiniteElementSpace &trial_fespace,
               const FiniteElementSpace &test_fespace)
    : trial_fespace(trial_fespace), test_fespace(test_fespace)
  {
  }
  BilinearForm(const FiniteElementSpace &fespace) : BilinearForm(fespace, fespace) {}

  const auto &GetTrialSpace() const { return trial_fespace; }
  const auto &GetTestSpace() const { return test_fespace; }

  template <typename T, typename... U>
  void AddDomainIntegrator(U &&...args)
  {
    domain_integs.push_back(std::make_unique<T>(std::forward<U>(args)...));
    domain_integ_attr.emplace_back();
  }

  // Add a domain integrator assembled only on the elements with the given (global) domain
  // attributes, whose geometry factor data includes the physical coordinates of the
  // quadrature points for 3D elements (see Mesh::GetCeedGeomFactorData).
  template <typename T, typename... U>
  void AddDomainIntegratorOnAttributes(std::vector<int> attr_list, U &&...args)
  {
    MFEM_VERIFY(!attr_list.empty(),
                "Domain integrator restricted to an empty list of attributes!");
    std::ranges::sort(attr_list);
    attr_list.erase(std::ranges::unique(attr_list).begin(), attr_list.end());
    domain_integs.push_back(std::make_unique<T>(std::forward<U>(args)...));
    domain_integ_attr.push_back(std::move(attr_list));
  }

  template <typename T, typename... U>
  void AddBoundaryIntegrator(U &&...args)
  {
    boundary_integs.push_back(std::make_unique<T>(std::forward<U>(args)...));
  }

  void AssembleQuadratureData();

  // Assemble an integrator over the shared active-domain or active-boundary support union
  // when that union contains its coefficient support. Elements outside the union contribute
  // exactly 0.0, so partially assembled application is unchanged. A fully assembled matrix
  // would lose corresponding explicit zeros from its sparsity pattern, so only enable this
  // for operators which are never fully assembled (BilinearForm::FullAssemble or
  // ParOperator::ParallelAssemble).
  void SkipZeroCoefficientElements(bool skip = true) { skip_zero_coeff_elems = skip; }

  // Assemble only the elements with the given domain attributes, and the boundary elements
  // whose neighboring domain (the one with the lower attribute, for an interior boundary)
  // has one of them, and of those only the ones where the coefficients of an integrator are
  // nonzero. The other elements are not assembled at all, so the sparsity pattern of a
  // fully assembled matrix depends on the domains and the coefficient values.
  void SetAssemblyDomains(const std::vector<int> &attrs) { assembly_domains = attrs; }

  std::unique_ptr<ceed::Operator> PartialAssemble() const
  {
    constexpr bool assemble_transpose = true;
    return PartialAssemble(GetTrialSpace(), GetTestSpace(), skip_zero_coeff_elems,
                           assemble_transpose);
  }

  std::unique_ptr<hypre::HypreCSRMatrix> FullAssemble(bool skip_zeros) const
  {
    // Full assembly keeps the explicit zeros of the zero-coefficient elements, so that the
    // sparsity pattern does not depend on the coefficient values (unless the assembly is
    // restricted to domains, see SetAssemblyDomains), and does not need the transposes.
    constexpr bool skip_zero_coeff_elems = false, assemble_transpose = false;
    return FullAssemble(*PartialAssemble(GetTrialSpace(), GetTestSpace(),
                                         skip_zero_coeff_elems, assemble_transpose),
                        skip_zeros, false);
  }

  static std::unique_ptr<hypre::HypreCSRMatrix> FullAssemble(const ceed::Operator &op,
                                                             bool skip_zeros)
  {
    return FullAssemble(op, skip_zeros, false);
  }

  static std::unique_ptr<hypre::HypreCSRMatrix> FullAssemble(const ceed::Operator &op,
                                                             bool skip_zeros, bool set);

  std::unique_ptr<Operator> Assemble(bool skip_zeros) const;

  std::vector<std::unique_ptr<Operator>>
  Assemble(const FiniteElementSpaceHierarchy &fespaces, bool skip_zeros,
           std::size_t l0 = 0) const;
};

//
// The domains to which a model operator restricts the assembly of its bilinear forms
// (BilinearForm::SetAssemblyDomains) while a Restriction is in scope.
//
class AssemblyDomains
{
private:
  std::optional<std::vector<int>> attrs;

public:
  // Restricts the assembly to the given domain attributes while in scope (the previous
  // restriction is restored).
  class Restriction
  {
  public:
    Restriction(AssemblyDomains &assembly_domains, const std::vector<int> &domain_attrs)
      : domains(assembly_domains),
        previous(std::exchange(assembly_domains.attrs, domain_attrs))
    {
    }
    ~Restriction() { domains.attrs = std::move(previous); }
    Restriction(const Restriction &) = delete;
    Restriction &operator=(const Restriction &) = delete;

  private:
    AssemblyDomains &domains;
    std::optional<std::vector<int>> previous;
  };

  // The domain attributes, or nullptr without a restriction.
  const std::vector<int> *Get() const { return attrs ? &*attrs : nullptr; }

  // Restrict the assembly of the form to the domains, if any.
  void Restrict(BilinearForm &form) const
  {
    if (attrs)
    {
      form.SetAssemblyDomains(*attrs);
    }
  }
};

// Discrete linear operators map primal vectors to primal vectors for interpolation between
// spaces.
class DiscreteLinearOperator
{
private:
  // Domain and range finite element spaces.
  const FiniteElementSpace &trial_fespace, &test_fespace;

  // List of domain interpolators making up the discrete linear operator.
  std::vector<std::unique_ptr<DiscreteInterpolator>> domain_interps;

public:
  DiscreteLinearOperator(const FiniteElementSpace &trial_fespace,
                         const FiniteElementSpace &test_fespace)
    : trial_fespace(trial_fespace), test_fespace(test_fespace)
  {
  }

  const auto &GetTrialSpace() const { return trial_fespace; }
  const auto &GetTestSpace() const { return test_fespace; }

  template <typename T, typename... U>
  void AddDomainInterpolator(U &&...args)
  {
    domain_interps.push_back(std::make_unique<T>(std::forward<U>(args)...));
  }

  std::unique_ptr<ceed::Operator> PartialAssemble() const;

  std::unique_ptr<hypre::HypreCSRMatrix> FullAssemble(bool skip_zeros) const
  {
    return BilinearForm::FullAssemble(*PartialAssemble(), skip_zeros, true);
  }

  static std::unique_ptr<hypre::HypreCSRMatrix> FullAssemble(const ceed::Operator &op,
                                                             bool skip_zeros)
  {
    return BilinearForm::FullAssemble(op, skip_zeros, true);
  }
};

}  // namespace palace

#endif  // PALACE_FEM_BILINEARFORM_HPP
