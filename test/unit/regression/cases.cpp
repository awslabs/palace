// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Regression cases: full Palace solves diffed against test data references.
// Each case carries [Serial][Parallel][GPU][Regression] (the category
// tag is orthogonal to execution style — every case is valid at any
// rank count and on either CPU or GPU), except substructuring_magnetostatic_mixed_amr,
// which is CPU-only (no [GPU]). [Long] modifies a regression
// case to be skipped from the default sweep and run only under the
// long-tests CI workflow.

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <regex>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>
#include <unistd.h>

#include <Eigen/Dense>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "driver.hpp"
#include "fixtures.hpp"

#include "fem/substructuremesh.hpp"
#include "fem/substructuremodel.hpp"
#include "models/drivensubstructure.hpp"
#include "regression_helpers.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/iodata.hpp"
#include "utils/omp.hpp"
#include "utils/outputdir.hpp"
#include "utils/tablecsv.hpp"
#include "utils/timer.hpp"

namespace
{

// Layout of a planar stack along the normal of the Floquet ports, lengths in m: vacuum from
// port 1 to a slab, the slab, then the exit medium to port 2. The exit medium is vacuum for
// a free-standing slab. For a half-space it is the slab material itself, and port 2 lies
// inside it, at a depth of thickness + back.
struct SlabLayout
{
  double front;             // Vacuum from port 1 to the slab
  double thickness;         // Slab
  double back = 0.0;        // Exit medium from the slab to port 2
  bool half_space = false;  // Exit medium is the slab material, not vacuum
};

// Normal-incidence Floquet port S-parameters of a slab of relative permittivity
// epsilon_r(f) (f in GHz) in the given layout. The oracle is the Fresnel solution of the
// three layers, with the phase of the vacuum and exit medium between the slab and the
// ports. Port 2 normalizes the transmitted wave to the power it carries, which in a lossy
// exit medium of index n is proportional to Re n. The frequencies come from the CSV, and
// must be those of the reference: they must print exactly in its nine significant digits,
// or the oracle sees the rounding where the S-parameters are steep. The reflected and
// transmitted amplitudes are those of the given polarizations at ports 1 and 2, and the
// other channels vanish: a linear polarization is kept, and a circular one keeps its
// handedness in transmission and reverses it in reflection.
palace::test::CustomCheck
TestDielectricSlab(std::function<std::complex<double>(double)> epsilon_r, SlabLayout layout,
                   double amplitude_tol = 1.0e-7, std::string_view reflected = "TE",
                   std::string_view transmitted = "TE")
{
  const auto reflected_header = "|S[P1(0;0)" + std::string(reflected) + "][1]| (dB)";
  const auto transmitted_header = "|S[P2(0;0)" + std::string(transmitted) + "][1]| (dB)";
  return [epsilon_r, layout, amplitude_tol, reflected_header, transmitted_header](
             palace::Table &actual, palace::Table &reference, const std::filesystem::path &)
  {
    REQUIRE(reference.n_rows() > 0);
    REQUIRE(actual.n_rows() == reference.n_rows());
    REQUIRE(actual.n_complete_rows() == actual.n_rows());
    REQUIRE(actual.n_cols() == 9);
    constexpr std::complex<double> imaginary{0.0, 1.0};
    for (std::size_t row = 0; row < actual.n_rows(); ++row)
    {
      const double frequency = actual[0].data[row];  // GHz
      INFO("Frequency: " << frequency << " GHz");
      CHECK_THAT(frequency, Catch::Matchers::WithinAbs(reference[0].data[row], 1.0e-8));
      // Positive-time convention: passive permittivity has negative imaginary part.
      const auto index = std::sqrt(epsilon_r(frequency));
      const auto exit_index = layout.half_space ? index : std::complex<double>{1.0};
      const double k0 = 2.0 * std::numbers::pi * frequency * 1.0e9 / 299792458.0;
      const auto q = std::exp(-imaginary * k0 * index * layout.thickness);
      const auto rho_front = (1.0 - index) / (1.0 + index);
      const auto rho_back = (index - exit_index) / (index + exit_index);
      const auto denominator = 1.0 + rho_front * rho_back * q * q;
      const auto reflection = (rho_front + rho_back * q * q) / denominator *
                              std::exp(-2.0 * imaginary * k0 * layout.front);
      const auto transmission = 2.0 / (1.0 + index) * 2.0 * index / (index + exit_index) *
                                q / denominator * std::sqrt(exit_index.real()) *
                                std::exp(-imaginary * k0 * layout.front) *
                                std::exp(-imaginary * k0 * exit_index * layout.back);
      double outgoing_power = 0.0;
      for (std::size_t column = 1; column + 1 < actual.n_cols(); column += 2)
      {
        const auto &header = actual[column].header_text;
        INFO("Floquet channel: " << header);
        const double magnitude = std::pow(10.0, actual[column].data[row] / 20.0);
        const double phase = actual[column + 1].data[row] * std::numbers::pi / 180.0;
        const auto amplitude = std::polar(magnitude, phase);
        const auto expected = header == reflected_header     ? reflection
                              : header == transmitted_header ? transmission
                                                             : std::complex<double>{};
        CHECK(std::abs(amplitude - expected) < amplitude_tol);
        outgoing_power += std::norm(amplitude);
      }
      const double absorption = 1.0 - outgoing_power;
      const double expected_absorption =
          1.0 - std::norm(reflection) - std::norm(transmission);
      CHECK(absorption >= -1.0e-8);
      CHECK(absorption <= 1.0 + 1.0e-8);
      CHECK_THAT(absorption, Catch::Matchers::WithinAbs(expected_absorption, 1.0e-8));
    }
  };
}

// ---------------------------------------------------------------------------
// Shared custom-check factories. Each returns a callable matching
// palace::test::CustomCheck so TEST_CASEs can register them per-CSV.
// ---------------------------------------------------------------------------

// Magnitude-only farfield check. Phase of the complex E components is not
// reproducible across MPI partitions, so we compare
//   |E|(row) = sqrt(|Ex|^2 + |Ey|^2 + |Ez|^2)
// at the case's rtol. The six trailing columns are r*Re{E_x}, r*Im{E_x}, ...,
// r*Im{E_z} for both driven and eigenmode output (the leading columns differ).
palace::test::CustomCheck TestFarfield(double rtol)
{
  return [rtol](palace::Table &a, palace::Table &r, const std::filesystem::path &)
  {
    CHECK(a.n_cols() >= 6);
    CHECK(a.n_cols() == r.n_cols());
    if (a.n_cols() < 6 || a.n_cols() != r.n_cols())
    {
      return;
    }
    const std::size_t e0 = a.n_cols() - 6;
    const std::size_t n_rows = std::min(a.n_rows(), r.n_rows());
    for (std::size_t i = 0; i < n_rows; ++i)
    {
      auto mag_sq = [&](palace::Table &t)
      {
        auto sq = [](double x, double y) { return x * x + y * y; };
        return sq(t[e0].data[i], t[e0 + 1].data[i]) +
               sq(t[e0 + 2].data[i], t[e0 + 3].data[i]) +
               sq(t[e0 + 4].data[i], t[e0 + 5].data[i]);
      };
      const double m_a = std::sqrt(mag_sq(a));
      const double m_r = std::sqrt(mag_sq(r));
      INFO("row " << i + 1 << ": |E| actual=" << m_a << " ref=" << m_r);
      const double thresh = rtol * std::max(m_a, m_r);
      CHECK(std::abs(m_a - m_r) <= thresh);
    }
  };
}

// The half-wave dipole fixture samples 11 rings uniformly in cos(theta), with
// NSample=100 plus an extra off-grid direction. Integrate ring-averaged intensity
// with Simpson's rule and compare radiation to accepted power, independently of refs.
palace::test::CustomCheck TestDipolePowerBalance(double rtol)
{
  return [rtol](palace::Table &actual, palace::Table &reference,
                const std::filesystem::path &path)
  {
    TestFarfield(rtol)(actual, reference, path);
    REQUIRE(actual.n_cols() == 10);
    std::array<double, 11> intensity{};
    std::array<int, 11> count{};
    for (std::size_t row = 0; row < actual.n_rows(); row++)
    {
      const double u = std::cos(actual[2].data[row] * std::numbers::pi / 180.0);
      const int ring = static_cast<int>(std::lround(5.0 * (u + 1.0)));
      if (std::abs(u - (0.2 * ring - 1.0)) > 1.0e-8)
      {
        continue;  // The extra ThetaPhis sample is not part of the quadrature.
      }
      double field_sq = 0.0;
      for (int col = 4; col < 10; col++)
      {
        field_sq += actual[col].data[row] * actual[col].data[row];
      }
      intensity[ring] += field_sq / (2.0 * palace::electromagnetics::Z0_);
      count[ring]++;
    }
    double radiated = 0.0;
    for (int ring = 0; ring <= 10; ring++)
    {
      REQUIRE(count[ring] > 0);
      const int weight = (ring == 0 || ring == 10) ? 1 : ((ring % 2) ? 4 : 2);
      radiated += weight * intensity[ring] / count[ring];
    }
    radiated *= 2.0 * std::numbers::pi * 0.2 / 3.0;
    palace::TableWithCSVFile scattering((path.parent_path() / "port-S.csv").string(), true);
    REQUIRE(scattering.table.n_rows() == 1);
    REQUIRE(scattering.table[1].header_text == "|S[1][1]| (dB)");
    const double accepted = 1.0 - std::pow(10.0, scattering.table[1].data[0] / 10.0);
    CHECK_THAT(radiated, Catch::Matchers::WithinRel(accepted, rtol));
  };
}

// Far field of a z-directed Hertzian dipole (I l = 1 A m). Check the result against the
// closed form r E = i eta k I l sin(theta) / (4 pi) theta_hat, which does not depend on the
// reference data: the co-polar magnitude |r E . theta_hat| and the residual (cross-polar
// and radial) components, relative to the maximum eta k I l / (4 pi). The magnitude
// comparison with the reference data (as in TestFarfield) has an absolute floor relative to
// the same maximum, since the field vanishes on the dipole axis and the values there are
// numerical noise, which depends on the partitioning.
palace::test::CustomCheck TestFarfieldDipole(double rtol, double tol_dipole)
{
  return
      [rtol, tol_dipole](palace::Table &a, palace::Table &r, const std::filesystem::path &)
  {
    REQUIRE(a.n_cols() >= 8);
    REQUIRE(a.n_cols() == r.n_cols());
    constexpr double c0 = 299792458.0;      // m/s
    constexpr double eta0 = 376.730313668;  // Ohm
    const std::size_t e0 = a.n_cols() - 6, it = e0 - 2, ip = e0 - 1;
    for (std::size_t i = 0; i < a.n_rows(); ++i)
    {
      const double k = 2.0 * std::numbers::pi * a[0].data[i] * 1.0e9 / c0;
      const double amax = eta0 * k / (4.0 * std::numbers::pi);
      const double theta = a[it].data[i] * std::numbers::pi / 180.0;
      const double phi = a[ip].data[i] * std::numbers::pi / 180.0;
      const double st = std::sin(theta), ct = std::cos(theta);
      const double sp = std::sin(phi), cp = std::cos(phi);
      const double th[3] = {ct * cp, ct * sp, -st};
      std::complex<double> E[3], e_th = 0.0;
      double res = 0.0;
      for (int d = 0; d < 3; d++)
      {
        E[d] = {a[e0 + 2 * d].data[i], a[e0 + 2 * d + 1].data[i]};
        e_th += E[d] * th[d];
      }
      for (int d = 0; d < 3; d++)
      {
        res += std::norm(E[d] - e_th * th[d]);
      }
      INFO("row " << i + 1 << ": theta = " << a[it].data[i] << ", phi = " << a[ip].data[i]
                  << ", |r E_theta| = " << std::abs(e_th) << ", closed form = "
                  << amax * std::abs(st) << ", residual = " << std::sqrt(res));
      CHECK(std::abs(std::abs(e_th) - amax * std::abs(st)) <= tol_dipole * amax);
      CHECK(std::sqrt(res) <= tol_dipole * amax);
      if (i < r.n_rows())
      {
        auto mag = [i, e0](palace::Table &t)
        {
          double m = 0.0;
          for (std::size_t j = e0; j < e0 + 6; j++)
          {
            m += t[j].data[i] * t[j].data[i];
          }
          return std::sqrt(m);
        };
        const double m_a = mag(a), m_r = mag(r);
        INFO("|r E| actual = " << m_a << ", reference = " << m_r);
        CHECK(std::abs(m_a - m_r) <= rtol * std::max(m_a, m_r) + 1.0e-6 * amax);
      }
    }
  };
}

// Far field of an incident plane wave of amplitude 1 V/m scattered by an object with
// mirror symmetry about the planes phi = 0 and phi = 90 deg (with the incident field
// polarized in one of them). Besides the magnitude comparison with the reference data (as
// in TestFarfield), check the magnitude |r E| (V) against closed-form values at the given
// (theta, phi) directions (deg), to tol_closed of each value, and the cross-polarized far
// field on the two planes (E . phi_hat on phi = 0, E . theta_hat on phi = 90), which
// vanishes by symmetry, to tol_cross of the largest closed-form value.
palace::test::CustomCheck
TestFarfieldPlaneWave(double rtol, double tol_closed, double tol_cross,
                      std::vector<std::array<double, 3>> closed_form)
{
  return [rtol, tol_closed, tol_cross, closed_form = std::move(closed_form)](
             palace::Table &a, palace::Table &r, const std::filesystem::path &path)
  {
    TestFarfield(rtol)(a, r, path);
    REQUIRE(a.n_cols() >= 8);
    const std::size_t e0 = a.n_cols() - 6, it = e0 - 2, ip = e0 - 1;
    double amax = 0.0;
    for (const auto &[theta, phi, value] : closed_form)
    {
      amax = std::max(amax, value);
    }
    for (const auto &[theta, phi, value] : closed_form)
    {
      bool found = false;
      for (std::size_t i = 0; i < a.n_rows() && !found; ++i)
      {
        if (std::abs(a[it].data[i] - theta) > 1.0e-6 ||
            std::abs(a[ip].data[i] - phi) > 1.0e-6)
        {
          continue;
        }
        found = true;
        double m = 0.0;
        for (std::size_t j = e0; j < e0 + 6; j++)
        {
          m += a[j].data[i] * a[j].data[i];
        }
        m = std::sqrt(m);
        INFO("theta = " << theta << ", phi = " << phi << ": |r E| = " << m
                        << ", closed form = " << value);
        CHECK(std::abs(m - value) <= tol_closed * value);
      }
      INFO("theta = " << theta << ", phi = " << phi);
      CHECK(found);
    }
    for (std::size_t i = 0; i < a.n_rows(); ++i)
    {
      const double theta = a[it].data[i] * std::numbers::pi / 180.0;
      const double phi = a[ip].data[i] * std::numbers::pi / 180.0;
      const double st = std::sin(theta), ct = std::cos(theta);
      const double sp = std::sin(phi), cp = std::cos(phi);
      const bool e_plane = std::abs(sp) < 1.0e-6, h_plane = std::abs(cp) < 1.0e-6;
      if (!e_plane && !h_plane)
      {
        continue;
      }
      // Cross-polarized direction on the plane: phi_hat on phi = 0, theta_hat on phi = 90.
      const double u[3] = {e_plane ? -sp : ct * cp, e_plane ? cp : ct * sp,
                           e_plane ? 0.0 : -st};
      std::complex<double> e_cross = 0.0;
      for (int d = 0; d < 3; d++)
      {
        e_cross +=
            std::complex<double>(a[e0 + 2 * d].data[i], a[e0 + 2 * d + 1].data[i]) * u[d];
      }
      INFO("row " << i + 1 << ": theta = " << a[it].data[i] << ", phi = " << a[ip].data[i]
                  << ", cross-polarized |r E| = " << std::abs(e_cross));
      CHECK(std::abs(e_cross) <= tol_cross * amax);
    }
  };
}

// Far field of an incident plane wave on an empty total-field region: the scattered field
// vanishes, and what remains is the leakage of the TF/SF source. Check that |r E| (V) stays
// below tol at all directions, independently of the reference data (the leakage is
// discretization noise).
palace::test::CustomCheck TestFarfieldLeakage(double tol)
{
  return [tol](palace::Table &a, palace::Table &, const std::filesystem::path &)
  {
    REQUIRE(a.n_cols() >= 6);
    const std::size_t e0 = a.n_cols() - 6;
    for (std::size_t i = 0; i < a.n_rows(); ++i)
    {
      double m = 0.0;
      for (std::size_t j = e0; j < e0 + 6; j++)
      {
        m += a[j].data[i] * a[j].data[i];
      }
      INFO("row " << i + 1 << ": |r E| = " << std::sqrt(m));
      CHECK(std::sqrt(m) <= tol);
    }
  };
}

// The radar cross section of a plane wave of amplitude E0 (V/m) must follow from the far
// field of the same run (farfield-rE.csv, next to the checked file): in farfield-rcs.csv,
// sigma_theta = 4 pi |r E . theta_hat|^2 / E0^2, sigma_phi likewise, and sigma their sum;
// in rcs-monostatic.csv (single plane wave along direction khat with polarization phat),
// sigma_co and sigma_cross from the far field along phat and khat x phat in the
// backscattering direction -khat, at each frequency (the far field has the same directions
// at every frequency, in consecutive blocks). The tolerance is relative to the largest
// value. With compare_ref, the table is also compared with the reference data (as for the
// other CSVs).
palace::test::CustomCheck TestRCS(double tol, double E0, std::array<double, 3> khat,
                                  std::array<double, 3> phat, bool compare_ref,
                                  palace::test::RegressionOptions opts)
{
  return [=](palace::Table &a, palace::Table &r, const std::filesystem::path &path)
  {
    if (compare_ref)
    {
      palace::test::CompareCSVFiles(a, r, opts);
    }
    palace::TableWithCSVFile ff_file((path.parent_path() / "farfield-rE.csv").string(),
                                     true);
    palace::Table &ff = ff_file.table;
    REQUIRE(ff.n_cols() >= 8);
    const std::size_t e0 = ff.n_cols() - 6, it = e0 - 2, ip = e0 - 1;
    auto E = [&](std::size_t i, int d)
    { return std::complex<double>(ff[e0 + 2 * d].data[i], ff[e0 + 2 * d + 1].data[i]); };
    auto sigma = [&](std::size_t i, const double(&u)[3])
    {
      return 4.0 * std::numbers::pi *
             std::norm(E(i, 0) * u[0] + E(i, 1) * u[1] + E(i, 2) * u[2]) / (E0 * E0);
    };
    if (path.filename() == "farfield-rcs.csv")
    {
      REQUIRE(a.n_rows() == ff.n_rows());
      REQUIRE(a.n_cols() >= 3);
      const std::size_t is = a.n_cols() - 3;
      double smax = 0.0;
      for (std::size_t i = 0; i < a.n_rows(); ++i)
      {
        smax = std::max(smax, a[is].data[i]);
      }
      for (std::size_t i = 0; i < a.n_rows(); ++i)
      {
        const double theta = ff[it].data[i] * std::numbers::pi / 180.0;
        const double phi = ff[ip].data[i] * std::numbers::pi / 180.0;
        const double st = std::sin(theta), ct = std::cos(theta);
        const double sp = std::sin(phi), cp = std::cos(phi);
        const double theta_hat[3] = {ct * cp, ct * sp, -st}, phi_hat[3] = {-sp, cp, 0.0};
        const double s_theta = sigma(i, theta_hat), s_phi = sigma(i, phi_hat);
        INFO("row " << i + 1 << ": sigma = " << a[is].data[i]
                    << ", from r E = " << s_theta + s_phi);
        CHECK(std::abs(a[is].data[i] - (s_theta + s_phi)) <= tol * smax);
        CHECK(std::abs(a[is + 1].data[i] - s_theta) <= tol * smax);
        CHECK(std::abs(a[is + 2].data[i] - s_phi) <= tol * smax);
      }
    }
    else
    {
      // Backscattering direction -khat.
      const double theta_b =
          std::acos(std::clamp(-khat[2], -1.0, 1.0)) * 180.0 / std::numbers::pi;
      double phi_b = std::atan2(-khat[1], -khat[0]) * 180.0 / std::numbers::pi;
      REQUIRE(a.n_rows() > 0);
      REQUIRE(ff.n_rows() % a.n_rows() == 0);
      const std::size_t n_dir = ff.n_rows() / a.n_rows();
      std::size_t ib = n_dir;
      for (std::size_t i = 0; i < n_dir; ++i)
      {
        if (std::abs(ff[it].data[i] - theta_b) < 1.0e-6 &&
            (std::abs(std::sin(theta_b * std::numbers::pi / 180.0)) < 1.0e-12 ||
             std::abs(std::remainder(ff[ip].data[i] - phi_b, 360.0)) < 1.0e-6))
        {
          ib = i;
          break;
        }
      }
      INFO("backscattering direction theta = " << theta_b << ", phi = " << phi_b);
      REQUIRE(ib < n_dir);
      REQUIRE(a.n_cols() == 4);  // f, sigma, sigma_co, sigma_cross
      const double p[3] = {phat[0], phat[1], phat[2]};
      const double q[3] = {khat[1] * phat[2] - khat[2] * phat[1],
                           khat[2] * phat[0] - khat[0] * phat[2],
                           khat[0] * phat[1] - khat[1] * phat[0]};
      for (std::size_t k = 0; k < a.n_rows(); ++k)
      {
        const std::size_t i = ib + k * n_dir;
        REQUIRE(std::abs(ff[0].data[i] - a[0].data[k]) <= 1.0e-9 * a[0].data[k]);
        const double s_co = sigma(i, p), s_cross = sigma(i, q);
        INFO("row " << k + 1 << ": sigma = " << a[1].data[k]
                    << ", from r E = " << s_co + s_cross);
        CHECK(std::abs(a[1].data[k] - (s_co + s_cross)) <= tol * (s_co + s_cross));
        CHECK(std::abs(a[2].data[k] - s_co) <= tol * (s_co + s_cross));
        CHECK(std::abs(a[3].data[k] - s_cross) <= tol * (s_co + s_cross));
      }
    }
  };
}

// Generalised comparison for any CSV with paired "Re{X} (unit)" / "Im{X} (unit)" complex
// columns. For each Re column it pairs the matching Im (looked up by header_text), then
// compares either the magnitudes |X| = sqrt(Re^2 + Im^2), or the complex values with a
// tolerance relative to |X| (|X_a - X_r| <= rtol * max(|X_a|, |X_r|)), at the case's
// tolerances. Real-only columns (frequency, V_inc, etc.) fall through to the same
// WithinRel || WithinAbs check the default comparator uses.
palace::test::CustomCheck CompareComplexColumns(double rtol, double atol,
                                                bool magnitude_only)
{
  return [rtol, atol, magnitude_only](palace::Table &actual, palace::Table &reference,
                                      const std::filesystem::path &)
  {
    auto find_by_header = [](palace::Table &t, const std::string &h) -> palace::Column *
    {
      for (auto &c : t)
      {
        if (c.header_text == h)
        {
          return &c;
        }
      }
      return nullptr;
    };

    const std::size_t n_cols = std::min(actual.n_cols(), reference.n_cols());
    const std::size_t n_rows = std::min(actual.n_rows(), reference.n_rows());
    for (std::size_t c = 0; c < n_cols; ++c)
    {
      const std::string &hdr = actual[c].header_text;
      INFO("column " << c << ": '" << hdr << "'");
      CHECK(hdr == reference[c].header_text);

      // Im{...} columns are checked alongside their Re partner; skip
      // them here so we don't double-count or compare the imaginary
      // half on its own.
      if (hdr.starts_with("Im{"))
      {
        continue;
      }

      if (hdr.starts_with("Re{"))
      {
        std::string im_hdr = hdr;
        im_hdr.replace(0, 3, "Im{");  // "Re{X} (unit)" -> "Im{X} (unit)"
        palace::Column *im_a = find_by_header(actual, im_hdr);
        palace::Column *im_r = find_by_header(reference, im_hdr);
        CHECK(im_a != nullptr);
        CHECK(im_r != nullptr);
        if (!im_a || !im_r)
        {
          continue;
        }
        for (std::size_t r = 0; r < n_rows; ++r)
        {
          const double re_av = actual[c].data[r];
          const double im_av = im_a->data[r];
          const double re_rv = reference[c].data[r];
          const double im_rv = im_r->data[r];
          const double mag_a = std::sqrt(re_av * re_av + im_av * im_av);
          const double mag_r = std::sqrt(re_rv * re_rv + im_rv * im_rv);
          INFO("row " << r + 1 << " |" << hdr.substr(3, hdr.find('}', 3) - 3) << "|");
          if (magnitude_only)
          {
            CHECK_THAT(mag_a, Catch::Matchers::WithinRel(mag_r, rtol) ||
                                  Catch::Matchers::WithinAbs(mag_r, atol));
          }
          else
          {
            const double diff = std::hypot(re_av - re_rv, im_av - im_rv);
            INFO("actual = " << re_av << " + " << im_av << "i, reference = " << re_rv
                             << " + " << im_rv << "i");
            CHECK(diff <= std::max(atol, rtol * std::max(mag_a, mag_r)));
          }
        }
        continue;
      }

      // Real-valued column (e.g. f (GHz), V_inc, |S| (dB)): compare
      // values directly with the same matchers.
      for (std::size_t r = 0; r < n_rows; ++r)
      {
        CHECK_THAT(actual[c].data[r],
                   Catch::Matchers::WithinRel(reference[c].data[r], rtol) ||
                       Catch::Matchers::WithinAbs(reference[c].data[r], atol));
      }
    }
  };
}

// Compare the magnitudes of complex columns. Used for adaptive frequency sweeps where the
// ROM-interpolated phase wobbles at zero crossings but |X| tracks the converged response.
palace::test::CustomCheck CompareComplexMagnitudes(double rtol, double atol)
{
  return CompareComplexColumns(rtol, atol, true);
}

// Compare complex columns as complex values, relative to their magnitude. Used for probed
// field components, whose real or imaginary part can be much smaller than their magnitude
// (near a zero crossing), where the relative error of that part alone is not meaningful.
palace::test::CustomCheck CompareComplexValues(double rtol, double atol)
{
  return CompareComplexColumns(rtol, atol, false);
}

// Compare port-S.csv as complex scattering amplitudes rather than separately comparing
// logarithmic magnitude and wrapped phase. This gives a stable absolute tolerance near
// transmission zeros and a relative tolerance for order-one reflection/transmission. In
// port-floquet-S.csv, an order which is evanescent at a frequency has a NaN magnitude and
// phase, which match a NaN in the reference.
palace::test::CustomCheck ComparePortSParameters(double rtol, double atol)
{
  return [rtol, atol](palace::Table &actual, palace::Table &reference,
                      const std::filesystem::path &)
  {
    CHECK(actual.n_rows() == reference.n_rows());
    CHECK(actual.n_cols() == reference.n_cols());
    const std::size_t n_rows = std::min(actual.n_rows(), reference.n_rows());

    auto find_header = [](palace::Table &table,
                          const std::string &needle) -> palace::Column *
    {
      for (auto &column : table)
      {
        if (column.header_text.find(needle) != std::string::npos)
        {
          return &column;
        }
      }
      return nullptr;
    };

    palace::Column *freq_a = find_header(actual, "f (GHz)");
    palace::Column *freq_r = find_header(reference, "f (GHz)");
    REQUIRE(freq_a != nullptr);
    REQUIRE(freq_r != nullptr);
    for (std::size_t row = 0; row < n_rows; row++)
    {
      CHECK_THAT(freq_a->data[row], Catch::Matchers::WithinAbs(freq_r->data[row], 1.0e-12));
    }

    std::size_t num_s_columns = 0;
    for (auto &mag_r : reference)
    {
      const std::string &header = mag_r.header_text;
      const auto start = header.find("S[");
      const auto end = header.find("]|", start);
      if (header.find("|S[") == std::string::npos || end == std::string::npos)
      {
        continue;
      }
      num_s_columns++;
      const std::string id = header.substr(start, end - start + 1);
      palace::Column *mag_a = find_header(actual, "|" + id + "|");
      palace::Column *phase_a = find_header(actual, "arg(" + id + ")");
      palace::Column *phase_r = find_header(reference, "arg(" + id + ")");
      REQUIRE(mag_a != nullptr);
      REQUIRE(phase_a != nullptr);
      REQUIRE(phase_r != nullptr);
      for (std::size_t row = 0; row < n_rows; row++)
      {
        if (std::isnan(mag_a->data[row]) && std::isnan(mag_r.data[row]))
        {
          continue;
        }
        const double amp_a = std::pow(10.0, mag_a->data[row] / 20.0);
        const double amp_r = std::pow(10.0, mag_r.data[row] / 20.0);
        const double phase_a_rad = phase_a->data[row] * std::numbers::pi / 180.0;
        const double phase_r_rad = phase_r->data[row] * std::numbers::pi / 180.0;
        const std::complex<double> s_a = std::polar(amp_a, phase_a_rad);
        const std::complex<double> s_r = std::polar(amp_r, phase_r_rad);
        const double error = std::abs(s_a - s_r);
        const double tolerance = atol + rtol * std::max(std::abs(s_a), std::abs(s_r));
        INFO("row " << row + 1 << " " << id << ": |ΔS|=" << error
                    << " tolerance=" << tolerance);
        CHECK(error <= tolerance);
      }
    }
    CHECK(num_s_columns > 0);
  };
}

// Reflection check for PML cases: every "|S[...]| (dB)" column of the actual output must be
// below max_db at every frequency (the PML absorbs the wave: a broken PML reflects, e.g. at
// -18 dB for a second-order ABC versus -62 dB for the PML), and must match the reference in
// linear magnitude within atol (a difference in dB is meaningless for |S| ~ 1e-3 that is
// dominated by the solver tolerances). Cross-polarization entries of Floquet ports below
// -200 dB in the reference are negligible and skipped.
palace::test::CustomCheck TestPMLReflection(double max_db, double atol)
{
  return [max_db, atol](palace::Table &actual, palace::Table &reference,
                        const std::filesystem::path &)
  {
    CHECK(actual.n_rows() == reference.n_rows());
    const std::size_t n_rows = std::min(actual.n_rows(), reference.n_rows());
    std::size_t num_s_columns = 0;
    for (auto &mag_r : reference)
    {
      const std::string &hdr = mag_r.header_text;
      if (hdr.find("|S[") == std::string::npos || hdr.find("(dB)") == std::string::npos)
      {
        continue;
      }
      palace::Column *mag_a = nullptr;
      for (auto &c : actual)
      {
        if (c.header_text == hdr)
        {
          mag_a = &c;
        }
      }
      REQUIRE(mag_a != nullptr);
      num_s_columns++;
      for (std::size_t r = 0; r < n_rows; r++)
      {
        if (mag_r.data[r] < -200.0)
        {
          continue;
        }
        INFO("row " << r + 1 << " column '" << hdr << "': " << mag_a->data[r] << " dB");
        CHECK(mag_a->data[r] < max_db);
        CHECK_THAT(std::pow(10.0, mag_a->data[r] / 20.0),
                   Catch::Matchers::WithinAbs(std::pow(10.0, mag_r.data[r] / 20.0), atol));
      }
    }
    CHECK(num_s_columns > 0);
  };
}

// Compare Y_ref and Z_ref of every port in rom-port-reference.csv with the reference as
// complex numbers, |X - X_ref| <= rtol |X_ref| at every frequency. A column-wise diff would
// compare the imaginary part of the reference admittance of a lossless port, which is
// roundoff of its real part.
palace::test::CustomCheck ComparePortReferences(double rtol)
{
  return
      [rtol](palace::Table &actual, palace::Table &reference, const std::filesystem::path &)
  {
    auto column = [](palace::Table &table,
                     const std::string &header) -> const palace::Column &
    {
      const auto it = std::ranges::find_if(table, [&header](const palace::Column &c)
                                           { return c.header_text == header; });
      REQUIRE(it != table.end());
      return *it;
    };
    CHECK(actual.n_rows() == reference.n_rows());
    const std::size_t n_rows = std::min(actual.n_rows(), reference.n_rows());
    std::size_t num_values = 0;
    for (const auto &re_r : reference)
    {
      if (!re_r.header_text.starts_with("Re{"))
      {
        continue;
      }
      const std::string im_header = "Im" + re_r.header_text.substr(2);
      const auto &im_r = column(reference, im_header);
      const auto &re_a = column(actual, re_r.header_text);
      const auto &im_a = column(actual, im_header);
      num_values++;
      for (std::size_t row = 0; row < n_rows; row++)
      {
        const std::complex<double> x_a(re_a.data[row], im_a.data[row]);
        const std::complex<double> x_r(re_r.data[row], im_r.data[row]);
        INFO("row " << row + 1 << " " << re_r.header_text << ": " << x_a << ", reference "
                    << x_r);
        CHECK(std::abs(x_a - x_r) <= rtol * std::abs(x_r));
      }
    }
    CHECK(num_values > 0);
  };
}

// Check that two ports have the same Y_ref in rom-port-reference.csv, to a relative
// tolerance at every frequency, for ports which are the same by symmetry. It compares the
// output with itself, not with the reference.
palace::test::CustomCheck CompareWavePortReferences(std::string port_1, std::string port_2,
                                                    double rtol)
{
  return [port_1, port_2, rtol](palace::Table &actual, palace::Table &,
                                const std::filesystem::path &)
  {
    auto column = [&actual](const std::string &needle) -> const palace::Column &
    {
      const auto it = std::ranges::find_if(actual, [&needle](const palace::Column &c)
                                           { return c.header_text.starts_with(needle); });
      REQUIRE(it != actual.end());
      return *it;
    };
    const auto &re_1 = column("Re{Y_ref[" + port_1 + "]}");
    const auto &im_1 = column("Im{Y_ref[" + port_1 + "]}");
    const auto &re_2 = column("Re{Y_ref[" + port_2 + "]}");
    const auto &im_2 = column("Im{Y_ref[" + port_2 + "]}");
    REQUIRE(actual.n_rows() > 0);
    for (std::size_t row = 0; row < actual.n_rows(); row++)
    {
      const std::complex<double> y_1(re_1.data[row], im_1.data[row]);
      const std::complex<double> y_2(re_2.data[row], im_2.data[row]);
      INFO("row " << row + 1 << ": Y_ref " << y_1 << " and " << y_2);
      CHECK(std::abs(y_1 - y_2) <= rtol * std::abs(y_1));
    }
  };
}

// Standard "drop per-element extrema + eigenmode error columns" list.
const std::vector<std::string> eigen_excluded = {"Maximum", "Minimum", "Mean",
                                                 "Error (Bkwd.)", "Error (Abs.)"};
constexpr auto force_default_solver = palace::test::SolverOverridePolicy::ForceDefault;
constexpr auto keep_case_solver = palace::test::SolverOverridePolicy::KeepCase;

// Floquet-port S-parameters: compare only the |S[...]| (dB) magnitude columns
// (phase isn't reproducible). NaN entries (evanescent modes) count as matches. By default
// the dB values are compared and signals below -200 dB (negligible) count as matches; with
// linear, the magnitudes |S| = 10^(dB/20) are compared within atol + rtol |S|, which gives
// adaptive sweeps an absolute tolerance near 0 dB. Unless lossless is false (a fixture
// with an absorbing PML), these fixtures are lossless and include all propagating channels,
// and their powers sum to one; include the sibling lumped/wave CSV in power closure.
palace::test::CustomCheck TestFloquetSParams(double rtol, double atol, bool linear = false,
                                             bool lossless = true)
{
  return [rtol, atol, linear, lossless](palace::Table &actual, palace::Table &reference,
                                        const std::filesystem::path &path)
  {
    const std::size_t n_cols = std::min(actual.n_cols(), reference.n_cols());
    const std::size_t n_rows = std::min(actual.n_rows(), reference.n_rows());
    for (std::size_t c = 0; c < n_cols; ++c)
    {
      const std::string &hdr = reference[c].header_text;
      if (hdr.find("|S[") == std::string::npos || hdr.find("(dB)") == std::string::npos)
      {
        continue;
      }
      for (std::size_t r = 0; r < n_rows; ++r)
      {
        const double v_new = actual[c].data[r];
        const double v_ref = reference[c].data[r];
        if ((std::isnan(v_new) && std::isnan(v_ref)) || (!linear && v_ref < -200.0))
        {
          continue;
        }
        INFO("row " << r + 1 << " column '" << hdr << "'");
        if (linear)
        {
          const double s_new = std::pow(10.0, v_new / 20.0);
          const double s_ref = std::pow(10.0, v_ref / 20.0);
          CHECK(std::abs(s_new - s_ref) <= atol + rtol * std::max(s_new, s_ref));
        }
        else
        {
          CHECK_THAT(v_new, Catch::Matchers::WithinRel(v_ref, rtol) ||
                                Catch::Matchers::WithinAbs(v_ref, atol));
        }
      }
    }

    if (!lossless)
    {
      return;
    }
    std::unique_ptr<palace::TableWithCSVFile> other_ports;
    const auto other_path = path.parent_path() / "port-S.csv";
    if (std::filesystem::is_regular_file(other_path))
    {
      other_ports = std::make_unique<palace::TableWithCSVFile>(other_path.string(), true);
      REQUIRE(other_ports->table.n_rows() == actual.n_rows());
    }
    for (std::size_t row = 0; row < actual.n_rows(); row++)
    {
      std::map<std::string, double> power;
      auto accumulate = [&](palace::Table &table)
      {
        for (const auto &column : table)
        {
          const auto &header = column.header_text;
          if (header.rfind("|S[", 0) != 0 || header.find("(dB)") == std::string::npos)
          {
            continue;
          }
          const auto start = header.rfind('[');
          const auto end = header.find(']', start);
          REQUIRE(start != std::string::npos);
          REQUIRE(end != std::string::npos);
          const double value = column.data[row];
          if (!std::isnan(value))  // Evanescent orders carry no real power.
          {
            power[header.substr(start + 1, end - start - 1)] +=
                std::pow(10.0, value / 10.0);
          }
        }
      };
      accumulate(actual);
      if (other_ports)
      {
        accumulate(other_ports->table);
      }
      REQUIRE_FALSE(power.empty());
      for (const auto &[excitation, sum] : power)
      {
        INFO("row " << row << ", excitation " << excitation);
        CHECK_THAT(sum, Catch::Matchers::WithinAbs(1.0, rtol));
      }
    }
  };
}

// Reciprocity of the coupling between a wave port and the specular order of a Floquet port,
// compared as complex values: S[w][f] of port-S.csv, with the Floquet port excited, and
// S[Pf(0;0)..][w] of port-floquet-S.csv, with the wave port excited, are equal for a
// reciprocal structure at normal incidence. Both carry the de-embedding factor of the wave
// port once, on the observation side for the one and on the source side for the other. The
// magnitude and power checks of TestFloquetSParams can't see a missing factor: for a
// lossless wave port, it is a phase.
palace::test::CustomCheck TestFloquetWaveReciprocity(std::string wave_id,
                                                     std::string floquet_id, double atol)
{
  return [wave_id = std::move(wave_id), floquet_id = std::move(floquet_id),
          atol](palace::Table &actual, palace::Table &, const std::filesystem::path &path)
  {
    palace::TableWithCSVFile wave_ports((path.parent_path() / "port-S.csv").string(), true);
    auto amplitude = [](palace::Table &table, const std::string &id, std::size_t row)
    {
      const palace::Column *magnitude = nullptr, *phase = nullptr;
      for (const auto &column : table)
      {
        if (column.header_text == "|" + id + "| (dB)")
        {
          magnitude = &column;
        }
        else if (column.header_text == "arg(" + id + ") (deg.)")
        {
          phase = &column;
        }
      }
      REQUIRE(magnitude != nullptr);
      REQUIRE(phase != nullptr);
      return std::polar(std::pow(10.0, magnitude->data[row] / 20.0),
                        phase->data[row] * std::numbers::pi / 180.0);
    };
    REQUIRE(actual.n_rows() > 0);
    REQUIRE(wave_ports.table.n_rows() == actual.n_rows());
    for (std::size_t row = 0; row < actual.n_rows(); row++)
    {
      const auto s_wave = amplitude(wave_ports.table, wave_id, row);
      const auto s_floquet = amplitude(actual, floquet_id, row);
      INFO("row " << row + 1 << ": " << wave_id << " = " << s_wave << ", " << floquet_id
                  << " = " << s_floquet);
      CHECK(std::abs(s_wave - s_floquet) <= atol);
    }
  };
}

// Reference-free check of error-indicators.csv, for a case whose indicator has no unique
// reference value. Each row of Norm, Minimum, Maximum, and Mean is finite and satisfies
// 0 <= Minimum <= Mean <= Maximum <= Norm <= upper: the indicator of an element is at most
// the root sum of squares of all of them, also after the RMS over solves. With nonzero, the
// Norm is also positive.
palace::test::CustomCheck TestErrorIndicatorBounds(double upper, bool nonzero)
{
  return [upper, nonzero](palace::Table &actual, palace::Table &,
                          const std::filesystem::path &)
  {
    auto column = [&](const std::string &hdr) -> const palace::Column *
    {
      for (auto &c : actual)
      {
        if (c.header_text == hdr)
        {
          return &c;
        }
      }
      return nullptr;
    };
    const auto *norm = column("Norm"), *min = column("Minimum"), *max = column("Maximum"),
               *mean = column("Mean");
    REQUIRE(norm);
    REQUIRE(min);
    REQUIRE(max);
    REQUIRE(mean);
    REQUIRE(actual.n_rows() > 0);
    constexpr double slack = 1.0e-12;  // Mean and Maximum are equal for a uniform indicator
    for (std::size_t r = 0; r < actual.n_rows(); ++r)
    {
      const double n = norm->data[r], lo = min->data[r], hi = max->data[r],
                   m = mean->data[r];
      INFO("row " << r + 1 << ": Norm = " << n << ", Minimum = " << lo
                  << ", Maximum = " << hi << ", Mean = " << m << ", upper = " << upper);
      CHECK(
          (std::isfinite(n) && std::isfinite(lo) && std::isfinite(hi) && std::isfinite(m)));
      CHECK(lo >= 0.0);
      CHECK(lo <= m * (1.0 + slack));
      CHECK(m <= hi * (1.0 + slack));
      CHECK(hi <= n * (1.0 + slack));
      CHECK(n <= upper);
      CHECK(hi <= upper);
      CHECK(m <= upper);
      CHECK(lo <= upper);
      if (nonzero)
      {
        CHECK(n > 0.0);
      }
    }
  };
}

// S-parameter check for a driven wave-port run on a lossless structure. Two guards:
//   (1) Reference-free power conservation: for each excitation j, Sum_i |S_ij|^2 == 1
//       within rtol. Insensitive to MPI partitioning; catches the wave-port n x H fix
//       (GetModalCorrectionOperator) regressing (without it Sum|S|^2 > 1 for E_n != 0
//       modes, e.g. cylinder TM01 |S11| ~ 1.07).
//   (2) Reference diff of the S-parameter PHASE columns "arg(S[i][j]) (deg.)" within
//       rtol/atol. For a lossless structure power conservation already pins the
//       magnitudes, so the phase is the discriminating quantity (it encodes the port
//       reactance/impedance): a wrong-phase result that still conserves power is caught
//       here. The magnitude column is skipped — |S|=1 is ~0 dB, where a relative diff is
//       meaningless.
palace::test::CustomCheck TestWavePortLossless(double rtol, double atol = 1.0e-16)
{
  return [rtol, atol](palace::Table &actual, palace::Table &reference,
                      const std::filesystem::path &)
  {
    const std::size_t n_rows = actual.n_rows();
    for (std::size_t r = 0; r < n_rows; ++r)
    {
      std::map<std::string, double> power_by_excitation;
      for (auto &c : actual)
      {
        const std::string &hdr = c.header_text;
        if (hdr.rfind("|S[", 0) != 0 || hdr.find("(dB)") == std::string::npos)
        {
          continue;
        }
        // Extract the excitation index j (second [..]) from "|S[i][j]| (dB)".
        const auto b1 = hdr.find(']');
        const auto b2 = hdr.find('[', b1);
        const auto b2e = hdr.find(']', b2);
        if (b1 == std::string::npos || b2 == std::string::npos || b2e == std::string::npos)
        {
          continue;
        }
        const std::string j = hdr.substr(b2 + 1, b2e - b2 - 1);
        const double s_lin = std::pow(10.0, c.data[r] / 20.0);  // dB -> linear |S|
        power_by_excitation[j] += s_lin * s_lin;
      }
      for (const auto &[j, sum_sq] : power_by_excitation)
      {
        INFO("row " << r + 1 << ", excitation " << j << ": Sum_i |S[i][" << j
                    << "]|^2 = " << sum_sq);
        CHECK_THAT(sum_sq, Catch::Matchers::WithinAbs(1.0, rtol));
      }
    }
    // (2) Reference diff of the phase columns only.
    const std::size_t n_cols = std::min(actual.n_cols(), reference.n_cols());
    const std::size_t n_cmp = std::min(actual.n_rows(), reference.n_rows());
    for (std::size_t c = 0; c < n_cols; ++c)
    {
      const palace::Column &ac = actual[c];
      const palace::Column &rc = reference[c];
      if (rc.header_text.rfind("arg(S", 0) != 0)
      {
        continue;
      }
      for (std::size_t r = 0; r < n_cmp; ++r)
      {
        INFO("row " << r + 1 << " column '" << rc.header_text << "'");
        CHECK_THAT(ac.data[r], Catch::Matchers::WithinRel(rc.data[r], rtol) ||
                                   Catch::Matchers::WithinAbs(rc.data[r], atol));
      }
    }
  };
}

// S-parameter check for a driven run on a uniform line between two wave ports, whose port
// modes are lossy (complex k_n). Reference-free guards:
//   (1) Matched ports, |S_jj| <= atol: the port boundary condition and the modal projection
//       must use the complex k_n and the unconjugated reaction of the lossy mode. With the
//       real part of k_n in the boundary condition and the conjugated (power) projection,
//       a matched lossy line shows a spurious reflection of the order of |Im{k_n}| /
//       Re{k_n}.
//   (2) Reciprocity, |S_ij - S_ji| <= atol, and passivity, Sum_i |S_ij|^2 <= 1.
// The transmission columns are also diffed against the reference data at the case
// tolerances, while the reflection columns, at the level of the discretization error, are
// only checked by (1).
palace::test::CustomCheck TestWavePortMatchedLine(double atol,
                                                  palace::test::RegressionOptions opts)
{
  return [atol, opts](palace::Table &actual, palace::Table &reference,
                      const std::filesystem::path &)
  {
    // Complex S[i][j] by row from the "|S[i][j]| (dB)" and "arg(S[i][j]) (deg.)" columns.
    std::map<std::pair<int, int>, std::vector<std::complex<double>>> S;
    for (auto &c : actual)
    {
      const std::string &hdr = c.header_text;
      int i = 0, j = 0;
      if (std::sscanf(hdr.c_str(), "|S[%d][%d]| (dB)", &i, &j) != 2)
      {
        continue;
      }
      const std::string arg_hdr =
          "arg(S[" + std::to_string(i) + "][" + std::to_string(j) + "]) (deg.)";
      const palace::Column *arg = nullptr;
      for (auto &c_arg : actual)
      {
        if (c_arg.header_text == arg_hdr)
        {
          arg = &c_arg;
        }
      }
      REQUIRE(arg != nullptr);
      auto &v = S[{i, j}];
      for (std::size_t r = 0; r < c.data.size(); r++)
      {
        v.push_back(std::polar(std::pow(10.0, c.data[r] / 20.0),
                               arg->data[r] * std::numbers::pi / 180.0));
      }
    }
    REQUIRE(!S.empty());
    std::vector<std::string> reflection_columns;
    for (const auto &[ij, v] : S)
    {
      const auto [i, j] = ij;
      for (std::size_t r = 0; r < v.size(); r++)
      {
        INFO("row " << r + 1 << ": S[" << i << "][" << j << "] = " << v[r]);
        if (i == j)
        {
          CHECK(std::abs(v[r]) <= atol);
        }
        else if (S.contains({j, i}))
        {
          CHECK(std::abs(v[r] - S.at({j, i})[r]) <= atol);
        }
      }
      if (i == j)
      {
        reflection_columns.push_back("S[" + std::to_string(i) + "][" + std::to_string(j) +
                                     "]");
      }
    }
    std::map<int, std::vector<double>> power;
    for (const auto &[ij, v] : S)
    {
      auto &p = power[ij.second];
      p.resize(v.size(), 0.0);
      for (std::size_t r = 0; r < v.size(); r++)
      {
        p[r] += std::norm(v[r]);
      }
    }
    for (const auto &[j, p] : power)
    {
      for (std::size_t r = 0; r < p.size(); r++)
      {
        INFO("row " << r + 1 << ", excitation " << j << ": Sum_i |S[i][" << j
                    << "]|^2 = " << p[r]);
        CHECK(p[r] <= 1.0);
      }
    }
    auto opts_tx = opts;
    opts_tx.excluded_columns.insert(opts_tx.excluded_columns.end(),
                                    reflection_columns.begin(), reflection_columns.end());
    palace::test::CompareCSVFiles(actual, reference, opts_tx);
  };
}

// Analytic TEM mode of a coaxial line filled with a lossy dielectric, of relative
// permittivity eps_r and loss tangent tan_delta, between conductors of radii a < b (in m):
// propagation constant kₙ = (ω / c₀) √(εᵣ (1 - i tanδ)) and characteristic impedance
// Z₀ = η₀ ln(b/a) / (2π √(εᵣ (1 - i tanδ))).
struct LossyCoaxialLine
{
  double eps_r, tan_delta, a, b;

  std::complex<double> Kn(double f_GHz) const
  {
    const double k0 =
        2.0 * std::numbers::pi * f_GHz * 1.0e9 / palace::electromagnetics::c0_;
    return k0 * std::sqrt(std::complex<double>(eps_r, -eps_r * tan_delta));
  }

  std::complex<double> Z0() const
  {
    return palace::electromagnetics::Z0_ * std::log(b / a) /
           (2.0 * std::numbers::pi *
            std::sqrt(std::complex<double>(eps_r, -eps_r * tan_delta)));
  }
};

// Reference-free check of the transmission of a uniform lossy line of length L (in m)
// between two wave ports against the analytic S_21 = S_12 = exp(-i kₙ L), on top of
// TestWavePortMatchedLine (matched ports, reciprocity, and passivity).
palace::test::CustomCheck TestWavePortAnalyticLine(LossyCoaxialLine line, double length,
                                                   double atol,
                                                   palace::test::RegressionOptions opts)
{
  return [line, length, atol, matched = TestWavePortMatchedLine(atol, opts)](
             palace::Table &actual, palace::Table &reference,
             const std::filesystem::path &actual_path)
  {
    matched(actual, reference, actual_path);
    auto find_header = [](palace::Table &table,
                          const std::string &header) -> palace::Column *
    {
      for (auto &column : table)
      {
        if (column.header_text == header)
        {
          return &column;
        }
      }
      return nullptr;
    };
    palace::Column *f = find_header(actual, "f (GHz)");
    REQUIRE(f != nullptr);
    for (const std::string ij : {"[2][1]", "[1][2]"})
    {
      palace::Column *abs_s = find_header(actual, "|S" + ij + "| (dB)");
      palace::Column *arg_s = find_header(actual, "arg(S" + ij + ") (deg.)");
      REQUIRE(abs_s != nullptr);
      REQUIRE(arg_s != nullptr);
      for (std::size_t r = 0; r < actual.n_rows(); r++)
      {
        const std::complex<double> S =
            std::polar(std::pow(10.0, abs_s->data[r] / 20.0),
                       arg_s->data[r] * std::numbers::pi / 180.0);
        const std::complex<double> S_line =
            std::exp(std::complex<double>(0.0, -1.0) * line.Kn(f->data[r]) * length);
        INFO("f = " << f->data[r] << " GHz: S" << ij << " = " << S
                    << ", exp(-i kn L) = " << S_line);
        CHECK(std::abs(S - S_line) <= atol);
      }
    }
  };
}

// Reference-free check of the complex characteristic impedance Z_PV of the wave ports of a
// lossy coaxial line in port-Z.csv against the analytic Z₀, after the reference diff.
palace::test::CustomCheck
TestWavePortAnalyticImpedance(LossyCoaxialLine line, double rtol,
                              palace::test::RegressionOptions opts)
{
  return [line, rtol, opts](palace::Table &actual, palace::Table &reference,
                            const std::filesystem::path &)
  {
    palace::test::CompareCSVFiles(actual, reference, opts);
    const std::complex<double> Z0 = line.Z0();
    for (const int port : {1, 2})
    {
      const palace::Column *re_z = nullptr, *im_z = nullptr;
      for (auto &column : actual)
      {
        if (column.header_text == "Re{Z_PV[" + std::to_string(port) + "]} (Ohm)")
        {
          re_z = &column;
        }
        else if (column.header_text == "Im{Z_PV[" + std::to_string(port) + "]} (Ohm)")
        {
          im_z = &column;
        }
      }
      REQUIRE(re_z != nullptr);
      REQUIRE(im_z != nullptr);
      for (std::size_t r = 0; r < actual.n_rows(); r++)
      {
        const std::complex<double> Z_PV(re_z->data[r], im_z->data[r]);
        INFO("row " << r + 1 << ": Z_PV[" << port << "] = " << Z_PV << ", Z0 = " << Z0);
        CHECK(std::abs(Z_PV - Z0) <= rtol * std::abs(Z0));
      }
    }
  };
}

// Analytic TE11 mode of a lossless circular waveguide of radius a (in m), filled with a
// dielectric of relative permittivity eps_r: kₙ² = (ω / c₀)² εᵣ − (χ'₁₁ / a)², with the
// first zero χ'₁₁ of J₁', and the root kₙ = −iα with α > 0 below cutoff.
struct CircularWaveguideTE11
{
  double eps_r, a;

  std::complex<double> Kn(double f_GHz) const
  {
    constexpr double chi11 = 1.8411837813406593;
    const double k = 2.0 * std::numbers::pi * f_GHz * 1.0e9 * std::sqrt(eps_r) /
                     palace::electromagnetics::c0_;
    const double kn2 = k * k - (chi11 / a) * (chi11 / a);
    return (kn2 < 0.0) ? std::complex<double>(0.0, -std::sqrt(-kn2))
                       : std::complex<double>(std::sqrt(kn2), 0.0);
  }
};

// Reference-free check of the reflection of a lossless waveguide of length L (in m),
// shorted at the far end, through its port mode, swept from below cutoff: S_11 =
// −exp(−2ikₙL), so |S_11| = exp(2 Im{kₙ} L) < 1 for the evanescent mode below cutoff, with
// kₙ = −iα on the branch which decays away from the port, and |S_11| = 1 above. The port
// mode on the other branch, growing away from the port, gives |S_11| = exp(2αL) > 1. The
// attenuation αL is compared to that of the analytic mode within rtol_analytic, for the
// discretization error of the cutoff near it. The complex S_11 is also compared to the
// reference data within rtol, rather than its phase, which is ±180° below cutoff.
palace::test::CustomCheck TestWavePortShortedGuide(CircularWaveguideTE11 guide,
                                                   double length, double rtol_analytic,
                                                   double rtol)
{
  return [guide, length, rtol_analytic, rtol](
             palace::Table &actual, palace::Table &reference, const std::filesystem::path &)
  {
    auto S11 = [](palace::Table &table, std::size_t r)
    {
      const palace::Column *abs_s = nullptr, *arg_s = nullptr;
      for (auto &column : table)
      {
        if (column.header_text == "|S[1][1]| (dB)")
        {
          abs_s = &column;
        }
        else if (column.header_text == "arg(S[1][1]) (deg.)")
        {
          arg_s = &column;
        }
      }
      REQUIRE(abs_s != nullptr);
      REQUIRE(arg_s != nullptr);
      return std::polar(std::pow(10.0, abs_s->data[r] / 20.0),
                        arg_s->data[r] * std::numbers::pi / 180.0);
    };
    const palace::Column *f = nullptr;
    for (auto &column : actual)
    {
      if (column.header_text == "f (GHz)")
      {
        f = &column;
      }
    }
    REQUIRE(f != nullptr);
    REQUIRE(actual.n_rows() == reference.n_rows());
    for (std::size_t r = 0; r < actual.n_rows(); r++)
    {
      const std::complex<double> S = S11(actual, r), S_ref = S11(reference, r);
      const double decay = 2.0 * guide.Kn(f->data[r]).imag() * length;
      INFO("f = " << f->data[r] << " GHz: S11 = " << S << ", reference " << S_ref
                  << ", analytic |S11| = " << std::exp(decay));
      CHECK(std::abs(S) <= 1.0 + 1.0e-6);
      CHECK(std::abs(std::log(std::abs(S)) - decay) <=
            rtol_analytic * std::abs(decay) + 1.0e-6);
      CHECK(std::abs(S - S_ref) <= rtol * std::abs(S_ref) + 1.0e-12);
    }
  };
}

// TestWavePortLossless, and a reference-free check of the reflection S₁₁ = −exp(−2ikₙL) of
// the TM01 port mode of a lossless circular waveguide of radius a and length L (in m),
// shorted at the far end, filled with a dielectric of relative permittivity εᵣ and a
// permeability with the relative permeability μₜ in the plane of the port: kₙ² = μₜ εᵣ
// (ω / c₀)² − (χ₀₁ / a)², with the first zero χ₀₁ of J₀, which does not depend on the
// permeability along the guide. S₁₁ is compared to it within atol.
palace::test::CustomCheck TestWavePortShortedGuideTM01(double eps_r, double mu_t, double a,
                                                       double length, double atol)
{
  return [eps_r, mu_t, a, length, atol](palace::Table &actual, palace::Table &reference,
                                        const std::filesystem::path &path)
  {
    TestWavePortLossless(1.0e-3)(actual, reference, path);
    const palace::Column *f = nullptr, *abs_s = nullptr, *arg_s = nullptr;
    for (auto &column : actual)
    {
      if (column.header_text == "f (GHz)")
      {
        f = &column;
      }
      else if (column.header_text == "|S[1][1]| (dB)")
      {
        abs_s = &column;
      }
      else if (column.header_text == "arg(S[1][1]) (deg.)")
      {
        arg_s = &column;
      }
    }
    REQUIRE(f != nullptr);
    REQUIRE(abs_s != nullptr);
    REQUIRE(arg_s != nullptr);
    constexpr double chi01 = 2.404825557695773;
    for (std::size_t r = 0; r < actual.n_rows(); r++)
    {
      const double k =
          2.0 * std::numbers::pi * f->data[r] * 1.0e9 / palace::electromagnetics::c0_;
      const double kn = std::sqrt(mu_t * eps_r * k * k - (chi01 / a) * (chi01 / a));
      const std::complex<double> S = std::polar(std::pow(10.0, abs_s->data[r] / 20.0),
                                                arg_s->data[r] * std::numbers::pi / 180.0);
      const std::complex<double> S_exact =
          -std::exp(std::complex<double>(0.0, -2.0 * kn * length));
      INFO("f = " << f->data[r] << " GHz: S11 = " << S << ", analytic " << S_exact);
      CHECK(std::abs(S - S_exact) <= atol);
    }
  };
}

// A reference-free check of the transmission of a matched mode, with the propagation
// constant kn(k) for the free-space wavenumber k (in 1/m), through a uniform guide of
// length L (in m) between two wave ports: |S₁₁| below s11_max_db, and S₂₁ = exp(−ikₙL)
// within atol (without kn, only |S₁₁|), and for a lossless guide TestWavePortLossless.
palace::test::CustomCheck
TestWavePortMatchedGuide(std::function<std::complex<double>(double)> kn, double length,
                         double s11_max_db, double atol, bool lossless = true)
{
  return [kn, length, s11_max_db, atol, lossless](palace::Table &actual,
                                                  palace::Table &reference,
                                                  const std::filesystem::path &path)
  {
    if (lossless)
    {
      TestWavePortLossless(1.0e-3)(actual, reference, path);
    }
    const palace::Column *f = nullptr, *abs_s11 = nullptr, *abs_s21 = nullptr,
                         *arg_s21 = nullptr;
    for (auto &column : actual)
    {
      if (column.header_text == "f (GHz)")
      {
        f = &column;
      }
      else if (column.header_text == "|S[1][1]| (dB)")
      {
        abs_s11 = &column;
      }
      else if (column.header_text == "|S[2][1]| (dB)")
      {
        abs_s21 = &column;
      }
      else if (column.header_text == "arg(S[2][1]) (deg.)")
      {
        arg_s21 = &column;
      }
    }
    REQUIRE(f != nullptr);
    REQUIRE(abs_s11 != nullptr);
    REQUIRE(abs_s21 != nullptr);
    REQUIRE(arg_s21 != nullptr);
    for (std::size_t r = 0; r < actual.n_rows(); r++)
    {
      INFO("f = " << f->data[r] << " GHz: |S11| = " << abs_s11->data[r] << " dB");
      CHECK(abs_s11->data[r] < s11_max_db);
      if (kn)
      {
        const double k =
            2.0 * std::numbers::pi * f->data[r] * 1.0e9 / palace::electromagnetics::c0_;
        const std::complex<double> S =
            std::polar(std::pow(10.0, abs_s21->data[r] / 20.0),
                       arg_s21->data[r] * std::numbers::pi / 180.0);
        const auto S_exact = std::exp(std::complex<double>(0.0, -1.0) * kn(k) * length);
        INFO("S21 = " << S << ", analytic " << S_exact);
        CHECK(std::abs(S - S_exact) <= atol);
      }
    }
  };
}

// Reference-free check of the propagation constants in mode-kn.csv: each of the expected
// kₙ(k) for the free-space wavenumber k = ω/c₀ (in 1/m) at freq_ghz is one of the modes,
// within rtol.
palace::test::CustomCheck
TestBoundaryModeKn(double freq_ghz,
                   std::vector<std::function<std::complex<double>(double)>> expected,
                   double rtol)
{
  return [freq_ghz, expected, rtol](palace::Table &actual, palace::Table &,
                                    const std::filesystem::path &)
  {
    const palace::Column *re = nullptr, *im = nullptr;
    for (auto &column : actual)
    {
      if (column.header_text == "Re{kn} (1/m)")
      {
        re = &column;
      }
      else if (column.header_text == "Im{kn} (1/m)")
      {
        im = &column;
      }
    }
    REQUIRE(re != nullptr);
    REQUIRE(im != nullptr);
    const double k =
        2.0 * std::numbers::pi * freq_ghz * 1.0e9 / palace::electromagnetics::c0_;
    for (const auto &kn_fn : expected)
    {
      const auto kn = kn_fn(k);
      bool found = false;
      for (std::size_t r = 0; r < actual.n_rows(); r++)
      {
        found = found || std::abs(std::complex<double>(re->data[r], im->data[r]) - kn) <=
                             rtol * std::abs(kn);
      }
      INFO("expected kn = " << kn);
      CHECK(found);
    }
  };
}

// Reference-free check of the wave-port total-field impedance in port-Z.csv. At the wave
// port's own excitation, Z[i][i] = |V|^2 / (2 conj(P)) must agree with the input impedance
// implied by the reflection coefficient in the sibling port-S.csv,
//   Z_PV (1 + S_ii) / (1 - S_ii).
// V and P are integrals of the total field while S_ii is a modal overlap, so the two
// agree only with the correct conjugation of P: a flipped Im{Z} is off by O(1) and cannot
// be hidden by regenerating the reference data. The reference diff of port-Z.csv still
// runs first at the case tolerances; the same rtol bounds |Z - Z_S| / |Z_S|.
palace::test::CustomCheck TestWavePortInputImpedance(int port,
                                                     palace::test::RegressionOptions opts)
{
  return [port, opts](palace::Table &actual, palace::Table &reference,
                      const std::filesystem::path &actual_path)
  {
    palace::test::CompareCSVFiles(actual, reference, opts);

    auto find_header = [](palace::Table &table,
                          const std::string &header) -> palace::Column *
    {
      for (auto &column : table)
      {
        if (column.header_text == header)
        {
          return &column;
        }
      }
      return nullptr;
    };
    palace::TableWithCSVFile s_file((actual_path.parent_path() / "port-S.csv").string(),
                                    /*load_existing_file=*/true);
    const std::string ii = "[" + std::to_string(port) + "][" + std::to_string(port) + "]";
    palace::Column *re_z = find_header(actual, "Re{Z" + ii + "} (Ohm)");
    palace::Column *im_z = find_header(actual, "Im{Z" + ii + "} (Ohm)");
    palace::Column *re_z_pv =
        find_header(actual, "Re{Z_PV[" + std::to_string(port) + "]} (Ohm)");
    palace::Column *im_z_pv =
        find_header(actual, "Im{Z_PV[" + std::to_string(port) + "]} (Ohm)");
    palace::Column *abs_s = find_header(s_file.table, "|S" + ii + "| (dB)");
    palace::Column *arg_s = find_header(s_file.table, "arg(S" + ii + ") (deg.)");
    REQUIRE(re_z != nullptr);
    REQUIRE(im_z != nullptr);
    REQUIRE(re_z_pv != nullptr);
    REQUIRE(im_z_pv != nullptr);
    REQUIRE(abs_s != nullptr);
    REQUIRE(arg_s != nullptr);
    REQUIRE(s_file.table.n_rows() == actual.n_rows());
    for (std::size_t r = 0; r < actual.n_rows(); r++)
    {
      const std::complex<double> Z(re_z->data[r], im_z->data[r]);
      const std::complex<double> Z_PV(re_z_pv->data[r], im_z_pv->data[r]);
      const std::complex<double> S = std::polar(std::pow(10.0, abs_s->data[r] / 20.0),
                                                arg_s->data[r] * std::numbers::pi / 180.0);
      const std::complex<double> Z_S = Z_PV * (1.0 + S) / (1.0 - S);
      INFO("row " << r + 1 << ": Z" << ii << " = " << Z
                  << ", Z_PV (1 + S) / (1 - S) = " << Z_S);
      CHECK(std::abs(Z - Z_S) <= opts.rtol * std::abs(Z_S));
    }
  };
}

// Reference-free check of the complex characteristic impedances of a lossy quasi-TEM
// boundary mode in mode-Z.csv. The power-voltage impedance Z_PV = |V|² / 2P* of the mode
// must match the voltage-current impedance Z_VI = V / I: P is a modal quantity, while V and
// I are line integrals of the field. On a line with a lossless dielectric, the shunt
// admittance per unit length is iωC with C real, so that the characteristic impedance
// Z0 = kₙ / ωC also has the phase of kₙ (from the sibling mode-kn.csv). The reference diff
// of mode-Z.csv still runs first at the case tolerances.
palace::test::CustomCheck
TestBoundaryModeLossyImpedance(int mode, palace::test::RegressionOptions opts)
{
  return [mode, opts](palace::Table &actual, palace::Table &reference,
                      const std::filesystem::path &actual_path)
  {
    palace::test::CompareCSVFiles(actual, reference, opts);

    auto find_header = [](palace::Table &table,
                          const std::string &header) -> palace::Column *
    {
      for (auto &column : table)
      {
        if (column.header_text == header)
        {
          return &column;
        }
      }
      return nullptr;
    };
    palace::TableWithCSVFile kn_file((actual_path.parent_path() / "mode-kn.csv").string(),
                                     /*load_existing_file=*/true);
    palace::Column *re_z_pv = find_header(actual, "Re{Z_PV[1]} (Ohm)");
    palace::Column *im_z_pv = find_header(actual, "Im{Z_PV[1]} (Ohm)");
    palace::Column *re_z_vi = find_header(actual, "Re{Z_VI[1]} (Ohm)");
    palace::Column *im_z_vi = find_header(actual, "Im{Z_VI[1]} (Ohm)");
    palace::Column *re_kn = find_header(kn_file.table, "Re{kn} (1/m)");
    palace::Column *im_kn = find_header(kn_file.table, "Im{kn} (1/m)");
    REQUIRE(re_z_pv != nullptr);
    REQUIRE(im_z_pv != nullptr);
    REQUIRE(re_z_vi != nullptr);
    REQUIRE(im_z_vi != nullptr);
    REQUIRE(re_kn != nullptr);
    REQUIRE(im_kn != nullptr);
    const auto r = static_cast<std::size_t>(mode - 1);
    REQUIRE(r < actual.n_rows());
    REQUIRE(r < kn_file.table.n_rows());
    const std::complex<double> Z_PV(re_z_pv->data[r], im_z_pv->data[r]);
    const std::complex<double> Z_VI(re_z_vi->data[r], im_z_vi->data[r]);
    const std::complex<double> kn(re_kn->data[r], im_kn->data[r]);
    INFO("mode " << mode << ": Z_PV = " << Z_PV << ", Z_VI = " << Z_VI << ", kn = " << kn);
    CHECK(std::abs(std::arg(kn)) > 0.1);  // Lossy enough for the check to be meaningful
    CHECK(std::abs(Z_PV - Z_VI) <= opts.rtol * std::abs(Z_VI));
    CHECK(std::abs(std::arg(Z_PV) - std::arg(kn)) <= opts.rtol * std::abs(std::arg(kn)));
  };
}

// Compare synthesized rom-eigenvalues.csv against the (regenerated) reference. Spurious
// low-Q roots (large HDM backward error) interleave with the converged eigenpairs (backward
// error <= bkwd_max), and their count/order drift with the partition, so pair each
// converged reference eigenpair with the nearest converged actual root by Re{f} and assert
// Re{f}, Im{f}, Q. Q is skipped for near-real modes (|Im{f}| <= atol_im), where Q ~ Re/(2
// Im) is noise-dominated; their Im is checked against an absolute floor instead.
palace::test::CustomCheck CompareRomEigenvalues(double bkwd_max, double rtol_re,
                                                double rtol_im, double atol_im,
                                                double rtol_q)
{
  return [=](palace::Table &actual, palace::Table &reference, const std::filesystem::path &)
  {
    auto col = [](palace::Table &t, const std::string &key)
    {
      for (std::size_t c = 0; c < t.n_cols(); ++c)
      {
        if (t[c].header_text.find(key) != std::string::npos)
        {
          return static_cast<int>(c);
        }
      }
      return -1;
    };
    const int a_re = col(actual, "Re{f}"), a_im = col(actual, "Im{f}"),
              a_q = col(actual, "Q"), a_bk = col(actual, "Bkwd");
    const int r_re = col(reference, "Re{f}"), r_im = col(reference, "Im{f}"),
              r_q = col(reference, "Q"), r_bk = col(reference, "Bkwd");
    REQUIRE(std::min({a_re, a_im, a_q, a_bk, r_re, r_im, r_q, r_bk}) >= 0);

    // Converged actual roots (candidate matches for each reference eigenpair).
    std::vector<std::size_t> a_phys;
    for (std::size_t r = 0; r < actual[a_bk].data.size(); ++r)
    {
      if (std::abs(actual[a_bk].data[r]) <= bkwd_max)
      {
        a_phys.push_back(r);
      }
    }
    REQUIRE(!a_phys.empty());

    std::size_t n_ref_phys = 0;
    for (std::size_t r = 0; r < reference[r_bk].data.size(); ++r)
    {
      if (std::abs(reference[r_bk].data[r]) > bkwd_max)
      {
        continue;
      }
      ++n_ref_phys;
      const double re_ref = reference[r_re].data[r], im_ref = reference[r_im].data[r],
                   q_ref = reference[r_q].data[r];
      std::size_t best = a_phys.front();
      for (std::size_t k : a_phys)
      {
        if (std::abs(actual[a_re].data[k] - re_ref) <
            std::abs(actual[a_re].data[best] - re_ref))
        {
          best = k;
        }
      }
      const double re_a = actual[a_re].data[best], im_a = actual[a_im].data[best],
                   q_a = actual[a_q].data[best];
      INFO("reference eigenpair Re{f}=" << re_ref << " Im{f}=" << im_ref << " Q=" << q_ref
                                        << " -> nearest converged actual Re{f}=" << re_a
                                        << " Im{f}=" << im_a << " Q=" << q_a);
      CHECK_THAT(re_a, Catch::Matchers::WithinRel(re_ref, rtol_re));
      CHECK_THAT(im_a, Catch::Matchers::WithinRel(im_ref, rtol_im) ||
                           Catch::Matchers::WithinAbs(im_ref, atol_im));
      if (std::abs(im_ref) > atol_im)
      {
        CHECK_THAT(q_a, Catch::Matchers::WithinRel(q_ref, rtol_q));
        // Root reporting uses the eigenmode convention Q = |f| / (2|Im f|) (full complex
        // magnitude), not |Re f| / (2|Im f|); verify the reported column follows it.
        const double q_conv = std::sqrt(re_a * re_a + im_a * im_a) / (2.0 * std::abs(im_a));
        CHECK_THAT(q_a, Catch::Matchers::WithinRel(q_conv, 1.0e-6));
      }
    }
    REQUIRE(n_ref_phys > 0);             // reference must contain a converged eigenpair
    CHECK(a_phys.size() >= n_ref_phys);  // live output must not drop converged modes
  };
}

// Compare the live field-derived S parameters against a reconstruction that solves the
// synthesized pencil with the frequency-dependent projected wave-port source/observation
// vectors. Hybrid modes rotate with frequency, so these coupling maps are required in
// addition to the fixed L/R/C pencil. With rtol, the tolerances also scale with the largest
// entry of S at the frequency. With coupled_ports_only, the S parameters of the ports left
// out of the synthesis ("IncludeInSynthesis": false), which have no column in
// rom-coupled-S.csv, are not compared.
palace::test::CustomCheck TestWavePortCoupledRoundTrip(double atol, double rtol = 0.0,
                                                       bool coupled_ports_only = false)
{
  return [atol, rtol, coupled_ports_only](palace::Table &actual, palace::Table &,
                                          const std::filesystem::path &actual_path)
  {
    namespace fs = std::filesystem;
    const fs::path dir = actual_path.parent_path();

    auto find = [](palace::Table &t, const std::string &header) -> int
    {
      for (std::size_t c = 0; c < t.n_cols(); c++)
      {
        if (t[c].header_text == header)
        {
          return static_cast<int>(c);
        }
      }
      return -1;
    };

    // Read a synthesized matrix CSV (column c header = node label, data[r] = M(r, c)); a
    // missing file yields an empty matrix, treated as zero.
    auto read_real = [](const fs::path &p, std::vector<std::string> *lab) -> Eigen::MatrixXd
    {
      if (!fs::is_regular_file(p))
      {
        return Eigen::MatrixXd(0, 0);
      }
      palace::TableWithCSVFile w(p.string(), /*load_existing_file=*/true);
      palace::Table &t = w.table;
      const long n = static_cast<long>(t.n_cols()), m = static_cast<long>(t.n_rows());
      Eigen::MatrixXd M(m, n);
      for (long c = 0; c < n; ++c)
      {
        if (lab)
        {
          lab->push_back(t[c].header_text);
        }
        for (long r = 0; r < m; ++r)
        {
          M(r, c) = t[c].data[r];
        }
      }
      return M;
    };

    // Rebuild the exported pencil Y_syn(ω) = L⁻¹/s + R⁻¹ + s·C and the coupling maps
    // G(ω)/H(ω), all from the CSVs, so the check validates the exported files (not the
    // in-memory objects). Node labels come from L⁻¹'s always-populated real part.
    std::vector<std::string> labels;
    const Eigen::MatrixXd linv_re = read_real(dir / "rom-Linv-re.csv", &labels);
    REQUIRE(linv_re.rows() > 0);
    const long na = linv_re.rows();
    std::map<std::string, long> row_of;
    for (long i = 0; i < na; ++i)
    {
      row_of[labels[i]] = i;
    }
    auto term = [&](const std::string &stem) -> Eigen::MatrixXcd
    {
      const Eigen::MatrixXd re = read_real(dir / (stem + "-re.csv"), nullptr);
      const Eigen::MatrixXd im = read_real(dir / (stem + "-im.csv"), nullptr);
      Eigen::MatrixXcd M = Eigen::MatrixXcd::Zero(na, na);
      if (re.rows() == na && re.cols() == na)
      {
        M.real() = re;
      }
      if (im.rows() == na && im.cols() == na)
      {
        M.imag() = im;
      }
      return M;
    };
    const Eigen::MatrixXcd linv = term("rom-Linv"), rinv = term("rom-Rinv"),
                           cap = term("rom-C");

    // Parse a coupling-map CSV. G columns are keyed Re/Im{G[<label>][<port>]} (state row,
    // port col); H columns Re/Im{H[<port>][<label>]}. Returns one na×n_ports (G) or
    // n_ports×na (H) matrix per frequency, plus the port order as first seen.
    auto load_coupling = [&](const std::string &fname, bool is_g,
                             std::vector<int> &ports) -> std::vector<Eigen::MatrixXcd>
    {
      palace::TableWithCSVFile w((dir / fname).string(), /*load_existing_file=*/true);
      palace::Table &t = w.table;
      const long nf = static_cast<long>(t.n_rows());
      struct Entry
      {
        long row, pcol, re_c, im_c;
      };
      std::vector<Entry> entries;
      ports.clear();
      auto port_col = [&](int port) -> long
      {
        for (std::size_t k = 0; k < ports.size(); ++k)
        {
          if (ports[k] == port)
          {
            return static_cast<long>(k);
          }
        }
        ports.push_back(port);
        return static_cast<long>(ports.size()) - 1;
      };
      for (std::size_t c = 0; c < t.n_cols(); ++c)
      {
        const std::string &h = t[c].header_text;
        const bool re = h.starts_with("Re{"), im = h.starts_with("Im{");
        if ((!re && !im) || h[3] != (is_g ? 'G' : 'H'))
        {
          continue;
        }
        const auto l = h.find('['), mid = h.find("]["), r = h.find("]}");
        REQUIRE(l != std::string::npos);
        REQUIRE(mid != std::string::npos);
        REQUIRE(r != std::string::npos);
        const std::string a = h.substr(l + 1, mid - l - 1);
        const std::string b = h.substr(mid + 2, r - mid - 2);
        const std::string label = is_g ? a : b;
        const int port = std::stoi(is_g ? b : a);
        auto it = row_of.find(label);
        REQUIRE(it != row_of.end());
        const long pc = port_col(port);
        // Find or create the entry for this (row, port).
        Entry *e = nullptr;
        for (auto &en : entries)
        {
          if (en.row == it->second && en.pcol == pc)
          {
            e = &en;
            break;
          }
        }
        if (!e)
        {
          entries.push_back({it->second, pc, -1, -1});
          e = &entries.back();
        }
        (re ? e->re_c : e->im_c) = static_cast<long>(c);
      }
      const long np = static_cast<long>(ports.size());
      std::vector<Eigen::MatrixXcd> out(nf);
      for (long f = 0; f < nf; ++f)
      {
        out[f] = is_g ? Eigen::MatrixXcd::Zero(na, np) : Eigen::MatrixXcd::Zero(np, na);
        for (const auto &e : entries)
        {
          const double vr = e.re_c >= 0 ? t[e.re_c].data[f] : 0.0;
          const double vi = e.im_c >= 0 ? t[e.im_c].data[f] : 0.0;
          const std::complex<double> v(vr, vi);
          if (is_g)
          {
            out[f](e.row, e.pcol) = v;
          }
          else
          {
            out[f](e.pcol, e.row) = v;
          }
        }
      }
      return out;
    };
    std::vector<int> g_ports, h_ports;
    const std::vector<Eigen::MatrixXcd> G =
        load_coupling("rom-coupled-G.csv", true, g_ports);
    const std::vector<Eigen::MatrixXcd> H =
        load_coupling("rom-coupled-H.csv", false, h_ports);
    REQUIRE(g_ports == h_ports);
    const long np = static_cast<long>(g_ports.size());

    palace::TableWithCSVFile sw((dir / "rom-coupled-S.csv").string(),
                                /*load_existing_file=*/true);
    palace::Table &circuit = sw.table;
    REQUIRE(circuit.n_rows() == actual.n_rows());
    REQUIRE(static_cast<long>(G.size()) == static_cast<long>(circuit.n_rows()));
    const int f_col = find(circuit, "f (GHz)");
    REQUIRE(f_col >= 0);

    // Per-port de-embed factor exp(i·kₙ·d_offset): G/H are boundary-plane maps,
    // rom-coupled-S carries the offset phase, so S[q][p] = (H Y⁻¹ G -
    // I)[q][p]·deembed[q]·deembed[p].
    std::vector<int> de_re(np, -1), de_im(np, -1);
    for (long p = 0; p < np; p++)
    {
      const auto key = "deembed[" + std::to_string(g_ports[p]) + "]";
      de_re[p] = find(circuit, "Re{" + key + "}");
      de_im[p] = find(circuit, "Im{" + key + "}");
      REQUIRE(de_re[p] >= 0);
      REQUIRE(de_im[p] >= 0);
    }
    // The columns of each entry of rom-coupled-S, looked up once for all frequencies.
    std::vector<std::array<int, 2>> s_cols(np * np);
    for (long obs = 0; obs < np; obs++)
    {
      for (long drive = 0; drive < np; drive++)
      {
        const auto key = "S[" + std::to_string(g_ports[obs]) + "][" +
                         std::to_string(g_ports[drive]) + "]";
        INFO(key);
        s_cols[obs * np + drive] = {find(circuit, "Re{" + key + "}"),
                                    find(circuit, "Im{" + key + "}")};
        REQUIRE(s_cols[obs * np + drive][0] >= 0);
        REQUIRE(s_cols[obs * np + drive][1] >= 0);
      }
    }
    for (std::size_t r = 0; r < circuit.n_rows(); r++)
    {
      // Reconstruct the boundary-plane S = H Y_syn⁻¹ G - I from the exported CSVs.
      const std::complex<double> s(0.0,
                                   2.0 * std::numbers::pi * circuit[f_col].data[r] * 1.0e9);
      const Eigen::MatrixXcd Y = linv / s + rinv + s * cap;
      const Eigen::MatrixXcd S_csv =
          H[r] * Y.fullPivLu().solve(G[r]) - Eigen::MatrixXcd::Identity(np, np);
      std::vector<std::complex<double>> deembed(np);
      for (long p = 0; p < np; p++)
      {
        deembed[p] = {circuit[de_re[p]].data[r], circuit[de_im[p]].data[r]};
      }
      // With rtol, the tolerance also scales with the largest entry of S at the frequency:
      // near a resonance of a high-Q circuit the pencil is nearly singular, and the entries
      // of reactive ports, referenced to a unit resistance, can be large.
      double s_max = 0.0;
      for (const auto &[re, im] : s_cols)
      {
        s_max = std::max(s_max, std::abs(std::complex<double>(circuit[re].data[r],
                                                              circuit[im].data[r])));
      }
      for (long obs = 0; obs < np; obs++)
      {
        for (long drive = 0; drive < np; drive++)
        {
          const auto [re, im] = s_cols[obs * np + drive];
          // The exported G/H/L/R/C plus de-embed factors must rebuild the exported S.
          const std::complex<double> s_rec =
              S_csv(obs, drive) * deembed[obs] * deembed[drive];
          const std::complex<double> s_rom(circuit[re].data[r], circuit[im].data[r]);
          INFO("row " << r + 1 << " S[" << g_ports[obs] << "][" << g_ports[drive]
                      << "] CSV-reconstructed " << s_rec << " vs rom-coupled-S " << s_rom);
          CHECK(std::abs(s_rec - s_rom) <= 1.0e-9 + rtol * s_max);
        }
      }
    }

    // rom-coupled-S vs the live field-derived port-S (physics; cross-backend tolerance).
    struct Compared
    {
      std::string key;
      int mag, phase, re, im;
    };
    std::vector<Compared> compared;
    for (std::size_t c = 0; c < actual.n_cols(); c++)
    {
      const std::string &header = actual[c].header_text;
      if (header.rfind("|S[", 0) != 0)
      {
        continue;
      }
      const auto close = header.find("| (dB)");
      REQUIRE(close != std::string::npos);
      const std::string key = header.substr(1, close - 1);
      const int phase = find(actual, "arg(" + key + ") (deg.)");
      const int re = find(circuit, "Re{" + key + "}");
      const int im = find(circuit, "Im{" + key + "}");
      if (coupled_ports_only && re < 0 && im < 0)
      {
        continue;
      }
      REQUIRE(phase >= 0);
      REQUIRE(re >= 0);
      REQUIRE(im >= 0);
      compared.push_back({key, static_cast<int>(c), phase, re, im});
    }
    CHECK(!compared.empty());
    for (std::size_t r = 0; r < actual.n_rows(); r++)
    {
      auto field = [&](const Compared &s)
      {
        const double mag = std::pow(10.0, actual[s.mag].data[r] / 20.0);
        const double arg = std::numbers::pi * actual[s.phase].data[r] / 180.0;
        return mag * std::exp(std::complex<double>(0.0, arg));
      };
      double s_max = 0.0;
      for (const auto &s : compared)
      {
        s_max = std::max(s_max, std::abs(field(s)));
      }
      for (const auto &s : compared)
      {
        const std::complex<double> synth(circuit[s.re].data[r], circuit[s.im].data[r]);
        INFO("row " << r + 1 << " " << s.key << ": synthesized " << synth << " vs field "
                    << field(s));
        CHECK(std::abs(synth - field(s)) <= atol + rtol * s_max);
      }
    }
  };
}

// End-to-end de-embed/reconnect round-trip for a synthesized wave-port network. The swept
// port-S.csv is field-derived (modal overlap of the ROM-reconstructed field); the
// rom-{Linv,Rinv,C} pencil is the independently synthesized circuit. This check closes the
// loop: it reduces the total pencil Y(iω) = L⁻¹/(iω) + R⁻¹ + iω·C to the physical port
// terminals by a Schur complement onto the internal (basis + aux) states, de-embeds each
// port's own reference load y_ref (baked into the port's diagonal load block), renormalizes
// to y_ref, complex for a lossy port mode (pseudo-waves, without conjugates, like the modal
// S-parameters), and checks the resulting |S| against Palace's field-derived port-S.
// Agreement validates that the exported circuit reproduces the solver's own S-parameters.
// Frequencies and per-port y_ref are read from the sibling rom-port-reference.csv (same
// sweep grid). It assumes that each terminal coordinate is the port's modal amplitude and
// that the load on its diagonal is y_ref. That does not hold for a lumped port: in the
// exported matrices its terminal coordinate carries a voltage of α² and a load of α²/R, α =
// orth_R(row, row), not 1 and 1/R. Use it for wave-port networks only;
// TestWavePortCoupledRoundTrip covers lumped ports.
palace::test::CustomCheck TestWavePortSRoundTrip(double atol_lin)
{
  return [atol_lin](palace::Table &actual, palace::Table &,
                    const std::filesystem::path &actual_path)
  {
    namespace fs = std::filesystem;
    const fs::path dir = actual_path.parent_path();

    // Read a synthesized matrix CSV. Table layout (see RomOperator::print_table): column c
    // has header = node label, data[r] = M(r, c). A zero real/imag part is not written, so
    // a missing file yields an empty matrix (treated as zero by the caller).
    auto read_real = [](const fs::path &p, std::vector<std::string> *lab) -> Eigen::MatrixXd
    {
      if (!fs::is_regular_file(p))
      {
        return Eigen::MatrixXd(0, 0);
      }
      palace::TableWithCSVFile w(p.string(), /*load_existing_file=*/true);
      palace::Table &t = w.table;
      const long n = static_cast<long>(t.n_cols());
      const long m = static_cast<long>(t.n_rows());
      Eigen::MatrixXd M(m, n);
      for (long c = 0; c < n; ++c)
      {
        if (lab)
        {
          lab->push_back(t[c].header_text);
        }
        for (long r = 0; r < m; ++r)
        {
          M(r, c) = t[c].data[r];
        }
      }
      return M;
    };

    // L⁻¹ real part is always populated (α₀ + HDM K), so it defines the label set and size.
    std::vector<std::string> labels;
    const Eigen::MatrixXd linv_re = read_real(dir / "rom-Linv-re.csv", &labels);
    REQUIRE(linv_re.rows() > 0);
    const long n_total = linv_re.rows();
    auto term = [&](const std::string &stem) -> Eigen::MatrixXcd
    {
      const Eigen::MatrixXd re = read_real(dir / (stem + "-re.csv"), nullptr);
      const Eigen::MatrixXd im = read_real(dir / (stem + "-im.csv"), nullptr);
      Eigen::MatrixXcd M = Eigen::MatrixXcd::Zero(n_total, n_total);
      if (re.rows() == n_total && re.cols() == n_total)
      {
        M.real() = re;
      }
      if (im.rows() == n_total && im.cols() == n_total)
      {
        M.imag() = im;
      }
      return M;
    };
    const Eigen::MatrixXcd linv = term("rom-Linv");
    const Eigen::MatrixXcd rinv = term("rom-Rinv");
    const Eigen::MatrixXcd cap = term("rom-C");

    // Port terminals and their modal reference y_ref(ω), read from the sibling
    // rom-port-reference.csv. Its "Re{Y_ref[<label>]} (S)" and "Im{Y_ref[<label>]} (S)"
    // columns give the port order and the de-embed/renormalization reference; its "f (GHz)"
    // column gives the sweep grid.
    palace::TableWithCSVFile ref_w((dir / "rom-port-reference.csv").string(),
                                   /*load_existing_file=*/true);
    palace::Table &ref_t = ref_w.table;
    std::vector<std::string> port_labels;
    std::vector<int> re_yref_col, im_yref_col;
    int f_col = -1;
    for (std::size_t c = 0; c < ref_t.n_cols(); ++c)
    {
      const std::string &h = ref_t[c].header_text;
      if (h.starts_with("f (GHz)"))
      {
        f_col = static_cast<int>(c);
      }
      else if (h.starts_with("Re{Y_ref["))
      {
        const auto lb = h.find('[');
        const auto rb = h.find(']', lb);
        port_labels.push_back(h.substr(lb + 1, rb - lb - 1));
        re_yref_col.push_back(static_cast<int>(c));
      }
    }
    for (const auto &pl : port_labels)
    {
      const auto im_header = "Im{Y_ref[" + pl + "]} (S)";
      const auto it = std::ranges::find_if(ref_t, [&im_header](const palace::Column &c)
                                           { return c.header_text == im_header; });
      REQUIRE(it != ref_t.end());
      im_yref_col.push_back(static_cast<int>(std::distance(ref_t.begin(), it)));
    }
    REQUIRE(f_col >= 0);
    const long n_ports = static_cast<long>(port_labels.size());
    REQUIRE(n_ports >= 1);

    // Map each port terminal to its pencil row, and everything else to the internal block.
    std::vector<long> pidx;
    for (const auto &pl : port_labels)
    {
      const auto it = std::ranges::find(labels, pl);
      REQUIRE(it != labels.end());
      pidx.push_back(static_cast<long>(it - labels.begin()));
    }
    std::vector<long> iidx;
    for (long i = 0; i < n_total; ++i)
    {
      if (std::ranges::find(pidx, i) == pidx.end())
      {
        iidx.push_back(i);
      }
    }
    const long n_int = static_cast<long>(iidx.size());

    // Sweep grid + per-port y_ref from the reference table.
    const std::size_t n_freq = ref_t.n_rows();
    const std::complex<double> j1(0.0, 1.0);
    for (std::size_t rr = 0; rr < n_freq; ++rr)
    {
      const double f_ghz = ref_t[f_col].data[rr];
      const std::complex<double> s = j1 * (2.0 * std::numbers::pi * f_ghz * 1.0e9);

      // Full nodal admittance, then Schur-reduce onto the n_ports terminals.
      const Eigen::MatrixXcd y = linv / s + rinv + s * cap;
      Eigen::MatrixXcd ypp(n_ports, n_ports), ypi(n_ports, n_int), yip(n_int, n_ports),
          yii(n_int, n_int);
      for (long a = 0; a < n_ports; ++a)
      {
        for (long b = 0; b < n_ports; ++b)
        {
          ypp(a, b) = y(pidx[a], pidx[b]);
        }
        for (long b = 0; b < n_int; ++b)
        {
          ypi(a, b) = y(pidx[a], iidx[b]);
          yip(b, a) = y(iidx[b], pidx[a]);
        }
      }
      for (long a = 0; a < n_int; ++a)
      {
        for (long b = 0; b < n_int; ++b)
        {
          yii(a, b) = y(iidx[a], iidx[b]);
        }
      }
      Eigen::MatrixXcd yports = ypp;
      if (n_int > 0)
      {
        yports -= ypi * yii.fullPivLu().solve(yip);
      }

      // De-embed each port's own reference load (baked into the diagonal), then renormalize
      // to y_ref, S = √Y0 (I − Z0·Yd)(I + Z0·Yd)⁻¹ √Z0 with Z0 = diag(1/y_ref).
      Eigen::VectorXcd yref(n_ports);
      for (long a = 0; a < n_ports; ++a)
      {
        yref(a) = {ref_t[re_yref_col[a]].data[rr], ref_t[im_yref_col[a]].data[rr]};
        yports(a, a) -= yref(a);
      }
      Eigen::MatrixXcd z0 = Eigen::MatrixXcd::Zero(n_ports, n_ports);
      Eigen::MatrixXcd rootY = Eigen::MatrixXcd::Zero(n_ports, n_ports);
      Eigen::MatrixXcd rootZ = Eigen::MatrixXcd::Zero(n_ports, n_ports);
      for (long a = 0; a < n_ports; ++a)
      {
        z0(a, a) = 1.0 / yref(a);
        rootY(a, a) = std::sqrt(yref(a));
        rootZ(a, a) = 1.0 / std::sqrt(yref(a));
      }
      const Eigen::MatrixXcd id = Eigen::MatrixXcd::Identity(n_ports, n_ports);
      const Eigen::MatrixXcd smat =
          rootY * (id - z0 * yports) * (id + z0 * yports).fullPivLu().inverse() * rootZ;

      // Compare |S[i][j]| against the live field-derived port-S (dB → linear).
      for (long i = 0; i < n_ports; ++i)
      {
        for (long jj = 0; jj < n_ports; ++jj)
        {
          const std::string hdr =
              "|S[" + std::to_string(i + 1) + "][" + std::to_string(jj + 1) + "]| (dB)";
          int sc = -1;
          for (std::size_t c = 0; c < actual.n_cols(); ++c)
          {
            if (actual[c].header_text == hdr)
            {
              sc = static_cast<int>(c);
              break;
            }
          }
          if (sc < 0 || rr >= actual.n_rows())
          {
            continue;
          }
          const double meas_lin = std::pow(10.0, actual[sc].data[rr] / 20.0);
          const double pen_lin = std::abs(smat(i, jj));
          INFO("f = " << f_ghz << " GHz, |S[" << i + 1 << "][" << jj + 1 << "]| pencil "
                      << pen_lin << " vs field " << meas_lin);
          CHECK_THAT(pen_lin, Catch::Matchers::WithinAbs(meas_lin, atol_lin));
        }
      }
    }
  };
}

// Reference-free check of the absorbing boundary reflection in the waveguide_absorbing
// case: a rectangular PEC waveguide (width a) driven in TE10 by a wave port and terminated
// by an absorbing boundary. On a flat boundary the TE10 field E_y = sin(kx x) e^{-i β z}
// is an eigenfunction of the boundary operator, which imposes n × ∇ × E = i k_eff E_t
// instead of the exact i β E_t, so |S11| = |β - k_eff| / (β + k_eff), with k_eff = k for
// first order and k - kx²/(2k) for second order (curl-curl coefficient 1/(2ik)). The
// opposite sign of the second-order term (k + kx²/(2k)) reflects more than first order.
palace::test::CustomCheck TestAbsorbingReflection(int order, double atol_lin)
{
  return [order, atol_lin](palace::Table &actual, palace::Table &,
                           const std::filesystem::path &)
  {
    constexpr double c0 = 299792458.0;
    constexpr double a = 20.0e-3;  // Guide width (m), see mesh/mesh.jl
    const double kx = std::numbers::pi / a;
    const palace::Column *freq = nullptr, *s11 = nullptr;
    for (auto &c : actual)
    {
      if (c.header_text.find("f (GHz)") != std::string::npos)
      {
        freq = &c;
      }
      else if (c.header_text.find("|S[1][1]| (dB)") != std::string::npos)
      {
        s11 = &c;
      }
    }
    REQUIRE(freq);
    REQUIRE(s11);
    for (std::size_t r = 0; r < actual.n_rows(); ++r)
    {
      const double k = 2.0 * std::numbers::pi * freq->data[r] * 1.0e9 / c0;
      const double beta = std::sqrt(k * k - kx * kx);
      const double k_eff = (order == 1) ? k : k - kx * kx / (2.0 * k);
      const double r_exact = std::abs(beta - k_eff) / (beta + k_eff);
      const double s11_lin = std::pow(10.0, s11->data[r] / 20.0);
      INFO("f = " << freq->data[r] << " GHz: |S11| = " << s11_lin << ", closed form "
                  << r_exact);
      CHECK_THAT(s11_lin, Catch::Matchers::WithinAbs(r_exact, atol_lin));
    }
  };
}

// After the setup, the static model in postpro/<name> is of the version of compressed
// models, holds the records blocks in block low-rank form (with blocks of low rank, if
// low_rank: the operators of small cases are held dense) and the records exact by their
// lower triangles, and no operator in both forms.
std::function<void(const std::filesystem::path &)>
CompressedStaticModel(const std::string &name, const std::vector<std::uint32_t> &blocks,
                      const std::vector<std::uint32_t> &exact, bool low_rank)
{
  return [=](const std::filesystem::path &dir)
  {
    if (!palace::Mpi::Root(palace::Mpi::World()))
    {
      return;
    }
    using palace::substructuring::ModelFile;
    const auto path = (dir / "postpro" / name / "environment.model").string();
    const auto file = ModelFile::Read(path, MPI_COMM_SELF);
    const auto *head = file.Find(ModelFile::Tag("HEAD"));
    REQUIRE(head);
    int version = 0;
    std::ifstream(path, std::ios::binary)
        .seekg(head->pos)
        .read(reinterpret_cast<char *>(&version), sizeof(int));
    CHECK(version == 12);
    palace::substructuring::InterfaceRecords iface;
    REQUIRE(iface.Read(path, file, MPI_COMM_SELF));
    palace::substructuring::ClusterRecord cr;
    REQUIRE(cr.Read(path, file, iface.n, MPI_COMM_SELF));
    // Each operator by its lower triangle or in block low-rank form, not both.
    for (const auto &[t, b] : {std::pair{ModelFile::Tag("SENV"), ModelFile::Tag("SENB")},
                               std::pair{ModelFile::Tag("SKEN"), ModelFile::Tag("SKEB")},
                               std::pair{ModelFile::Tag("SKIN"), ModelFile::Tag("SKIB")}})
    {
      CHECK_FALSE((file.Find(t) && file.Find(b)));
    }
    for (const auto tag : exact)
    {
      CHECK(file.Find(tag));
    }
    for (const auto tag : blocks)
    {
      const auto *r = file.Find(tag);
      REQUIRE(r);
      const auto ranks =
          palace::substructuring::ReadCompressedRanks(path, *r, cr.clusters, MPI_COMM_SELF);
      REQUIRE(ranks);
      CHECK((std::ranges::count_if(*ranks, [](int k) { return k >= 0; }) > 0) == low_rank);
    }
  };
}

// An online run on the mesh of the region written by an offline run in the same staging
// directory: the reference diff at the case tolerances, then the outputs of the offline run
// (in postpro/<offline>) reproduced to rounding (rtol), or to the tolerance of a model's
// compression.
palace::test::CustomCheck TestOfflineRunReproduced(const std::string &offline,
                                                   palace::test::RegressionOptions opts,
                                                   double rtol = 1.0e-10)
{
  return [offline, opts, rtol](palace::Table &actual, palace::Table &reference,
                               const std::filesystem::path &actual_path)
  {
    palace::test::CompareCSVFiles(actual, reference, opts);
    palace::TableWithCSVFile offline_file(
        (actual_path.parent_path().parent_path() / offline / actual_path.filename())
            .string(),
        /*load_existing_file=*/true);
    palace::test::RegressionOptions rounding = opts;
    rounding.rtol = rtol;
    rounding.atol = 0.0;
    palace::test::CompareCSVFiles(actual, offline_file.table, rounding);
  };
}

// The check, and that the fields of the online run saved as grid functions are those of the
// offline run, on the same mesh and processes.
palace::test::CustomCheck TestFieldsReproduced(const std::string &offline,
                                               const std::vector<std::string> &fields,
                                               const palace::test::CustomCheck &check)
{
  return [=](palace::Table &actual, palace::Table &reference,
             const std::filesystem::path &actual_path)
  {
    check(actual, reference, actual_path);
    const auto dir = actual_path.parent_path();
    for (const auto &field : fields)
    {
      double diff = 0.0, scale = 0.0;
      int ranks = 0;
      for (;; ranks++)
      {
        std::string rank = std::to_string(ranks);
        rank = std::string(6 - rank.size(), '0') + rank;
        const auto on = dir / "gridfunction" / "magnetostatic",
                   off = dir.parent_path() / offline / "gridfunction" / "magnetostatic";
        if (!std::filesystem::is_regular_file(on / ("mesh." + rank)))
        {
          break;
        }
        mfem::Mesh mesh((on / ("mesh." + rank)).string().c_str());
        std::ifstream on_file(on / (field + ".gf." + rank)),
            off_file(off / (field + ".gf." + rank));
        mfem::GridFunction x(&mesh, on_file), y(&mesh, off_file);
        scale = std::max(scale, y.Normlinf());
        y -= x;
        diff = std::max(diff, y.Normlinf());
      }
      CAPTURE(field, ranks, diff, scale);
      CHECK(ranks > 0);
      CHECK(diff <= 1.0e-10 * scale);
    }
  };
}

// The check, and that the mesh of the region alone next to the model (in the staging
// directory), with the model's collar as an online run adds it, lacks the boundary
// attributes left_out and holds those kept.
palace::test::CustomCheck TestRegionMeshLeavesOut(const std::string &model,
                                                  const std::vector<int> &left_out,
                                                  const std::vector<int> &kept,
                                                  const palace::test::CustomCheck &check)
{
  return [=](palace::Table &actual, palace::Table &reference,
             const std::filesystem::path &actual_path)
  {
    check(actual, reference, actual_path);
    const auto path =
        (actual_path.parent_path().parent_path().parent_path() / model).string();
    const auto records = palace::ReadRegionMeshRecords(path);
    REQUIRE(records);
    mfem::Mesh region(palace::RegionMeshPath(path).c_str());
    const auto mesh = palace::AddRegionCollar(region, records->interface, records->collar,
                                              palace::InterfaceMeshPath(path));
    for (int a : left_out)
    {
      CAPTURE(a);
      CHECK(mesh->bdr_attributes.Find(a) < 0);
    }
    for (int a : kept)
    {
      CAPTURE(a);
      CHECK(mesh->bdr_attributes.Find(a) >= 0);
    }
  };
}

// The default comparison, and the error indicators next to the file: substructured adaptive
// refinement writes them as a regular one does, but they are those of the region only, so
// no regular simulation gives their reference.
palace::test::CustomCheck TestRegionErrorIndicators(palace::test::RegressionOptions opts)
{
  return [opts](palace::Table &actual, palace::Table &reference,
                const std::filesystem::path &actual_path)
  {
    palace::test::CompareCSVFiles(actual, reference, opts);
    const auto path = actual_path.parent_path() / "error-indicators.csv";
    REQUIRE(std::filesystem::is_regular_file(path));
    palace::TableWithCSVFile indicators(path.string(), /*load_existing_file=*/true);
    CHECK(indicators.table[0].data.at(0) > 0.0);  // the norm
  };
}

// Reference-free check of the absorbing boundary reflection in the floquet_absorbing case:
// a doubly periodic vacuum cell with a Floquet port and a second-order absorbing boundary
// on opposite faces, so that the port excites a TE plane wave incident on the absorbing
// boundary at the angle sin θ = k_y / k, for the Floquet wave vector k_y. The boundary
// imposes n × ∇ × E = i k_eff E_t instead of the exact i k cos θ E_t, so |S11| =
// |k cos θ - k_eff| / (k cos θ + k_eff), with k_eff = k (1 - sin²θ / 2) (k_eff = k for the
// first-order condition). The periodic part of the plane wave is uniform on the boundary,
// so that without the Floquet wave vector in its surface curl, the second-order condition
// reduces to the first-order one. With FloquetReferenceFrequency f_ref > 0, the wave vector
// scales with frequency and θ is fixed.
palace::test::CustomCheck TestFloquetAbsorbingReflection(double f_ref, double atol_lin)
{
  return [f_ref, atol_lin](palace::Table &actual, palace::Table &,
                           const std::filesystem::path &)
  {
    constexpr double c0 = 299792458.0;
    constexpr double ky = 0.4445958682e2;  // Floquet wave vector (1/m), see JSON configs
    const palace::Column *freq = nullptr, *s11 = nullptr;
    for (auto &c : actual)
    {
      if (c.header_text.find("f (GHz)") != std::string::npos)
      {
        freq = &c;
      }
      else if (c.header_text.find("|S[P1(0;0)TE][1]| (dB)") != std::string::npos)
      {
        s11 = &c;
      }
    }
    REQUIRE(freq);
    REQUIRE(s11);
    REQUIRE(actual.n_rows() > 0);
    for (std::size_t r = 0; r < actual.n_rows(); ++r)
    {
      const double k = 2.0 * std::numbers::pi * freq->data[r] * 1.0e9 / c0;
      const double sin_theta = (f_ref > 0.0 ? ky * freq->data[r] / f_ref : ky) / k;
      const double cos_theta = std::sqrt(1.0 - sin_theta * sin_theta);
      const double k_eff = 1.0 - 0.5 * sin_theta * sin_theta;
      const double r_exact = std::abs(cos_theta - k_eff) / (cos_theta + k_eff);
      const double s11_lin = std::pow(10.0, s11->data[r] / 20.0);
      INFO("f = " << freq->data[r] << " GHz: |S11| = " << s11_lin << ", closed form "
                  << r_exact);
      CHECK_THAT(s11_lin, Catch::Matchers::WithinAbs(r_exact, atol_lin));
    }
  };
}

// Reference-free check of the eigenfrequencies in the floquet_absorbing_eigen case: a guide
// with PEC walls x = 0, a, shorted at z = 0 and terminated by a second-order absorbing
// boundary at z = L, periodic in y with period b and Floquet wave vector k_y. Its modes are
// TE or TM to z, with transverse wave number k_t² = (m π / a)² + (k_y + 2 π n / b)² and
// E_t ∝ sin(β z), β² = k² - k_t². For TE modes the boundary imposes n × ∇ × E = i k_eff E_t
// with k_eff = k - k_t² / (2 k), so β cos(β L) + i k_eff sin(β L) = 0, and for TM modes the
// second-order term vanishes and k cos(β L) + i β sin(β L) = 0. Every eigenfrequency
// must be a root of one of these relations: Newton's method from the computed value
// converges to the nearest root. The modes with m > 0 or n ≠ 0 have a periodic part
// which is not uniform on the absorbing boundary, and the TM modes are only unaffected by
// the second-order term when its Floquet terms are included.
palace::test::CustomCheck TestFloquetAbsorbingEigen(double rtol)
{
  return [rtol](palace::Table &actual, palace::Table &, const std::filesystem::path &)
  {
    constexpr double c0 = 299792458.0;
    constexpr double a = 2.0e-2, b = 2.0e-2, L = 4.0e-2;  // m, see mesh/mesh.jl
    constexpr double ky = 1.0e2;                          // 1/m, see JSON config
    const palace::Column *re = nullptr, *im = nullptr;
    for (auto &c : actual)
    {
      if (c.header_text.find("Re{f} (GHz)") != std::string::npos)
      {
        re = &c;
      }
      else if (c.header_text.find("Im{f} (GHz)") != std::string::npos)
      {
        im = &c;
      }
    }
    REQUIRE(re);
    REQUIRE(im);
    REQUIRE(actual.n_rows() > 0);
    const std::complex<double> i(0.0, 1.0);
    for (std::size_t r = 0; r < actual.n_rows(); ++r)
    {
      const std::complex<double> k_h = 2.0 * std::numbers::pi *
                                       std::complex<double>(re->data[r], im->data[r]) *
                                       1.0e9 / c0;
      double min_rel = std::numeric_limits<double>::infinity();
      std::string match;
      for (int te = 0; te < 2; te++)
      {
        for (int m = (te ? 0 : 1); m <= 2; m++)
        {
          for (int n = -1; n <= 1; n++)
          {
            const double kyn = ky + 2.0 * std::numbers::pi * n / b;
            const double kt2 = std::pow(m * std::numbers::pi / a, 2) + kyn * kyn;
            auto F = [&](std::complex<double> k)
            {
              const auto beta = std::sqrt(k * k - kt2);
              return te ? beta * std::cos(beta * L) +
                              i * (k - kt2 / (2.0 * k)) * std::sin(beta * L)
                        : k * std::cos(beta * L) + i * beta * std::sin(beta * L);
            };
            std::complex<double> k = k_h;
            bool converged = false;
            for (int it = 0; it < 50 && !converged; it++)
            {
              const double h = 1.0e-7 * std::abs(k);
              const auto dk = -F(k) * 2.0 * h / (F(k + h) - F(k - h));
              k += dk;
              converged = (std::abs(dk) < 1.0e-13 * std::abs(k));
            }
            const double rel = std::abs(k - k_h) / std::abs(k);
            if (converged && rel < min_rel)
            {
              min_rel = rel;
              match = std::string(te ? "TE" : "TM") + "(m = " + std::to_string(m) +
                      ", n = " + std::to_string(n) + ")";
            }
          }
        }
      }
      INFO("f = " << re->data[r] << " + " << im->data[r] << "i GHz: nearest closed form "
                  << match << ", relative difference " << min_rel);
      CHECK(min_rel < rtol);
    }
  };
}

// The transverse electric field at probe 1 (columns E_x and E_y of probe-E.csv) has the
// same polarization at every frequency: (E_x, E_y) of each row is a complex multiple of
// that of the first row, to a relative tol. One polarization of a mode of a homogeneous
// guide has this property. Which polarization of a degenerate pair is selected depends on
// the partition of the mesh, so that the field itself has no reference value.
palace::test::CustomCheck TestProbePolarization(double tol)
{
  return [tol](palace::Table &a, palace::Table &, const std::filesystem::path &)
  {
    REQUIRE(a.n_cols() >= 5);
    REQUIRE(a.n_rows() > 1);
    auto E = [&a](std::size_t i, std::size_t c)
    { return std::complex<double>(a[c].data[i], a[c + 1].data[i]); };
    const std::complex<double> ex0 = E(0, 1), ey0 = E(0, 3);
    const double mag0 = std::hypot(std::abs(ex0), std::abs(ey0));
    REQUIRE(mag0 > 0.0);
    for (std::size_t i = 1; i < a.n_rows(); ++i)
    {
      const std::complex<double> ex = E(i, 1), ey = E(i, 3);
      INFO("row " << i + 1 << ": E_x = " << ex << ", E_y = " << ey
                  << ", row 1: E_x = " << ex0 << ", E_y = " << ey0);
      CHECK(std::abs(ex * ey0 - ey * ex0) <=
            tol * std::hypot(std::abs(ex), std::abs(ey)) * mag0);
    }
  };
}

}  // namespace

// ===========================================================================
// 3D cases. Order follows the retired Julia regression harness.
// ===========================================================================

TEST_CASE("spheres", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.gridfunction_fields = true;
  palace::test::RunRegressionCase("spheres", "spheres.json", "", opts);
}

TEST_CASE("rings", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("rings", "rings.json", "", opts);
}

// The rings with a natural far field (PEC only on the planar rings): the constant field
// along z satisfies the boundary conditions, so AMS's auxiliary space operator is singular.
// Checks that the singular AMS solve converges.
TEST_CASE("rings_natural_farfield", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("rings_natural", "rings_natural.json", "", opts);
}

TEST_CASE("rings_multiring_inactive_ports", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("multiring", "multiring_inactive_ports.json",
                                  "multiring_inactive_ports", opts);
}

// Square SQUID washer flux loop. The λ→0 loop inductance is checked against the
// analytic Ketchen-Jaycox washer formula L ≈ 1.25 μ₀ d (d = hole side); here d = 2 μm
// gives L ≈ 3.14 pH, and the extracted value ≈ 3.01 pH is a Ritz lower bound.
TEST_CASE("square_hole_flux_loop", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("square_hole", "square_hole.json", "", opts);
}

// London flux film (single hole, λ = 0.4 μm, d = 0.1 μm): the interior penetrates, so the
// extracted self-inductance is the total L = L_geom + L_kin. Locks in the finite-λ London
// extraction.
TEST_CASE("circular_hole_london_flux", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("circular_hole_london", "circular_hole.json", "base",
                                  opts);
}

// Two-sided (two-port) London film at d > λ, on a solution space broken across the film.
// Locks the sheet terms of the two sides and their consistent use in the stiffness, flux
// RHS, and inductance postprocessing.
TEST_CASE("circular_hole_london_two_sided", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean", "Norm"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("circular_hole_london", "circular_hole_two_sided.json",
                                  "two_sided", opts);
}

// Two-sided film under nonconformal AMR. Locks the broken space on hanging and shared DOFs
// (film faces refined on one side only) and the generator projection (the cut meets hanging
// film edges). Omits [GPU] like the other adaptive cases.
TEST_CASE("circular_hole_london_two_sided_nc_amr", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean", "Norm"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("circular_hole_london",
                                  "circular_hole_two_sided_nc_amr.json", "two_sided_nc_amr",
                                  opts);
}

// Two-sided film meeting the PEC walls on three edges. Locks the elimination of the sheet
// terms at the essential DOFs of both sides (without it CG nearly stalls and L is off by
// 1e-3).
TEST_CASE("two_sided_london_pec", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean", "Norm"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("two_sided_london", "two_sided_pec.json", "pec", opts);
}

// Two-sided square washer with quadrilateral faces, on a mesh mirror-symmetric about the
// film, where L equals the common-mode sheet ½μ₀λ·coth(d/2λ).
TEST_CASE("two_sided_london_hex", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean", "Norm"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("two_sided_london", "two_sided_hex.json", "hex", opts);
}

// Two London holes on a shared film, each an independent flux loop. Locks the London-London
// off-diagonal cross-energy correction: a bare AᵀM_mag A mutual corrupts the inverted
// selves.
TEST_CASE("double_hole_london_flux", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("double_hole_london", "double_hole.json", "base", opts);
}

// The same two holes driven together as one excitation (loop 1 at fluxoid 1, loop 3 at
// -0.5), so there is no inductance matrix: terminal-Phi.csv reports the excitation's stored
// energy, E = ½ΦᵀM⁻¹Φ of the swept matrix above, and the fluxoid imposed on each loop. The
// field is written under the excitation index.
TEST_CASE("double_hole_london_flux_excitation", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("double_hole_london", "double_hole_excitation.json",
                                  "excitation", opts);
}

// Narrow London ring vs the analytic thin-ring L = L_geom + L_ksq*2*pi*r/w: the extracted
// kinetic (~71 pH) matches to ~1%, locking in the fluxoid fix (the flux-pinned solve gave
// ~0).
TEST_CASE("narrow_ring_london_flux", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("narrow_ring", "narrow_ring.json", "", opts);
}

// Shorted micro-coax driven by a radial SurfaceCurrent, PEC walls: L matches the exact
// mu0 l/(2 pi) ln(b/a) to 0.09% on the 256-element example mesh.
TEST_CASE("coaxial_magnetostatic_pec", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("coaxial", "coaxial_magnetostatic_pec.json",
                                  "magnetostatic_pec", opts);
}

// The same coax with London walls (lambda = 0.4 um, d = 0.1 um). Current-driven finite
// lambda: the kinetic energy lives only in the sheet term (domain E_mag stays geometric),
// and L - L_PEC matches mu0 lambda coth(d/lambda) l/(2 pi) (1/a + 1/b) to 0.002%.
TEST_CASE("coaxial_magnetostatic_superconductor", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("coaxial", "coaxial_magnetostatic_superconductor.json",
                                  "magnetostatic_superconductor", opts);
}

// Two-port line of three London slabs (λ = t = 0.2 μm, gaps d = 0.5 μm, W = 1 μm,
// ℓ = 4 μm), a port across each gap and the far end shorted: the exact
// L11 = L22 = μ0 ℓ/W (d + 2λ coth(t/λ)) and M12 = −μ0 ℓ/W λ csch(t/λ), which comes from the
// middle slab, match to 3e-10.
TEST_CASE("parallel_plate_london", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("parallel_plate_london", "parallel_plate_london.json",
                                  "london", opts);
}

// The same line with Short inactive ports: each self-inductance is the screened L11 −
// M12²/L22.
TEST_CASE("parallel_plate_london_short", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("parallel_plate_london",
                                  "parallel_plate_london_short.json", "london_short", opts);
}

// The same line with the upper slab replaced by the equivalent one-sided Superconductor
// sheet: the inductance matrix is unchanged, checking the sum of the sheet and domain
// kinetic energies.
TEST_CASE("parallel_plate_london_sheet", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("parallel_plate_london",
                                  "parallel_plate_london_sheet.json", "london_sheet", opts);
}

// Substructuring condenses on the host (with sparse and dense direct solvers): only a few
// of its cases are tagged [GPU], whose jobs run each [GPU] case on one process.

// The line substructured, with the gaps and the middle slab in the region: the currents
// close through the London slabs on both sides of the interface, and the energy of the
// field leaves out their kinetic energy. The references are a regular simulation, solved to
// a tight tolerance.
TEST_CASE("substructuring_parallel_plate_london", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("parallel_plate_london",
                                  "parallel_plate_london_substructuring.json",
                                  "london_substructuring", opts);
}

// The same with the slabs in the environment, condensed without saving a model.
TEST_CASE("substructuring_parallel_plate_london_unsaved", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("parallel_plate_london",
                                  "parallel_plate_london_substructuring_unsaved.json",
                                  "london_substructuring_unsaved", opts);
}

// Current-driven microstrip with PEC conductors (lambda -> 0 limit).
TEST_CASE("microstrip_pec", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("microstrip", "microstrip_pec.json", "pec", opts);
}

// The same microstrip with London conductors (lambda = 0.4 um, d = 0.1 um): current-driven
// finite lambda on an open geometry with edge crowding.
TEST_CASE("microstrip_superconductor", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("microstrip", "microstrip_superconductor.json",
                                  "superconductor", opts);
}

// London flux film under non-conformal AMR. Locks the curl-free projection of the cut
// generator on the hanging-edge mesh, so L converges upward (15.1643 -> 15.1644 pH after
// one refinement). Omits [GPU]: adaptive cases skip GPU CI (cf. cpw_wave_adaptive,
// awslabs/palace#375).
TEST_CASE("circular_hole_london_nc_amr", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("circular_hole_london", "circular_hole_nc_amr.json",
                                  "nc_amr", opts);
}

// As above with two refinements, each followed by a forced rebalance, so the film, the cut
// and the hole are split differently across ranks at each solve.
TEST_CASE("circular_hole_london_nc_amr_rebalance", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  // Split by the vertex order set at load, which differs by compiler (Intel off by 3.0e-5).
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("circular_hole_london",
                                  "circular_hole_nc_amr_rebalance.json", "nc_amr_rebalance",
                                  opts);
}

// Region-condensed (substructuring) electrostatic solve: the environment (attr 2) is
// condensed to a Dirichlet-to-Neumann operator and the region (attr 1) is solved against
// it, producing the terminal capacitance matrix. Exercises the SubstructuringSolver driver
// path.
TEST_CASE("substructuring_electrostatic", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-19;
  opts.paraview_fields = true;  // Solver.Electrostatic.Save = 1
  palace::test::RunRegressionCase("substructuring_electrostatic", "electrostatic.json",
                                  "base", opts);
}

// The postprocessing of the region: the energy of its domain, and the surface flux and the
// interface dielectric on its terminal, not those outside it. The references are a regular
// simulation of these, solved to a tight tolerance (the substructured solves are direct).
TEST_CASE("substructuring_electrostatic_postprocessing", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Electrostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_electrostatic",
                                  "electrostatic_postpro.json", "postpro", opts);
}

// The same online on the mesh of the region, where the sides of the cube, which the
// environment also borders, are not in the region either.
TEST_CASE("substructuring_electrostatic_postprocessing_region",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Electrostatic.Save = 0
  opts.setup_config = "electrostatic_postpro.json";
  opts.custom_checks["surface-Q.csv"] = TestOfflineRunReproduced("postpro", opts);
  palace::test::RunRegressionCase("substructuring_electrostatic",
                                  "electrostatic_postpro_online_region.json",
                                  "postpro_online_region", opts);
}

// An online run on the mesh of the region alone written by the offline run (the
// environment's terminal is not in it), against the reference of the full mesh.
TEST_CASE("substructuring_electrostatic_region", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;
  opts.setup_config = "electrostatic.json";
  opts.custom_checks["terminal-C.csv"] = TestOfflineRunReproduced("base", opts);
  palace::test::RunRegressionCase("substructuring_electrostatic",
                                  "electrostatic_online_region.json", "online_region",
                                  opts);
}

// substructuring_electrostatic_region against a model with S_E in block low-rank form,
// read onto the grid from its blocks.
TEST_CASE("substructuring_electrostatic_region_compressed",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;
  opts.stage = "online_region_compressed";
  opts.setup_config = "electrostatic_compressed.json";
  opts.custom_checks["terminal-C.csv"] = TestOfflineRunReproduced("base", opts, 1.0e-8);
  using palace::substructuring::ModelFile;
  opts.after_setup = CompressedStaticModel("base", {ModelFile::Tag("SENB")}, {}, false);
  palace::test::RunRegressionCase("substructuring_electrostatic",
                                  "electrostatic_online_region.json", "online_region",
                                  opts);
}

// Region-condensed (substructuring) magnetostatic solve on the mirror-split
// double-circular- hole slab: the environment (right hole, attr 2) is condensed to a DtN
// operator and the region (left hole, attr 1) is solved against it for each flux-loop
// excitation, giving the 2x2 mutual-inductance matrix. The shared film is a London sheet
// with the small PecPenetrationDepth, as in the native solver, which the result matches.
TEST_CASE("substructuring_magnetostatic", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic", "magnetostatic.json",
                                  "base", opts);
}

// The flux loops of substructuring_magnetostatic in one excitation: the stored energy and
// the fluxoids of the loops, without an inductance matrix. The references are regular
// simulations.
TEST_CASE("substructuring_magnetostatic_grouped", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_grouped.json", "grouped", opts);
}

// The same with the loop of the environment held at zero fluxoid instead: the inductance of
// the region's loop, screened by the other.
TEST_CASE("substructuring_magnetostatic_held", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic", "magnetostatic_held.json",
                                  "held", opts);
}

// Magnetostatic substructuring with a finite-penetration-depth London film (λ = 0.4 μm,
// d = 0.1 μm) shared by both flux loops and crossing the interface: the film is a free
// London sheet in the condensation, and the total inductance includes the kinetic part.
TEST_CASE("substructuring_magnetostatic_london", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_london.json", "london", opts);
}

// Magnetostatic substructuring with surface currents across two square holes of a film
// that crosses the interface, one hole in the region and one in the environment. The
// references are regular simulations of the same configuration.
TEST_CASE("substructuring_magnetostatic_current", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_current.json", "current", opts);
}

// As above with a finite-penetration-depth London film (λ = 0.4 μm, d = 0.1 μm), whose
// supercurrent closes the port currents.
TEST_CASE("substructuring_magnetostatic_current_london", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_current_london.json", "current_london",
                                  opts);
}

// As above with the environment a London domain (λ = 2 μm), whose kinetic energy the
// energy of the field leaves out, as the environment's excitation shows.
TEST_CASE("substructuring_magnetostatic_current_london_domain",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_current_london_domain.json",
                                  "current_london_domain", opts);
}

// Mixed surface-current and flux-loop extraction with substructuring on a small ring-disk
// mesh: the region holds the ring terminal, and the ring's aperture crosses the interface.
// The references are regular simulations of the same configurations.
TEST_CASE("substructuring_magnetostatic_mixed", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_mixed.json", "mixed", opts);
}

// An online run on the mesh of the region alone written by the offline run of the mixed
// case (whose collar holds the environment elements at the surface current, its aperture
// and the flux-loop film), against the references of the mixed case.
TEST_CASE("substructuring_magnetostatic_mixed_region", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_mixed.json";
  opts.custom_checks["terminal-M.csv"] = TestOfflineRunReproduced("mixed", opts);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_mixed_online_region.json",
                                  "mixed_online_region", opts);
}

// An online run on the mesh of the region alone written by an offline run, for two films
// with a flux loop each, one in the region and one in the environment: the mesh with the
// model's collar leaves out the film and the hole of the environment, whose excitation
// comes from the model. The references are regular simulations.
TEST_CASE("substructuring_magnetostatic_two_films_region", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_two_films.json";
  opts.custom_checks["terminal-M.csv"] =
      TestRegionMeshLeavesOut("postpro/two_films/environment.model", {4, 5}, {2, 3},
                              TestOfflineRunReproduced("two_films", opts));
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_films_online_region.json",
                                  "two_films_online_region", opts);
}

// An online run on the full mesh of the two films: the excitation of the flux loop of the
// environment, unchanged, needs no generator, as the model holds it. The references are
// regular simulations.
TEST_CASE("substructuring_magnetostatic_two_films_online", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_two_films.json";
  opts.custom_checks["terminal-M.csv"] = TestOfflineRunReproduced("two_films", opts);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_films_online.json", "two_films_online",
                                  opts);
}

// substructuring_magnetostatic_two_films_online against a model with its energy operators
// S^K and S^Kin in block low-rank form (version 12), some of their blocks of low rank, and
// S_E exact.
TEST_CASE("substructuring_magnetostatic_two_films_online_compressed",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.stage = "two_films_online_compressed";
  opts.setup_config = "magnetostatic_two_films_compressed.json";
  opts.custom_checks["terminal-M.csv"] =
      TestOfflineRunReproduced("two_films", opts, 1.0e-8);
  using palace::substructuring::ModelFile;
  opts.after_setup =
      CompressedStaticModel("two_films", {ModelFile::Tag("SKEB"), ModelFile::Tag("SKIB")},
                            {ModelFile::Tag("SENV")}, true);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_films_online.json", "two_films_online",
                                  opts);
}

// The same with the fields of both excitations saved: that of the flux loop of the
// environment, whose excitation is the model's, has its own drive.
TEST_CASE("substructuring_magnetostatic_two_films_fields", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;
  opts.gridfunction_fields = true;  // Solver.Magnetostatic.Save = 2
  opts.setup_config = "magnetostatic_two_films_fields.json";
  opts.custom_checks["terminal-M.csv"] =
      TestFieldsReproduced("two_films_fields", {"B_000001", "B_000002"},
                           TestOfflineRunReproduced("two_films_fields", opts));
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_films_fields_online.json",
                                  "two_films_fields_online", opts);
}

// The same with the flux of the loop of the environment changed: its excitation is then
// that of its generator, whose modes are computed again. The references are regular
// simulations of this configuration.
TEST_CASE("substructuring_magnetostatic_two_films_online_changed",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_two_films.json";
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_films_online_changed.json",
                                  "two_films_online_changed", opts);
}

// The postprocessing of the region of the two films: the energy of the domain of the region
// and the flux through the hole of its loop, not those of the environment. The references
// are a regular simulation of the region's postprocessing (to a tight tolerance).
TEST_CASE("substructuring_magnetostatic_two_films_postprocessing",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_films_postpro.json",
                                  "two_films_postpro", opts);
}

// The same online on the mesh of the region.
TEST_CASE("substructuring_magnetostatic_two_films_postprocessing_region",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_two_films_postpro.json";
  opts.custom_checks["surface-F.csv"] = TestOfflineRunReproduced("two_films_postpro", opts);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_films_postpro_online_region.json",
                                  "two_films_postpro_online_region", opts);
}

// The same with the two loops in one excitation: the stored energy and the fluxoids of the
// loops, that on the loop of the environment from the model.
TEST_CASE("substructuring_magnetostatic_two_films_grouped_region",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_two_films_grouped.json";
  opts.custom_checks["terminal-Phi.csv"] =
      TestOfflineRunReproduced("two_films_grouped", opts);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_films_grouped_online_region.json",
                                  "two_films_grouped_online_region", opts);
}

// Online adaptive refinement of the region of the mixed case (one iteration), with the
// environment of the saved model. The marked elements depend on the partition (one element
// more on 2 or 4 processes, a 4e-5 change of the inductances, against 4e-3 for the
// refinement).
TEST_CASE("substructuring_magnetostatic_mixed_amr", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_mixed.json";
  opts.unstored_files = {"error-indicators.csv"};
  opts.custom_checks["terminal-M.csv"] = TestRegionErrorIndicators(opts);
  opts.custom_checks["iteration1/terminal-M.csv"] = TestRegionErrorIndicators(opts);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_mixed_online_amr.json", "mixed_online_amr",
                                  opts);
}

// As above with a finite-penetration-depth London disk (λ = 0.4 μm, d = 0.1 μm).
TEST_CASE("substructuring_magnetostatic_mixed_london", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_mixed_london.json", "mixed_london", opts);
}

// As above with a two-sided (two-port) London disk at d > λ (λ = 0.1 μm, d = 0.2 μm) in the
// environment, on the parent space broken across the film. The references are regular
// simulations.
TEST_CASE("substructuring_magnetostatic_two_sided", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided.json", "two_sided", opts);
}

// An online run on the mesh of the region alone written by the offline run of the
// two-sided case (whose collar holds the flux-loop film), against its references.
TEST_CASE("substructuring_magnetostatic_two_sided_region",
          "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_two_sided.json";
  opts.custom_checks["terminal-M.csv"] = TestOfflineRunReproduced("two_sided", opts);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided_online_region.json",
                                  "two_sided_online_region", opts);
}

// substructuring_magnetostatic_two_sided_region against a model with its operators in
// block low-rank form, on clusters of the points of the two-sided interface (the split
// DOFs' signatures with their side moments).
TEST_CASE("substructuring_magnetostatic_two_sided_region_compressed",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.stage = "two_sided_online_region_compressed";
  opts.setup_config = "magnetostatic_two_sided_compressed.json";
  opts.custom_checks["terminal-M.csv"] =
      TestOfflineRunReproduced("two_sided", opts, 1.0e-8);
  using palace::substructuring::ModelFile;
  opts.after_setup = CompressedStaticModel("two_sided", {ModelFile::Tag("SKEB")},
                                           {ModelFile::Tag("SENV")}, false);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided_online_region.json",
                                  "two_sided_online_region", opts);
}

// The two-sided case with the region and the environment swapped, so the film lies in the
// region.
TEST_CASE("substructuring_magnetostatic_two_sided_swapped",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided_swapped.json",
                                  "two_sided_swapped", opts);
}

// An online run on the mesh of the region, for a surface-current port standing on a
// two-sided film of the environment, which the model's collar holds as a plain boundary
// under the port (the environment DOFs are not solved for). The references are regular
// simulations.
TEST_CASE("substructuring_magnetostatic_two_sided_port_region",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_two_sided_port.json";
  opts.custom_checks["terminal-M.csv"] = TestOfflineRunReproduced("two_sided_port", opts);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided_port_online_region.json",
                                  "two_sided_port_online_region", opts);
}

// Two-sided films crossing the interface (λ = 0.1 μm, d = 0.2 μm), whose interface DOFs on
// them have a version on each side: a flux-loop washer with the hole in the region (in the
// environment when swapped) and a surface-current port across the interface, the washer as
// a film without a flux loop driven by that port ("ground") or by a port inside the region
// ("inner", whose collar holds no environment element on the film), and a film
// ending on the interface in the region (in the environment when swapped, "end"). The
// online runs are on the meshes of the region of their offline runs, which they reproduce.
// The references are regular simulations; the smallest output is the current-flux mutual
// of about 4.9e-14 H.
TEST_CASE("substructuring_magnetostatic_two_sided_cross", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided_cross.json", "two_sided_cross",
                                  opts);
}

TEST_CASE("substructuring_magnetostatic_two_sided_cross_swapped",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided_cross_swapped.json",
                                  "two_sided_cross_swapped", opts);
}

// Without a saved model, a partial factorization condenses the environment, whose dense
// Schur root can exceed the workspace estimates of the analysis in parallel.
TEST_CASE("substructuring_magnetostatic_two_sided_cross_unsaved",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.stage = "two_sided_cross_unsaved";
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided_cross_unsaved.json",
                                  "two_sided_cross", opts);
}

TEST_CASE("substructuring_magnetostatic_two_sided_cross_region",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_two_sided_cross.json";
  opts.custom_checks["terminal-M.csv"] = TestOfflineRunReproduced("two_sided_cross", opts);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided_cross_online_region.json",
                                  "two_sided_cross_online_region", opts);
}

TEST_CASE("substructuring_magnetostatic_two_sided_ground_region",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_two_sided_ground.json";
  opts.custom_checks["terminal-M.csv"] = TestOfflineRunReproduced("two_sided_ground", opts);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided_ground_online_region.json",
                                  "two_sided_ground_online_region", opts);
}

TEST_CASE("substructuring_magnetostatic_two_sided_inner_region",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_two_sided_inner.json";
  opts.custom_checks["terminal-M.csv"] = TestOfflineRunReproduced("two_sided_inner", opts);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided_inner_online_region.json",
                                  "two_sided_inner_online_region", opts);
}

TEST_CASE("substructuring_magnetostatic_two_sided_end_region",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_two_sided_end.json";
  opts.custom_checks["terminal-M.csv"] = TestOfflineRunReproduced("two_sided_end", opts);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided_end_online_region.json",
                                  "two_sided_end_online_region", opts);
}

TEST_CASE("substructuring_magnetostatic_two_sided_end_swapped_region",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-19;
  opts.paraview_fields = false;  // Solver.Magnetostatic.Save = 0
  opts.setup_config = "magnetostatic_two_sided_end_swapped.json";
  opts.custom_checks["terminal-M.csv"] =
      TestOfflineRunReproduced("two_sided_end_swapped", opts);
  palace::test::RunRegressionCase("substructuring_magnetostatic",
                                  "magnetostatic_two_sided_end_swapped_online_region.json",
                                  "two_sided_end_swapped_online_region", opts);
}

#if defined(MFEM_USE_MUMPS) || defined(MFEM_USE_STRUMPACK)

// Driven substructuring with exact per-frequency condensation: lumped ports across two
// holes of a PEC film crossing the interface, one in the region (lossy dielectric) and one
// in the environment. The references are regular simulations of the same configuration, in
// the columns of the region's outputs (no total energies).
TEST_CASE("substructuring_driven", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("substructuring_driven", "driven.json", "lumped", opts);
}

// The offline sweep of substructuring_driven, interrupted after three of its six results
// (with the model halfway through its second record) and restarted from the fourth: the
// references are those of the uninterrupted sweep, whose model it reproduces. A sentinel in
// the first record, which the restart keeps, shows that it continued.
TEST_CASE("substructuring_driven_offline_restart", "[Serial][Parallel][Regression]")
{
  namespace fs = std::filesystem;
  using palace::DrivenSubstructureModel;
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_offline.json";
  const double sentinel = 12345.0;
  opts.after_setup = [&](const fs::path &dir)
  {
    if (!palace::Mpi::Root(palace::Mpi::World()))
    {
      return;
    }
    // The tables: the first row, and the second without the second excitation (the
    // columns with its index last).
    auto split = [](const std::string &line)
    {
      std::vector<std::string> cells;
      std::stringstream ss(line);
      for (std::string cell; std::getline(ss, cell, ',');)
      {
        cells.push_back(cell);
      }
      return cells;
    };
    for (const auto &entry : fs::directory_iterator(dir / "postpro" / "offline"))
    {
      if (entry.path().extension() != ".csv")
      {
        continue;
      }
      std::ifstream in(entry.path());
      std::string header, first, second;
      std::getline(in, header);
      std::getline(in, first);
      std::getline(in, second);
      in.close();
      const auto names = split(header);
      auto cells = split(second);
      std::string row;
      for (std::size_t i = 0; i < cells.size(); i++)
      {
        const auto last = names[i].rfind('[');
        if (last != std::string::npos && names[i].compare(last, 3, "[2]") == 0)
        {
          cells[i] = std::string(cells[i].size() - 4, ' ') + "NULL";
        }
        row += (i > 0 ? "," : "") + cells[i];
      }
      std::ofstream(entry.path()) << header << "\n" << first << "\n" << row << "\n";
    }
    // The model: its first record and half of its second.
    const auto model = dir / "postpro" / "offline" / "environment.model";
    fs::copy_file(model, dir / "environment_full.model");
    using palace::substructuring::ModelFile;
    std::vector<ModelFile::Record> records;
    for (const auto &r : ModelFile::Read(model.string(), MPI_COMM_SELF).records)
    {
      if (r.tag == ModelFile::Tag("DREC") || r.tag == ModelFile::Tag("DRRL"))
      {
        records.push_back(r);
      }
    }
    REQUIRE(records.size() == 3);
    fs::resize_file(model, records[1].pos + records[1].size / 2);
    std::fstream f(model, std::ios::binary | std::ios::in | std::ios::out);
    f.seekp(records[0].pos);
    f.write(reinterpret_cast<const char *>(&sentinel), sizeof(sentinel));
  };
  opts.after_run = [&](const fs::path &dir)
  {
    if (!palace::Mpi::Root(palace::Mpi::World()))
    {
      return;
    }
    const auto path = (dir / "postpro" / "offline" / "environment.model").string(),
               full = (dir / "environment_full.model").string();
    DrivenSubstructureModel m, ref;
    m.ReadHeader(path, MPI_COMM_SELF);
    ref.ReadHeader(full, MPI_COMM_SELF);
    CHECK(m.SameHeader(ref, 1.0e-10));
    CHECK(m.NumRecords(path) == 3);
    CHECK(fs::file_size(path) == fs::file_size(full));
    for (int j = 0; j < std::min(m.NumRecords(path), ref.NumRecords(full)); j++)
    {
      auto x = palace::test::ReadDrivenRecord(m, path, j);
      const auto y = palace::test::ReadDrivenRecord(ref, full, j);
      if (j == 0)
      {
        CHECK(x[0].real() == sentinel);
        x[0] = y[0];
      }
      double diff = 0.0, scale = 0.0;
      for (std::size_t i = 0; i < x.size(); i++)
      {
        diff = std::max(diff, std::abs(x[i] - y[i]));
        scale = std::max(scale, std::abs(y[i]));
      }
      CHECK(diff <= 1.0e-10 * scale);
    }
  };
  palace::test::RunRegressionCase("substructuring_driven", "driven_offline_restart.json",
                                  "offline", opts);
}

// Online driven substructuring: an offline sweep saves the environment model, and an online
// sweep at two of its frequencies solves a redesigned region (permittivity 4 -> 5) against
// it. Environment-port voltages come from the model; the region's energy is written, the
// environment's (and the totals) are not. The references are a regular simulation of the
// redesigned configuration, in the online run's columns.
TEST_CASE("substructuring_driven_online", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_offline.json";
  palace::test::RunRegressionCase("substructuring_driven", "driven_online.json", "online",
                                  opts);
}

// The online sweep of substructuring_driven_online with surface fluxes: the two the region
// holds are written, and those in or crossing into the environment are skipped.
TEST_CASE("substructuring_driven_online_flux", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_offline.json";
  palace::test::RunRegressionCase("substructuring_driven", "driven_online_flux.json",
                                  "online_flux", opts);
}

// Adaptive driven substructuring: an offline adaptive sweep samples the environment
// greedily for a rational model of its condensed data, and an online sweep at frequencies
// between the samples solves the redesigned region of substructuring_driven_online against
// it. The references are a regular simulation of the redesigned configuration, in the
// online run's columns. The environment is lossless but for its lumped ports, so that the
// model's records are real, their imaginary parts of low rank.
TEST_CASE("substructuring_driven_adaptive", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_offline_adaptive.json";
  opts.after_setup = [](const std::filesystem::path &dir)
  {
    if (!palace::Mpi::Root(palace::Mpi::World()))
    {
      return;
    }
    const auto path = (dir / "postpro" / "offline_adaptive" / "environment.model").string();
    palace::DrivenSubstructureModel m;
    m.ReadHeader(path, MPI_COMM_SELF);
    const auto layouts = m.RecordLayouts(path, MPI_COMM_SELF);
    REQUIRE(!layouts.empty());
    for (const auto &layout : layouts)
    {
      CHECK(layout.rank >= 0);
      CHECK(m.RealRecordBytes(layout.rank) <= 0.6 * m.RecordBytes());
    }
  };
  palace::test::RunRegressionCase("substructuring_driven", "driven_online_adaptive.json",
                                  "online_adaptive", opts);
}

// Adaptive online driven substructuring: the redesigned region of
// substructuring_driven_adaptive reduced by Galerkin projection onto its fields at greedily
// chosen frequencies, against the saved rational model. The references are a regular
// simulation of the redesigned configuration, in the online run's columns.
TEST_CASE("substructuring_driven_adaptive_online", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_offline_adaptive.json";
  palace::test::RunRegressionCase("substructuring_driven", "driven_online_reduced.json",
                                  "online_reduced", opts);
}

// substructuring_driven_adaptive with the records of the model in block low-rank form
// ("ModelCompressionTol"), as the offline run holds its samples and saves them, and the
// online run reads them: the online run against the same references.
TEST_CASE("substructuring_driven_adaptive_compressed", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.stage = "online_adaptive_compressed";
  opts.setup_config = "driven_offline_adaptive_compressed.json";
  opts.after_setup = [](const std::filesystem::path &dir)
  {
    if (!palace::Mpi::Root(palace::Mpi::World()))
    {
      return;
    }
    const auto path = (dir / "postpro" / "offline_adaptive" / "environment.model").string();
    palace::DrivenSubstructureModel m;
    m.ReadHeader(path, MPI_COMM_SELF);
    CHECK(m.compression.tol == 1.0e-8);
    const auto layouts = m.RecordLayouts(path, MPI_COMM_SELF);
    REQUIRE(!layouts.empty());
    long long low_rank = 0;
    for (const auto &layout : layouts)
    {
      REQUIRE(layout.compressed);
      CHECK(layout.rank >= 0);
      CHECK(m.CompressedRecordBytes(layout.block_ranks, layout.rank) <
            m.RealRecordBytes(layout.rank));
      low_rank += std::ranges::count_if(layout.block_ranks, [](int r) { return r >= 0; });
    }
    CHECK(low_rank > 0);
  };
  palace::test::RunRegressionCase("substructuring_driven", "driven_online_adaptive.json",
                                  "online_adaptive", opts);
}

// substructuring_driven_adaptive_online against the model of
// substructuring_driven_adaptive_compressed: the reduced model's terms from the records'
// blocks.
TEST_CASE("substructuring_driven_adaptive_online_compressed",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  // The reduced model from records within 1e-8 of the exact ones puts the small real parts
  // of the ports' couplings up to about 1e-6 off the exact references (2.6e-7 to 1.4e-6,
  // as the compilers round).
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.stage = "online_reduced_compressed";
  opts.setup_config = "driven_offline_adaptive_compressed.json";
  palace::test::RunRegressionCase("substructuring_driven", "driven_online_reduced.json",
                                  "online_reduced", opts);
}

// substructuring_driven_adaptive with the online run holding the records of the model,
// saved without compression, in block low-rank form: against the same references.
TEST_CASE("substructuring_driven_adaptive_compressed_online",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.stage = "online_adaptive_compressed_online";
  opts.setup_config = "driven_offline_adaptive.json";
  palace::test::RunRegressionCase("substructuring_driven",
                                  "driven_online_adaptive_compressed.json",
                                  "online_adaptive", opts);
}

// substructuring_driven_online against an exact model whose records are in block low-rank
// form, each read onto the grid at its frequency: against the same references.
TEST_CASE("substructuring_driven_online_compressed", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.stage = "online_compressed";
  opts.setup_config = "driven_offline_compressed.json";
  palace::test::RunRegressionCase("substructuring_driven", "driven_online.json", "online",
                                  opts);
}

#if defined(PALACE_WITH_SLEPC)

// substructuring_driven_adaptive_online with the environment's modes held apart from its
// rational model offline (saved with it, and the remainder sampled): the online run against
// the same references. Without SLEPc, the sweep does not hold the modes apart.
TEST_CASE("substructuring_driven_adaptive_online_modes", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.stage = "online_reduced_modes";
  opts.setup_config = "driven_offline_adaptive_modes.json";
  palace::test::RunRegressionCase("substructuring_driven", "driven_online_reduced.json",
                                  "online_reduced", opts);
}

// substructuring_driven_adaptive_online_modes with the records of the model in block
// low-rank form: S_E(ω) on the grid from their blocks, with the modal part added there.
TEST_CASE("substructuring_driven_adaptive_online_modes_compressed",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  // The reduced model from records within 1e-8 of the exact ones puts the small real parts
  // of the ports' couplings up to about 1e-6 off the exact references (2.6e-7 to 1.4e-6,
  // as the compilers round).
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.stage = "online_reduced_modes_compressed";
  opts.setup_config = "driven_offline_adaptive_modes_compressed.json";
  palace::test::RunRegressionCase("substructuring_driven", "driven_online_reduced.json",
                                  "online_reduced", opts);
}

#endif

// Driven substructuring with a wave port (a TM mode of a shorted circular waveguide, whose
// modal terms border the factored side), in the region; and in the environment, with an
// online sweep of a redesigned region (permittivity 2.08 -> 2.3) against a saved model.
// The references are regular simulations, in the substructured runs' columns.
TEST_CASE("substructuring_driven_wave", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("substructuring_driven_wave", "driven_wave.json", "wave",
                                  opts);
}

// The adaptive sweep of substructuring_driven_wave: a rational model of the environment,
// and the region, which holds the wave port, reduced by Galerkin projection, with the
// port's boundary term and modal correction projected at each frequency. The references are
// those of substructuring_driven_wave, in the adaptive sweep's columns.
TEST_CASE("substructuring_driven_wave_adaptive", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("substructuring_driven_wave", "driven_wave_adaptive.json",
                                  "adaptive", opts);
}

TEST_CASE("substructuring_driven_wave_online", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_wave_offline.json";
  palace::test::RunRegressionCase("substructuring_driven_wave", "driven_wave_online.json",
                                  "online", opts);
}

// An inactive wave port (without its modal terms, observed through its mode) in the
// environment, with the active one in the region: the online sweep of a redesigned region
// (permittivity 2.08 -> 2.3) against a saved model. The references are a regular
// simulation, in the online run's columns. As in the other wave port cases, the ports
// select TM01 by its effective index ("Target", "Mode": 1): as the third mode, after the
// degenerate pair of TE11, it needs the eigensolver to converge both of them.
TEST_CASE("substructuring_driven_wave_inactive_online", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_wave_inactive_offline.json";
  palace::test::RunRegressionCase("substructuring_driven_wave",
                                  "driven_wave_inactive_online.json", "online_inactive",
                                  opts);
}

// Online runs on the mesh of the region alone written by the offline run (whose collar
// holds the environment's ports), against the references of the online runs on the full
// mesh.
TEST_CASE("substructuring_driven_region", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_offline.json";
  palace::test::RunRegressionCase("substructuring_driven", "driven_online_region.json",
                                  "online_region", opts);
}

// Absorbing walls crossing Γ, of which the mesh of the region holds the region's part only:
// an online run on it skips their surface fluxes, as the model records (and writes those
// in the region). The references are a regular simulation, in the online run's columns.
TEST_CASE("substructuring_driven_absorbing_region", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_offline_absorbing.json";
  palace::test::RunRegressionCase("substructuring_driven",
                                  "driven_online_absorbing_region.json",
                                  "online_absorbing_region", opts);
}

TEST_CASE("substructuring_driven_reduced_region", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_offline_adaptive.json";
  palace::test::RunRegressionCase("substructuring_driven",
                                  "driven_online_reduced_region.json",
                                  "online_reduced_region", opts);
}

TEST_CASE("substructuring_driven_wave_region", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_wave_offline.json";
  palace::test::RunRegressionCase("substructuring_driven_wave",
                                  "driven_wave_online_region.json", "online_region", opts);
}

// A region strictly inside the box (its mesh is smaller than the model's reference length)
// and a PEC sheet in the environment ending on an edge of Γ (Dirichlet DOFs of the region
// from the environment), redesigned: against a regular simulation of the redesign. The
// sheet is not cracked (the default for PEC): cracking it fails in the mesh preprocessing
// on 24 or more processes, also without substructuring.
TEST_CASE("substructuring_driven_box_region", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_offline.json";
  palace::test::RunRegressionCase("substructuring_driven_box", "driven_online_region.json",
                                  "online_region", opts);
}

#if defined(PALACE_WITH_SLEPC)

// An offline adaptive sweep of the box through a mode of its environment with the interface
// held (at 77.2 GHz), with the environment's modes held apart from its rational model:
// against the exact sweep's port values (and its region's energies, which agree with the
// exact sweep's). Without SLEPc, the sweep does not hold the modes apart.
TEST_CASE("substructuring_driven_box_adaptive_modes", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("substructuring_driven_box", "driven_adaptive_modes.json",
                                  "adaptive_modes", opts);
}

// The same, the sweep's samples of the environment held in block low-rank form: against
// the same references.
TEST_CASE("substructuring_driven_box_adaptive_modes_compressed",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.stage = "adaptive_modes_compressed";
  palace::test::RunRegressionCase("substructuring_driven_box",
                                  "driven_adaptive_modes_compressed.json", "adaptive_modes",
                                  opts);
}

// The same, the environment's modes found and saved by one run (EnvironmentModesOnly), and
// read by the sweep of another (EnvironmentModesFile), as on fewer processes than the
// shift's kept factors take: against the same references.
TEST_CASE("substructuring_driven_box_adaptive_modes_split",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.stage = "adaptive_modes_split";
  opts.setup_config = "driven_adaptive_modes_only.json";
  palace::test::RunRegressionCase("substructuring_driven_box",
                                  "driven_adaptive_modes_file.json", "adaptive_modes",
                                  opts);
}

#endif

#if defined(MFEM_USE_MUMPS)

// The box at order 3 (|Γ| = 1722, the interface system in many blocks over the process
// grid, of two rows from 4 processes), with the region's Schur complement from MUMPS,
// distributed over the grid: against a regular simulation of the redesign.
TEST_CASE("substructuring_driven_box_region_order3", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = keep_case_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_offline_order3.json";
  palace::test::RunRegressionCase("substructuring_driven_box",
                                  "driven_online_region_order3.json",
                                  "online_region_order3", opts);
}

// The exact offline sweep of substructuring_driven with the environment condensed
// hierarchically, with leaves of one process, keeping the factors over the tree to expand
// the environment's field: against the same references, but for its error indicators,
// which are checked against those of MUMPS's sweep, run first (the stored ones are of the
// restarted sweep of substructuring_driven_offline_restart).
TEST_CASE("substructuring_driven_offline_hierarchical", "[Serial][Parallel][Regression]")
{
  namespace fs = std::filesystem;
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.setup_config = "driven_offline.json";
  opts.excluded_files = {"error-indicators.csv"};
  opts.after_setup = [](const fs::path &dir)
  {
    if (palace::Mpi::Root(palace::Mpi::World()))
    {
      fs::copy_file(dir / "postpro" / "offline" / "error-indicators.csv",
                    dir / "error-indicators-mumps.csv",
                    fs::copy_options::overwrite_existing);
    }
  };
  opts.after_run = [](const fs::path &dir)
  {
    if (!palace::Mpi::Root(palace::Mpi::World()))
    {
      return;
    }
    // The values of a table, after its header.
    auto read = [](const fs::path &path)
    {
      std::ifstream f(path);
      std::string line;
      std::getline(f, line);
      std::vector<double> v;
      while (std::getline(f, line))
      {
        std::stringstream ss(line);
        for (std::string cell; std::getline(ss, cell, ',');)
        {
          v.push_back(std::stod(cell));
        }
      }
      return v;
    };
    const auto x = read(dir / "postpro" / "offline" / "error-indicators.csv"),
               y = read(dir / "error-indicators-mumps.csv");
    REQUIRE(x.size() == y.size());
    REQUIRE(!x.empty());
    double diff = 0.0, scale = 0.0;
    for (std::size_t i = 0; i < x.size(); i++)
    {
      diff = std::max(diff, std::abs(x[i] - y[i]));
      scale = std::max(scale, std::abs(y[i]));
    }
    CHECK(diff <= 1.0e-10 * scale);
  };
  palace::test::RunRegressionCase("substructuring_driven",
                                  "driven_offline_hierarchical.json", "offline", opts);
}

// substructuring_driven_adaptive with the environment condensed hierarchically, over the
// tree of a nested dissection of its partition with leaves of one process: the online run
// against the same references.
TEST_CASE("substructuring_driven_adaptive_hierarchical", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.stage = "online_adaptive_hierarchical";
  opts.setup_config = "driven_offline_adaptive_hierarchical.json";
  palace::test::RunRegressionCase("substructuring_driven", "driven_online_adaptive.json",
                                  "online_adaptive", opts);
}

// substructuring_driven_wave_online against a rational model of the environment, which
// holds the wave port, condensed hierarchically (the modal unknowns of the port in the
// root's separator), with leaves of one process: the online run against the same
// references.
TEST_CASE("substructuring_driven_wave_online_hierarchical",
          "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-22;
  opts.linear_solver_policy = force_default_solver;
  opts.paraview_fields = false;
  opts.stage = "online_hierarchical";
  opts.setup_config = "driven_wave_offline_adaptive_hierarchical.json";
  palace::test::RunRegressionCase("substructuring_driven_wave", "driven_wave_online.json",
                                  "online", opts);
}

#endif

#endif

// London flux film under two conformal AMR steps, each followed by a forced rebalance
// ("MaximumImbalance" 1.0), which marks the gathered mesh afresh from its geometry only:
// the marks of each refinement, and so the mesh, are the same for any number of processes
// from 2 on. On 1 process nothing rebalances and the refinements keep their own marks. At
// exact ties of edge lengths the marks depend on the compiler (icx rounds the lengths
// otherwise), which moves the indicator norm by 1.5e-3: it is compared at 5e-3, the rest at
// 1e-4. Omits [GPU]: adaptive cases skip GPU CI.
TEST_CASE("circular_hole_london_conformal_amr_rebalance", "[Serial][Parallel][Regression]")
{
  if (palace::Mpi::Size(palace::Mpi::World()) < 2)
  {
    SKIP("On 1 process nothing rebalances, so the refinements keep their own marks");
  }
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  auto indicator_opts = opts;
  indicator_opts.rtol = 5.0e-3;
  for (const auto *file : {"error-indicators.csv", "iteration1/error-indicators.csv",
                           "iteration2/error-indicators.csv"})
  {
    opts.custom_checks[file] = [indicator_opts](palace::Table &actual,
                                                palace::Table &reference,
                                                const std::filesystem::path &)
    { palace::test::CompareCSVFiles(actual, reference, indicator_opts); };
  }
  palace::test::RunRegressionCase("circular_hole_london",
                                  "circular_hole_conformal_amr_rebalance.json",
                                  "conformal_amr_rebalance", opts);
}

// Mixed current-flux excitation. The current-flux mutual M[1][2] is measured from a surface
// flux integral over the current port's aperture (not energy-recoverable); that quadrature
// is reduced over partitioner-split faces, so M[1][2] shifts ~1e-4 across partitions and
// ~3e-4 across toolchains (self terms stay within 1e-4). Hence rtol 5e-4.
TEST_CASE("ring_disk_mixed_current_flux", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 5.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("ring_disk", "ring_disk.json", "", opts);
}

// --- cylinder: reltol=1e-4, abstol=1e-16 for the four eigen-style cases ---

// The quality factor of every mode of a cavity with PEC walls and a uniform loss tangent
// tan δ: ε = ε'(1 - i tan δ) gives ω = ω₀ (1 - i tan δ)^(-1/2) for every mode, so that
// Q = |ω| / (2 Im{ω}) = 1 / (2 sin(atan(tan δ) / 2)). The energy balance of the
// eigenvectors gives it whatever their error, while the eigenvalues of a solve at Tol
// 1e-8 give it to 1e-8 only. The other columns are compared to the reference.
palace::test::CustomCheck
TestUniformLossTangentQ(double tan_delta, const palace::test::RegressionOptions &opts)
{
  const double q_exact = 0.5 / std::sin(0.5 * std::atan(tan_delta));
  return [q_exact, opts](palace::Table &actual, palace::Table &reference,
                         const std::filesystem::path &)
  {
    palace::test::CompareCSVFiles(actual, reference, opts);
    const palace::Column *q = nullptr;
    for (auto &c : actual)
    {
      if (c.header_text.find("Q") != std::string::npos)
      {
        q = &c;
      }
    }
    REQUIRE(q);
    REQUIRE(actual.n_rows() > 0);
    for (std::size_t r = 0; r < actual.n_rows(); ++r)
    {
      INFO("mode " << r + 1 << ": Q = " << q->data[r] << ", exact " << q_exact);
      CHECK_THAT(q->data[r], Catch::Matchers::WithinRel(q_exact, 1.0e-11));
    }
  };
}

TEST_CASE("cylinder_cavity_pec", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.linear_solver_policy = force_default_solver;
  opts.custom_checks["eig.csv"] = TestUniformLossTangentQ(4.0e-4, opts);
  palace::test::RunRegressionCase("cylinder", "cavity_pec.json", "cavity_pec", opts);
}

// The cavity of cylinder_cavity_pec without dielectric loss. The imaginary parts of its
// eigenvalues are of the order of the tolerance of the eigenvalue solve, while the reported
// Im{f}, from the energy balance of the eigenvectors, vanishes to round-off.
TEST_CASE("cylinder_cavity_lossless", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.excluded_columns.insert(opts.excluded_columns.end(), {"Im{f}", "Q"});
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  opts.custom_checks["eig.csv"] =
      [opts](palace::Table &actual, palace::Table &reference, const std::filesystem::path &)
  {
    palace::test::CompareCSVFiles(actual, reference, opts);
    const palace::Column *re = nullptr, *im = nullptr;
    for (auto &c : actual)
    {
      if (c.header_text.find("Re{f} (GHz)") != std::string::npos)
      {
        re = &c;
      }
      else if (c.header_text.find("Im{f} (GHz)") != std::string::npos)
      {
        im = &c;
      }
    }
    REQUIRE(re);
    REQUIRE(im);
    REQUIRE(actual.n_rows() > 0);
    for (std::size_t r = 0; r < actual.n_rows(); ++r)
    {
      INFO("mode " << r + 1 << ": Re{f} = " << re->data[r] << ", Im{f} = " << im->data[r]);
      CHECK(std::abs(im->data[r]) <= 1.0e-12 * re->data[r]);
    }
  };
  palace::test::RunRegressionCase("cylinder", "cavity_lossless.json", "cavity_lossless",
                                  opts);
}

TEST_CASE("cylinder_cavity_impedance", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  palace::test::RunRegressionCase("cylinder", "cavity_impedance.json", "cavity_impedance",
                                  opts);
}

// One adaptation iteration of cylinder_cavity_impedance at order 2, refining every element:
// the initial solve takes about nine Krylov cycles, so the solve of the adaptation
// iteration starts from its eigenvectors (warm start), with the tighter linear solver
// tolerance in its first cycle.
TEST_CASE("cylinder_cavity_impedance_amr", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("cylinder", "cavity_impedance_amr.json",
                                  "cavity_impedance_amr", opts);
}

// The dispersive cavity cases check nonlinear eigenfrequencies and model stored energy.
// Per-element estimator extrema remain excluded as in the nondispersive eigenmode cases.
TEST_CASE("cylinder_cavity_drude", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("cylinder", "cavity_drude.json", "cavity_drude", opts);
}

// Lorentz medium tuned to the TM010 cavity mode. Each cavity mode splits into a polariton
// branch on each side of the material pole; above a target below the pole the lowest modes
// are the lower branches, including that of TM011 next to the pole, which a polynomial seed
// or an unscaled Newton step misses. This case solves the exactly linearized pole terms,
// cylinder_cavity_lorentz_slp the same problem with the SLP nonlinear eigensolver.
TEST_CASE("cylinder_cavity_lorentz", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("cylinder", "cavity_lorentz.json", "cavity_lorentz",
                                  opts);
}

TEST_CASE("cylinder_cavity_lorentz_slp", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("cylinder", "cavity_lorentz_slp.json",
                                  "cavity_lorentz_slp", opts);
}

// Lorentz medium tuned just above the TM010 and TE111 modes, with a target well below: the
// lowest modes, with the degenerate TE111 pair, are the lower branches between the target
// and the pole. This case solves the exactly linearized pole terms.
TEST_CASE("cylinder_cavity_lorentz_detuned", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("cylinder", "cavity_lorentz_detuned.json",
                                  "cavity_lorentz_detuned", opts);
}

// The example of cylinder_cavity_lorentz with N = 8. As in the Lorentz-filled box of the
// eigenmode driver tests, every mode of a cavity filled with one material solves f² ε(f) =
// f_h² ε∞ for a mode f_h of the constant ε∞ on the same mesh, and the list of the roots for
// each of the constant modes has the multiplicity of the modes: a pair of constant modes
// gives a pair of roots. Each root must be found as often as it is in the list. The roots
// increase with f_h on each side of the resonance (2.903636 GHz). Below it, from the
// example's target of 2.8 GHz, the 8 modes end with the roots of the constant pair at
// 4.4117 GHz. From 2.95 GHz, above the zero of ε at 2.91059 + 0.01i GHz (the root for f_h
// = 0, the longitudinal modes of the material, of a large multiplicity), they end with the
// roots of that pair above the resonance, at 4.4197 GHz, the pair one of which the
// nonlinear eigensolver missed in the review. The pairs of this mesh are not exactly
// degenerate (split by 1.2e-7 of their frequency with the constant material), but the roots
// of a pair are closer than the tolerance of the solves. The case uses the default
// eigensolver of the build, as the other regression cases do: these run with as many
// processes as the machine has cores, and ARPACK needs more unknowns on every process than
// it has basis vectors. The eigenmode driver tests compare both eigensolvers.
TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "cylinder_cavity_lorentz_pairs: both modes of each pair",
                 "[Serial][Parallel][Regression]")
{
  namespace fs = std::filesystem;
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "regression" / "input" / "cylinder";
  auto example =
      palace::IoData::ParseAndValidate((dir / "cavity_lorentz.json").string().c_str());
  example["Model"]["Mesh"] = (dir / example["Model"]["Mesh"].get<std::string>()).string();
  example["Problem"]["Verbose"] = 0;
  const auto &permittivity = example["Domains"]["Materials"][0]["Permittivity"];
  const auto &term = permittivity["Terms"][0];
  REQUIRE(term["Type"] == "Lorentz");
  const double e_inf = permittivity["HighFrequencyLimit"],
               d_eps = term["DeltaPermittivity"], f_res = term["ResonanceFrequency"],
               gamma = term["DampingFrequency"];
  // Distinct roots are 5e-5 of their frequency apart or more, the roots of a pair within
  // 1e-7, and the modes are found to 2e-7 (with the tolerances of the example).
  constexpr double rtol = 1.0e-6;
  constexpr std::size_t n = 8, n_constant = 12;
  const std::complex<double> i(0.0, 1.0);
  // The roots of f² (ε∞ D(f) + Δε f₀²) = f_h² ε∞ D(f), D(f) = f₀² − f² + i γ f, above the
  // target, from the companion matrix of the monic quartic.
  auto Roots = [&](std::complex<double> f_h, double target)
  {
    const double h2 = std::norm(f_h) * e_inf;  // f_h is real for a lossless cavity
    Eigen::Matrix4cd companion = Eigen::Matrix4cd::Zero();
    companion(0, 0) = i * gamma;
    companion(0, 1) = (e_inf * f_res * f_res + d_eps * f_res * f_res + h2) / e_inf;
    companion(0, 2) = -i * gamma * h2 / e_inf;
    companion(0, 3) = -h2 * f_res * f_res / e_inf;
    companion(1, 0) = companion(2, 1) = companion(3, 2) = 1.0;
    const Eigen::ComplexEigenSolver<Eigen::Matrix4cd> solver(companion);
    REQUIRE(solver.info() == Eigen::Success);
    std::vector<std::complex<double>> roots;
    std::ranges::copy_if(solver.eigenvalues(), std::back_inserter(roots),
                         [target](auto f) { return f.real() >= target; });
    return roots;
  };
  // The eigenfrequencies in eig.csv, in the order of the output (nearest the target first).
  auto Solve = [this](nlohmann::json config, const std::string &name)
  {
    MPI_Comm comm = palace::Mpi::World();
    const auto output = temp_dir / name;
    config["Problem"]["Output"] = output.string();
    palace::IoData iodata(config, false);
    palace::MakeOutputFolder(iodata, comm);
    palace::BlockTimer::Reset();
    palace::Run(iodata, comm, palace::utils::ConfigureOmp());
    palace::Mpi::Barrier(comm);
    palace::TableWithCSVFile eig((output / "eig.csv").string(), true);
    std::vector<std::complex<double>> f;
    for (std::size_t k = 0; k < eig.table[1].data.size(); k++)
    {
      f.emplace_back(eig.table[1].data[k], eig.table[2].data[k]);
    }
    return f;
  };
  auto by_frequency = [](auto a, auto b) { return a.real() < b.real(); };
  auto close = [](auto a, auto b) { return std::abs(a - b) <= rtol * std::abs(b); };

  auto config = example;
  config["Solver"]["Eigenmode"]["N"] = n_constant;
  config["Solver"]["Eigenmode"]["Target"] = 1.0;
  config["Domains"]["Materials"][0]["Permittivity"] = e_inf;
  const auto constant = Solve(config, "constant");
  REQUIRE(constant.size() >= n_constant);
  for (const double target : {example["Solver"]["Eigenmode"]["Target"].get<double>(), 2.95})
  {
    CAPTURE(target);
    std::vector<std::complex<double>> expected;
    for (std::size_t h = 0; h < n_constant; h++)
    {
      std::ranges::copy(Roots(constant[h], target), std::back_inserter(expected));
    }
    std::ranges::sort(expected, by_frequency);
    REQUIRE(expected.size() > n);
    // The roots of the higher constant modes are higher, and the n modes end with a
    // complete pair.
    REQUIRE(std::ranges::min(Roots(constant[n_constant - 1], target), by_frequency).real() >
            expected[n].real());
    REQUIRE(!close(expected[n], expected[n - 1]));
    config = example;
    config["Solver"]["Eigenmode"]["N"] = n;
    config["Solver"]["Eigenmode"]["Target"] = target;
    const auto lorentz = Solve(config, "lorentz-" + std::to_string(target));
    REQUIRE(lorentz.size() >= n);
    std::vector<std::complex<double>> found(lorentz.begin(), lorentz.begin() + n);
    std::ranges::sort(found, by_frequency);
    for (std::size_t k = 0; k < n; k++)
    {
      auto copies = [&](const auto &list)
      {
        return std::ranges::count_if(list, [&](auto f) { return close(f, expected[k]); });
      };
      CAPTURE(k, found[k], expected[k]);
      CHECK(close(found[k], expected[k]));
      CHECK(copies(found) == copies(std::span(expected).first(n)));
    }
  }
}

// The SLEPc NEP (SLP) shell receives device arrays on a GPU. The impedance boundary adds
// damping, so this covers the full (K, C, M) path of the NEP solver. Without SLEPc,
// Palace replaces SLP with Hybrid, which the SLP references do not check.
TEST_CASE("cylinder_cavity_impedance_conductivity_slp",
          "[Serial][Parallel][GPU][Regression]")
{
#if !defined(PALACE_WITH_SLEPC)
  SKIP("SLP requires SLEPc");
#endif
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("cylinder", "cavity_impedance_conductivity_slp.json",
                                  "cavity_impedance_conductivity_slp", opts);
}
TEST_CASE("cylinder_waveguide", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  palace::test::RunRegressionCase("cylinder", "waveguide.json", "waveguide", opts);
}

TEST_CASE("cylinder_floquet", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  palace::test::RunRegressionCase("cylinder", "floquet.json", "floquet", opts);
}

// Looser rtol than the cylinder eigen cases above (partition-sensitive).
TEST_CASE("cylinder_driven_wave", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  palace::test::RunRegressionCase("cylinder", "driven_wave.json", "driven_wave", opts);
}

// Drives the TM01 port mode (Mode 3) of a lossless PEC-shorted circular waveguide.
// TM01 carries a longitudinal field (E_n != 0 on the port face), so a correct wave
// port must still reflect all incident power: |S11| = 1. TestWavePortLossless asserts
// Sum_i |S_i1|^2 = 1 directly. The dominant TE11 mode (Mode 1, E_n = 0) is a separate
// case (cylinder_driven_wave).
TEST_CASE("cylinder_driven_wave_tm", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.custom_checks["port-S.csv"] = TestWavePortLossless(1.0e-3);
  palace::test::RunRegressionCase("cylinder", "driven_wave_tm.json", "driven_wave_tm",
                                  opts);
}

// TM01 (E_n != 0) driven through a uniaxial-anisotropic mu (mu_t != mu_z); mu_x = mu_y
// keeps TM01 clean so the anisotropic mu^-1 path must still give Sum_i |S_i1|^2 = 1, and
// the port mode has the propagation constant of mu_t (about 90.2 1/m), for which the
// short at the far end gives S11 = -exp(-2 i kn L): here within 4e-3 (0.2 degrees), and
// within 8e-2 with the propagation constant of 75.2 1/m of the unrotated mu^-1, so that
// 1e-2 tells them apart. The rectangular_guide cases cover a mu anisotropic in the plane
// of the port.
TEST_CASE("cylinder_driven_wave_tm_aniso", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.custom_checks["port-S.csv"] =
      TestWavePortShortedGuideTM01(2.08, 1.5, 2.74e-2, 5.48e-2, 1.0e-2);
  palace::test::RunRegressionCase("cylinder", "driven_wave_tm_aniso.json",
                                  "driven_wave_tm_aniso", opts);
}

// A uniform PEC guide, W x H x L = 1 x 0.4 x 1 m, at 0.5 GHz, between two wave ports, with
// μ = diag(μx, μy, μz) = diag(2, 3, 1): the port mode with E along y has kₙ² = μx (k² -
// (π/W)²/μz), the propagation constant of μy without the rotation of μ⁻¹ in the plane of
// the port, and with the rotated μ⁻¹ of the port boundary condition and of the n×H of the
// mode, S₂₁ = exp(−ikₙL) (here within 6e-3) and |S₁₁| is small (−67 dB here). The mode
// with E along x, selected with its target, has kₙ² = μy (k² - (π/H)²/μz). With μ rotated
// by 30 degrees in the plane of the ports, the modes have no closed form, and |S₁₁| (−71 dB
// here) and |S₁₁|² + |S₂₁|² = 1 are checked.
TEST_CASE("rectangular_guide_driven_aniso_te10", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.custom_checks["port-S.csv"] = TestWavePortMatchedGuide(
      [](double k) { return std::sqrt(2.0 * (k * k - std::pow(std::numbers::pi, 2))); },
      1.0, -50.0, 1.5e-2);
  palace::test::RunRegressionCase("rectangular_guide", "driven_aniso_te10.json",
                                  "aniso_te10", opts);
}

TEST_CASE("rectangular_guide_driven_aniso_te01", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.custom_checks["port-S.csv"] = TestWavePortMatchedGuide(
      [](double k)
      { return std::sqrt(3.0 * (k * k - std::pow(std::numbers::pi / 0.4, 2))); }, 1.0,
      -50.0, 1.5e-2);
  palace::test::RunRegressionCase("rectangular_guide", "driven_aniso_te01.json",
                                  "aniso_te01", opts);
}

TEST_CASE("rectangular_guide_driven_aniso_rotated", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.custom_checks["port-S.csv"] = TestWavePortMatchedGuide({}, 1.0, -50.0, 0.0);
  palace::test::RunRegressionCase("rectangular_guide", "driven_aniso_rotated.json",
                                  "aniso_rotated", opts);
}

// A uniform guide, W x H x L = 1 x 0.5 x 2 m, between PEC plates y = 0 and y = H, with
// absorbing sides x = 0 and x = W of second order, between two wave ports, at 0.4 to 0.6
// GHz: the port mode is that of test::ExactAbsorbingParallelPlateKn, and with the term of
// the second-order condition along the edges of the ports on the sides, which the
// absorbing faces beyond the ports give the port boundary condition, S₂₁ = exp(−ikₙL)
// (here within 4e-3) and |S₁₁| is small (−79 dB or less here, against −30 dB or more
// without the edge term).
TEST_CASE("rectangular_guide_driven_absorbing_edges", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.custom_checks["port-S.csv"] = TestWavePortMatchedGuide(
      [](double k)
      { return palace::test::ExactAbsorbingParallelPlateKn(1.0, 0.5, k, 0, 2); }, 2.0,
      -70.0, 1.0e-2, false);
  palace::test::RunRegressionCase("rectangular_guide", "driven_absorbing_edges.json",
                                  "absorbing_edges", opts);
}

// The guide of rectangular_guide_driven_absorbing_edges at 0.5 GHz, with the m = 1 mode of
// Hₓ = 0 at its ports, whose curl normal to the absorbing sides vanishes: it has the kₙ of
// the first-order condition (test::ExactAbsorbingParallelPlateKn), and the two parts of the
// term of the second-order condition along the edges of the ports, from ∇ₜEₙ and ikₙEₜ,
// cancel (without the first, |S₁₁| is −49 dB instead of −98 dB).
TEST_CASE("rectangular_guide_driven_absorbing_edges_m1",
          "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.custom_checks["port-S.csv"] = TestWavePortMatchedGuide(
      [](double k)
      { return palace::test::ExactAbsorbingParallelPlateKn(1.0, 0.5, k, 1, 1); }, 2.0,
      -70.0, 1.0e-2, false);
  palace::test::RunRegressionCase("rectangular_guide", "driven_absorbing_edges_m1.json",
                                  "absorbing_edges_m1", opts);
}

// The cross-section z = 0 of the guide of rectangular_guide_driven_aniso_te10, extracted
// from the 3D mesh: with μ of principal values (2, 1.5, 1) rotated by 30 degrees about y,
// tilted from the normal of the cross-section, the mode with E along y, a principal axis,
// has kₙ² = μxx (k² - (μ⁻¹)zz (π/W)²), with the inverse of the in-plane block of μ and the
// normal part of μ⁻¹ (the mode is 0.37% off with the normal part of μ inverted instead,
// see RotateMaterialDefinitions). With absorbing sides x = 0 and x = W of second order
// instead, the fundamental mode is that of test::ExactAbsorbingParallelPlateKn. The
// BoundaryMode cases ask for the mode they check only: the modes odd about x = W/2, such as
// the one with E along y varying twice along x, are orthogonal to the start vector of the
// eigenvalue solver, so that it finds them through roundoff only, and their index is not
// reliable (#1172).
TEST_CASE("rectangular_guide_boundarymode_tilted", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.paraview_fields = false;
  const double c = std::cos(std::numbers::pi / 6.0), s = std::sin(std::numbers::pi / 6.0);
  const double mu_xx = 2.0 * c * c + s * s, muinv_zz = 0.5 * s * s + c * c;
  opts.custom_checks["mode-kn.csv"] = TestBoundaryModeKn(
      0.5,
      {[=](double k) -> std::complex<double>
       { return std::sqrt(mu_xx * (k * k - muinv_zz * std::pow(std::numbers::pi, 2))); }},
      1.0e-6);
  palace::test::RunRegressionCase("rectangular_guide", "boundarymode_tilted.json", "tilted",
                                  opts);
}

TEST_CASE("rectangular_guide_boundarymode_absorbing", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.paraview_fields = false;
  opts.custom_checks["mode-kn.csv"] = TestBoundaryModeKn(
      0.5,
      {[](double k)
       { return palace::test::ExactAbsorbingParallelPlateKn(1.0, 0.4, k, 0, 2); }},
      1.0e-6);
  palace::test::RunRegressionCase("rectangular_guide", "boundarymode_absorbing.json",
                                  "absorbing", opts);
}

// The cross-section of rectangular_guide_boundarymode_absorbing with "WavePortPEC" on its
// sides x = 0 and x = W, over an impedance boundary and a second-order absorbing boundary,
// which it overrides: the PEC rectangle, with the TE10 mode. The PEC list repeats an
// attribute, which is one boundary condition.
TEST_CASE("rectangular_guide_boundarymode_waveportpec",
          "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.paraview_fields = false;
  opts.custom_checks["mode-kn.csv"] =
      TestBoundaryModeKn(0.5,
                         {[](double k) -> std::complex<double>
                          { return std::sqrt(k * k - std::pow(std::numbers::pi, 2)); }},
                         1.0e-6);
  palace::test::RunRegressionCase("rectangular_guide", "boundarymode_waveportpec.json",
                                  "waveportpec", opts);
}

// The cross-section of the rectangular_guide_boundarymode cases, PEC all around and filled
// with vacuum, at 0.1 GHz, below the cutoff c₀ / 2W ≈ 0.15 GHz of TE10:
// kₙ = −i √((π/W)² − k²), the root which decays along the guide. The error of a mode is
// estimated only when it is propagating, so that the solve computes no error indicator and
// writes no error-indicators.csv. The target is the automatic one, not n_eff = 1, where the
// shift cancels the vacuum mass term of the transverse block: SuperLU_DIST does not factor
// the system with its curl-curl block accurately, and finds a spurious mode.
TEST_CASE("rectangular_guide_boundarymode_cutoff", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.paraview_fields = false;
  opts.custom_checks["mode-kn.csv"] = TestBoundaryModeKn(
      0.1,
      {[](double k) -> std::complex<double>
       { return {0.0, -std::sqrt(std::pow(std::numbers::pi, 2) - k * k)}; }},
      1.0e-6);
  palace::test::RunRegressionCase("rectangular_guide", "boundarymode_cutoff.json", "cutoff",
                                  opts);
}

// TM01 (E_n != 0) swept just above cutoff (~2.9 GHz): small k_n stresses the
// modal-correction conditioning while the port propagates, so Sum_i |S_i1|^2 = 1 must hold
// across the sweep.
TEST_CASE("cylinder_driven_wave_tm_cutoff", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.custom_checks["port-S.csv"] = TestWavePortLossless(1.0e-3);
  palace::test::RunRegressionCase("cylinder", "driven_wave_tm_cutoff.json",
                                  "driven_wave_tm_cutoff", opts);
}

// TE11 (Mode 1) of the circular guide is a degenerate pair, and the field at a point off
// the axis shows which polarization each port mode solve selected: in this homogeneous
// guide it must be the same at every frequency. Which one it is depends on the partition of
// the mesh, so the probed fields are not compared with the reference. S11 and the energies
// do not depend on the polarization; |S11| is round-off around 0 dB.
TEST_CASE("cylinder_driven_wave_te11_sweep", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean", "(dB)"};
  opts.custom_checks["probe-E.csv"] = TestProbePolarization(1.0e-4);
  opts.excluded_files = {"probe-B.csv"};
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("cylinder", "driven_wave_te11_sweep.json",
                                  "driven_wave_te11_sweep", opts);
}

// TM01 port of the guide filled with a lossless Lorentz medium, whose Re ε exceeds the
// high-frequency value by 50%. The reference S-parameters are from the constant
// permittivity ε(ω) solved at each frequency. TE21 propagates below TM01 above 3.02 GHz.
// Both modes reflect all the power, so |S11| is round-off around 0 dB and the phase is
// compared. Stored energy and frequency-aware error indicators use dispersive references.
TEST_CASE("cylinder_driven_wave_tm_dispersive", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"(dB)"};
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("cylinder", "driven_wave_tm_dispersive.json",
                                  "driven_wave_tm_dispersive", opts);
}

// The Lorentz-filled guide of cylinder_driven_wave_tm_dispersive ending in a second-order
// absorbing boundary, which uses ε(ω) of the medium next to it and reflects -39 to -48 dB
// of TE11 (Mode 1). The second-order term needs a mode with a tangential curl on the end:
// TM01 has none. The reference S-parameters are from the constant permittivity ε(ω) solved
// at each frequency; the adaptive case checks the reduced model's factored terms.
// As in cylinder_driven_wave, the per-element error indicator extrema and mean are not
// compared. TE11 is a degenerate pair. Its mode solve starts from the same fixed vector at
// every frequency and returns the same polarization at each, on 1 and on 2 processes alike
// (the fields at two probes agree to a relative 1e-9). S, the energies, and the indicator
// Norm do not depend on the polarization.
TEST_CASE("cylinder_driven_wave_absorbing", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("cylinder", "driven_wave_absorbing.json",
                                  "driven_wave_absorbing", opts);
}

// The error indicator is the RMS over the greedy samples, which depend on the TE11
// polarization and so on the number of processes: it has no unique reference value. The
// medium is homogeneous, the recovered fluxes are L2 projections of εE and B/μ, and the
// lossless Lorentz medium has W >= ε > 0. The squared indicators then sum to at most
// (|ε|²/W ||E||² + ||B||²/μ) / (4 E_t) <= 1 for each sample, with the time-averaged
// stored energy E_t = (W ||E||² + ||B||²/μ) / 4.
TEST_CASE("cylinder_driven_wave_absorbing_adaptive", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-16;
  opts.custom_checks["error-indicators.csv"] = TestErrorIndicatorBounds(1.0, true);
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("cylinder", "driven_wave_absorbing_adaptive.json",
                                  "driven_wave_absorbing_adaptive", opts);
}

// TE11 mode of the lossless PEC-shorted circular waveguide swept from below its cutoff
// (about 2.23 GHz) to above it: below cutoff, the propagation constant of the lossless port
// mode is imaginary, and the wave port must take the root which decays away from the port,
// independently of the sign of the roundoff in kₙ², for |S11| = exp(2 Im{kₙ} L) < 1.
TEST_CASE("cylinder_driven_wave_cutoff", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.custom_checks["port-S.csv"] =
      TestWavePortShortedGuide({2.08, 2.74e-2}, 5.48e-2, 5.0e-2, 1.0e-3);
  palace::test::RunRegressionCase("cylinder", "driven_wave_cutoff.json",
                                  "driven_wave_cutoff", opts);
}

// Adaptive (PROM) counterpart of cylinder_driven_wave_tm: the same non-TEM TM01 mode swept
// 3.1-3.6 GHz, exercising the wave-port modal correction W on the reduced operator.
// TestWavePortLossless asserts Sum_i |S_i1|^2 = 1 (reference-free); partition-dependent
// error-indicators.csv / domain-E.csv are kept for the file-set check but not diffed.
TEST_CASE("cylinder_driven_wave_tm_adaptive", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.excluded_files = {"domain-E.csv", "error-indicators.csv"};
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  opts.custom_checks["port-S.csv"] = TestWavePortLossless(1.0e-3);
  palace::test::RunRegressionCase("cylinder", "driven_wave_tm_adaptive.json",
                                  "driven_wave_tm_adaptive", opts);
}

// Rectangular waveguide terminated by a first- or second-order absorbing boundary;
// |S11| is checked against its closed form (TestAbsorbingReflection), the other outputs
// against the reference.
TEST_CASE("waveguide_absorbing_order1", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.custom_checks["port-S.csv"] = TestAbsorbingReflection(1, 1.0e-3);
  palace::test::RunRegressionCase("waveguide_absorbing", "waveguide_absorbing_order1.json",
                                  "order1", opts);
}

TEST_CASE("waveguide_absorbing_order2", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.custom_checks["port-S.csv"] = TestAbsorbingReflection(2, 1.0e-3);
  palace::test::RunRegressionCase("waveguide_absorbing", "waveguide_absorbing_order2.json",
                                  "order2", opts);
}

// Circuit synthesis of the shorted guide of cylinder_driven_wave_tm_adaptive with a lossy
// fill. The TM01 port mode (E_n != 0, so the modal correction W is folded into the
// synthesized circuit) is lossy, and the synthesized port load must carry its attenuation
// Im{k_n}: the coupled round-trip reconstructs S11 from the synthesized pencil to ~1e-8 of
// the live field-derived port-S, which a fit of Re{k_n} only misses by up to 8e-3. Reduced
// to the port, with its complex Y_ref removed, the pencil reproduces S11 to 2.3e-9, and to
// 1.8e-2 with Re{Y_ref} only. The synthesized eigenvalue estimates are not converged HDM
// eigenpairs here, so they are presence-checked only, without a stored reference.
TEST_CASE("cylinder_driven_wave_tm_lossy_synth", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.skip_rowcount = true;
  opts.min_rows = 1;
  opts.excluded_columns = {"Error (Bkwd.)", "Error (Abs.)", "Maximum", "Minimum", "Mean"};
  opts.unstored_files = {"rom-Linv",
                         "rom-Rinv",
                         "rom-C-",
                         "rom-portload-",
                         "rom-orthogonalization-matrix-R",
                         "rom-coupled-S",
                         "rom-coupled-G",
                         "rom-coupled-H",
                         "rom-eigenvalues",
                         "rom-eigenvectors"};
  opts.required_unstored_files = {"rom-eigenvalues.csv", "rom-eigenvectors-re.csv",
                                  "rom-eigenvectors-im.csv"};
  opts.excluded_files = {"error-indicators.csv", "domain-E.csv"};
  opts.custom_checks["rom-port-reference.csv"] = ComparePortReferences(1.0e-5);
  opts.custom_checks["port-S.csv"] = [round_trip = TestWavePortCoupledRoundTrip(1.0e-6),
                                      deembed = TestWavePortSRoundTrip(1.0e-7),
                                      compare_s = ComparePortSParameters(1.0e-4, 1.0e-7)](
                                         palace::Table &actual, palace::Table &reference,
                                         const std::filesystem::path &actual_path)
  {
    round_trip(actual, reference, actual_path);
    deembed(actual, reference, actual_path);
    compare_s(actual, reference, actual_path);
  };
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("cylinder", "driven_wave_tm_lossy_synth.json",
                                  "driven_wave_tm_lossy_synth", opts);
}

// Floquet periodic cells terminated by a second-order absorbing boundary: |S11| of the
// Floquet port (TestFloquetAbsorbingReflection) and the eigenfrequencies of a Floquet
// periodic guide (TestFloquetAbsorbingEigen) are checked against their closed forms, the
// other outputs against the reference.
TEST_CASE("floquet_absorbing_adaptive", "[Serial][Parallel][GPU][Regression]")
{
  // Frequency dependent Floquet wave vector (fixed angle of incidence) and adaptive
  // frequency sweep. The error indicators depend on the adaptive samples.
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.excluded_files = {"error-indicators.csv"};
  opts.paraview_fields = false;
  opts.custom_checks["port-floquet-S.csv"] = TestFloquetAbsorbingReflection(3.0, 1.0e-4);
  palace::test::RunRegressionCase("floquet_absorbing", "floquet_absorbing_adaptive.json",
                                  "adaptive", opts);
}

TEST_CASE("floquet_absorbing_scatterer_adaptive", "[Serial][Parallel][GPU][Regression]")
{
  // Adaptive frequency sweep with a Floquet wave vector which does not depend on frequency
  // and a dielectric scatterer. The domain Floquet terms make the stiffness matrix
  // Hermitian, and the scatterer makes the periodic field vary in the cell, so that the
  // reduced-order model only converges with the stiffness matrix projected as a
  // nonsymmetric matrix. The higher Floquet orders decay before they reach the absorbing
  // boundary, so this case does not test the mixed boundary curl terms of the second-order
  // condition: floquet_absorbing_eigen does. The noise-level TM response is not compared,
  // and the error indicators depend on the adaptive samples.
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean", "TM]"};
  opts.excluded_files = {"error-indicators.csv"};
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("floquet_absorbing",
                                  "floquet_absorbing_scatterer_adaptive.json",
                                  "scatterer_adaptive", opts);
}

TEST_CASE("floquet_absorbing_eigen", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean", "Error (Bkwd.)", "Error (Abs.)"};
  opts.paraview_fields = false;
  opts.custom_checks["eig.csv"] = TestFloquetAbsorbingEigen(1.0e-4);
  palace::test::RunRegressionCase("floquet_absorbing", "floquet_absorbing_eigen.json",
                                  "eigen", opts);
}

// Eigenmode counterpart of iris_filter_driven_wave_synth. Both wave ports of this two-port
// iris-coupled slab-loaded guide carry the hybrid/LSM mode (Mode 3), so the modal
// correction W is rank>=2 and enters the nonlinear eigensolver on the LHS. Dropping or
// breaking W shifts the cavity resonance Q (Re{f} ~ 6.690 GHz, Q ~ 22), so the diffed
// eig.csv is the W-sensitivity guard.
TEST_CASE("iris_filter_wave_eigen", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("iris_filter", "wave_eigen.json", "wave_eigen", opts);
}

// Circuit synthesis of the two-port iris-coupled slab-loaded guide (hybrid/LSM port, W
// rank>=2). The inductive irises make the cavity a strongly-coupled |S21| resonance, so the
// greedy real-frequency samples capture the pole and the synthesized root reproduces the
// eigenmode Re{f} (6.690 GHz) AND Q (~22.4) across partitions, asserted by
// TestRomEigenvalueMatchesEigenmode. The common-pole AAA + signed-residue fit resolves the
// pole as a converged HDM eigenpair (backward error ~1e-9), so Q is partition-stable
// (np=1,2,4,8 all give Q=22.40); swept S and the pencil matrices are partition-dependent
// and presence-checked only.
TEST_CASE("iris_filter_driven_wave_synth", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-11;
  opts.skip_rowcount = true;
  opts.min_rows = 1;
  opts.excluded_columns = {"Error (Bkwd.)", "Error (Abs.)", "Maximum", "Minimum", "Mean"};
  // Multi-MB partition-dependent pencil matrices consumed by no check here (their export is
  // exercised by the adapter round-trip); not stored rather than kept as dead weight.
  opts.unstored_files = {"rom-Linv",
                         "rom-Rinv",
                         "rom-C-",
                         "rom-portload-",
                         "rom-orthogonalization-matrix-R",
                         "rom-coupled-S",
                         "rom-coupled-G",
                         "rom-coupled-H"};
  // The error-estimator extrema drift with the partition/BLAS near the pole, so they are
  // presence-only here.
  opts.excluded_files = {"rom-eigenvectors", "error-indicators.csv"};
  // Y_ref agrees to 6e-7 between 1 and 16 processes; 1e-4 leaves room for its
  // modal-correction fit (residual ~2e-6) on other backends.
  opts.custom_checks["rom-port-reference.csv"] = ComparePortReferences(1.0e-4);
  // Near the iris resonance both S paths wobble with partition/backend by up to ~1.3e-4;
  // 1e-3 clears that while still catching the dB-scale shift a regressed W would produce.
  opts.custom_checks["port-S.csv"] = TestWavePortCoupledRoundTrip(1.0e-3);
  opts.custom_checks["rom-eigenvalues.csv"] =
      CompareRomEigenvalues(/*bkwd_max=*/1.0e-6, /*rtol_re=*/1.0e-3, /*rtol_im=*/5.0e-3,
                            /*atol_im=*/1.0e-4, /*rtol_q=*/5.0e-3);
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("iris_filter", "driven_wave_synth.json",
                                  "driven_wave_synth", opts);
}

// Floquet-port dielectric grating: structure + Floquet S-parameter magnitudes
// (phase, evanescent-NaN and negligible entries skipped). Tolerances from the
// driven_wave block.
TEST_CASE("dielectric_grating_uniform", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  opts.custom_checks["port-floquet-S.csv"] = TestFloquetSParams(opts.rtol, opts.atol);
  palace::test::RunRegressionCase("dielectric_grating", "dielectric_grating_uniform.json",
                                  "uniform", opts);
}

// At normal incidence, the 8 cm vacuum gap should transmit with phase exp(-ikL),
// no reflection or polarization leakage, and conserved power. The reference CSV
// defines the output layout; the expected amplitudes come from the analytic solution.
TEST_CASE("floquet_vacuum_phase", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.paraview_fields = false;
  opts.unstored_files = {"domain-E.csv", "error-indicators.csv"};
  opts.custom_checks["port-floquet-S.csv"] =
      [](palace::Table &actual, palace::Table &, const std::filesystem::path &)
  {
    CHECK(actual.n_rows() == 1);
    CHECK(actual.n_complete_rows() == 1);
    if (actual.n_rows() != 1 || actual.n_complete_rows() != 1)
    {
      return;
    }
    CHECK_THAT(actual[0].data[0], Catch::Matchers::WithinAbs(2.0, 1.0e-12));
    // Positive-time phasors propagate as exp(-ikL); the port separation is 8 cm.
    const auto transmission =
        std::polar(1.0, -2.0 * std::numbers::pi * 2.0e9 * 0.08 / 299792458.0);
    int channels = 0;
    double power = 0.0;
    for (std::size_t c = 1; c + 1 < actual.n_cols(); c += 2)
    {
      const auto &header = actual[c].header_text;
      INFO("Floquet channel: " << header);
      const double magnitude = std::pow(10.0, actual[c].data[0] / 20.0);
      const double phase = actual[c + 1].data[0] * std::numbers::pi / 180.0;
      const auto amplitude = std::polar(magnitude, phase);
      const auto expected =
          header == "|S[P2(0;0)TE][1]| (dB)" ? transmission : std::complex<double>{};
      CHECK(std::abs(amplitude - expected) < 2.0e-8);
      power += std::norm(amplitude);
      ++channels;
    }
    CHECK(channels == 4);
    CHECK_THAT(power, Catch::Matchers::WithinAbs(1.0, 1.0e-8));
  };
  palace::test::RunRegressionCase("dielectric_grating", "vacuum.json", "vacuum", opts);
}

// The cell of dielectric_grating_uniform with a PML extruded along the normal of its top
// (1 cm in 4 layers, with the periodic boundaries through the layer) in place of the second
// Floquet port. The specular reflection is that of the second Floquet port to 0.07 dB, and
// that of a meshed slab of the same elements to 1e-9 dB.
TEST_CASE("dielectric_grating_pml", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  opts.custom_checks["port-floquet-S.csv"] =
      TestFloquetSParams(opts.rtol, opts.atol, false, /*lossless=*/false);
  palace::test::RunRegressionCase("dielectric_grating", "dielectric_grating_pml.json",
                                  "pml", opts);
}

// Adaptive (PROM) counterpart of dielectric_grating_uniform, which assembles the Floquet
// DtN correction at every greedy sample. As in the other adaptive cases, the outputs other
// than the S-parameters are structural smoke checks.
TEST_CASE("dielectric_grating_adaptive", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = std::numeric_limits<double>::infinity();
  opts.atol = std::numeric_limits<double>::infinity();
  opts.paraview_fields = false;
  opts.custom_checks["port-floquet-S.csv"] = TestFloquetSParams(1.0e-3, 1.0e-4, true);
  palace::test::RunRegressionCase("dielectric_grating", "dielectric_grating_adaptive.json",
                                  "adaptive", opts);
}

// Mixed Floquet + lumped/wave port S-parameter tests: all port families share the unit
// time-averaged incident power normalization, so cross-type S needs no bridge factor. Use
// custom checks to verify power balance (sum |S|^2 = 1 for the lossless structure). Floquet
// NaN and negligible entries handled as in dielectric_grating.
TEST_CASE("floquet_lumped", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.paraview_fields = false;
  opts.custom_checks["port-floquet-S.csv"] = TestFloquetSParams(opts.rtol, opts.atol);
  palace::test::RunRegressionCase("floquet_lumped", "floquet_lumped.json", "floquet_lumped",
                                  opts);
}

// The wave port has an offset, so that the couplings between the ports carry its
// de-embedding factor, which both must include once (TestFloquetWaveReciprocity).
TEST_CASE("floquet_wave", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.paraview_fields = false;
  opts.custom_checks["port-floquet-S.csv"] =
      [floquet = TestFloquetSParams(opts.rtol, opts.atol),
       reciprocity = TestFloquetWaveReciprocity("S[2][1]", "S[P1(0;0)TE][2]", 1.0e-6)](
          palace::Table &actual, palace::Table &reference,
          const std::filesystem::path &actual_path)
  {
    floquet(actual, reference, actual_path);
    reciprocity(actual, reference, actual_path);
  };
  palace::test::RunRegressionCase("floquet_wave", "floquet_wave.json", "floquet_wave",
                                  opts);
}

// --- PML: perfectly matched layer absorbing regions. ---
//
// Rectangular waveguide (TE10 at 3 GHz, |S11| = -18 dB with a second-order ABC) terminated
// by a static PML on +z. The PML terms are evaluated at the quadrature points (per element,
// per rank), so the reflection is partition independent to solver tolerance; the absolute
// tolerance of 1e-4 on |S11| ~ 7e-4 (-63 dB) catches a PML regressing to a partially
// reflecting layer, while the max_db threshold is reference free.
void RunPMLDrivenCase(std::string_view case_dir, const std::string &config,
                      const std::string &s_file, double max_db)
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.excluded_files = {"error-indicators.csv"};
  opts.paraview_fields = false;
  opts.custom_checks[s_file] = TestPMLReflection(max_db, /*atol=*/1.0e-4);
  palace::test::RunRegressionCase(case_dir, config + ".json", config, opts);
}

TEST_CASE("pml_waveguide", "[Serial][Parallel][GPU][Regression]")
{
  RunPMLDrivenCase("pml_waveguide", "waveguide_pml", "port-S.csv", -55.0);
}

// The guide of waveguide_absorbing terminated by a PML extruded along the normal of its end
// (10 mm in 4 layers), in place of the absorbing boundary, with the PEC walls extending
// through the layer. |S11| is -58 to -84 dB from 8 to 14 GHz, against -13 to -43 dB for
// the second-order absorbing boundary, and the same as for the meshed slab of the same
// elements.
TEST_CASE("waveguide_absorbing_pml", "[Serial][Parallel][GPU][Regression]")
{
  RunPMLDrivenCase("waveguide_absorbing", "waveguide_absorbing_pml", "port-S.csv", -55.0);
}

// E-plane bifurcation with arms of different lengths, each terminated by its own block of
// PML regions (one static, one frequency-dependent with a real stretch and a complex
// frequency shift). The complex S11 (|S11| ~ -19 dB, the
// reflection of the bifurcation) is diffed against the reference, and against the
// PML-independent values of the same bifurcation with arms of equal lengths terminated by a
// single PML block (separate mesh). The atol of 4e-3 covers the discretization differences
// of the two meshes (~1.5e-3), while a poorly absorbing PML (reflection target 1e-2 in the
// shorter arm) is off by 1e-2 to 2e-2.
palace::test::CustomCheck TestPMLBifurcation(double atol_ref, double atol_pml)
{
  // (f (GHz), |S11| (dB), arg(S11) (deg.)) with arms of equal lengths.
  constexpr std::array<std::array<double, 3>, 3> pml_independent = {
      {{2.0, -18.964354921, -130.742504370},
       {2.4, -18.947565085, 100.122345236},
       {2.8, -18.939765133, -15.454213064}}};
  return [=](palace::Table &actual, palace::Table &reference, const std::filesystem::path &)
  {
    auto col = [](palace::Table &t, const std::string &key)
    {
      for (std::size_t c = 0; c < t.n_cols(); ++c)
      {
        if (t[c].header_text.find(key) != std::string::npos)
        {
          return static_cast<int>(c);
        }
      }
      return -1;
    };
    auto S = [](double db, double deg)
    { return std::polar(std::pow(10.0, db / 20.0), deg * std::numbers::pi / 180.0); };
    const int a_f = col(actual, "f (GHz)"), a_mag = col(actual, "|S[1][1]| (dB)"),
              a_arg = col(actual, "arg(S[1][1])");
    const int r_mag = col(reference, "|S[1][1]| (dB)"),
              r_arg = col(reference, "arg(S[1][1])");
    REQUIRE(std::min({a_f, a_mag, a_arg, r_mag, r_arg}) >= 0);
    REQUIRE(actual.n_rows() == pml_independent.size());
    REQUIRE(reference.n_rows() == pml_independent.size());
    for (std::size_t r = 0; r < pml_independent.size(); r++)
    {
      const auto s = S(actual[a_mag].data[r], actual[a_arg].data[r]);
      const auto s_ref = S(reference[r_mag].data[r], reference[r_arg].data[r]);
      const auto &[f, db, deg] = pml_independent[r];
      INFO("f = " << actual[a_f].data[r] << " GHz: S11 = " << s << ", reference " << s_ref
                  << ", PML-independent " << S(db, deg));
      CHECK_THAT(actual[a_f].data[r], Catch::Matchers::WithinAbs(f, 1.0e-12));
      CHECK(std::abs(s - s_ref) < atol_ref);
      CHECK(std::abs(s - S(db, deg)) < atol_pml);
    }
  };
}

TEST_CASE("pml_waveguide_bifurcation", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.excluded_files = {"error-indicators.csv"};
  opts.paraview_fields = false;
  opts.custom_checks["port-S.csv"] = TestPMLBifurcation(1.0e-4, 4.0e-3);
  palace::test::RunRegressionCase("pml_waveguide", "bifurcation.json", "bifurcation", opts);
}

// Iris-coupled cavity: a shorted section of the waveguide coupled through an inductive iris
// to an output section terminated by the PML. With the static stretch the eigenvalue
// problem is linear; with the frequency-dependent stretch (evaluated at the complex
// eigenfrequency) it is nonlinear and solved by the hybrid eigensolver seeded with the
// stretch frozen at the target. The resonance (1.778 GHz, Q ~ 495, set by the radiation
// through the iris) is diffed against the reference, and against the same PML-independent
// value for both stretches: with poorly absorbing PML parameters (a reflection target of
// 1e-2 instead of 1e-6), Q changes by 11%.
palace::test::CustomCheck TestPMLCavityResonance(double rtol, double f_re, double q,
                                                 double rtol_f_re, double rtol_q)
{
  return [=](palace::Table &actual, palace::Table &reference, const std::filesystem::path &)
  {
    auto col = [](palace::Table &t, const std::string &key)
    {
      for (std::size_t c = 0; c < t.n_cols(); ++c)
      {
        if (t[c].header_text.find(key) != std::string::npos)
        {
          return static_cast<int>(c);
        }
      }
      return -1;
    };
    REQUIRE(actual.n_rows() >= 1);
    REQUIRE(reference.n_rows() >= 1);
    for (const std::string key : {"Re{f}", "Im{f}", "Q"})
    {
      const int a = col(actual, key), r = col(reference, key);
      REQUIRE(a >= 0);
      REQUIRE(r >= 0);
      INFO("column '" << key << "'");
      CHECK_THAT(actual[a].data[0], Catch::Matchers::WithinRel(reference[r].data[0], rtol));
    }
    const double f_re_a = actual[col(actual, "Re{f}")].data[0];
    const double q_a = actual[col(actual, "Q")].data[0];
    INFO("resonance Re{f} = " << f_re_a << " GHz, Q = " << q_a);
    CHECK_THAT(f_re_a, Catch::Matchers::WithinRel(f_re, rtol_f_re));
    CHECK_THAT(q_a, Catch::Matchers::WithinRel(q, rtol_q));

    // The resonance of the cavity has a small fraction of its energy in the PML region (the
    // field leaking through the iris and attenuated in the layer).
    const int a = col(actual, "PML fraction"), r = col(reference, "PML fraction");
    REQUIRE(a >= 0);
    REQUIRE(r >= 0);
    INFO("PML fraction = " << actual[a].data[0]);
    CHECK_THAT(actual[a].data[0], Catch::Matchers::WithinRel(reference[r].data[0], rtol_q));
    CHECK(actual[a].data[0] < 0.05);
  };
}

void RunPMLCavityCase(const std::string &config)
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.excluded_files = {"error-indicators.csv"};
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  opts.custom_checks["eig.csv"] =
      TestPMLCavityResonance(1.0e-4, 1.77827, 494.6, 2.0e-5, 1.0e-2);
  palace::test::RunRegressionCase("pml_waveguide", config + ".json", config, opts);
}

// Omits [GPU]: the device code of the static PML is covered by the other GPU cases, and the
// frequency-dependent case covers the PML eigenmode solve on GPU.
TEST_CASE("pml_waveguide_iris_cavity", "[Serial][Parallel][Regression]")
{
  RunPMLCavityCase("iris_cavity");
}

TEST_CASE("pml_waveguide_iris_cavity_fd", "[Serial][Parallel][GPU][Regression]")
{
  RunPMLCavityCase("iris_cavity_fd");
}

// Adaptive fast frequency sweep and circuit synthesis with a frequency-dependent PML on a
// dielectric-filled waveguide stepping into the vacuum PML region (|S11| ~ -13 dB). The PML
// terms of the PROM are projected per frequency during the greedy sampling, fit with a
// rational function (poles on the imaginary axis) for the online sweep, and realized with
// auxiliary states in the synthesized circuit. The swept S-parameters match the reference
// to the adaptive tolerance, and the synthesized S round-trips to the PROM S. Omits [GPU]
// for its cost: the PML terms of the PROM on GPU are covered by pml_oblique_45_tm_adaptive,
// and the rational fit and synthesis run on the host.
TEST_CASE("pml_waveguide_fd_synth", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-11;
  opts.skip_rowcount = true;
  opts.min_rows = 1;
  opts.excluded_columns = {"Error (Bkwd.)", "Error (Abs.)", "Maximum", "Minimum", "Mean"};
  // Partition-dependent pencil matrices and eigenvectors consumed by no check here.
  opts.unstored_files = {"rom-Linv",
                         "rom-Rinv",
                         "rom-C-",
                         "rom-portload-",
                         "rom-orthogonalization-matrix-R",
                         "rom-coupled-S",
                         "rom-coupled-G",
                         "rom-coupled-H",
                         "rom-eigenvectors"};
  opts.excluded_files = {"rom-eigenvalues", "error-indicators.csv", "rom-port-reference",
                         "domain-E.csv"};
  opts.custom_checks["port-S.csv"] = TestWavePortCoupledRoundTrip(1.0e-3);
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("pml_waveguide", "waveguide_pml_fd_synth.json",
                                  "waveguide_pml_fd_synth", opts);
}

// Layered parallel-plate waveguide (substrate and vacuum) whose material interface crosses
// the +z PML: the stretch must be the same in both PML regions (σ_max from the smallest
// refractive index of their materials), otherwise the quasi-TEM mode reflects at -23 dB
// from the interface inside the layer, versus below -85 dB at 2, 5, and 8 GHz here.
TEST_CASE("pml_layered", "[Serial][Parallel][GPU][Regression]")
{
  RunPMLDrivenCase("pml_layered", "pml_layered", "port-S.csv", -60.0);
}

// Plane wave absorption at grazing incidence (80° TE, Floquet port on a periodic vacuum
// cell), with the conductivity computed from a reflection target R = 1e-12: the reflection,
// about R^cos θ (|S11| ~ -42 dB), grows towards grazing incidence like that of a continuous
// PML.
TEST_CASE("pml_oblique_grazing_80_te", "[Serial][Parallel][GPU][Regression]")
{
  RunPMLDrivenCase("pml_oblique", "grazing_80_te", "port-floquet-S.csv", -38.0);
}

// Adaptive fast frequency sweep (2.5-3.5 GHz) of the oblique incidence case with a
// frequency-dependent PML. With the Floquet wave vector, the PML terms of the PROM are not
// symmetric: symmetrizing them drops the Floquet cross terms and the greedy sampling does
// not converge. The TM reflection stays below -70 dB over the band.
TEST_CASE("pml_oblique_45_tm_adaptive", "[Serial][Parallel][GPU][Regression]")
{
  RunPMLDrivenCase("pml_oblique", "oblique_45_tm_adaptive", "port-floquet-S.csv", -70.0);
}

// TM plane wave at the angle θ from a dielectric of relative permittivity eps_r onto the
// half-space z > 0 of a uniaxial crystal of principal permittivities eps_o, eps_e, and
// eps_o on the material axes (1, 0, 0), (0, c, s), and (0, -s, c), rotated by the tilt
// about x. In the plane of incidence, the crystal has the permittivity
// [ε_yy ε_yz; ε_yz ε_zz]. With k_y = √eps_r sin θ in units of k₀, its TM waves have
// k_z = (-ε_yz k_y ± √D) / ε_zz with D = det ε (ε_zz - k_y²), and the Fresnel reflection
// is R = (Z_i - Z_t) / (Z_i + Z_t) for the impedances Z_i = √(eps_r - k_y²) / eps_r
// and Z_t = √D / det ε, the same for both signs of the tilt.
struct UniaxialHalfSpaceTM
{
  double eps_r, eps_o, eps_e, tilt_deg, theta_deg;

  double ReflectionDB() const
  {
    const double c = std::cos(tilt_deg * std::numbers::pi / 180.0),
                 s = std::sin(tilt_deg * std::numbers::pi / 180.0);
    const double eps_yy = eps_e * c * c + eps_o * s * s,
                 eps_zz = eps_e * s * s + eps_o * c * c, eps_yz = (eps_e - eps_o) * c * s;
    const double det = eps_yy * eps_zz - eps_yz * eps_yz;
    const double k_y = std::sqrt(eps_r) * std::sin(theta_deg * std::numbers::pi / 180.0);
    const double D = det * (eps_zz - k_y * k_y);
    const double Z_i = std::sqrt(eps_r - k_y * k_y) / eps_r, Z_t = std::sqrt(D) / det;
    return 20.0 * std::log10(std::abs((Z_i - Z_t) / (Z_i + Z_t)));
  }
};

// Reference-free check of the TM reflection in port-floquet-S.csv against the Fresnel
// reflection of the half-space within tol_db, after the reference diff of the magnitudes.
palace::test::CustomCheck TestPMLHalfSpaceReflection(UniaxialHalfSpaceTM half_space,
                                                     double tol_db, double rtol,
                                                     double atol)
{
  const auto reference_check = TestFloquetSParams(rtol, atol, false, /*lossless=*/false);
  return [=](palace::Table &actual, palace::Table &reference,
             const std::filesystem::path &path)
  {
    reference_check(actual, reference, path);
    const palace::Column *s_tm = nullptr;
    for (auto &column : actual)
    {
      if (column.header_text == "|S[P1(0;0)TM][1]| (dB)")
      {
        s_tm = &column;
      }
    }
    REQUIRE(s_tm != nullptr);
    REQUIRE(actual.n_rows() == 1);
    const double r_db = half_space.ReflectionDB();
    INFO("|S11| (TM) = " << s_tm->data[0] << " dB, Fresnel reflection " << r_db << " dB");
    CHECK_THAT(s_tm->data[0], Catch::Matchers::WithinAbs(r_db, tol_db));
  };
}

// A tensor material in a PML region: the periodic cell of pml_oblique filled with a
// dielectric (relative permittivity 9) in front of a +z PML region whose background is a
// uniaxial crystal of principal permittivities 9, 1, and 9 on material axes rotated by
// -45° about x. The layer stands for a half-space of the crystal, so the TM reflection at
// 30° is the Fresnel reflection of the half-space, -10.065 dB. The wave going into the
// crystal has its phase running towards the interface (k_z / k₀ = -0.205), so the stretch
// amplifies it, by e^(|k_z| A) = 17 across the layer for R(0) = e^(-2 k₀ A) = 1e-12: the
// electric energy in the layer is 1.4e3 times that in the cell. The angle stays away from
// total reflection (48.2°), towards which this growth reaches 1.5e5 at 40° and 9.5e8 at
// 47°, and the computed reflection then depends on the mesh and the linear solver. The
// tolerance of 0.01 dB is 2.6 times the discretization error, which converges as h⁴
// (0.0038 dB here, and 0.0002 dB with one uniform refinement).
TEST_CASE("pml_oblique_uniaxial_30_tm", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.excluded_files = {"error-indicators.csv"};
  opts.paraview_fields = false;
  opts.custom_checks["port-floquet-S.csv"] = TestPMLHalfSpaceReflection(
      UniaxialHalfSpaceTM{9.0, 9.0, 1.0, -45.0, 30.0}, 1.0e-2, opts.rtol, opts.atol);
  palace::test::RunRegressionCase("pml_oblique", "uniaxial_30_tm.json", "uniaxial_30_tm",
                                  opts);
}

// The microstrip patch antenna of examples/patch_antenna at 6, 7.5, 10 and 14.5 GHz, whose
// substrate and ground plane run through the open faces of the box: with the second-order
// absorbing boundary, and (without 6 GHz) with the PML extruded from the open faces as one
// closed layer from a segment through the substrate, which ends flush with the ground plane
// and the port face (the absorbing boundary continues across its ends). At 7.5 GHz, near
// the first resonance, |S11| is -17.8 dB with the absorbing boundary and -19.9 dB with the
// PML.
void RunPatchAntennaCase(const std::string &config)
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.excluded_files = {"error-indicators.csv"};
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("patch_antenna", config + ".json", config, opts);
}

TEST_CASE("patch_antenna", "[Serial][Parallel][GPU][Regression]")
{
  RunPatchAntennaCase("patch_antenna");
}

TEST_CASE("patch_antenna_pml", "[Serial][Parallel][GPU][Regression]")
{
  RunPatchAntennaCase("patch_antenna_pml");
}

// floquet_wave filled with a lossless Lorentz medium, at oblique incidence. The reference
// wave-port S-parameters, including the coupling from the Floquet port, are from the
// constant permittivity ε(ω) solved at each frequency. The Floquet S-parameters are
// compared as complex values, so that their phases are checked too, with an absolute
// tolerance of 1e-8 (-160 dB): the orders that are not excited are round-off below -170
// dB, and the excited orders, down to -52 dB, are compared to the relative tolerance.
TEST_CASE("floquet_wave_dispersive", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-5;
  opts.atol = 1.0e-16;
  opts.custom_checks["port-floquet-S.csv"] = ComparePortSParameters(opts.rtol, 1.0e-8);
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("floquet_wave", "floquet_wave_dispersive.json",
                                  "floquet_wave_dispersive", opts);
}

// At 2 GHz, compare complex TE reflection and transmission for a 5 mm slab between
// vacuum Floquet ports with the Fresnel solution. The lossless slab conserves power;
// the lossy slab absorbs the fraction predicted for a loss tangent of 0.05.
TEST_CASE("floquet_dielectric_slab_lossless", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.paraview_fields = false;
  opts.unstored_files = {"domain-E.csv", "error-indicators.csv"};
  opts.custom_checks["port-floquet-S.csv"] =
      TestDielectricSlab([](double) { return std::complex<double>{4.0, 0.0}; },
                         {.front = 0.0375, .thickness = 0.005, .back = 0.0375}, 2.0e-8);
  palace::test::RunRegressionCase("dielectric_slab", "lossless.json", "lossless", opts);
}

TEST_CASE("floquet_dielectric_slab_lossy", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.paraview_fields = false;
  opts.unstored_files = {"domain-E.csv", "error-indicators.csv"};
  opts.custom_checks["port-floquet-S.csv"] =
      TestDielectricSlab([](double) { return std::complex<double>{4.0, -4.0 * 0.05}; },
                         {.front = 0.0375, .thickness = 0.005, .back = 0.0375}, 2.0e-8);
  palace::test::RunRegressionCase("dielectric_slab", "lossy.json", "lossy", opts);
}

// The lossless slab with a right-hand circular incident wave from port 1, whose outward
// normal is -z: the reflected wave is left-handed and the transmitted one right-handed,
// both with the TE amplitudes of the Fresnel solution.
TEST_CASE("floquet_dielectric_slab_circular", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.paraview_fields = false;
  opts.unstored_files = {"domain-E.csv", "error-indicators.csv"};
  opts.custom_checks["port-floquet-S.csv"] = TestDielectricSlab(
      [](double) { return std::complex<double>{4.0, 0.0}; },
      {.front = 0.0375, .thickness = 0.005, .back = 0.0375}, 2.0e-8, "LHC", "RHC");
  palace::test::RunRegressionCase("dielectric_slab", "circular.json", "circular", opts);
}

// A left-hand circular wave at 45° incidence through vacuum between the ports of the slab
// mesh leaves through port 2 with all its power in the LHC channel. TE and TM carry
// different powers per unit tangential field at oblique incidence: equal tangential fields
// would make the wave elliptical, with the fraction (1 - cos θ)² / (2 (1 + cos² θ)) of
// its power in the RHC channel, -15.4 dB at 45°.
TEST_CASE("floquet_vacuum_circular_oblique", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.paraview_fields = false;
  opts.unstored_files = {"domain-E.csv", "error-indicators.csv"};
  opts.custom_checks["port-floquet-S.csv"] =
      [](palace::Table &actual, palace::Table &, const std::filesystem::path &)
  {
    REQUIRE(actual.n_rows() == 1);
    REQUIRE(actual.n_cols() == 9);
    for (std::size_t c = 1; c + 1 < actual.n_cols(); c += 2)
    {
      const auto &header = actual[c].header_text;
      INFO("Floquet channel: " << header);
      const double magnitude = std::pow(10.0, actual[c].data[0] / 20.0);
      const double expected = (header == "|S[P2(0;0)LHC][1]| (dB)") ? 1.0 : 0.0;
      CHECK(std::abs(magnitude - expected) < 1.0e-8);
    }
  };
  palace::test::RunRegressionCase("dielectric_slab", "circular_oblique.json",
                                  "circular_oblique", opts);
}

// Adaptive sweep of a 5 mm slab with the Lorentz permittivity 2 + f0^2 / (f0^2 - f^2 +
// i gamma f), f0 = 2 GHz and gamma = 0.2 GHz, between vacuum Floquet ports at normal
// incidence. Nine frequencies from 1 to 3 GHz cross the resonance and the band of negative
// real permittivity above it. At every frequency, sampled or not, the TE reflection and
// transmission, with the vacuum phase to the ports, must match the Fresnel solution to
// 1e-7, the cross-polarized TM outputs must vanish, and the absorption must match to 1e-8.
// The case is 5.3e-10 from the Fresnel solution at order 3, and 2.6e-6 at order 2.
TEST_CASE("floquet_lorentz_slab_adaptive", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.paraview_fields = false;
  opts.unstored_files = {"domain-E.csv", "error-indicators.csv"};
  opts.custom_checks["port-floquet-S.csv"] = TestDielectricSlab(
      [](double f) { return 2.0 + 4.0 / std::complex<double>(4.0 - f * f, 0.2 * f); },
      {.front = 0.0375, .thickness = 0.005, .back = 0.0375});
  palace::test::RunRegressionCase("dielectric_slab", "adaptive.json", "adaptive", opts);
}

// Adaptive sweep of the silicon carbide half-space of the dielectric_grating example: the
// Lorentz permittivity 6.7 + 3.305 f0^2 / (f0^2 - f^2 + i gamma f), f0 = 23.8 THz and gamma
// = 142.8 GHz, of 6H-SiC (Spitzer et al., 1959) at normal incidence, from vacuum 0.5 um
// above the surface. Port 2 lies 0.25 um deep in the silicon carbide, whose permittivity
// its Floquet port uses, so it terminates the half-space. 149 frequencies from 2 to 22 um,
// from 9 full solves, cross the reststrahlen band of negative real permittivity between the
// TO and LO phonons, where |epsilon| reaches 550. The checks are those of the slab above.
TEST_CASE("dielectric_grating_sic_reststrahlen", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.paraview_fields = false;
  opts.unstored_files = {"domain-E.csv", "error-indicators.csv"};
  opts.custom_checks["port-floquet-S.csv"] = TestDielectricSlab(
      [](double f)
      {
        return 6.7 + 3.305 * 23800.0 * 23800.0 /
                         std::complex<double>(23800.0 * 23800.0 - f * f, 142.8 * f);
      },
      {.front = 0.5e-6, .thickness = 0.25e-6, .half_space = true});
  palace::test::RunRegressionCase("dielectric_grating", "sic_reststrahlen.json",
                                  "sic_reststrahlen", opts);
}

// --- antenna: reltol=2e-2, atol=50*1e-10 = 5e-9 for all four ---

TEST_CASE("antenna_halfwave_dipole", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 5.0e-9;
  opts.custom_checks["farfield-rE.csv"] = TestDipolePowerBalance(opts.rtol);
  palace::test::RunRegressionCase("antenna", "antenna_halfwave_dipole.json",
                                  "antenna_halfwave_dipole", opts);
}

TEST_CASE("antenna_halfwave_dipole_pml", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 5.0e-9;
  palace::test::RunRegressionCase("antenna", "antenna_halfwave_dipole_pml.json",
                                  "antenna_halfwave_dipole_pml", opts);
}

TEST_CASE("antenna_short_dipole", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 5.0e-9;
  opts.custom_checks["farfield-rE.csv"] = TestFarfield(opts.rtol);
  palace::test::RunRegressionCase("antenna", "antenna_short_dipole.json",
                                  "antenna_short_dipole", opts);
}

TEST_CASE("antenna_halfwave_dipole_surfacecurrent", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 5.0e-9;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("antenna", "antenna_halfwave_dipole_surfacecurrent.json",
                                  "antenna_halfwave_dipole_surfacecurrent", opts);
}

TEST_CASE("farfield_interior", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 5.0e-9;
  opts.paraview_fields = false;  // "SaveStep": 0
  opts.custom_checks["farfield-rE.csv"] = TestFarfieldDipole(opts.rtol, 1.0e-2);
  palace::test::RunRegressionCase("farfield_interior", "farfield_interior.json",
                                  "farfield_interior", opts);
}

// Plane wave scattering by a coated sphere (examples/rcs_coated_sphere): PEC core of radius
// 5 cm with a lossy magnetic coating (eps_r = 4, mu_r = 2, sigma = 0.5 S/m) to 7.5 cm,
// plane wave of 1 V/m along +z polarized along +x at 600 MHz. The far field is checked
// against the Mie series of the coated sphere, and the radar cross section against the far
// field.
TEST_CASE("rcs_coated_sphere", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-10;
  opts.paraview_fields = false;  // "SaveStep": 0
  // |r E| (V) of the Mie series on the E-plane (phi = 0) and H-plane (phi = 90 deg).
  std::vector<std::array<double, 3>> mie = {
      {0.0, 0.0, 7.2510022e-02},    {30.0, 0.0, 6.2770498e-02},
      {60.0, 0.0, 3.8238762e-02},   {90.0, 0.0, 1.3388941e-02},
      {120.0, 0.0, 2.5369425e-02},  {150.0, 0.0, 4.2185252e-02},
      {180.0, 0.0, 4.8259146e-02},  {30.0, 90.0, 7.0169882e-02},
      {60.0, 90.0, 6.4338504e-02},  {90.0, 90.0, 5.7641865e-02},
      {120.0, 90.0, 5.2317057e-02}, {150.0, 90.0, 4.9228392e-02}};
  opts.custom_checks["farfield-rE.csv"] =
      TestFarfieldPlaneWave(opts.rtol, 5.0e-2, 1.0e-3, std::move(mie));
  opts.custom_checks["farfield-rcs.csv"] =
      TestRCS(1.0e-8, 1.0, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, true, opts);
  opts.custom_checks["rcs-monostatic.csv"] =
      TestRCS(1.0e-8, 1.0, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, true, opts);
  palace::test::RunRegressionCase("rcs_coated_sphere", "rcs_coated_sphere.json",
                                  "rcs_coated_sphere", opts);
}

// The same plane wave on the empty box: the far field measures the leakage of the TF/SF
// source, which must stay well below the far field of the sphere (-46 dB of its maximum
// here); the radar cross section is only checked against the far field of the run.
TEST_CASE("rcs_empty", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-10;
  opts.paraview_fields = false;  // "SaveStep": 0
  opts.custom_checks["farfield-rE.csv"] = TestFarfieldLeakage(1.0e-3);
  opts.custom_checks["farfield-rcs.csv"] =
      TestRCS(1.0e-8, 1.0, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, false, opts);
  opts.custom_checks["rcs-monostatic.csv"] =
      TestRCS(1.0e-8, 1.0, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, false, opts);
  palace::test::RunRegressionCase("rcs_coated_sphere", "rcs_empty.json", "rcs_empty", opts);
}

// A uniform frequency sweep of the coated sphere at first order, from 500 to 700 MHz, and
// the same with an adaptive sweep, which is checked against the reference data of the
// uniform sweep (its reference files link to those of rcs_sweep, so that the two cases run
// in separate directories): the plane wave excitation of the reduced-order model is exact
// at each frequency, so the outputs agree to AdaptiveTol = 1e-5 (the radar cross section,
// as the square of the far field, to twice that). The error indicators of the two sweeps
// differ. The plane wave has "Index" 3 in the uniform sweep and 2 in the adaptive sweep,
// both for "Excitation" 1: the outputs are keyed by the excitation.
TEST_CASE("rcs_sweep", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-10;
  opts.paraview_fields = false;  // "SaveStep": 0
  opts.custom_checks["farfield-rcs.csv"] =
      TestRCS(1.0e-8, 1.0, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, true, opts);
  opts.custom_checks["rcs-monostatic.csv"] =
      TestRCS(1.0e-8, 1.0, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, true, opts);
  palace::test::RunRegressionCase("rcs_coated_sphere", "rcs_sweep.json", "rcs_sweep", opts);
}

TEST_CASE("rcs_sweep_adaptive", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-7;
  opts.paraview_fields = false;  // "SaveStep": 0
  opts.excluded_files = {"error-indicators.csv"};
  palace::test::RunRegressionCase("rcs_coated_sphere", "rcs_sweep_adaptive.json",
                                  "rcs_sweep_adaptive", opts);
}

// --- coaxial + cpw non-adaptive + cpw eigen: reltol still 2e-2 (from  ---
// --- antenna block), abstol drops to 1e-11 before the coaxial block.  ---

TEST_CASE("coaxial_open", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = {"Maximum", "Minimum"};
  palace::test::RunRegressionCase("coaxial", "coaxial_open.json", "open", opts);
}

TEST_CASE("coaxial_matched", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = {"Maximum", "Minimum"};
  palace::test::RunRegressionCase("coaxial", "coaxial_matched.json", "matched", opts);
}

// Mixed lumped + wave port S-parameters (added in PR #743). Same tolerances as the
// other coaxial cases; port-Z.csv / port-S.csv are diffed like any other CSV.
TEST_CASE("coaxial_lumped_wave", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = {"Maximum", "Minimum"};
  // Wave port 2 at its own excitation: Z[2][2] against Z_PV (1 + S22) / (1 - S22).
  opts.custom_checks["port-Z.csv"] = TestWavePortInputImpedance(2, opts);
  palace::test::RunRegressionCase("coaxial", "coaxial_lumped_wave.json", "lumped_wave",
                                  opts);
}

// Uniform coaxial line of finite-conductivity conductors between two wave ports, whose port
// modes are lossy (|Im{k_n}| / Re{k_n} = 0.04 to 0.065 in the band). The ports are matched
// to the line, so S_11 = S_22 = 0 up to the discretization error (below 1e-5 here), where
// the real part of k_n in the port boundary condition and the conjugated projection gave
// |S_11| = 0.07 to 0.12, and S_21 = S_12 = exp(-i k_n L) (diffed against the reference).
// The wave port characteristic impedance Z_PV = |V|^2 / P* is complex for the lossy mode
// (Im{Z_PV} = -3.5 to -2.1 Ohm), and the total-field input impedance of the excited port
// must match Z_PV (1 + S11) / (1 - S11) up to the discretization error of the total-field
// power, which reaches 1.3% at 15 GHz (a real Z_PV would be off by 5%).
TEST_CASE("coaxial_wave_conductivity", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-11;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.paraview_fields = false;
  opts.custom_checks["port-S.csv"] = TestWavePortMatchedLine(1.0e-4, opts);
  auto opts_z = opts;
  opts_z.rtol = 2.0e-2;
  opts.custom_checks["port-Z.csv"] = TestWavePortInputImpedance(1, opts_z);
  palace::test::RunRegressionCase("coaxial", "wave_conductivity.json", "wave_conductivity",
                                  opts);
}

// Uniform coaxial line filled with a lossy dielectric (loss tangent 0.1) between two wave
// ports, against the analytic TEM line (issue 960): the ports are matched (|S_11| below
// 1e-5 here), S_21 = S_12 = exp(-i kₙ L) with the analytic complex kₙ to the discretization
// error (1e-4), and the complex Z_PV is the analytic Z₀ = 49.87 + 2.49i Ω to 0.1%. With the
// real part of kₙ in the port boundary condition and the conjugated projection onto the
// port mode, the line had |S_11| = 0.014 to 0.024, and a real Z_PV = |Z₀|.
TEST_CASE("coaxial_wave_losstan", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-11;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.paraview_fields = false;
  const LossyCoaxialLine line{2.08, 0.1, 0.81915e-3, 2.7305e-3};
  opts.custom_checks["port-S.csv"] = TestWavePortAnalyticLine(line, 40.0e-3, 2.0e-4, opts);
  opts.custom_checks["port-Z.csv"] = TestWavePortAnalyticImpedance(line, 2.0e-3, opts);
  palace::test::RunRegressionCase("coaxial", "wave_losstan.json", "wave_losstan", opts);
}

// Circuit synthesis of the uniform coaxial line of finite-conductivity conductors between
// two wave ports of coaxial_wave_conductivity. The synthesized port loads must carry the
// attenuation of the lossy quasi-TEM port modes, Im{k_n}: the coupled round-trip
// reconstructs the 2x2 S from the synthesized pencil to 5e-6 of the live field-derived
// port-S, which a fit of Re{k_n} only (a lossless port line) misses by up to 5e-2, and the
// polynomial part of the fits of the conductivity terms realized on their full projected
// mass instead of the directions of their poles by 8.4e-5. The synthesized eigenvalues are
// the far, nonphysical poles of the matched line (Q < 1), so they and the eigenvectors are
// presence-checked only, without a stored reference. The two ports are the same port of the
// symmetric line, so they must have the same Y_ref, which differed by more than 100% when
// it was set by roundoff. Reduced to the ports, with their complex Y_ref removed, the
// pencil reproduces port-S to 1.1e-5, and to 6.4e-2 with Re{Y_ref} only.
TEST_CASE("coaxial_wave_conductivity_synth", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-11;
  opts.skip_rowcount = true;
  opts.min_rows = 1;
  opts.excluded_columns = {"Error (Bkwd.)", "Error (Abs.)", "Maximum", "Minimum", "Mean"};
  opts.unstored_files = {"rom-Linv",
                         "rom-Rinv",
                         "rom-C-",
                         "rom-portload-",
                         "rom-orthogonalization-matrix-R",
                         "rom-coupled-S",
                         "rom-coupled-G",
                         "rom-coupled-H",
                         "rom-eigenvalues",
                         "rom-eigenvectors"};
  opts.required_unstored_files = {"rom-eigenvalues.csv", "rom-eigenvectors-re.csv",
                                  "rom-eigenvectors-im.csv"};
  opts.excluded_files = {"error-indicators.csv"};
  opts.custom_checks["rom-port-reference.csv"] =
      [compare = ComparePortReferences(1.0e-5),
       symmetric = CompareWavePortReferences("waveport_1_re", "waveport_2_re", 1.0e-7)](
          palace::Table &actual, palace::Table &reference,
          const std::filesystem::path &actual_path)
  {
    compare(actual, reference, actual_path);
    symmetric(actual, reference, actual_path);
  };
  opts.custom_checks["port-S.csv"] = [round_trip = TestWavePortCoupledRoundTrip(2.0e-5),
                                      deembed = TestWavePortSRoundTrip(1.0e-4),
                                      compare_s = ComparePortSParameters(1.0e-4, 1.0e-5)](
                                         palace::Table &actual, palace::Table &reference,
                                         const std::filesystem::path &actual_path)
  {
    round_trip(actual, reference, actual_path);
    deembed(actual, reference, actual_path);
    compare_s(actual, reference, actual_path);
  };
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("coaxial", "wave_conductivity_synth.json",
                                  "wave_conductivity_synth", opts);
}

// Mixed lumped + wave port circuit synthesis. Validates that the exported coupling maps
// carry lumped-to-wave and wave-to-lumped scattering, not just the wave-port block: the
// coupled round-trip reconstructs the full 2x2 S (including the cross-type terms) from the
// synthesized pencil and matches the live field-derived port-S. Coaxial TEM => W = 0.
TEST_CASE("coaxial_lumped_wave_synth", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.skip_rowcount = true;
  opts.min_rows = 1;
  opts.excluded_columns = {"Error (Bkwd.)", "Error (Abs.)", "Maximum", "Minimum", "Mean"};
  opts.unstored_files = {"rom-Linv",
                         "rom-Rinv",
                         "rom-C-",
                         "rom-portload-",
                         "rom-orthogonalization-matrix-R",
                         "rom-coupled-S",
                         "rom-coupled-G",
                         "rom-coupled-H"};
  opts.excluded_files = {"rom-eigenvectors",    "rom-port-reference", "port-I.csv",
                         "port-V.csv",          "port-Z.csv",         "domain-E.csv",
                         "error-indicators.csv"};
  // Full mixed 2x2 round-trip: synthesized-vs-field S to 7e-13 here at 16 processes, with
  // the lumped port coupled through its voltage functional; 2e-3 is the tolerance set for
  // the earlier unit terminal selector, kept unchanged.
  opts.custom_checks["port-S.csv"] = TestWavePortCoupledRoundTrip(2.0e-3);
  opts.custom_checks["rom-eigenvalues.csv"] =
      CompareRomEigenvalues(/*bkwd_max=*/1.0e-6, /*rtol_re=*/1.0e-3, /*rtol_im=*/5.0e-3,
                            /*atol_im=*/1.0e-4, /*rtol_q=*/5.0e-3);
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("coaxial", "lumped_wave_synth.json", "lumped_wave_synth",
                                  opts);
}

TEST_CASE_METHOD(
    palace::test::SharedTempDir,
    "coaxial_lumped_pec_synth: lumped-port coupling of the synthesized circuit",
    "[Serial][Parallel][Regression]")
{
  // A lossless coaxial line, shorted at its far end and driven by a 50 Ω lumped port, at
  // Order 2. The L2 projection of the coaxial port mode onto this coarse mesh has a W norm
  // of about 0.995 of the continuum mode, so its basis vector has a voltage of about 0.995,
  // not 1. The synthesized circuit with its exported source and observation maps must
  // reproduce the field S-parameters of the reduced model (S = V/√R - 1) at every swept
  // frequency, much more tightly than the 2e-2 error of a unit terminal selector.
  const std::string mesh =
      std::string(PALACE_TEST_DATA_DIR) + "/regression/input/coaxial/mesh/coaxial.msh";
  nlohmann::json config = {
      {"Problem", {{"Type", "Driven"}, {"Verbose", 0}, {"Output", temp_dir.string()}}},
      {"Model", {{"Mesh", mesh}, {"L0", 1.0e-3}}},
      {"Domains",
       {{"Materials",
         {{{"Attributes", {1}}, {"Permeability", 1.0}, {"Permittivity", 2.08}}}}}},
      {"Boundaries",
       {{"PEC", {{"Attributes", {2, 4}}}},
        {"LumpedPort",
         {{{"Index", 1},
           {"Attributes", {3}},
           {"R", 50.0},
           {"Direction", "+R"},
           {"Excitation", 1}}}}}},
      {"Solver",
       {{"Order", 2},
        {"Device", "CPU"},
        {"Driven",
         {{"MinFreq", 0.5},
          {"MaxFreq", 20.0},
          {"FreqStep", 0.5},
          {"AdaptiveTol", 1.0e-4},
          {"AdaptiveCircuitSynthesis", true},
          {"SaveStep", 0}}},
        {"Linear",
         {{"Type", "Default"}, {"KSPType", "GMRES"}, {"Tol", 1.0e-10}, {"MaxIts", 400}}}}}};
  MPI_Comm comm = palace::Mpi::World();
  palace::IoData iodata(config, false);
  palace::MakeOutputFolder(iodata, comm);
  palace::BlockTimer::Reset();
  palace::Run(iodata, comm, palace::utils::ConfigureOmp());
  palace::Mpi::Barrier(comm);
  if (palace::Mpi::Root(comm))
  {
    const auto port_s = temp_dir / "port-S.csv";
    palace::TableWithCSVFile field(port_s.string(), /*load_existing_file=*/true);
    REQUIRE(field.table.n_rows() == 40);
    TestWavePortCoupledRoundTrip(1.0e-6)(field.table, field.table, port_s);
  }
}

TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "coaxial_lumped_interface_synth: interface capacitance matrices",
                 "[Serial][Parallel][Regression]")
{
  // The shorted coaxial line of coaxial_lumped_pec_synth, with interface dielectric
  // postprocessing on its conductors: an MS interface, between the conductors and the
  // dielectric, and a generic one, which also covers the short. At every swept frequency,
  // the synthesized circuit driven through its exported source map, Y(ω) y = G(ω) e_1, must
  // give the participations yᴴ C_Γ y / yᴴ Re{C} y in the interfaces, from the exported
  // interface capacitance matrices, which surface-Q.csv reports for the field of the
  // reduced model (to 1e-13 here on 2 processes). The matrices must also be symmetric and
  // positive semidefinite, with the node labels of rom-C-re.csv.
  namespace fs = std::filesystem;
  const std::string mesh =
      std::string(PALACE_TEST_DATA_DIR) + "/regression/input/coaxial/mesh/coaxial.msh";
  nlohmann::json config = {
      {"Problem", {{"Type", "Driven"}, {"Verbose", 0}, {"Output", temp_dir.string()}}},
      {"Model", {{"Mesh", mesh}, {"L0", 1.0e-3}}},
      {"Domains",
       {{"Materials",
         {{{"Attributes", {1}}, {"Permeability", 1.0}, {"Permittivity", 2.08}}}}}},
      {"Boundaries",
       {{"PEC", {{"Attributes", {2, 4}}}},
        {"LumpedPort",
         {{{"Index", 1},
           {"Attributes", {3}},
           {"R", 50.0},
           {"Direction", "+R"},
           {"Excitation", 1}}}},
        {"Postprocessing",
         {{"Dielectric",
           {{{"Index", 1},
             {"Type", "MS"},
             {"Attributes", {2}},
             {"Thickness", 2.0e-3},
             {"Permittivity", 10.0}},
            {{"Index", 2},
             {"Type", "Default"},
             {"Attributes", {2, 4}},
             {"Thickness", 2.0e-3},
             {"Permittivity", 10.0}}}}}}}},
      {"Solver",
       {{"Order", 2},
        {"Device", "CPU"},
        {"Driven",
         {{"MinFreq", 0.5},
          {"MaxFreq", 20.0},
          {"FreqStep", 0.5},
          {"AdaptiveTol", 1.0e-4},
          {"AdaptiveCircuitSynthesis", true},
          {"SaveStep", 0}}},
        {"Linear",
         {{"Type", "Default"}, {"KSPType", "GMRES"}, {"Tol", 1.0e-10}, {"MaxIts", 400}}}}}};
  MPI_Comm comm = palace::Mpi::World();
  palace::IoData iodata(config, false);
  palace::MakeOutputFolder(iodata, comm);
  palace::BlockTimer::Reset();
  palace::Run(iodata, comm, palace::utils::ConfigureOmp());
  palace::Mpi::Barrier(comm);
  if (!palace::Mpi::Root(comm))
  {
    return;
  }

  auto find = [](palace::Table &t, const std::string &header) -> int
  {
    for (std::size_t c = 0; c < t.n_cols(); c++)
    {
      if (t[c].header_text == header)
      {
        return static_cast<int>(c);
      }
    }
    return -1;
  };
  // A synthesized matrix (column c header = node label, data[r] = M(r, c)), zero when its
  // file is not written.
  std::vector<std::string> labels;
  auto read = [&labels](const fs::path &p, std::vector<std::string> *lab) -> Eigen::MatrixXd
  {
    const long n = static_cast<long>(labels.size());
    if (!fs::is_regular_file(p))
    {
      return Eigen::MatrixXd::Zero(n, n);
    }
    palace::TableWithCSVFile w(p.string(), true);
    palace::Table &t = w.table;
    Eigen::MatrixXd M(t.n_rows(), t.n_cols());
    for (std::size_t c = 0; c < t.n_cols(); c++)
    {
      if (lab)
      {
        lab->push_back(t[c].header_text);
      }
      for (std::size_t r = 0; r < t.n_rows(); r++)
      {
        M(r, c) = t[c].data[r];
      }
    }
    return M;
  };
  const Eigen::MatrixXd C_re = read(temp_dir / "rom-C-re.csv", &labels);
  const long n = C_re.rows();
  REQUIRE(n > 0);
  REQUIRE(C_re.cols() == n);
  auto term = [&](const std::string &stem) -> Eigen::MatrixXcd
  {
    Eigen::MatrixXcd M(n, n);
    M.real() = read(temp_dir / (stem + "-re.csv"), nullptr);
    M.imag() = read(temp_dir / (stem + "-im.csv"), nullptr);
    return M;
  };
  const Eigen::MatrixXcd linv = term("rom-Linv"), rinv = term("rom-Rinv"),
                         cap = term("rom-C");

  std::map<int, Eigen::MatrixXd> C_interface;
  for (int idx : {1, 2})
  {
    INFO("rom-interface-" << idx << "-C.csv");
    std::vector<std::string> lab;
    const fs::path p = temp_dir / ("rom-interface-" + std::to_string(idx) + "-C.csv");
    REQUIRE(fs::is_regular_file(p));
    const Eigen::MatrixXd C_i = read(p, &lab);
    CHECK(lab == labels);
    REQUIRE(C_i.rows() == n);
    REQUIRE(C_i.cols() == n);
    CHECK((C_i - C_i.transpose()).norm() == 0.0);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(C_i);
    CHECK(eig.eigenvalues().maxCoeff() > 0.0);
    CHECK(eig.eigenvalues().minCoeff() >= -1.0e-12 * eig.eigenvalues().maxCoeff());
    C_interface.emplace(idx, C_i);
  }

  // The source map of port 1 and the participations of surface-Q.csv, at every frequency.
  palace::TableWithCSVFile g_file((temp_dir / "rom-coupled-G.csv").string(), true);
  palace::TableWithCSVFile q_file((temp_dir / "surface-Q.csv").string(), true);
  palace::Table &G = g_file.table, &Q = q_file.table;
  REQUIRE(Q.n_rows() == 40);
  REQUIRE(G.n_rows() == Q.n_rows());
  const int g_f = find(G, "f (GHz)"), q_f = find(Q, "f (GHz)");
  REQUIRE(g_f >= 0);
  REQUIRE(q_f >= 0);
  std::vector<std::array<int, 2>> g_cols(n);
  for (long i = 0; i < n; i++)
  {
    const std::string key = "{G[" + labels[i] + "][1]}";
    g_cols[i] = {find(G, "Re" + key), find(G, "Im" + key)};
  }
  for (std::size_t r = 0; r < Q.n_rows(); r++)
  {
    const double f = Q[q_f].data[r];
    REQUIRE_THAT(G[g_f].data[r], Catch::Matchers::WithinAbs(f, 1.0e-9));
    const std::complex<double> s(0.0, 2.0 * std::numbers::pi * f * 1.0e9);
    Eigen::VectorXcd g(n);
    for (long i = 0; i < n; i++)
    {
      g(i) = {(g_cols[i][0] >= 0) ? G[g_cols[i][0]].data[r] : 0.0,
              (g_cols[i][1] >= 0) ? G[g_cols[i][1]].data[r] : 0.0};
    }
    const Eigen::VectorXcd y = (linv / s + rinv + s * cap).fullPivLu().solve(g);
    const double energy = (y.adjoint() * C_re * y)(0).real();
    REQUIRE(energy > 0.0);
    for (const auto &[idx, C_i] : C_interface)
    {
      const int q_p = find(Q, "p_surf[" + std::to_string(idx) + "]");
      REQUIRE(q_p >= 0);
      const double p = (y.adjoint() * C_i * y)(0).real() / energy;
      INFO("f = " << f << " GHz, interface " << idx << ": circuit " << p
                  << ", surface-Q.csv " << Q[q_p].data[r]);
      CHECK_THAT(p, Catch::Matchers::WithinRel(Q[q_p].data[r], 1.0e-9));
    }
  }
}

TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "coaxial_lumped_anchor_synth: anchor solve of the synthesized circuit",
                 "[Serial][Parallel][Regression]")
{
  // The coaxial line of coaxial_lumped_pec_synth, driven by a 50 Ω lumped port at one end
  // and terminated by an inductive lumped port at the other, which is not excited and has
  // an anchor. Through the driven solver, the exported matrices and orthogonalization
  // matrix must have the anchor column after the port modes, whose coordinates v satisfy
  // (Re L⁻¹ + ν² Re C) v = s e_p on the rows and columns of the basis, at the default
  // screening frequency of the resolved configuration.
  namespace fs = std::filesystem;
  constexpr double L = 1.0e-9, f_min = 0.5;
  const std::string mesh =
      std::string(PALACE_TEST_DATA_DIR) + "/regression/input/coaxial/mesh/coaxial.msh";
  nlohmann::json config = {
      {"Problem", {{"Type", "Driven"}, {"Verbose", 0}, {"Output", temp_dir.string()}}},
      {"Model", {{"Mesh", mesh}, {"L0", 1.0e-3}}},
      {"Domains",
       {{"Materials",
         {{{"Attributes", {1}}, {"Permeability", 1.0}, {"Permittivity", 2.08}}}}}},
      {"Boundaries",
       {{"PEC", {{"Attributes", {2}}}},
        {"LumpedPort",
         {{{"Index", 1},
           {"Attributes", {3}},
           {"R", 50.0},
           {"Direction", "+R"},
           {"Excitation", 1}},
          {{"Index", 2},
           {"Attributes", {4}},
           {"L", L},
           {"Direction", "+R"},
           {"SynthesisAnchor", true}}}}}},
      {"Solver",
       {{"Order", 2},
        {"Device", "CPU"},
        {"Driven",
         {{"MinFreq", f_min},
          {"MaxFreq", 20.0},
          {"FreqStep", 0.5},
          {"AdaptiveTol", 1.0e-4},
          {"AdaptiveCircuitSynthesis", true},
          {"SaveStep", 0}}},
        {"Linear",
         {{"Type", "Default"}, {"KSPType", "GMRES"}, {"Tol", 1.0e-12}, {"MaxIts", 400}}}}}};
  MPI_Comm comm = palace::Mpi::World();
  palace::IoData iodata(config, false);
  // The screening frequency, one tenth of the lowest sweep frequency by default, as the
  // resolved configuration records it.
  const double f_nu =
      palace::IoData::ConcretizeDefaults(
          iodata, config)["Solver"]["Driven"]["AdaptiveCircuitSynthesisAnchorFreq"]
          .get<double>();
  CHECK_THAT(f_nu, Catch::Matchers::WithinRel(0.1 * f_min, 1.0e-12));
  palace::MakeOutputFolder(iodata, comm);
  palace::BlockTimer::Reset();
  palace::Run(iodata, comm, palace::utils::ConfigureOmp());
  palace::Mpi::Barrier(comm);
  if (!palace::Mpi::Root(comm))
  {
    return;
  }

  // A synthesized matrix (column c header = node label, data[r] = M(r, c)).
  auto read = [](const fs::path &p, std::vector<std::string> &labels) -> Eigen::MatrixXd
  {
    REQUIRE(fs::is_regular_file(p));
    palace::TableWithCSVFile w(p.string(), true);
    palace::Table &t = w.table;
    Eigen::MatrixXd M(t.n_rows(), t.n_cols());
    labels.clear();
    for (std::size_t c = 0; c < t.n_cols(); c++)
    {
      labels.push_back(t[c].header_text);
      for (std::size_t r = 0; r < t.n_rows(); r++)
      {
        M(r, c) = t[c].data[r];
      }
    }
    return M;
  };
  std::vector<std::string> labels, labels_R, labels_L;
  const Eigen::MatrixXd C = read(temp_dir / "rom-C-re.csv", labels);
  const Eigen::MatrixXd L_inv = read(temp_dir / "rom-Linv-re.csv", labels_L);
  const Eigen::MatrixXd R = read(temp_dir / "rom-orthogonalization-matrix-R.csv", labels_R);
  REQUIRE(labels.size() >= 3);
  CHECK(labels[0] == "port_1_re");
  CHECK(labels[1] == "port_2_re");
  CHECK(labels[2] == "anchor_2_re");
  CHECK(labels_L == labels);
  const long n = R.rows();
  REQUIRE(R.cols() == n);
  REQUIRE(labels_R.size() == static_cast<std::size_t>(n));
  CHECK(labels_R[2] == "anchor_2_re");
  REQUIRE(C.rows() >= n);

  const double nu = 2.0 * std::numbers::pi * f_nu * 1.0e9;

  // The coordinates of the anchor, with the port rows divided by their diagonal entries.
  Eigen::VectorXd v = R.col(2);
  for (long i = 0; i < 2; i++)
  {
    v(i) /= R(i, i);
  }
  const Eigen::VectorXd r =
      (L_inv.topLeftCorner(n, n) + nu * nu * C.topLeftCorner(n, n)) * v;
  Eigen::VectorXd r_off = r;
  r_off(1) = 0.0;
  INFO("identity residual " << r_off.norm() / std::abs(r(1)));
  CHECK(r_off.norm() <= 1.0e-8 * std::abs(r(1)));
}

TEST_CASE("rational_impedance", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = {"Maximum", "Minimum"};
  palace::test::RunRegressionCase("rational_impedance", "parallel_rlc_rational.json",
                                  "rational", opts);
}

// Eigenmode with a series-RLC rational impedance.
TEST_CASE("rational_impedance_eigen", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("rational_impedance", "series_rlc18_rational_eigen.json",
                                  "series_rlc18_eigen", opts);
}

// The seed of the nonlinear eigensolve of rational_impedance_eigen, without the
// quasi-Newton refinement. Its Robin coefficient has a pole (the 18 GHz notch) inside the
// interpolation window, which the seed freezes at the target instead of interpolating; the
// seed eigenvalue is then within 1% of the mode at ~9.60 + 0.045i GHz (Q = 131 for 108),
// and 4% off with Q = 14 when the coefficient is interpolated. In eig.csv, as for the other
// seed cases below, Re{f} is that of the seed eigenvalue, and Im{f} and Q are those of the
// energy balance of its eigenvector (here Q = 106).
TEST_CASE("rational_impedance_eigen_seed", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("rational_impedance",
                                  "series_rlc18_rational_eigen_seed.json",
                                  "series_rlc18_eigen_seed", opts);
}

// The seed of rational_impedance_eigen_seed with a capacitance in parallel with the
// termination, whose Robin coefficient has a polynomial part of degree 2, exact in the
// seed, and a pole part, which the seed freezes at the target: the seed eigenvalue is
// ~11.41 + 0.032i GHz (Q = 65 from the energy balance), and ~9.96 + 1.35i GHz when the
// whole Robin coefficient is frozen or interpolated.
TEST_CASE("rational_impedance_eigen_seed_shunt", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("rational_impedance",
                                  "series_rlc18_shunt_rational_eigen_seed.json",
                                  "series_rlc18_shunt_eigen_seed", opts);
}

// The seed of rational_impedance_eigen_seed with an admittance 1e-26 s² in parallel with
// the termination (not passive), whose Robin coefficient has a polynomial part of degree 3,
// not exact in the seed: the seed freezes the whole coefficient at the target, with the
// seed eigenvalue ~9.6695 + 0.0004i GHz (Q = 995 from the energy balance), against ~9.6694
// - 0.0035i GHz with only its pole part frozen and ~9.24 + 0.32i GHz with the interpolant
// of the whole coefficient.
TEST_CASE("rational_impedance_eigen_seed_cubic", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("rational_impedance",
                                  "series_rlc18_cubic_rational_eigen_seed.json",
                                  "series_rlc18_cubic_eigen_seed", opts);
}

// The seed of a series RLC termination whose notch (40 GHz) lies above the interpolation
// window: the seed keeps the polynomial interpolant of its Robin coefficient, with the seed
// eigenvalue ~9.9388 - 0.00065i GHz (Q = 4001 from the energy balance), against ~9.9420 +
// 0.0009i GHz with its pole part frozen.
TEST_CASE("rational_impedance_eigen_seed_fit", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("rational_impedance",
                                  "series_rlc40_rational_eigen_seed.json",
                                  "series_rlc40_eigen_seed", opts);
}

TEST_CASE("cpw_lumped_uniform", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.custom_checks["farfield-rE.csv"] = TestFarfield(opts.rtol);
  opts.custom_checks["probe-E.csv"] = CompareComplexValues(opts.rtol, opts.atol);
  opts.custom_checks["probe-B.csv"] = CompareComplexValues(opts.rtol, opts.atol);
  palace::test::RunRegressionCase("cpw", "cpw_lumped_uniform.json", "lumped_uniform", opts);
}

// The cpw_lumped_uniform model with a copper trace instead of a PEC one, at two
// frequencies: an interior conductivity sheet modeled as a single sheet with the admittance
// of both faces ("Crack": false), or as two independent faces ("Crack": true), which carry
// different currents and so give a higher conductor loss.
TEST_CASE("cpw_lumped_conductivity", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-11;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("cpw", "cpw_lumped_conductivity.json",
                                  "lumped_conductivity", opts);
}

TEST_CASE("cpw_lumped_conductivity_crack", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-11;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("cpw", "cpw_lumped_conductivity_crack.json",
                                  "lumped_conductivity_crack", opts);
}

TEST_CASE("cpw_wave_uniform", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = {"Maximum", "Minimum"};
  palace::test::RunRegressionCase("cpw", "cpw_wave_uniform.json", "wave_uniform", opts);
}

// Adaptive frequency sweeps primarily run as structural smoke tests because the greedy
// sample sequence can vary. The wave-port case additionally applies a targeted complex
// S-parameter comparison over every output frequency. Both run on GPU now that the online
// phase reuses reduced wave-port modes and operators (awslabs/palace#375).
TEST_CASE("cpw_lumped_adaptive", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = std::numeric_limits<double>::infinity();
  opts.atol = std::numeric_limits<double>::infinity();
  palace::test::RunRegressionCase("cpw", "cpw_lumped_adaptive.json", "lumped_adaptive",
                                  opts);
}

TEST_CASE("cpw_wave_adaptive", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  // Keep non-port outputs as structural smoke checks because their adaptive interpolation
  // can vary with the greedy sample sequence, but require the complete complex S-parameter
  // response to match the exact-wave-port reference over every output frequency.
  opts.rtol = std::numeric_limits<double>::infinity();
  opts.atol = std::numeric_limits<double>::infinity();
  opts.custom_checks["port-S.csv"] = ComparePortSParameters(1.0e-3, 1.0e-4);
  palace::test::RunRegressionCase("cpw", "cpw_wave_adaptive.json", "wave_adaptive", opts);
}

// Adaptive sweep of a lumped port on a small cube with an "AdaptiveTol" of 1e-6, far below
// the accuracy of the HDM solutions at a linear tolerance of 1e-3. The sweep converges only
// if the samples which the PROM does not reproduce are refined: its outputs must then match
// those of a uniform sweep at a linear tolerance of 1e-12 to "AdaptiveTol". Without the
// refinement, the sampling reaches "AdaptiveMaxSamples" with domain energies off by 1e-4 or
// more. The error indicators depend on the samples.
TEST_CASE("cube_lumped_adaptive_loose", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 0.0;
  opts.excluded_files = {"error-indicators.csv"};
  opts.paraview_fields = false;
  opts.custom_checks["port-V.csv"] = CompareComplexValues(opts.rtol, opts.atol);
  opts.custom_checks["port-I.csv"] = CompareComplexValues(opts.rtol, opts.atol);
  opts.custom_checks["port-S.csv"] = ComparePortSParameters(opts.rtol, opts.atol);
  palace::test::RunRegressionCase("cube", "lumped_adaptive_loose.json",
                                  "lumped_adaptive_loose", opts);
}

TEST_CASE("cpw_lumped_eigen", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  // Drop phase-sensitive port columns and compare κ_ext by magnitude, since its sign is the
  // sign of Re{I}; keep the farfield magnitude check.
  opts.excluded_columns = {"Maximum", "Minimum", "Mean",  "Error (Bkwd.)", "Error (Abs.)",
                           "Re{V[",   "Im{V[",   "Re{I[", "Im{I["};
  opts.abs_columns = {"\u03ba_ext"};
  opts.skip_rowcount = true;
  opts.custom_checks["farfield-rE.csv"] = TestFarfield(opts.rtol);
  palace::test::RunRegressionCase("cpw", "cpw_lumped_eigen.json", "lumped_eigen", opts);
}

// The microstrip loop read as a line on a Djordjevic-Sarkar FR4 substrate (Re ε ≈ 4.3,
// tan δ ≈ 0.02) between wave ports, in an air box whose absorbing faces neighbor only air:
// the air beyond the ends has no material, so it is removed and the end planes become the
// ports. The reference S-parameters are from the constant permittivity ε(ω), with its loss
// tangent, solved at each frequency. Stored energy and frequency-aware error indicators
// use dispersive references. The port modes see the box faces as WavePortPEC here, and as
// absorbing in the adaptive case.
TEST_CASE("microstrip_wave_pec", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("microstrip", "microstrip_wave_pec.json", "wave_pec",
                                  opts);
}

TEST_CASE("microstrip_wave_adaptive", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  // Vertex orders move the indicator min. (~1e-6) by 1e-10; S <= 3e-9, E 4e-10, Norm 6e-6.
  opts.excluded_columns = {"Maximum", "Minimum", "Mean"};
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("microstrip", "microstrip_wave_adaptive.json",
                                  "wave_adaptive", opts);
}

// The port mode of microstrip_wave as a BoundaryMode solve on the end plane, at 10 GHz,
// against the constant permittivity ε(ω) with its loss tangent.
TEST_CASE("microstrip_boundarymode", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("microstrip", "microstrip_boundarymode.json",
                                  "boundarymode", opts);
}

TEST_CASE("cpw_wave_eigen", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  palace::test::RunRegressionCase("cpw", "cpw_wave_eigen.json", "wave_eigen", opts);
}

// --- adapter: same reltol / atol as the cpw eigen block above ---

TEST_CASE("adapter_hybrid", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  palace::test::RunRegressionCase("adapter", "hybrid.json", "hybrid", opts);
}

// Adaptive driven sweep + circuit synthesis with wave ports whose kn(ω) dispersion
// forces the Augmented (rational + auxiliary state) synthesis regime. The raw
// synthesized circuit matrices (rom-Linv/Rinv/C and per-port loads) are excluded from
// comparison: their dimension follows the adaptive sample count and their entries
// depend on the orthogonalized basis, so runs that represent the same physical system
// can differ freely. The physically meaningful regression signal is
// rom-eigenvalues.csv — the eigenvalues of the synthesized L⁻¹/R⁻¹/C system inside the
// trained band (the adapter resonance at 10.526 GHz, Q 30.5, matches the eigenmode
// reference of adapter_hybrid) — together with the end-to-end S-parameter round-trip.
TEST_CASE("adapter_driven_synth", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  // The synthesized-eigenvalue rows track the adaptive greedy sampling: mode count and
  // order drift with the partition, so allow row-count drift and let the custom check pair
  // converged reference eigenpairs with converged actual roots. Require at least 5 rows so
  // a partial loss cannot pass silently. The HDM eigenpair error columns are residual
  // diagnostics, not regression targets.
  opts.skip_rowcount = true;
  opts.min_rows = 5;
  opts.excluded_columns = {"Error (Bkwd.)", "Error (Abs.)"};
  // Synthesis matrices, eigenvectors, and the Y_ref table vary with the greedy sampling and
  // partition, so only their presence is checked; the round-trip below consumes them live.
  opts.unstored_files = {"rom-coupled-S", "rom-coupled-G", "rom-coupled-H"};
  opts.excluded_files = {"rom-Linv",
                         "rom-Rinv",
                         "rom-C-",
                         "rom-portload-",
                         "rom-orthogonalization-matrix-R",
                         "rom-eigenvectors",
                         "rom-port-reference"};
  // Compare the synthesized eigenvalues against the reference: pair each converged
  // reference eigenpair with the nearest converged actual root and check Re{f}, Im{f}, Q.
  opts.custom_checks["rom-eigenvalues.csv"] =
      CompareRomEigenvalues(/*bkwd_max=*/1.0e-6, /*rtol_re=*/1.0e-3, /*rtol_im=*/5.0e-3,
                            /*atol_im=*/1.0e-4, /*rtol_q=*/5.0e-3);
  // End-to-end de-embed/reconnect: reduce the total synthesized pencil to the port
  // terminals, de-embed the reference loads, and confirm the resulting S reproduces the
  // solver's field-derived port-S (a stronger check than the pointwise field-S diff, and
  // one that also catches the dB-scale shift a regressed W would produce). The physical S
  // is partition-independent: |S| matches to ~6e-8 at np=1 and np=2, so a 1e-6 linear
  // tolerance is robust. AdaptiveTol is 1e-6 for this case, so also compare the physical
  // complex S-parameters over all 61 output frequencies, much more tightly than the generic
  // 2% synthesis/eigenvalue tolerance while retaining a small absolute allowance near
  // zeros. custom_checks holds one check per file, so run both from a single entry.
  opts.custom_checks["port-S.csv"] = [round_trip = TestWavePortSRoundTrip(1.0e-6),
                                      compare_s = ComparePortSParameters(1.0e-4, 1.0e-7)](
                                         palace::Table &actual, palace::Table &reference,
                                         const std::filesystem::path &actual_path)
  {
    round_trip(actual, reference, actual_path);
    compare_s(actual, reference, actual_path);
  };
  // No field output is requested in the config.
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("adapter", "driven_synth.json", "driven_synth", opts);
}

// Wave port 2 is Active:false but IncludeInSynthesis:true, i.e. an unloaded matched
// terminal. A reference-only load pencil is synthesized for it so rom-port-reference.csv
// resolves its matched admittance instead of aborting on a missing load. This is a
// crash regression: running to completion with rom-port-reference.csv present is the guard
// (the single-excitation synthesis is low-rank and backend-sensitive, so the loose
// AdaptiveTol keeps the greedy well-conditioned and the synthesized values are
// presence-checked, not value-compared).
TEST_CASE("adapter_driven_synth_inactive", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-11;
  opts.skip_rowcount = true;
  // Presence-only guard: keep just the small files that prove the run completed (notably
  // rom-port-reference.csv, whose synthesis is the path that used to abort). The multi-MB
  // matrices/eigenvectors are dropped rather than stored-but-excluded.
  opts.unstored_files = {
      "rom-coupled-S",   "rom-coupled-G", "rom-coupled-H", "rom-Linv",
      "rom-Rinv",        "rom-C-",        "rom-portload-", "rom-orthogonalization-matrix-R",
      "rom-eigenvectors"};
  opts.excluded_files = {"rom-eigenvalues", "rom-port-reference", "port-S",
                         "error-indicators.csv", "domain-E.csv"};
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("adapter", "driven_synth_inactive.json",
                                  "driven_synth_inactive", opts);
}

namespace
{

// Circuit synthesis of adapter_driven_synth at Order 1, with its vacuum replaced by the
// given material, on [f_min, f_max] GHz at the given AdaptiveTol. Reference-free checks of
// what is written and what is warned about:
//   (1) the S-parameters, the synthesized circuit with its port loads and coupling maps,
//       and the eigenvalue estimates are all written, with finite S-parameters;
//   (2) a warning for each port fit whose residual exceeds AdaptiveTol, and for no other;
//   (3) NaN errors for exactly the eigenvalue estimates which the warning lists, finite
//       errors for the others;
//   (4) the circuit reproduces the S-parameters of the reduced model on the band within the
//       largest port fit residual printed, or AdaptiveTol if every fit meets it: a circuit
//       which is less accurate than its fits report fails.
void CheckAdapterSynthesis(const std::filesystem::path &temp_dir,
                           const nlohmann::json &material, double f_min, double f_max,
                           double tol)
{
  namespace fs = std::filesystem;
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "regression" / "input" / "adapter";
  auto config =
      palace::IoData::ParseAndValidate((dir / "driven_synth.json").string().c_str());
  config["Model"]["Mesh"] = (dir / config["Model"]["Mesh"].get<std::string>()).string();
  config["Problem"]["Output"] = temp_dir.string();
  config["Problem"]["Verbose"] = 0;
  config["Domains"]["Materials"][0].update(material);
  config["Solver"]["Order"] = 1;
  config["Solver"]["Driven"]["MinFreq"] = f_min;
  config["Solver"]["Driven"]["MaxFreq"] = f_max;
  config["Solver"]["Driven"]["AdaptiveTol"] = tol;
  const std::size_t n_freq =
      1 +
      std::lround((f_max - f_min) / config["Solver"]["Driven"]["FreqStep"].get<double>());
  MPI_Comm comm = palace::Mpi::World();
  palace::IoData iodata(config, false);
  palace::MakeOutputFolder(iodata, comm);
  palace::BlockTimer::Reset();
  // What the run prints (on the root), with the standard output restored also when it
  // throws.
  struct Capture
  {
    std::FILE *file = std::tmpfile();
    int saved = -1;
    Capture()
    {
      std::fflush(stdout);
      saved = dup(fileno(stdout));
      dup2(fileno(file), fileno(stdout));
    }
    ~Capture()
    {
      std::fflush(stdout);
      dup2(saved, fileno(stdout));
      close(saved);
      std::fclose(file);
    }
    std::string Text()
    {
      std::fflush(stdout);
      std::rewind(file);
      std::string text;
      for (int c; (c = std::fgetc(file)) != EOF;)
      {
        text.push_back(static_cast<char>(c));
      }
      return text;
    }
  };
  std::string out;
  {
    Capture capture;
    palace::Run(iodata, comm, palace::utils::ConfigureOmp());
    palace::Mpi::Barrier(comm);
    out = capture.Text();
  }
  if (!palace::Mpi::Root(comm))
  {
    return;
  }
  INFO(out.substr(0, 20000));
  auto Column = [](palace::Table &t,
                   const std::string &header) -> const std::vector<double> &
  {
    for (auto &c : t)
    {
      if (c.header_text == header)
      {
        return c.data;
      }
    }
    FAIL("No column " << header);
    return t.begin()->data;
  };

  // (1)
  for (const std::string file :
       {"port-S.csv", "rom-coupled-S.csv", "rom-coupled-G.csv", "rom-coupled-H.csv",
        "rom-eigenvalues.csv", "rom-eigenvectors-re.csv", "rom-port-reference.csv",
        "rom-Linv-re.csv", "rom-Rinv-re.csv", "rom-C-re.csv",
        "rom-portload-waveport_1_re-Linv-re.csv", "rom-portload-waveport_2_re-Linv-re.csv"})
  {
    CAPTURE(file);
    CHECK(fs::is_regular_file(temp_dir / file));
  }
  palace::TableWithCSVFile field((temp_dir / "port-S.csv").string(), true);
  palace::TableWithCSVFile circuit((temp_dir / "rom-coupled-S.csv").string(), true);
  REQUIRE(field.table.n_rows() == n_freq);
  REQUIRE(circuit.table.n_rows() == n_freq);

  // (2)
  double residual_max = 0.0;
  for (const std::string port : {"1", "2"})
  {
    CAPTURE(port);
    const std::regex fit(" Wave port " + port +
                         R"(: (polynomial|augmented) synthesis residual (\S+)( → (\S+))? )"
                         R"(\(tol (\S+?),)");
    std::smatch m;
    REQUIRE(std::regex_search(out, m, fit));
    const double residual = std::stod(m[4].matched ? m[4].str() : m[2].str());
    CAPTURE(residual);
    CHECK(std::abs(std::stod(m[5].str()) - tol) <= 1.0e-12);
    const bool warned =
        std::regex_search(out, std::regex("Wave port " + port +
                                          R"(: augmented synthesis residual \S+ exceeds )"
                                          R"(AdaptiveTol)"));
    CHECK(warned == (residual > tol));
    residual_max = std::max(residual_max, residual);
  }

  // (3)
  std::vector<std::complex<double>> listed;
  const std::regex line(R"(\n f = (\S+) (\S+)i GHz: wave port \d+ has \d+ of \d+ modes)");
  for (auto it = std::sregex_iterator(out.begin(), out.end(), line);
       it != std::sregex_iterator(); ++it)
  {
    listed.emplace_back(std::stod((*it)[1].str()), std::stod((*it)[2].str()));
  }
  CHECK(listed.empty() == (out.find("estimates not evaluated (NaN)") == std::string::npos));
  palace::TableWithCSVFile estimates((temp_dir / "rom-eigenvalues.csv").string(), true);
  const auto &re = Column(estimates.table, "Re{f} (GHz)");
  const auto &im = Column(estimates.table, "Im{f} (GHz)");
  const auto &bkwd = Column(estimates.table, "Error (Bkwd.)");
  const auto &absolute = Column(estimates.table, "Error (Abs.)");
  std::size_t num_nan = 0;
  for (std::size_t r = 0; r < re.size(); r++)
  {
    const std::complex<double> f(re[r], im[r]);
    CAPTURE(f, bkwd[r], absolute[r]);
    CHECK(std::isnan(bkwd[r]) == std::isnan(absolute[r]));
    if (std::isnan(bkwd[r]))
    {
      num_nan++;
      CHECK(std::ranges::any_of(listed, [f](auto g)
                                { return std::abs(g - f) <= 1.0e-6 * std::abs(f); }));
    }
    else
    {
      CHECK(std::isfinite(bkwd[r]));
      CHECK(std::isfinite(absolute[r]));
    }
  }
  CHECK(num_nan == listed.size());

  // (4)
  double error = 0.0;
  for (const std::string ij : {"[1][1]", "[2][1]", "[1][2]", "[2][2]"})
  {
    const auto &db = Column(field.table, "|S" + ij + "| (dB)");
    const auto &deg = Column(field.table, "arg(S" + ij + ") (deg.)");
    const auto &s_re = Column(circuit.table, "Re{S" + ij + "}");
    const auto &s_im = Column(circuit.table, "Im{S" + ij + "}");
    for (std::size_t r = 0; r < db.size(); r++)
    {
      const auto s =
          std::polar(std::pow(10.0, db[r] / 20.0), deg[r] * std::numbers::pi / 180.0);
      CHECK(std::isfinite(std::abs(s)));
      error = std::max(error, std::abs(std::complex<double>(s_re[r], s_im[r]) - s));
    }
  }
  CAPTURE(residual_max, error, num_nan);
  CHECK(error <= std::max(tol, residual_max));
}

}  // namespace

// The resonance of the review of the frequency-dependent materials (a damped Lorentz medium
// at 9.5 GHz, damping 0.2 GHz) inside the band of adapter_driven_synth, at AdaptiveTol 1e-3
// for the run time. The propagation constants of the wave ports in the resonant medium are
// not rational, and their fits miss the tolerance. Next to the resonance the port modes at
// the complex frequencies of some synthesized eigenvalue estimates do not converge.
TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "adapter_driven_synth_lorentz: circuit synthesis through a resonance",
                 "[Serial][Parallel][Regression]")
{
  const nlohmann::json lorentz = {{"Permittivity",
                                   {{"HighFrequencyLimit", 1.0},
                                    {"Terms",
                                     {{{"Type", "Lorentz"},
                                       {"DeltaPermittivity", 0.02},
                                       {"ResonanceFrequency", 9.5},
                                       {"DampingFrequency", 0.2}}}}}}};
  CheckAdapterSynthesis(temp_dir, lorentz, 8.0, 11.0, 1.0e-3);
}

// A weaker resonance (Δε 0.005), on a band around it (9 to 10 GHz) where the fits of the
// port propagation constants meet AdaptiveTol 1e-6. Their pole part, realized on the
// directions of the port mass above the rank tolerance, cancels most of their polynomial
// part: realized on the full mass instead, the polynomial part left the circuit 5e-6 from
// the reduced model.
TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "adapter_driven_synth_lorentz_band: circuit synthesis at a resonance",
                 "[Serial][Parallel][Regression]")
{
  const nlohmann::json lorentz = {{"Permittivity",
                                   {{"HighFrequencyLimit", 1.0},
                                    {"Terms",
                                     {{{"Type", "Lorentz"},
                                       {"DeltaPermittivity", 0.005},
                                       {"ResonanceFrequency", 9.5},
                                       {"DampingFrequency", 0.2}}}}}}};
  CheckAdapterSynthesis(temp_dir, lorentz, 9.0, 10.0, 1.0e-6);
}

// A strongly lossy constant medium (loss tangent 0.95). The modes of the ports are real
// after their phase normalization, up to the noise of the mode solve in one of them: as a
// node of the circuit, that noise left the synthesized pencil numerically singular and its
// S-parameters 3e-5 from the reduced model.
TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "adapter_driven_synth_lossy: circuit synthesis with lossy ports",
                 "[Serial][Parallel][Regression]")
{
  CheckAdapterSynthesis(temp_dir, {{"Permittivity", 1.0}, {"LossTan", 0.95}}, 9.0, 10.0,
                        1.0e-6);
}

// --- transmon: heavy eigen cases. Tagged `[Regression][Long]` so the
// default `ctest -L "^regression$"` sweep skips them (the regression
// block uses TEST_SPEC `[Regression]~[Long]`); CI exercises them via
// the `trigger-long-tests` PR label, which runs `ctest -L "^long$"`.
// Each case takes ~10 minutes at np=2 — hence the dedicated `[Long]`
// modifier and longer per-test TIMEOUT in the CMakeLists registration.

TEST_CASE("transmon_coarse", "[Serial][Parallel][GPU][Regression][Long]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-2;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean",  "Error (Bkwd.)", "Error (Abs.)",
                           "Re{V[",   "Im{V[",   "Re{I[", "Im{I["};
  opts.abs_columns = {"\u03ba_ext"};
  opts.skip_rowcount = true;
  opts.gridfunction_fields = true;
  opts.linear_solver_policy = force_default_solver;
  opts.eigen_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("transmon", "transmon_coarse.json", "transmon_coarse",
                                  opts);
}

TEST_CASE("transmon_amr", "[Serial][Parallel][GPU][Regression][Long]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-2;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean",  "Error (Bkwd.)", "Error (Abs.)",
                           "Re{V[",   "Im{V[",   "Re{I[", "Im{I["};
  opts.abs_columns = {"\u03ba_ext"};
  opts.skip_rowcount = true;
  opts.gridfunction_fields = true;
  opts.linear_solver_policy = force_default_solver;
  opts.eigen_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("transmon", "transmon_amr.json", "transmon_amr", opts);
}

// --- qpu17: the 17-transmon processor of the DemoQPU17 example of DeviceLayout.jl, on a
// 15 mm x 15 mm sapphire chip, with 42 readout, drive, and flux lines terminated by 50 Ω
// lumped ports and the 34 Josephson junctions of its SQUIDs as lumped ports with an
// inductance and a capacitance. input/qpu17/mesh/mesh.jl generates the mesh and the
// configuration files. At Order 2 the model has 7.1M unknowns, and 1.3M on the coarse level
// of the p-multigrid preconditioner. Tagged `[Regression][Long]` like the transmon cases:
// on 64 Graviton4 cores, the uniform case takes 4 minutes and the adaptive case 14. The
// mesh is stored gzip-compressed, which MFEM reads only when it is built with zlib.

// The readout input of the first feedline (port 38), which couples to the line through a
// series capacitor, driven at 4, 6, and 8 GHz: below, between, and in the band of the
// readout resonators and their Purcell filters. Between 24 and 64 processes on Graviton3,
// Graviton4, and x86 nodes, the S-parameters differ by up to 1.2e-7, and the energies by up
// to 8e-6 relative to each one, at most 6% of the tolerances.
TEST_CASE("qpu17_driven_uniform", "[Serial][Parallel][GPU][Regression][Long]")
{
#if !defined(MFEM_USE_ZLIB)
  SKIP("The qpu17 mesh is gzip-compressed, and MFEM is built without zlib");
#endif
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-20;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.custom_checks["port-S.csv"] = [compare_s = ComparePortSParameters(1.0e-4, 1.0e-6)](
                                         palace::Table &actual, palace::Table &reference,
                                         const std::filesystem::path &actual_path)
  {
    compare_s(actual, reference, actual_path);
    // Passivity: the 50 Ω ports (1 to 42) carry away at most the incident power, less what
    // the substrate and the absorbing boundary dissipate.
    for (std::size_t r = 0; r < actual.n_rows(); r++)
    {
      double power = 0.0;
      for (auto &column : actual)
      {
        const std::string &header = column.header_text;
        if (header.starts_with("|S[") && std::stoi(header.substr(3)) <= 42)
        {
          power += std::pow(10.0, column.data[r] / 10.0);
        }
      }
      INFO("row " << r + 1 << ": power carried away by the 50 Ω ports " << power);
      CHECK(power <= 1.0);
    }
  };
  // The incident voltage and current are 10 V and 0.2 A.
  opts.custom_checks["port-V.csv"] = CompareComplexValues(opts.rtol, 1.0e-5);
  opts.custom_checks["port-I.csv"] = CompareComplexValues(opts.rtol, 1.0e-7);
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("qpu17", "qpu17_driven_uniform.json", "driven_uniform",
                                  opts);
}

// A junction of the first transmon of that feedline (port 43) driven with an adaptive sweep
// from 3.745 to 3.77 GHz, with circuit synthesis of the 34 junctions: the 50 Ω lines
// terminate the model, but are left out of the synthesized circuit. The band holds the mode
// at 3.7664 GHz with a Q of 1.41e4 (the dielectric loss) of another transmon, that of
// junctions 61 and 62 (qpu17_eigenmode), which the excited junction barely participates in
// (EPR 7e-6), and the sweep converges with 8 samples. The S-parameters of the junctions,
// which are referenced to the impedance unit (376.7 Ω), reach 1.8e3 near the mode. On 24 to
// 64 processes on Graviton3, Graviton4, and x86 nodes, the sweep takes the same samples,
// and the S-parameters differ by up to 3.5e-4 (2e-7 of the largest at the frequency,
// and 7.7e-5 for those below 1), the energies by 3e-6 relative to each one, and the Q of
// the mode by 6e-8, at most 7% of the tolerances. The port voltages and currents are the
// S-parameters, scaled for each port, so they are only checked to be written.
TEST_CASE("qpu17_driven_synth", "[Serial][Parallel][Regression][Long]")
{
#if !defined(MFEM_USE_ZLIB)
  SKIP("The qpu17 mesh is gzip-compressed, and MFEM is built without zlib");
#endif
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-20;
  opts.skip_rowcount = true;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean", "Error (Bkwd.)", "Error (Abs.)"};
  opts.unstored_files = {"rom-Linv",
                         "rom-Rinv",
                         "rom-C-",
                         "rom-portload-",
                         "rom-orthogonalization-matrix-R",
                         "rom-eigenvectors",
                         "rom-coupled-S",
                         "rom-coupled-G",
                         "rom-coupled-H",
                         "port-V.csv",
                         "port-I.csv"};
  opts.required_unstored_files = {"rom-coupled-S.csv", "rom-coupled-G.csv",
                                  "rom-coupled-H.csv", "port-V.csv", "port-I.csv"};
  opts.excluded_files = {"error-indicators.csv"};
  opts.custom_checks["rom-eigenvalues.csv"] =
      CompareRomEigenvalues(/*bkwd_max=*/1.0e-8, /*rtol_re=*/1.0e-6, /*rtol_im=*/1.0e-3,
                            /*atol_im=*/1.0e-6, /*rtol_q=*/1.0e-3);
  // On 32 to 64 processes on Graviton4 and x86 nodes, the synthesized circuit reproduces
  // the S-parameters of the reduced model to 3e-8 to 1e-7 of the largest at each frequency,
  // and the S-parameters which it exports are rebuilt from its matrices to 1e-7 to 4e-7:
  // near the mode the pencil is nearly singular (condition number up to 6e9), so the
  // rebuild is limited by the precision of the exported matrices.
  opts.custom_checks["port-S.csv"] = [round_trip = TestWavePortCoupledRoundTrip(
                                          1.0e-6, 5.0e-6, /*coupled_ports_only=*/true),
                                      compare_s = ComparePortSParameters(1.0e-4, 1.0e-3)](
                                         palace::Table &actual, palace::Table &reference,
                                         const std::filesystem::path &actual_path)
  {
    round_trip(actual, reference, actual_path);
    compare_s(actual, reference, actual_path);
  };
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("qpu17", "qpu17_driven_synth.json", "driven_synth", opts);
}

// The mode nearest 3.766 GHz, with a subspace of 6 vectors, so that the eigensolver
// converges in one iteration, of 6 linear solves: the mode of qpu17_driven_synth, at 3.7664
// GHz with a Q of 1.41e4, which the synthesized circuit of that case has to 2e-10 in
// frequency and 1e-7 in Q. The two junctions of its transmon each have an energy
// participation of 0.49, and the flux and drive lines of that transmon (ports 29 and 30)
// the shortest external Q, 6.1e7 and 2.4e7. κ_ext, as in the transmon cases, and the energy
// participations are compared by magnitude: their signs, those of the real parts of the
// currents of the ports, are not meaningful for the ports which barely couple to the mode
// (on 192 processes, the participations of junctions 65 and 66, 8e-10, change sign). On 32
// to 192 processes on Graviton4 and x86 nodes, the outputs differ by up to 9e-5 relative to
// each one (the external Q of those ports), less than a tenth of the tolerance.
TEST_CASE("qpu17_eigenmode", "[Serial][Parallel][GPU][Regression][Long]")
{
#if !defined(MFEM_USE_ZLIB)
  SKIP("The qpu17 mesh is gzip-compressed, and MFEM is built without zlib");
#endif
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-16;
  opts.excluded_columns = {"Maximum", "Minimum", "Mean",  "Error (Bkwd.)", "Error (Abs.)",
                           "Re{V[",   "Im{V[",   "Re{I[", "Im{I["};
  opts.abs_columns = {"\u03ba_ext", "p["};
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  opts.eigen_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("qpu17", "qpu17_eigenmode.json", "eigenmode", opts);
}

// adapter_slp is a dormant entry in runtests.jl: the case is listed in
// the conditional block but neither examples/adapter/slp.json nor
// No adapter/slp reference data exists on this branch. Omit until the
// fixtures are added.

// ===========================================================================
// 2D cases.
// ===========================================================================

// cavity2d eigenmode uses the tight 1e-4 / 1e-16 tolerance.
TEST_CASE("cavity2d_eigenmode", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.linear_solver_policy = force_default_solver;
  opts.custom_checks["eig.csv"] = TestUniformLossTangentQ(4.0e-4, opts);
  palace::test::RunRegressionCase("cavity2d", "cavity2d.json", "eigenmode", opts);
}

// NonlinearType: SLP with no nonlinear term must fall back to the linear eigensolver (not
// abort on a null A2), giving the same eigenvalues as cavity2d_eigenmode.
TEST_CASE("cavity2d_eigenmode_slp_fallback", "[Serial][Parallel][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("cavity2d", "eigenmode_slp.json", "eigenmode_slp", opts);
}

// More modes requested than converge in a single iteration of the eigenvalue solver
// ("MaxIts": 1): the converged modes are postprocessed, with a warning, rather than
// aborting. Their leading modes are those of cavity2d_eigenmode.
TEST_CASE("cavity2d_eigenmode_partial", "[Serial][Parallel][Regression]")
{
  constexpr std::size_t num_requested = 20;  // config["Solver"]["Eigenmode"]["N"]
  constexpr std::size_t num_compared = 5;
  constexpr double rtol = 1.0e-4;
  palace::test::RegressionOptions opts;
  opts.rtol = rtol;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.max_rows = num_compared;
  opts.min_rows = num_compared;
  // The error indicators accumulate over the converged modes, whose number depends on the
  // eigenvalue solver.
  opts.excluded_files = {"error-indicators.csv"};
  opts.linear_solver_policy = force_default_solver;
  opts.custom_checks["eig.csv"] =
      [=](palace::Table &actual, palace::Table &reference, const std::filesystem::path &)
  {
    // Fewer modes than requested converged, and all of them are written.
    CHECK(actual.n_rows() >= num_compared);
    CHECK(actual.n_rows() < num_requested);
    auto col = [](palace::Table &t, const std::string &key)
    {
      for (std::size_t c = 0; c < t.n_cols(); ++c)
      {
        if (t[c].header_text.find(key) != std::string::npos)
        {
          return static_cast<int>(c);
        }
      }
      return -1;
    };
    const std::size_t n_rows =
        std::min({actual.n_rows(), reference.n_rows(), num_compared});
    for (const std::string key : {"Re{f}", "Im{f}", "Q"})
    {
      const int a = col(actual, key), r = col(reference, key);
      REQUIRE(a >= 0);
      REQUIRE(r >= 0);
      for (std::size_t i = 0; i < n_rows; i++)
      {
        INFO("column '" << key << "', row " << i + 1);
        CHECK_THAT(actual[a].data[i],
                   Catch::Matchers::WithinRel(reference[r].data[i], rtol));
      }
    }
  };
  palace::test::RunRegressionCase("cavity2d", "eigenmode_partial.json", "eigenmode_partial",
                                  opts);
}

// The cavity filled with a damped Lorentz medium. Each mode solves ω²ε(ω) = ω_b²ε_b for a
// mode ω_b of the cavity at constant ε_b, which the reference matches to 10 digits. The
// error indicators depend on the basis of the degenerate pair and are not compared.
TEST_CASE("cavity2d_eigenmode_lorentz", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-6;
  opts.atol = 1.0e-16;
  opts.excluded_columns = eigen_excluded;
  opts.excluded_files = {"error-indicators.csv"};
  opts.skip_rowcount = true;
  opts.paraview_fields = false;
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("cavity2d", "eigenmode_lorentz.json", "eigenmode_lorentz",
                                  opts);
}

// Coarse 2D driven tolerances (partition- and platform-sensitive).
TEST_CASE("cavity2d_driven", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 2.0e-2;
  opts.atol = 1.0e-8;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("cavity2d", "cavity2d_driven.json", "driven", opts);
}

TEST_CASE("cavity2d_electrostatic", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-10;
  opts.excluded_columns = {"Maximum", "Minimum"};
  palace::test::RunRegressionCase("cavity2d", "cavity2d_electrostatic.json",
                                  "electrostatic", opts);
}

// The surface current gives a uniform B (the inductance is μ₀/2 to 1e-10), which the
// discrete spaces represent exactly: the true error is zero. The indicator then follows the
// relative residual at which CG stops, below its tolerance of 1e-8 (4e-10 to 1.6e-9 on 2-8
// processes, 3e-12 to 1.3e-11 at a tolerance of 1e-10), and is bounded by that tolerance
// rather than compared. The reference-cell 2D curl recovery gave 4.8e-6.
TEST_CASE("cavity2d_magnetostatic", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-10;
  opts.custom_checks["error-indicators.csv"] = TestErrorIndicatorBounds(1.0e-8, false);
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("cavity2d", "cavity2d_magnetostatic.json",
                                  "magnetostatic", opts);
}

TEST_CASE("cavity2d_transient", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-10;
  opts.excluded_columns = {"Maximum", "Minimum"};
  opts.linear_solver_policy = force_default_solver;
  palace::test::RunRegressionCase("cavity2d", "cavity2d_transient.json", "transient", opts);
}

// cpw2d boundary-mode cases: the coordinate-path line integrals are exact for the discrete
// field, so Z_PV only varies with the eigensolver (below 1e-4 across process counts).
TEST_CASE("cpw2d_thin", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-10;  // abstol from the preceding cavity2d block
  opts.excluded_columns = {"Maximum",       "Minimum",          "Mean",
                           "Error (Bkwd.)", "Error (Abs.)",     "Im{kn} (1/m)",
                           "Im{n_eff}",     "Im{Z_PV[1]} (Ohm)"};
  opts.skip_rowcount = true;
  opts.linear_solver_policy = force_default_solver;
  opts.custom_checks["mode-V.csv"] = CompareComplexMagnitudes(opts.rtol, opts.atol);
  // The energies are below atol, so compare them with the relative tolerance only.
  opts.custom_checks["domain-E.csv"] = CompareComplexMagnitudes(opts.rtol, 0.0);
  palace::test::RunRegressionCase("cpw2d", "cpw2d_thin.json", "thin", opts);
}

TEST_CASE("cpw2d_thick_impedance", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-10;
  opts.excluded_columns = {"Maximum",       "Minimum",          "Mean",
                           "Error (Bkwd.)", "Error (Abs.)",     "Im{kn} (1/m)",
                           "Im{n_eff}",     "Im{Z_PV[1]} (Ohm)"};
  opts.skip_rowcount = true;
  opts.linear_solver_policy = force_default_solver;
  // The energies are below atol, so compare them with the relative tolerance only.
  opts.custom_checks["domain-E.csv"] = CompareComplexMagnitudes(opts.rtol, 0.0);
  palace::test::RunRegressionCase("cpw2d", "cpw2d_thick_impedance.json", "thick_impedance",
                                  opts);
}

// The CPW of cpw2d_thick_impedance with finite-conductivity conductors (a 100 nm copper
// film), whose CPW mode (mode 2) is lossy at 5 GHz (arg kₙ = -24 degrees). Its complex
// power-voltage impedance must match the voltage-current impedance of a current loop around
// the center conductor, and have the phase of kₙ: with the longitudinal-field term of the
// Poynting power conjugated wrongly, Re{Z_PV} was 4.8 times too low (issue 1115).
TEST_CASE("cpw2d_thick_conductivity", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-3;
  opts.atol = 1.0e-10;
  // The current around the center conductor nearly vanishes for the other mode (mode 1), so
  // its Z_VI is not reproducible: the Z_VI of mode 2 enters the impedance check instead.
  opts.excluded_columns = {"Maximum",           "Minimum",       "Mean",
                           "Error (Bkwd.)",     "Error (Abs.)",  "Re{Z_VI[1]} (Ohm)",
                           "Im{Z_VI[1]} (Ohm)", "L_VI[1] (H/m)", "C_VI[1] (F/m)"};
  opts.skip_rowcount = true;
  opts.linear_solver_policy = force_default_solver;
  // The energies are below atol, so compare them with the relative tolerance only.
  opts.custom_checks["domain-E.csv"] = CompareComplexMagnitudes(opts.rtol, 0.0);
  opts.custom_checks["mode-Z.csv"] = TestBoundaryModeLossyImpedance(2, opts);
  opts.paraview_fields = false;
  palace::test::RunRegressionCase("cpw2d", "cpw2d_thick_conductivity.json",
                                  "thick_conductivity", opts);
}

// 2D mode analysis from a 3D mesh: back to reltol=1e-4, atol still 1e-10.
TEST_CASE("cpw_wave_2dmode", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-10;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.linear_solver_policy = force_default_solver;
  // The energies are below atol, so compare them with the relative tolerance only.
  opts.custom_checks["domain-E.csv"] = CompareComplexMagnitudes(opts.rtol, 0.0);
  palace::test::RunRegressionCase("cpw", "cpw_wave_2dmode.json", "wave_2dmode", opts);
}

// superconducting_line boundary-mode cases: Mattis-Bardeen Nb films as domains and as
// surface impedance boundaries.
TEST_CASE("superconducting_line_mode", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-10;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.linear_solver_policy = force_default_solver;
  // The energies are below atol, so compare them with the relative tolerance only.
  opts.custom_checks["domain-E.csv"] = CompareComplexMagnitudes(opts.rtol, 0.0);
  palace::test::RunRegressionCase("superconducting_line", "superconducting_line_mode.json",
                                  "mode", opts);
}

TEST_CASE("superconducting_line_mode_surface", "[Serial][Parallel][GPU][Regression]")
{
  palace::test::RegressionOptions opts;
  opts.rtol = 1.0e-4;
  opts.atol = 1.0e-10;
  opts.excluded_columns = eigen_excluded;
  opts.skip_rowcount = true;
  opts.linear_solver_policy = force_default_solver;
  opts.custom_checks["domain-E.csv"] = CompareComplexMagnitudes(opts.rtol, 0.0);
  palace::test::RunRegressionCase("superconducting_line",
                                  "superconducting_line_mode_surface.json", "mode_surface",
                                  opts);
}
