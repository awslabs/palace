// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_TEST_IDENTIFICATION_V2_FIX3D_TESTING_HPP
#define PALACE_TEST_IDENTIFICATION_V2_FIX3D_TESTING_HPP

// THE FIXTURE FIX3D-A's SEAM FOR THE STAGE CASES: the device's IoData, its route on a
// communicator (the preflight pass against the fixture's store, the form of the plan case
// of test-identificationv2fix3d.cpp), the run's inputs beside the fields (the device's
// three target entries and permittivities) and potentials constant on each conductor, and
// the served records in bits.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <span>
#include <sstream>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "driver.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2servingsolve.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2wiring.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"
#include "utils/omp.hpp"
#include "utils/outputdir.hpp"
#include "utils/timer.hpp"
#include "utils/units.hpp"

namespace palace::test::fix3d
{

inline std::filesystem::path FixtureDir()
{
  return std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "fix3d";
}

inline std::filesystem::path StoreDir()
{
  return FixtureDir() / "store";
}

inline std::string BytesIn(const std::filesystem::path &path)
{
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

inline nlohmann::json FixtureConfig()
{
  return nlohmann::json::parse(BytesIn(FixtureDir() / "config-es.json"));
}

// The device's IoData as the seam reads it: its materials and boundaries from
// config-es.json, lengths in um (L0 = 1 um, Lc = 1 um: the mesh as stored), Order 2.
inline IoData FixtureIoData(const std::filesystem::path &out)
{
  const nlohmann::json config = FixtureConfig();
  IoData iodata(Units(1.0e-6, 1.0e-6));
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  for (const auto &material : config["Domains"]["Materials"])
  {
    auto &m = iodata.domains.materials.emplace_back();
    m.attributes = material["Attributes"].get<std::vector<int>>();
    m.epsilon_r.s.fill(material["Permittivity"].get<double>());
  }
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  iodata.model.refinement.max_it = 0;
  iodata.model.mesh = (FixtureDir() / config["Model"]["Mesh"].get<std::string>()).string();
  iodata.problem.output = out.string();
  iodata.solver.order = 2;
  return iodata;
}

// The seam: the device's IoData, its mesh on a communicator and the route of the preflight
// pass against `store` (the fixture's store or a copy of it).
struct Seam
{
  IoData iodata;
  std::unique_ptr<mfem::ParMesh> mesh;
  std::shared_ptr<const identv2::ServingRoute> route;
};
inline Seam SeamOf(MPI_Comm comm, const std::filesystem::path &out,
                   const std::filesystem::path &store = StoreDir())
{
  identv2::StoreReadOptions options;
  options.developer = true;
  const auto index = identv2::ReadStoreIndex(store, options);
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  request.preflight_only = true;
  request.developer = true;
  Seam seam{FixtureIoData(out), nullptr, nullptr};
  mfem::Mesh serial(seam.iodata.model.mesh);
  seam.mesh = std::make_unique<mfem::ParMesh>(comm, serial);
  const identv2::Version4Run v4{store, identv2::StoreRunKind::kElectrostatic};
  seam.route =
      identv2::RouteIdentification(request, seam.iodata, *seam.mesh,
                                   identv2::ProcessOfStoreIndex(index.fields, 1.0), &v4);
  return seam;
}

// The run's inputs beside the fields (the driver's ElectrostaticSolvedRun on this device):
// the configuration's three target entries (SA, MS, MA), the density degree, the
// permittivities of the substrate (attribute 1, 11.45) and the vacuum, R 1.9 um, one mesh
// unit 1 um, volt and joule 1; the density of a sample 1 (Palace's units) unless a case
// sets its own; every stored model placed (PlacingSettings{}).
inline identv2::SolvedRun RunOf(const Seam &seam)
{
  identv2::SolvedRun run;
  run.entries = identv2::owners::OwnerCellsTargetsOf(seam.iodata, {1, 2, 3});
  run.density_degree = identv2::owners::DensityDegree(seam.iodata);
  run.um_per_unit = 1.0, run.nm_per_unit = 1000.0;
  run.density = [](std::int32_t, std::size_t, int, const identv2::Point3 &) { return 1.0; };
  run.epsilon = [](int attribute, mfem::DenseMatrix &eps)
  {
    eps.SetSize(3);
    eps = 0.0;
    eps(0, 0) = eps(1, 1) = eps(2, 2) = (attribute == 1) ? 11.45 : 1.0;
  };
  const double R_um = 1.9;
  run.settings.models.t_um = identv2::kMatchingToleranceR * R_um;
  run.settings.models.length_scale = 1.0;
  run.settings.models.walk.tau = identv2::kInFaceToleranceOverR * R_um;
  run.settings.models.walk.delta_out = identv2::kDeltaOutOverR * R_um;
  run.settings.order = 2, run.settings.R_um = R_um;
  run.options.developer = true;
  run.options.run = identv2::StoreRunKind::kElectrostatic;
  return run;
}

// THE ISLAND'S POTENTIAL (V; x in um): max(0, 1 - r / 6), r the distance to the island's
// rectangle (|x| <= 18, |y| <= 8, z = 0): 1 on the island, 0 on every ground point (each at
// least 6 um from it: the finger ends). `tilt`: tilt x / 60 V added at x > 0, where the
// conductors are then not equipotential (a placement's contact check refuses them there).
inline double IslandPotential(const mfem::Vector &x, double tilt = 0.0)
{
  const double dx = std::max(std::abs(x(0)) - 18.0, 0.0),
               dy = std::max(std::abs(x(1)) - 8.0, 0.0);
  const double r = std::sqrt(dx * dx + dy * dy + x(2) * x(2));
  return std::max(0.0, 1.0 - r / 6.0) + tilt * std::max(x(0), 0.0) / 60.0;
}

// The field parts' potentials on H1 of order 2 (Gauss-Lobatto), one a tilt.
struct Potentials
{
  mfem::H1_FECollection fec;
  mfem::ParFiniteElementSpace fes;
  std::vector<std::unique_ptr<mfem::ParGridFunction>> phi;
  std::vector<const mfem::ParGridFunction *> pointers;
  Potentials(mfem::ParMesh &mesh, const std::vector<double> &tilts)
    : fec(2, mesh.Dimension(), mfem::BasisType::GaussLobatto), fes(&mesh, &fec)
  {
    for (const double tilt : tilts)
    {
      auto &p = phi.emplace_back(std::make_unique<mfem::ParGridFunction>(&fes));
      mfem::FunctionCoefficient c([tilt](const mfem::Vector &x)
                                  { return IslandPotential(x, tilt); });
      p->ProjectCoefficient(c);
      pointers.push_back(p.get());
    }
  }
};

// THE RECORDS IN BITS: per record its integers and words, and every number by its binary64
// bits (two lists are equal to the bit when their texts are equal).
inline std::string RecordBits(std::span<const identv2::ServedRecord> records)
{
  std::ostringstream s;
  const auto bits = [&s](double v) { s << ' ' << std::bit_cast<std::uint64_t>(v); };
  for (const auto &r : records)
  {
    const auto &o = r.record;
    s << o.owner << ' ' << o.row << ' ' << o.field.field << ' ' << int(o.field.part) << ' '
      << int(o.by) << " [" << o.word << "] " << r.run << " [" << r.cell_word << "] "
      << r.cell_device_evaluated << ' ' << r.pieces << ' ' << o.pieces_without_d;
    for (std::size_t T = 0; T < identv2::kServedTypes; T++)
    {
      bits(o.served[T]), bits(o.thin[T]);
    }
    for (const double v : {o.cell_device, o.cell_device_d, o.cell_bar, o.cell_stored,
                           o.residual, o.departure})
    {
      bits(v);
    }
    for (const auto &u : r.units)
    {
      for (const double v : u)
      {
        bits(v);
      }
    }
    s << '\n';
  }
  return s.str();
}

// THE KEPT TABLES OF A RUN (the driver's output folder `postpro`): its CSV tables by name
// and the serving's own record (palace.json's SurfaceResponse V2Serving: the stage's
// counts, each source's coverage by cause and raw by word) as v2serving.json; the run's
// times and memory are not kept.
inline std::map<std::string, std::string> KeptTables(const std::filesystem::path &postpro)
{
  std::map<std::string, std::string> out;
  for (const auto &e : std::filesystem::directory_iterator(postpro))
  {
    if (e.is_regular_file() && e.path().extension() == ".csv")
    {
      out[e.path().filename().string()] = BytesIn(e.path());
    }
  }
  const auto palace = nlohmann::json::parse(BytesIn(postpro / "palace.json"));
  out["v2serving.json"] = palace.at("SurfaceResponse").at("V2Serving").dump(1) + "\n";
  return out;
}

// HOW A KEPT TABLE IS READ: per table its relative bound (a number against its kept number,
// over the larger modulus), and per table the columns (CSV) or keys (JSON) that carry their
// own bound in place of the table's (a column class read apart); the cells, by their CSV
// column or JSON key, that are FREE (not compared: round-off readings, the eigenvector's
// free phase) or compared by their MODULUS (the eigenvector's free sign); a FREE table only
// for its shape.
struct KeptRules
{
  std::map<std::string, double> bound;  // per table
  std::set<std::string> free, modulus, free_tables;
  std::map<std::string, std::map<std::string, double>> column_bound;  // per table
};

// THE ROUND-OFF CELLS (FREE in every problem: a value that is round-off itself carries no
// digit to compare): the serving's ledger closure L5, the contact check's largest passing
// departure and spread (about 1e-16 V over the drive), a Maxwell field's largest imaginary
// share; an eigenmode's imaginary frequency, its Q (1 / round-off for a lossless mode) and
// the eigensolver's errors; a lossless one-port's |S11| in dB (about -3e-7 dB).
inline const std::set<std::string> kRoundOffCells = {"L5",
                                                     "SpreadLargestPassing",
                                                     "ContactLargestPassing",
                                                     "LargestImaginaryShare",
                                                     "Im{f} (GHz)",
                                                     "Q",
                                                     "Error (Bkwd.)",
                                                     "Error (Abs.)",
                                                     "|S[1][1]| (dB)"};

// ONE CELL AGAINST ITS KEPT CELL: text equal (spaces trimmed); a whole number (no '.', 'e'
// or "nan") equal; a number (it reads whole as a double) within `bound` of the larger
// modulus (of the moduli where `modulus`), NaN against NaN. `worst`: the largest relative
// difference met.
inline bool CellsAgree(std::string a, std::string b, double bound, bool modulus,
                       double &worst)
{
  const auto trim = [](std::string &s)
  {
    s.erase(0, s.find_first_not_of(' '));
    s.erase(s.find_last_not_of(' ') + 1);
  };
  trim(a), trim(b);
  const auto number = [](const std::string &s, double &v)
  {
    char *end = nullptr;
    v = std::strtod(s.c_str(), &end);
    return !s.empty() && end == s.c_str() + s.size();
  };
  double x = 0.0, y = 0.0;
  if (!number(a, x) || !number(b, y) || a.find_first_of(".en") == std::string::npos)
  {
    return a == b;
  }
  if (std::isnan(x) || std::isnan(y))
  {
    return std::isnan(x) && std::isnan(y);
  }
  if (modulus)
  {
    x = std::abs(x), y = std::abs(y);
  }
  const double scale = std::max(std::abs(x), std::abs(y));
  const double d = (scale > 0.0) ? std::abs(x - y) / scale : 0.0;
  worst = std::max(worst, d);
  return d <= bound;
}

// A TABLE'S CELLS WITH THEIR NAMES: a CSV table by commas and lines, each cell named by its
// column's header; the JSON record by its punctuation, each value named by its key.
inline std::vector<std::pair<std::string, std::string>> NamedCells(const std::string &text,
                                                                   bool csv)
{
  const std::string cuts = csv ? ",\n" : ",\n:[]{}";
  std::vector<std::pair<std::string, std::string>> out;
  std::vector<std::string> header;
  std::string cell, key;
  std::size_t column = 0, row = 0;
  for (std::size_t i = 0; i <= text.size(); i++)
  {
    const char c = (i < text.size()) ? text[i] : '\n';
    if (cuts.find(c) == std::string::npos)
    {
      cell += c;
      continue;
    }
    std::string name =
        csv ? ((row > 0 && column < header.size()) ? header[column] : "") : key;
    name.erase(0, name.find_first_not_of(" \""));
    name.erase(name.find_last_not_of(" \"") + 1);
    if (csv && row == 0)
    {
      header.push_back(cell);
    }
    if (!csv && c == ':')
    {
      key = cell;
    }
    out.emplace_back(name, cell + c);
    cell.clear();
    column = (c == ',') ? column + 1 : ((c == '\n') ? 0 : column);
    row += (c == '\n') ? 1 : 0;
  }
  return out;
}

// A TABLE AGAINST ITS KEPT FORM (`name` its file): the same cells in the same order, each
// agreeing by `rules`; the cells that disagree, at most 8 told.
inline std::vector<std::string> TableDisagrees(const std::string &name,
                                               const std::string &live,
                                               const std::string &kept,
                                               const KeptRules &rules, double &worst)
{
  const bool csv = name.size() > 4 && name.substr(name.size() - 4) == ".csv";
  const auto L = NamedCells(live, csv), K = NamedCells(kept, csv);
  if (L.size() != K.size())
  {
    return {"cells " + std::to_string(L.size()) + " against " + std::to_string(K.size())};
  }
  const bool table_free = rules.free_tables.count(name) > 0;
  const auto bound = rules.bound.find(name);
  const auto columns = rules.column_bound.find(name);
  std::vector<std::string> told;
  for (std::size_t i = 0; i < L.size(); i++)
  {
    const auto &[n, l] = L[i];
    const auto &k = K[i].second;
    const bool shape = l.back() == k.back();
    const bool skip = table_free || rules.free.count(n) > 0;
    double b = (bound != rules.bound.end()) ? bound->second : -1.0;
    if (columns != rules.column_bound.end() && columns->second.count(n) > 0)
    {
      b = columns->second.at(n);
    }
    if (!shape || (!skip && (b < 0.0 || !CellsAgree(l.substr(0, l.size() - 1),
                                                    k.substr(0, k.size() - 1), b,
                                                    rules.modulus.count(n) > 0, worst))))
    {
      if (told.size() < 8)
      {
        told.push_back("cell " + std::to_string(i) + " [" + n + "]: [" + l + "] against [" +
                       k + "]");
      }
    }
  }
  return told;
}

// THE DEVICE'S CONFIGURATION AS COMMITTED (config-es.json), its mesh and library by their
// absolute paths and its output folder `out`.
inline nlohmann::json EsConfig(const std::filesystem::path &out)
{
  nlohmann::json c = FixtureConfig();
  c["Model"]["Mesh"] = (FixtureDir() / "fix3d-a.msh2").string();
  c["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      (StoreDir() / "process-library.json").string();
  c["Problem"]["Output"] = out.string();
  return c;
}

// THE DRIVER END TO END (palace::Run on every rank, the executable's own path) on
// `config`; its kept tables (KeptTables of its output folder) on the root, none elsewhere.
inline std::map<std::string, std::string> RunDriver(const nlohmann::json &config)
{
  MPI_Comm comm = Mpi::World();
  IoData iodata(config, false);
  MakeOutputFolder(iodata, comm);
  BlockTimer::Reset();
  Run(iodata, comm, utils::ConfigureOmp());
  Mpi::Barrier(comm);
  return Mpi::Root(comm) ? KeptTables(config["Problem"]["Output"].get<std::string>())
                         : std::map<std::string, std::string>{};
}

// EVERY TABLE AGAINST ITS KEPT REFERENCE (on the root; expected-<problem>/ of the fixture,
// every file of it): the same tables, every cell agreeing (CellsAgree at `bound`); the
// largest relative difference met is printed. With PALACE_FIX3D_KEEP set to a folder, the
// run's tables are written to <folder>/expected-<problem>/ instead (the references' make)
// and nothing is compared.
inline void CheckAgainstKept(const std::map<std::string, std::string> &live,
                             const std::string &problem, const KeptRules &rules)
{
  if (!Mpi::Root(Mpi::World()))
  {
    return;
  }
  const auto dir = FixtureDir() / ("expected-" + problem);
  if (const char *keep = std::getenv("PALACE_FIX3D_KEEP"))
  {
    const auto to = std::filesystem::path(keep) / ("expected-" + problem);
    std::filesystem::create_directories(to);
    for (const auto &[name, text] : live)
    {
      std::ofstream(to / name, std::ios::binary) << text;
    }
    WARN("the run's tables written to " << to.string() << ", not compared");
    return;
  }
  std::set<std::string> kept, made;
  for (const auto &e : std::filesystem::directory_iterator(dir))
  {
    kept.insert(e.path().filename().string());
  }
  for (const auto &[name, text] : live)
  {
    made.insert(name);
  }
  CHECK(made == kept);
  double worst = 0.0;
  for (const auto &[name, text] : live)
  {
    if (kept.count(name) == 0)
    {
      continue;
    }
    const auto told = TableDisagrees(name, text, BytesIn(dir / name), rules, worst);
    std::string words;
    for (const auto &t : told)
    {
      words += t + "\n";
    }
    CAPTURE(name, words);
    CHECK(told.empty());
  }
  Mpi::Print(Mpi::World(),
             "fix3d {}: {:d} tables against the kept references: the largest relative "
             "difference {:.3e}\n",
             problem, live.size(), worst);
}

}  // namespace palace::test::fix3d

#endif  // PALACE_TEST_IDENTIFICATION_V2_FIX3D_TESTING_HPP
