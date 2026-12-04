// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE BRIDGE FOR THE SUITE (identification v2, package P2; design note 9.2): a developer
// test executable, built with the unit tests and never installed. It reads a family's
// chains in the bridge's form (test/unit/identificationv2statementio.hpp, FamilyCases:
// binary64 P, closed, X, R, optional fixed and metal_left) and puts them through the
// product's exact filter. The statement's path (stage B6, design note 9.2, G1):
//   palace-idv2-bridge fullread <set's stage-A inputs .npz> <points .npz> <out dir>
//   [<stage-A asset>]
// reads worker A's <set>-in.npz (per chain P after the harness's exact filter, closed,
// metal_left, the guard's X; its .index.json names each chain's family and case) case by
// case through Classify (StageA, then StageB with each chain's context = every other
// chain's nodes of its case, built here), then Read at the chain's points (the harness's
// design points, gate_wrappers.py points): the read mode's per-point columns; with a
// stage-A asset the context built here is compared with the asset's 'others' (stderr).
// gate_wrappers.py lays the columns out as the goldens (layout) and compares (golden, g1).
//   palace-idv2-bridge filter <family .npz or directory of .npy> <out dir>
// writes per chain <case>#<k>__kept ('<i8', the kept raw indices) and <case>#<k>__Pk
// ('<f8', the kept rows x, y flattened) as .npy files, and one line per family to stdout.
// The chips' modes (stage B5; design note G7 (i), G13): classify (StageA and StageB on a
// set's or a chip's stage-A inputs, out/a and out/r as the assets' columns), chip
// (ClassifyChains on a pass's dump as the seam runs it: out/dump the statement's files,
// out/r and out/a) and select (chains of a column set by index, in order).
// The shim's process (stage B6, design note 9.2, N2): palace-idv2-bridge serve answers
// cpp_statement.py (the harness's classifier module) on stdin / stdout, one message per
// request (framing at ReadMessage):
//   classify  P ('<f8' rows x, y), P.off ('<i8'), closed, metal_left ('|u1'), X ('<f8')
//             -> readings: id ('<i8') and the per-chain asset's columns of the chains,
//             read by Classify with every other chain's nodes as context; kept under id;
//   read      id, k ('<i8'), q ('<f8') -> points: Read of kept chain k at q (the read
//             mode's columns, the guard on the chain's guard_X);
//   drop      id -> dropped (the readings of id forgotten).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <exception>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>
#include "identificationv2statementio.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2mesh.hpp"
#include "stageb-testing.hpp"

using namespace palace;
using identv2::stagebtest::ReadOfAsset;

namespace palace::identv2::owners
{
// The P4 mode (bridgeownercells.cpp).
int OwnerCellsMode(const std::filesystem::path &in, const std::filesystem::path &out);
}  // namespace palace::identv2::owners
using identv2::stagebtest::SiteTally;

namespace
{

// The family's chains through the filter, as columns of the out directory.
identv2::io::Columns FilterFamily(const identv2::io::Columns &family, std::size_t &chains)
{
  identv2::io::Columns out;
  for (const auto &fc : identv2::io::FamilyCases(family))
  {
    for (std::size_t k = 0; k < fc.kept.size(); k++)
    {
      const std::string c = fc.name + "#" + std::to_string(k);
      const std::vector<std::int64_t> kept(fc.kept[k].begin(), fc.kept[k].end());
      npy::NpyArray a;
      a.descr = "<i8";
      a.shape = {kept.size()};
      a.data.assign(reinterpret_cast<const char *>(kept.data()),
                    kept.size() * sizeof(std::int64_t));
      out[c + "__kept"] = std::move(a);
      out[c + "__Pk"] = npy::Float64Array({kept.size(), 2}, fc.input.chains[k].P);
      chains++;
    }
  }
  return out;
}

// An asset read into the structs (r: ChainReading, a: the stage-A chains) and written back.
identv2::io::Columns AssetRoundTrip(char kind, const std::string &path, std::size_t &chains)
{
  const auto columns = identv2::io::ReadColumns(path);
  if (kind == 'a')
  {
    const auto a = identv2::io::StageAFromColumns(columns);
    chains = a.size();
    return identv2::io::StageAColumns(a);
  }
  const auto r = identv2::io::ReadingsFromColumns(columns);
  chains = r.size();
  return identv2::io::ReadingColumns(r);
}

// A stage-A asset's chains through STAGE B (B's feed until stage A's code exists, design
// note 11.5): per chain a Guard on the asset's X, StageB on its atoms, context nodes and
// metal_left; the readings as the per-chain asset's columns.
identv2::io::Columns StageBOfAsset(const std::string &path, std::size_t &chains)
{
  auto in = identv2::io::StageAFromColumns(identv2::io::ReadColumns(path));
  std::vector<identv2::ChainReading> out;
  out.reserve(in.size());
  for (auto &c : in)
  {
    const identv2::Guard guard(c.X);
    out.push_back(identv2::StageB(guard, std::move(c.atoms), c.others, c.metal_left));
  }
  chains = out.size();
  return identv2::io::ReadingColumns(out);
}

// THE STAGE-A INPUTS of a set or a chip (<set>-in.npz: stagea_inputs.py's, or worker A's
// chip gate inputs): per chain P (rows x, y as classify_chain read them), closed,
// metal_left and the guard's X.
struct InputChain
{
  identv2::StatementChain chain;
  double X = 0.0;
};
template <class T>
std::vector<T> Values(const identv2::io::Columns &cols, const std::string &name)
{
  const auto &a = cols.at(name);
  std::vector<T> v(a.data.size() / sizeof(T));
  std::memcpy(v.data(), a.data.data(), v.size() * sizeof(T));
  return v;
}
std::vector<InputChain> InputChains(const std::string &path)
{
  const auto cols = identv2::io::ReadColumns(path);
  const auto P = Values<double>(cols, "P"), X = Values<double>(cols, "guard_X");
  const auto off = Values<std::int64_t>(cols, "P.off");
  const auto closed = Values<std::uint8_t>(cols, "closed");
  const auto left = Values<std::uint8_t>(cols, "metal_left");
  std::vector<InputChain> in;
  for (std::size_t k = 0; k + 1 < off.size(); k++)
  {
    in.push_back({{std::vector<double>(P.begin() + off[k], P.begin() + off[k + 1]),
                   closed[k] != 0, left[k] != 0},
                  X[k]});
  }
  return in;
}

// THE STATEMENT ON A SET'S OR A CHIP'S OWN INPUTS (design note G7 (i), G13): per chain a
// Guard on its X, StageA on its input, StageB with the stage-A asset's context nodes; out/a
// the stage-A columns (the asset's 'others'), out/r the per-chain asset's.
void ClassifyOfInputs(const std::string &inputs, const std::string &asset,
                      const fs::path &out, std::size_t &chains)
{
  const auto in = InputChains(inputs);
  auto a = identv2::io::StageAFromColumns(identv2::io::ReadColumns(asset));
  if (a.size() != in.size())
  {
    throw std::runtime_error("classify: the inputs and the stage-A asset differ in chains");
  }
  std::vector<identv2::ChainReading> r;
  for (std::size_t k = 0; k < in.size(); k++)
  {
    const identv2::Guard guard(in[k].X);
    a[k].atoms = identv2::StageA(guard, in[k].chain);
    r.push_back(identv2::StageB(guard, a[k].atoms, a[k].others, in[k].chain.metal_left));
  }
  identv2::io::WriteColumns(out / "a", identv2::io::StageAColumns(a));
  identv2::io::WriteColumns(out / "r", identv2::io::ReadingColumns(r));
  chains = in.size();
}

// THE FIRST FULL READING (design note 9.2, G1; stage B6): the C++ statement end to end on a
// set's inputs, case by case (the chains of one family and case tag, consecutive in the
// index); see the header. Returns the read mode's per-point columns, chains in order.
identv2::io::Columns FullRead(const std::string &inputs, const fs::path &points,
                              const std::string &asset, std::size_t &chains)
{
  const auto in = InputChains(inputs);
  auto index_path = fs::path(inputs);
  std::ifstream index_file(index_path.replace_extension(".index.json"));
  const auto index = nlohmann::json::parse(index_file).at("chains");
  const auto pc = identv2::io::ReadColumns(points);
  const auto q = npy::Float64Values(pc.at("q"));
  const auto off = Values<std::int64_t>(pc, "q.off");
  const auto a = asset.empty()
                     ? std::vector<identv2::io::StageAChain>{}
                     : identv2::io::StageAFromColumns(identv2::io::ReadColumns(asset));
  if (index.size() != in.size() || off.size() != in.size() + 1 ||
      (!a.empty() && a.size() != in.size()))
  {
    throw std::runtime_error("fullread: the inputs, their index, the points or the asset "
                             "differ in chains");
  }
  identv2::PointReading all;
  std::size_t context_differs = 0;
  for (std::size_t first = 0, last = 0; first < in.size(); first = last)
  {
    while (last < in.size() && index[last][0] == index[first][0] &&
           index[last][1] == index[first][1])
    {
      last++;
    }
    identv2::StatementInput input;
    input.X = in[first].X;
    for (std::size_t k = first; k < last; k++)
    {
      if (in[k].X != input.X)
      {
        throw std::runtime_error("fullread: the chains of a case differ in the guard's X");
      }
      input.chains.push_back(in[k].chain);
    }
    // the context [10ah:1355]: every other chain's nodes, in the case's order
    for (std::size_t k = first; k < last; k++)
    {
      auto &others = input.others.emplace_back();
      for (std::size_t j = first; j < last; j++)
      {
        if (j != k)
        {
          others.insert(others.end(), in[j].chain.P.begin(), in[j].chain.P.end());
        }
      }
      context_differs += (!a.empty() && a[k].others != others) ? 1 : 0;
    }
    const auto readings = identv2::Classify(input);
    const identv2::Guard guard(input.X);
    for (std::size_t k = first; k < last; k++)
    {
      const std::span<const double> at(q.data() + off[k], q.data() + off[k + 1]);
      identv2::stagebtest::AppendPoints(all, identv2::Read(guard, readings[k - first], at));
    }
  }
  if (!a.empty())
  {
    std::cerr << "fullread: the context built of " << context_differs << " of " << in.size()
              << " chains differs from the stage-A asset's\n";
  }
  chains = in.size();
  return identv2::stagebtest::PointColumns(all, off);
}

// P1's dump of a pass read back into what ClassifyChains reads (P1's AppendChain: per chain
// its raw nodes in walk order, its pieces, its kept raw indices, its loop flag): the node
// positions (raw_xyz), the pieces' metal normals (piece_nmetal), X and R (perimeter.json's
// nondimensional ones, binary64 round trips) and the mesh length scale.
struct DumpedStage
{
  identv2::EdgeClassification classification;
  identv2::ChainSet chains;
  double X = 0.0, R = 0.0, length_scale = 1.0;
};
DumpedStage ReadDump(const fs::path &dir)
{
  auto file = [&](const char *name)
  {
    std::ifstream f(dir / name, std::ios::binary);
    return npy::ParseNpy(std::string(std::istreambuf_iterator<char>(f), {}));
  };
  auto i64 = [&](const char *name)
  {
    const auto a = file(name);
    std::vector<std::int64_t> v(a.data.size() / sizeof(std::int64_t));
    std::memcpy(v.data(), a.data.data(), v.size() * sizeof(std::int64_t));
    return v;
  };
  const auto raw = npy::Float64Values(file("raw_xyz.npy"));
  const auto nm = npy::Float64Values(file("piece_nmetal.npy"));
  const auto off = i64("chain_offsets.npy"), kept = i64("kept.npy"),
             koff = i64("kept_offsets.npy");
  const std::string loop = file("chain_loop.npy").data;
  DumpedStage d;
  for (std::size_t i = 0; 3 * i + 2 < raw.size(); i++)
  {
    d.classification.node.push_back({raw[3 * i], raw[3 * i + 1], raw[3 * i + 2]});
  }
  for (std::size_t i = 0; 3 * i + 2 < nm.size(); i++)
  {
    d.classification.n_metal.push_back({nm[3 * i], nm[3 * i + 1], nm[3 * i + 2]});
  }
  std::int64_t piece = 0;
  for (std::size_t k = 0; k + 1 < off.size(); k++)
  {
    identv2::EdgeChain ch;
    ch.loop = loop.at(k) != 0;
    for (std::int64_t i = off[k]; i < off[k + 1]; i++)
    {
      ch.node.push_back(i);
    }
    for (std::int64_t j = 0; j < (off[k + 1] - off[k]) - (ch.loop ? 0 : 1); j++)
    {
      ch.piece.push_back(piece++);
    }
    for (std::int64_t j = koff[k]; j < koff[k + 1]; j++)
    {
      ch.kept.push_back(std::size_t(kept[j]));
    }
    d.chains.chains.push_back(std::move(ch));
  }
  if (std::size_t(piece) != d.classification.n_metal.size())
  {
    throw std::runtime_error("chip: the dump's pieces are not its chains'");
  }
  std::ifstream table(dir / "perimeter.json");
  const auto perimeter = nlohmann::json::parse(table);
  d.X = perimeter.at("Nondimensional").at("X").get<double>();
  d.R = perimeter.at("Nondimensional").at("R").get<double>();
  d.length_scale = perimeter.at("MeshLengthRelativeScale").get<double>();
  return d;
}

// THE STATEMENT STAGE ON A PASS'S DUMP (design note G7, G13): ClassifyChains on P1's dumped
// chains, as the seam runs it: out/dump the statement's files (StatementDumpFiles of the
// dump's points: byte-equal to the run's own statement_*.npy when the bridge computes what
// the seam did; the fold's files of no decision: P1's dump holds no triangles to decide
// on), out/r every chain's reading as the per-chain asset's columns (P1's order), out/a the
// atoms with no context nodes (ClassifyChains keeps them inside).
void ChipOfDump(const fs::path &dump, const fs::path &out, std::size_t &chains)
{
  const auto d = ReadDump(dump);
  const auto stage = identv2::ClassifyChains(d.classification, d.chains, d.X, d.R);
  const auto points =
      identv2::StatementDumpPointsOf(stage, d.classification, d.chains, d.length_scale);
  fs::create_directories(out / "dump");
  identv2::WriteEdgeStageDump(
      out / "dump", identv2::StatementDumpFiles(identv2::StatementDumpArrays(stage, points),
                                                identv2::FoldDecision{}, std::string()));
  std::vector<identv2::ChainReading> r;
  std::vector<identv2::io::StageAChain> a;
  for (const auto &c : stage.chains)
  {
    r.push_back(c.reading);
    a.push_back({c.reading.atoms, {}, c.reading.metal_left, c.reading.guard_X});
  }
  identv2::io::WriteColumns(out / "r", identv2::io::ReadingColumns(r));
  identv2::io::WriteColumns(out / "a", identv2::io::StageAColumns(a));
  chains = stage.chains.size();
}

// Chains of a column set picked by index, in the given order (one index a line), written
// back (kind r: readings; a: stage-A chains, with no_others their context nodes dropped).
void SelectChains(char kind, const std::string &columns, const std::string &list,
                  const fs::path &out, bool no_others, std::size_t &chains)
{
  std::vector<std::size_t> pick;
  std::ifstream f(list);
  for (std::size_t k; f >> k;)
  {
    pick.push_back(k);
  }
  const auto cols = identv2::io::ReadColumns(columns);
  if (kind == 'a')
  {
    const auto all = identv2::io::StageAFromColumns(cols);
    std::vector<identv2::io::StageAChain> sel;
    for (const auto k : pick)
    {
      sel.push_back(all.at(k));
      if (no_others)
      {
        sel.back().others.clear();
      }
    }
    identv2::io::WriteColumns(out, identv2::io::StageAColumns(sel));
  }
  else
  {
    const auto all = identv2::io::ReadingsFromColumns(cols);
    std::vector<identv2::ChainReading> sel;
    for (const auto k : pick)
    {
      sel.push_back(all.at(k));
    }
    identv2::io::WriteColumns(out, identv2::io::ReadingColumns(sel));
  }
  chains = pick.size();
}

// THE SHIM'S PROCESS (design note 9.2, N2; stage B6): serve answers the requests of the
// harness's classifier module cpp_statement.py on stdin, one message each on stdout, until
// stdin ends. A message: its op (u32 length, bytes), its entries' count (u32), per entry a
// name (u32 length, bytes) and one .npy file (u64 length, bytes); integers little-endian.
std::string ReadBytes(std::istream &in, std::uint64_t n)
{
  std::string s(n, '\0');
  if (!in.read(s.data(), static_cast<std::streamsize>(n)))
  {
    throw std::runtime_error("serve: a request ends early");
  }
  return s;
}
std::uint64_t ReadWord(std::istream &in, int bytes)
{
  const auto s = ReadBytes(in, bytes);
  std::uint64_t v = 0;
  for (int i = bytes - 1; i >= 0; i--)
  {
    v = (v << 8) | static_cast<unsigned char>(s[i]);
  }
  return v;
}

// One message; false at the end of stdin before its first byte.
bool ReadMessage(std::istream &in, std::string &op, identv2::io::Columns &cols)
{
  if (in.peek() == std::char_traits<char>::eof())
  {
    return false;
  }
  op = ReadBytes(in, ReadWord(in, 4));
  cols.clear();
  for (auto n = ReadWord(in, 4); n > 0; n--)
  {
    const auto name = ReadBytes(in, ReadWord(in, 4));
    cols[name] = npy::ParseNpy(ReadBytes(in, ReadWord(in, 8)));
  }
  return true;
}
void WriteWord(std::ostream &out, std::uint64_t v, int bytes)
{
  for (int i = 0; i < bytes; i++, v >>= 8)
  {
    out.put(static_cast<char>(v & 0xff));
  }
}
void WriteMessage(std::ostream &out, const std::string &op,
                  const identv2::io::Columns &cols)
{
  WriteWord(out, op.size(), 4);
  out << op;
  WriteWord(out, cols.size(), 4);
  for (const auto &[name, a] : cols)
  {
    const auto file = npy::FormatNpy(a);
    WriteWord(out, name.size(), 4);
    out << name;
    WriteWord(out, file.size(), 8);
    out << file;
  }
  if (!out.flush())
  {
    throw std::runtime_error("serve: an answer could not be written");
  }
}

// The classify request's chains (P as the caller gives it, closed, metal_left) and X; each
// chain's context is every other chain's nodes, in order [10ah:1355].
identv2::StatementInput ServedInput(const identv2::io::Columns &cols)
{
  identv2::StatementInput input;
  input.X = npy::Float64Values(cols.at("X")).at(0);
  const auto P = npy::Float64Values(cols.at("P"));
  const auto off = Values<std::int64_t>(cols, "P.off");
  const auto closed = Values<std::uint8_t>(cols, "closed");
  const auto left = Values<std::uint8_t>(cols, "metal_left");
  if (off.empty() || off.front() != 0 ||
      off.back() != static_cast<std::int64_t>(P.size()) ||
      !std::is_sorted(off.begin(), off.end()))
  {
    throw std::runtime_error("serve: P.off is not the CSR of P");
  }
  for (std::size_t k = 0; k + 1 < off.size(); k++)
  {
    input.chains.push_back({std::vector<double>(P.begin() + off[k], P.begin() + off[k + 1]),
                            closed.at(k) != 0, left.at(k) != 0});
  }
  for (std::size_t k = 0; k < input.chains.size(); k++)
  {
    auto &others = input.others.emplace_back();
    for (std::size_t j = 0; j < input.chains.size(); j++)
    {
      if (j != k)
      {
        const auto &Pj = input.chains[j].P;
        others.insert(others.end(), Pj.begin(), Pj.end());
      }
    }
  }
  return input;
}

// One request answered (the ops in the header); the readings of a classify kept under its
// id (next, never reused).
void ServeOne(const std::string &op, const identv2::io::Columns &cols, std::ostream &out,
              std::map<std::int64_t, std::vector<identv2::ChainReading>> &kept,
              std::int64_t &next)
{
  if (op == "classify")
  {
    auto readings = identv2::Classify(ServedInput(cols));
    auto answer = identv2::io::ReadingColumns(readings);
    const std::int64_t id = next++;
    answer["id"] = identv2::stagebtest::Typed("<i8", std::vector<std::int64_t>{id});
    kept.emplace(id, std::move(readings));
    return WriteMessage(out, "readings", answer);
  }
  const auto id = Values<std::int64_t>(cols, "id").at(0);
  if (op == "drop")
  {
    kept.erase(id);
    return WriteMessage(out, "dropped", {});
  }
  if (op != "read")
  {
    throw std::runtime_error("serve: no op '" + op + "'");
  }
  const auto &reading = kept.at(id).at(Values<std::int64_t>(cols, "k").at(0));
  const auto q = npy::Float64Values(cols.at("q"));
  const identv2::Guard guard(reading.guard_X);
  WriteMessage(out, "points",
               identv2::stagebtest::PointColumns(identv2::Read(guard, reading, q),
                                                 {0, static_cast<std::int64_t>(q.size())}));
}

// The requests until stdin ends; a failed request answers 'error: <what>' and the process
// goes on (a message cut short ends it with the error on stderr).
int Serve(std::istream &in, std::ostream &out)
{
  std::map<std::int64_t, std::vector<identv2::ChainReading>> kept;
  std::int64_t next = 0;
  std::string op;
  identv2::io::Columns cols;
  while (ReadMessage(in, op, cols))
  {
    try
    {
      ServeOne(op, cols, out, kept, next);
    }
    catch (const std::exception &e)
    {
      WriteMessage(out, std::string("error: ") + e.what(), {});
    }
  }
  return 0;
}

}  // namespace

int main(int argc, char *argv[])
{
  const std::string mode = (argc > 1) ? argv[1] : "";
  if (!((argc == 4 && (mode == "filter" || mode == "stageb" || mode == "ownercells")) ||
        (argc == 5 && mode == "read") || (argc == 4 && mode == "record") ||
        ((argc == 5 || argc == 6) && mode == "fullread") ||
        (argc == 5 && mode == "asset" &&
         (std::string(argv[2]) == "r" || std::string(argv[2]) == "a")) ||
        (argc == 5 && mode == "classify") || (argc == 4 && mode == "chip") ||
        (argc == 2 && mode == "serve") ||
        ((argc == 6 || argc == 7) && mode == "select" &&
         (std::string(argv[2]) == "r" || std::string(argv[2]) == "a"))))
  {
    std::cerr
        << "usage: palace-idv2-bridge filter <family .npz or directory> <out dir>\n"
           "       palace-idv2-bridge asset r|a <asset .npz or directory> <out dir>\n"
           "       palace-idv2-bridge stageb <stage-A asset .npz or directory> <out dir>\n"
           "       palace-idv2-bridge read <stage-A asset> <points .npz or directory> <out "
           "dir>\n"
           "       palace-idv2-bridge record <stage-A asset> <points .npz or directory>\n"
           "       palace-idv2-bridge fullread <stage-A inputs .npz> <points .npz>\n"
           "                          <out dir> [<stage-A asset>]\n"
           "       palace-idv2-bridge classify <stage-A inputs .npz> <stage-A asset> <out "
           "dir>\n"
           "       palace-idv2-bridge chip <a pass's dump directory> <out dir>\n"
           "       palace-idv2-bridge select r|a <columns> <index list> <out dir> "
           "[--no-others]\n"
           "       palace-idv2-bridge serve (cpp_statement.py's process: stdin / stdout)\n"
           "       palace-idv2-bridge ownercells <P4's arrays .npz or directory> <out "
           "dir>\n";
    return 2;
  }
  try
  {
    if (mode == "ownercells")
    {
      return identv2::owners::OwnerCellsMode(argv[2], argv[3]);
    }
    if (mode == "serve")
    {
      std::ios::sync_with_stdio(false);
      return Serve(std::cin, std::cout);
    }
    if (mode == "record")
    {
      // the guard's tally of stage B and read() per call string, to stdout
      std::size_t chains = 0;
      SiteTally tally;
      ReadOfAsset(argv[2], argv[3], chains, &tally);
      std::cout << "# bridge record: " << argv[2] << ": " << chains << " chains\n";
      for (const auto &[site, r] : tally.rows)
      {
        std::cout << site << "\t" << r.calls << "\t" << r.values << "\t" << r.inside << "\t"
                  << r.flipped << "\t" << std::setprecision(17) << r.min_q << "\t"
                  << r.max_raise << "\t" << r.raised << "\n";
      }
      return 0;
    }
    if (mode == "read")
    {
      std::size_t chains = 0;
      identv2::io::WriteColumns(argv[4], ReadOfAsset(argv[2], argv[3], chains));
      std::cout << "bridge read: " << argv[2] << ": " << chains << " chains -> " << argv[4]
                << "\n";
      return 0;
    }
    if (mode == "fullread")
    {
      std::size_t chains = 0;
      identv2::io::WriteColumns(
          argv[4], FullRead(argv[2], argv[3], (argc == 6) ? argv[5] : "", chains));
      std::cout << "bridge fullread: " << argv[2] << ": " << chains << " chains -> "
                << argv[4] << "\n";
      return 0;
    }
    if (mode == "stageb")
    {
      std::size_t chains = 0;
      identv2::io::WriteColumns(argv[3], StageBOfAsset(argv[2], chains));
      std::cout << "bridge stageb: " << argv[2] << ": " << chains << " chains -> "
                << argv[3] << "\n";
      return 0;
    }
    if (mode == "classify" || mode == "chip" || mode == "select")
    {
      std::size_t chains = 0;
      if (mode == "classify")
      {
        ClassifyOfInputs(argv[2], argv[3], argv[4], chains);
      }
      else if (mode == "chip")
      {
        ChipOfDump(argv[2], argv[3], chains);
      }
      else
      {
        SelectChains(argv[2][0], argv[3], argv[4], argv[5],
                     argc == 7 && std::string(argv[6]) == "--no-others", chains);
      }
      std::cout << "bridge " << mode << ": " << argv[2] << ": " << chains << " chains\n";
      return 0;
    }
    if (mode == "asset")
    {
      std::size_t chains = 0;
      identv2::io::WriteColumns(argv[4], AssetRoundTrip(argv[2][0], argv[3], chains));
      std::cout << "bridge asset: " << argv[3] << ": " << chains << " chains -> " << argv[4]
                << "\n";
      return 0;
    }
    std::size_t chains = 0;
    const auto out = FilterFamily(identv2::io::ReadColumns(argv[2]), chains);
    identv2::io::WriteColumns(argv[3], out);
    std::cout << "bridge filter: " << argv[2] << ": " << chains << " chains -> " << argv[3]
              << "\n";
  }
  catch (const std::exception &e)
  {
    std::cerr << "bridge filter: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
