// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE BRIDGE FOR THE SUITE (identification v2, package P2; design note 9.2): a developer
// test executable, built with the unit tests and never installed. It reads a family's
// chains in the bridge's form (test/unit/identificationv2statementio.hpp, FamilyCases:
// binary64 P, closed, X, R, optional fixed and metal_left) and puts them through the
// product's exact filter. The statement's path and the golden layout's writer are stage
// B6's.
//   palace-idv2-bridge filter <family .npz or directory of .npy> <out dir>
// writes per chain <case>#<k>__kept ('<i8', the kept raw indices) and <case>#<k>__Pk
// ('<f8', the kept rows x, y flattened) as .npy files, and one line per family to stdout.

#include <cstdint>
#include <exception>
#include <iostream>
#include <string>
#include "identificationv2statementio.hpp"

using namespace palace;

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

}  // namespace

int main(int argc, char *argv[])
{
  const std::string mode = (argc > 1) ? argv[1] : "";
  if (!((argc == 4 && mode == "filter") ||
        (argc == 5 && mode == "asset" &&
         (std::string(argv[2]) == "r" || std::string(argv[2]) == "a"))))
  {
    std::cerr
        << "usage: palace-idv2-bridge filter <family .npz or directory> <out dir>\n"
           "       palace-idv2-bridge asset r|a <asset .npz or directory> <out dir>\n";
    return 2;
  }
  try
  {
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
