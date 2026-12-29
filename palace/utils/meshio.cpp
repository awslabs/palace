// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "meshio.hpp"

#include <array>
#include <cstdint>
#include <limits>
#include <system_error>
#include <unordered_map>
#include <vector>
#include <mfem.hpp>
#include "utils/filesystem.hpp"

#define GMSH_BIN  // Use binary Gmsh format

namespace palace
{

namespace
{

// Return the topological dimension of a COMSOL element type (1-based internal indexing).
inline int ElemDimComsol(int elem_type)
{
  if (elem_type == 1 || elem_type == 8)
  {
    return 1;  // 2-node or 3-node edge
  }
  if (elem_type == 15)
  {
    return 0;  // 1-node point
  }
  if (elem_type == 2 || elem_type == 3 || elem_type == 9 || elem_type == 10 ||
      elem_type == 16)
  {
    return 2;  // triangle, quad, and their 2nd-order variants
  }
  return 3;  // tet, hex, prism, pyramid and their 2nd-order variants
}

inline int ElemTypeComsol(const std::string &type)
{
  if (!type.compare("edg"))  // 2-node edge (1D boundary element)
  {
    return 1;
  }
  if (!type.compare("tri"))  // 3-node triangle
  {
    return 2;
  }
  if (!type.compare("quad"))  // 4-node quadrangle
  {
    return 3;
  }
  if (!type.compare("tet"))  // 4-node tetrahedron
  {
    return 4;
  }
  if (!type.compare("hex"))  // 8-node hexahedron
  {
    return 5;
  }
  if (!type.compare("prism"))  // 6-node prism
  {
    return 6;
  }
  if (!type.compare("pyr"))  // 5-node pyramid
  {
    return 7;
  }
  if (!type.compare("edg2"))  // 3-node edge (1D boundary element, 2nd order)
  {
    return 8;
  }
  if (!type.compare("tri2"))  // 6-node triangle
  {
    return 9;
  }
  if (!type.compare("quad2"))  // 9-node quadrangle
  {
    return 10;
  }
  if (!type.compare("tet2"))  // 10-node tetrahedron
  {
    return 11;
  }
  if (!type.compare("hex2"))  // 27-node hexahedron
  {
    return 12;
  }
  if (!type.compare("prism2"))  // 18-node prism
  {
    return 13;
  }
  if (!type.compare("pyr2"))  // 14-node pyramid
  {
    return 14;
  }
  return 0;  // Skip this element type
}

inline int ElemTypeNastran(const std::string &type)
{
  // Returns only the low-order type for a given keyword.
  if (type.starts_with("CTRIA"))  // 3-node triangle
  {
    return 2;
  }
  if (type.starts_with("CQUAD"))  // 4-node quadrangle
  {
    return 3;
  }
  if (type.starts_with("CTETRA"))  // 4-node tetrahedron
  {
    return 4;
  }
  if (type.starts_with("CHEXA"))  // 8-node hexahedron
  {
    return 5;
  }
  if (type.starts_with("CPENTA"))  // 6-node prism
  {
    return 6;
  }
  if (type.starts_with("CPYRAM"))  // 5-node pyramid
  {
    return 7;
  }
  return 0;  // Skip this element type
}

inline int HOElemTypeNastran(const int lo_type, const int num_nodes)
{
  // Get high-order element type for corresponding low-order type.
  if (lo_type == 2 && num_nodes > 3)  // 6-node triangle
  {
    MFEM_VERIFY(num_nodes == 6, "Invalid high-order Nastran element!");
    return 9;
  }
  if (lo_type == 3)
  {
    if (num_nodes == 9)  // 9-node quadrangle
    {
      return 10;
    }
    if (num_nodes == 8)  // 8-node quadrangle
    {
      return 16;
    }
    MFEM_VERIFY(num_nodes == 4, "Invalid high-order Nastran element!");
    return lo_type;
  }
  if (lo_type == 4 && num_nodes > 4)  // 10-node tetrahedron
  {
    MFEM_VERIFY(num_nodes == 10, "Invalid high-order Nastran element!");
    return 11;
  }
  if (lo_type == 5 && num_nodes > 8)  // 20-node hexahedron
  {
    MFEM_VERIFY(num_nodes == 20, "Invalid high-order Nastran element!");
    return 17;
  }
  if (lo_type == 6 && num_nodes > 6)  // 15-node prism
  {
    MFEM_VERIFY(num_nodes == 15, "Invalid high-order Nastran element!");
    return 18;
  }
  if (lo_type == 7 && num_nodes > 5)  // 13-node pyramid
  {
    MFEM_VERIFY(num_nodes == 13, "Invalid high-order Nastran element!");
    return 19;
  }
  return lo_type;
}

inline int LOElemTypeGmsh(int ho_type)
{
  if (ho_type == 9)  // 6-node triangle
  {
    return 2;
  }
  if (ho_type == 10 || ho_type == 16)  // 9- or 8-node quadrangle
  {
    return 3;
  }
  if (ho_type == 11)  // 10-node tetrahedron
  {
    return 4;
  }
  if (ho_type == 12 || ho_type == 17)  // 27- or 20-node hexahedron
  {
    return 5;
  }
  if (ho_type == 13 || ho_type == 18)  // 18- or 15-node prism
  {
    return 6;
  }
  if (ho_type == 14 || ho_type == 19)  // 14- or 13-node pyramid
  {
    return 7;
  }
  return ho_type;
}

constexpr int ElemNumNodes[] = {2,  // 2-node edge (Gmsh type 1)
                                3, 4,  4,  8,  6,  5,
                                3,  // 3-node edge (Gmsh type 8, 2nd order)
                                6, 9,  10, 27, 18, 14,
                                1,  // 1-node point (Gmsh type 15)
                                8, 20, 15, 13};

// From COMSOL or Nastran to Gmsh ordering. See:
//   - https://gmsh.info/doc/texinfo/gmsh.html#Node-ordering
//   - https://tinyurl.com/yezswzfv
//   - https://tinyurl.com/4d32zxtn
constexpr int SkipElem[] = {-1};
constexpr int Msh2[] = {0, 1};
constexpr int Msh3[] = {0, 1, 2};
constexpr int Msh4[] = {0, 1, 2, 3};
constexpr int Msh5[] = {0, 1, 2, 3, 4};
constexpr int Msh6[] = {0, 1, 2, 3, 4, 5};
constexpr int Msh8[] = {0, 1, 2, 3, 4, 5, 6, 7};
constexpr int Msh9[] = {0, 1, 2, 3, 4, 5, 6, 7, 8};

constexpr int MphQuad4[] = {0, 1, 3, 2};
constexpr int MphHex8[] = {0, 1, 3, 2, 4, 5, 7, 6};
constexpr int MphPyr5[] = {0, 1, 3, 2, 4};
constexpr int MphTri6[] = {0, 1, 2, 3, 5, 4};
constexpr int MphQuad9[] = {0, 1, 3, 2, 4, 7, 8, 5, 6};
constexpr int MphTet10[] = {0, 1, 2, 3, 4, 6, 5, 7, 9, 8};
constexpr int MphHex27[] = {0,  1,  3,  2,  4,  5,  7,  6,  8,  9,  20, 11, 13, 10,
                            21, 12, 22, 26, 23, 15, 24, 14, 16, 17, 25, 18, 19};
constexpr int MphWdg18[] = {0, 1, 2, 3, 4, 5, 6, 7, 9, 8, 15, 10, 16, 17, 11, 12, 13, 14};
constexpr int MphPyr14[] = {0, 1, 3, 2, 4, 5, 6, 13, 8, 10, 7, 9, 12, 11};

constexpr int NasTet10[] = {0, 1, 2, 3, 4, 5, 6, 7, 9, 8};
constexpr int NasHex20[] = {0,  1, 2,  3,  4,  5,  6,  7,  8,  11,
                            13, 9, 10, 12, 14, 15, 16, 18, 19, 17};
constexpr int NasWdg15[] = {0, 1, 2, 3, 4, 5, 6, 9, 7, 8, 10, 11, 12, 14, 13};
constexpr int NasPyr13[] = {0, 1, 2, 3, 4, 5, 8, 10, 6, 7, 9, 11, 12};

constexpr const int *ElemNodesComsol[] = {Msh2,     Msh3,     MphQuad4, Msh4,     MphHex8,
                                          Msh6,     MphPyr5,  Msh3,     MphTri6,  MphQuad9,
                                          MphTet10, MphHex27, MphWdg18, MphPyr14, SkipElem,
                                          SkipElem, SkipElem, SkipElem, SkipElem};
constexpr const int *ElemNodesNastran[] = {SkipElem, Msh3,     Msh4,     Msh4,     Msh8,
                                           Msh6,     Msh5,     SkipElem, Msh6,     Msh9,
                                           NasTet10, SkipElem, SkipElem, SkipElem, SkipElem,
                                           Msh8,     NasHex20, NasWdg15, NasPyr13};

// Get line, strip comments, leading/trailing whitespace. Should not be called if end of
// file is expected.
inline std::string GetLineComsol(std::ifstream &input)
{
  std::string str;
  std::getline(input, str);
  MFEM_VERIFY(input, "Unexpected read failure parsing mesh file!");
  std::erase(str, '\r');
  const auto pos = str.find_first_of('#');
  if (pos != std::string::npos)
  {
    str.erase(pos);
  }
  const auto start = str.find_first_not_of(" \t");
  if (start == std::string::npos)
  {
    return "";
  }
  const auto stop = str.find_last_not_of(" \t");
  return str.substr(start, stop - start + 1);
}

// Get the next Nastran line, returning false at the end of the file. Comment ('$') lines
// are returned empty. The final line does not need a trailing newline.
inline bool GetLineNastran(std::ifstream &input, std::string &str)
{
  if (!std::getline(input, str))
  {
    MFEM_VERIFY(input.eof(), "Unexpected read failure parsing mesh file!");
    return false;
  }
  std::erase(str, '\r');
  if (str.empty() || str[0] == '$')
  {
    str.clear();
    return true;
  }
  // Nastran fixed-format cards are 80 columns, but some writers trim trailing blanks.
  // Pad so fixed-width substr slicing never throws std::out_of_range and trailing blank
  // fields are read as blank (zero) by ConvertDoubleNastran.
  if (str.size() < 80)
  {
    str.resize(80, ' ');
  }
  return true;
}

// A continuation line starts with a '+' marker or, when it directly follows its parent
// card, a blank first field (Gmsh writes the latter in its large field format).
inline bool NextIsContinuationNastran(std::ifstream &input)
{
  const auto c = input.peek();
  return c == '+' || c == ' ' || c == ',';
}

inline bool IsBlankNastran(const std::string &field)
{
  return field.find_first_not_of(' ') == std::string::npos;
}

// Split a small field (8-column) or free field (comma-separated) Nastran line into its ten
// fields. Fields absent from the line, such as trailing fields a free field card omits, are
// blank.
inline std::array<std::string, 10> SplitFieldsNastran(const std::string &line)
{
  constexpr std::size_t FIELD_WIDTH = 8;
  std::array<std::string, 10> fields;
  if (line.find(',') == std::string::npos)
  {
    for (std::size_t i = 0; i < fields.size() && i * FIELD_WIDTH < line.size(); i++)
    {
      fields[i] = line.substr(i * FIELD_WIDTH, FIELD_WIDTH);
    }
    return fields;
  }
  std::size_t start = 0;
  for (auto &field : fields)
  {
    const std::size_t stop = line.find(',', start);
    field = line.substr(start, stop - start);
    if (stop == std::string::npos)
    {
      break;
    }
    start = stop + 1;
  }
  return fields;
}

// COMSOL strings are parsed as an integer length followed by array of integers for the
// string characters.
inline std::string ReadStringComsol(std::istream &input)
{
  int n;
  std::string str;
  input >> n >> str;
  return str;
}

template <typename T>
inline void ReadComsolBinary(std::istream &input, T *data, int n = 1)
{
  input.read(reinterpret_cast<char *>(data), static_cast<std::streamsize>(n * sizeof(T)));
  MFEM_VERIFY(input, "Unexpected read failure parsing mesh file!");
}

inline std::string ReadStringComsolBinary(std::istream &input)
{
  int n;
  ReadComsolBinary(input, &n);
  MFEM_VERIFY(n >= 0, "Invalid string length in COMSOL mesh file!");
  std::string str;
  for (int i = 0; i < n; i++)
  {
    int c;
    ReadComsolBinary(input, &c);
    str.push_back(static_cast<char>(c));
  }
  return str;
}

// Size of the array for num_values values of each of the count > 0 nodes or elements of a
// mesh file. The array is indexed with int, and each value takes at least one byte of the
// file.
inline int ArraySizeComsol(int count, int num_values, std::uintmax_t file_size)
{
  const auto size = static_cast<std::uintmax_t>(count) * num_values;
  MFEM_VERIFY(size <= file_size && size <= std::numeric_limits<int>::max(),
              "Invalid number of nodes or elements in COMSOL mesh file (" << count << ")!");
  return static_cast<int>(size);
}

// Convert a node index of a COMSOL element to a 1-based node tag.
inline int NodeTagComsol(int node, int nodes_start, int num_nodes)
{
  MFEM_VERIFY(node >= nodes_start && node - nodes_start < num_nodes,
              "COMSOL mesh element has a node which is not in the mesh (" << node << ")!");
  return node - nodes_start + 1;
}

// Convert a geometry entity index of a COMSOL element to a 1-based geometry tag. geom_start
// is 1 for 0-based indices and 0 for 1-based ones.
inline int GeomTagComsol(int geom, int geom_start)
{
  MFEM_VERIFY(geom >= 1 - geom_start &&
                  geom <= std::numeric_limits<int>::max() - geom_start,
              "Invalid geometry tag in COMSOL mesh file (" << geom << ")!");
  return geom + geom_start;
}

// Nastran has special floating point formats: "-7.-1" instead of "-7.E-01", "2.3+2"
// instead of "2.3E+02", and Fortran-style 'D' exponents ("1.0D+00"). std::stod parses
// only the longest valid prefix of such strings without signaling an error, so the
// implicit exponent must be detected by a full-consumption check, not by exception.
inline double ConvertDoubleNastran(const std::string &str)
{
  // Trim fixed-width field padding. A blank field is zero by Nastran convention.
  const std::size_t first = str.find_first_not_of(' ');
  if (first == std::string::npos)
  {
    return 0.0;
  }
  std::string fstr(str, first, str.find_last_not_of(' ') - first + 1);
  auto Parse = [&str](const std::string &s, std::size_t &pos)
  {
    try
    {
      return std::stod(s, &pos);
    }
    catch (const std::exception &)
    {
      MFEM_ABORT("Invalid number \"" << str << "\" parsing Nastran mesh!");
      return 0.0;  // Unreachable: MFEM_ABORT does not return.
    }
  };
  std::size_t pos = 0;
  double d = Parse(fstr, pos);
  if (pos == fstr.size())
  {
    return d;
  }
  // Unconsumed suffix: an implicit exponent ("+2", "-1") or a 'D' exponent marker.
  if (fstr[pos] == '+' || fstr[pos] == '-')
  {
    fstr.insert(pos, "E");
  }
  else if (fstr[pos] == 'D' || fstr[pos] == 'd')
  {
    fstr[pos] = 'E';
  }
  else
  {
    MFEM_ABORT("Invalid number \"" << str << "\" parsing Nastran mesh!");
  }
  d = Parse(fstr, pos);
  MFEM_VERIFY(pos == fstr.size(), "Invalid number \"" << str << "\" parsing Nastran mesh!");
  return d;
}

inline int ConvertIntNastran(const std::string &str)
{
  std::size_t pos = 0;
  int i = 0;
  try
  {
    i = std::stoi(str, &pos);
  }
  catch (const std::exception &)
  {
    MFEM_ABORT("Invalid integer \"" << str << "\" parsing Nastran mesh!");
  }
  MFEM_VERIFY(IsBlankNastran(str.substr(pos)),
              "Invalid integer \"" << str << "\" parsing Nastran mesh!");
  return i;
}

// Coordinate systems are not applied, so a GRID point must be given in the basic system
// (blank or zero CP field) to be placed correctly.
inline void VerifyBasicCoordinatesNastran(const std::string &cp)
{
  MFEM_VERIFY(IsBlankNastran(cp) || ConvertIntNastran(cp) == 0,
              "Nastran GRID points in a coordinate system other than the basic one (CP = "
                  << ConvertIntNastran(cp) << ") are not supported!");
}

inline void WriteNode(std::ostream &buffer, const int tag, const double *coord)
{
#if defined(GMSH_BIN)
  buffer.write(reinterpret_cast<const char *>(&tag), sizeof(int));
  buffer.write(reinterpret_cast<const char *>(coord), 3 * sizeof(double));
  // No newline for binary data.
#else
  // Always 3D coordinates (user sets floating point format/precision on buffer).
  buffer << tag << ' ' << coord[0] << ' ' << coord[1] << ' ' << coord[2] << '\n';
#endif
}

inline void WriteElement(std::ostream &buffer, const int tag, const int type,
                         const int geom, const int nodes[])
{
#if defined(GMSH_BIN)
  const int data[3] = {tag, geom, geom};
  buffer.write(reinterpret_cast<const char *>(data), 3 * sizeof(int));
  buffer.write(reinterpret_cast<const char *>(nodes),
               static_cast<std::streamsize>(ElemNumNodes[type - 1] * sizeof(int)));
  // No newline for binary data.
#else
  buffer << tag << ' ' << type << " 2 " << geom << ' ' << geom;
  for (int i = 0; i < ElemNumNodes[type - 1]; i++)
  {
    buffer << ' ' << nodes[i];
  }
  buffer << '\n';
#endif
}

void WriteGmsh(std::ostream &buffer, const std::vector<double> &node_coords,
               const std::vector<int> &node_tags,
               const std::unordered_map<int, std::vector<int>> &elem_nodes,
               const bool use_lo_type)
{
  // Write the Gmsh file header (version 2.2).
  buffer << "$MeshFormat\n2.2 "
         <<
#if defined(GMSH_BIN)
      "1 " <<
#else
      "0 " <<
#endif
      sizeof(double) << '\n';
#if defined(GMSH_BIN)
  const int one = 1;
  buffer.write(reinterpret_cast<const char *>(&one), sizeof(int));
  buffer << '\n';
#endif
  buffer << "$EndMeshFormat\n";

  // Write mesh nodes.
  const int num_nodes = static_cast<int>(node_coords.size()) / 3;
  MFEM_VERIFY(num_nodes > 0 && node_coords.size() % 3 == 0,
              "Gmsh nodes should always be in 3D space!");
  buffer << "$Nodes\n" << num_nodes << '\n';
  {
    if (!node_tags.empty())
    {
      // Use input node tags which should be positive but don't need to be contiguous.
      MFEM_VERIFY(node_tags.size() == static_cast<std::size_t>(num_nodes),
                  "Invalid size for node tags!");
      for (int i = 0; i < num_nodes; i++)
      {
        WriteNode(buffer, node_tags[i], &node_coords[3 * i]);
      }
    }
    else
    {
      // Label nodes as contiguous starting at 1.
      for (int i = 0; i < num_nodes; i++)
      {
        WriteNode(buffer, i + 1, &node_coords[3 * i]);
      }
    }
  }
#if defined(GMSH_BIN)
  buffer << '\n';
#endif
  buffer << "$EndNodes\n";

  // Write mesh elements.
  int tot_num_elem = 0;
  for (const auto &[elem_type, nodes] : elem_nodes)
  {
    MFEM_VERIFY(elem_type > 0, "Invalid element type writing Gmsh elements!");
    const int &num_elem_nodes = ElemNumNodes[elem_type - 1];
    tot_num_elem += static_cast<int>(nodes.size()) / (num_elem_nodes + 1);
    MFEM_VERIFY(nodes.size() % (num_elem_nodes + 1) == 0,
                "Unexpected data size when writing elements!");
  }
  MFEM_VERIFY(tot_num_elem > 0, "No mesh elements parsed from COMSOL mesh file!");
  buffer << "$Elements\n" << tot_num_elem << '\n';
  {
    int tag = 1;  // Global element tag
    for (const auto &[elem_type, nodes] : elem_nodes)
    {
      const int elem_type_w = use_lo_type ? LOElemTypeGmsh(elem_type) : elem_type;
      const int &num_elem_nodes = ElemNumNodes[elem_type - 1];
      const int num_elem = static_cast<int>(nodes.size()) / (num_elem_nodes + 1);
#if defined(GMSH_BIN)
      // For binary output, write the element header for each type. Always have 2 tags
      // (physical + geometry).
      const int header[3] = {elem_type_w, num_elem, 2};
      buffer.write(reinterpret_cast<const char *>(header), 3 * sizeof(int));
#endif
      for (int i = 0; i < num_elem; i++)
      {
        WriteElement(buffer, tag++, elem_type_w,
                     nodes[i * (num_elem_nodes + 1)],        // Geometry tag
                     &nodes[i * (num_elem_nodes + 1) + 1]);  // Element nodes
      }
    }
  }
#if defined(GMSH_BIN)
  buffer << '\n';
#endif
  buffer << "$EndElements\n";
}

}  // namespace

namespace mesh
{

void ConvertMeshComsol(const std::string &filename, std::ostream &buffer,
                       bool remove_curvature)
{
  // Read a COMSOL format mesh.
  const int comsol_bin = filename.ends_with(".mphbin") || filename.ends_with(".MPHBIN");
  MFEM_VERIFY(filename.ends_with(".mphtxt") || filename.ends_with(".MPHTXT") || comsol_bin,
              "Invalid file extension for COMSOL mesh format conversion!");
  std::ifstream input(filename);
  if (!input.is_open())
  {
    MFEM_ABORT("Unable to open mesh file \"" << filename << "\"!");
  }
  std::error_code ec;  // A named pipe has no size, and gives the largest value
  const auto file_size = fs::file_size(filename, ec);

  // Parse COMSOL header. COMSOL encodes strings as integer-string pairs where the integer
  // is the string length. It also allows for blank lines and other whitespace wherever in
  // the file.
  {
    int version[2] = {-1, -1};
    int num_tags = -1;
    int num_types = -1;
    if (!comsol_bin)
    {
      while (num_types < 0)
      {
        auto line = GetLineComsol(input);
        if (!line.empty())
        {
          std::istringstream sline(line);
          if (version[0] < 0)
          {
            sline >> version[0] >> version[1];
          }
          else if (num_tags < 0)
          {
            sline >> num_tags;
            int i = 0;
            while (i < num_tags)
            {
              if (!GetLineComsol(input).empty())
              {
                i++;
              }
            }
          }
          else if (num_types < 0)
          {
            sline >> num_types;
            int i = 0;
            while (i < num_types)
            {
              if (!GetLineComsol(input).empty())
              {
                i++;
              }
            }
          }
        }
      }
    }
    else
    {
      ReadComsolBinary(input, version, 2);
      ReadComsolBinary(input, &num_tags);
      {
        int i = 0;
        while (i < num_tags)
        {
          ReadStringComsolBinary(input);
          i++;
        }
      }
      ReadComsolBinary(input, &num_types);
      {
        int i = 0;
        while (i < num_types)
        {
          ReadStringComsolBinary(input);
          i++;
        }
      }
    }
    MFEM_VERIFY(version[0] == 0 && version[1] == 1, "Invalid COMSOL file version!");
  }

  // Parse mesh objects until we get to the mesh. Currently only supports a single mesh
  // object in the file, and selections are ignored.
  while (true)
  {
    int object[3] = {-1, -1, -1};
    std::string object_class;
    if (!comsol_bin)
    {
      while (object_class.empty())
      {
        auto line = GetLineComsol(input);
        if (!line.empty())
        {
          std::istringstream sline(line);
          if (object[0] < 0)
          {
            sline >> object[0] >> object[1] >> object[2];
          }
          else if (object_class.empty())
          {
            object_class = ReadStringComsol(sline);
          }
        }
      }
    }
    else
    {
      ReadComsolBinary(input, object, 3);
      object_class = ReadStringComsolBinary(input);
    }
    MFEM_VERIFY(object[0] == 0 && object[1] == 0 && object[2] == 1,
                "Invalid COMSOL object version!");

    // If yes, then ready to parse the mesh.
    if (object_class.starts_with("Mesh"))
    {
      break;
    }

    // Otherwise, parse over the selection to the next object.
    MFEM_VERIFY(object_class.starts_with("Selection"),
                "COMSOL mesh file only supports Mesh and Selection objects!");
    int version = -1;
    std::string label_str;
    std::string tag_str;
    int sdim = -1;
    int num_ent = -1;
    if (!comsol_bin)
    {
      while (num_ent < 0)
      {
        auto line = GetLineComsol(input);
        if (!line.empty())
        {
          std::istringstream sline(line);
          if (version < 0)
          {
            sline >> version;
          }
          else if (label_str.empty())
          {
            label_str = ReadStringComsol(sline);
          }
          else if (tag_str.empty())
          {
            tag_str = ReadStringComsol(sline);
          }
          else if (sdim < 0)
          {
            sline >> sdim;
          }
          else if (num_ent < 0)
          {
            sline >> num_ent;
          }
        }
      }
    }
    else
    {
      ReadComsolBinary(input, &version);
      label_str = ReadStringComsolBinary(input);
      tag_str = ReadStringComsolBinary(input);
      ReadComsolBinary(input, &sdim);
      ReadComsolBinary(input, &num_ent);
    }

    // Parse over the entities in the selection.
    int i = 0;
    if (!comsol_bin)
    {
      while (i < num_ent)
      {
        if (!GetLineComsol(input).empty())
        {
          i++;
        }
      }
    }
    else
    {
      while (i < num_ent)
      {
        int dummy;
        ReadComsolBinary(input, &dummy);
        i++;
      }
    }
  }  // Repeat until Mesh is found

  // Parse the mesh object header.
  int sdim = -1;
  int num_nodes = -1;
  int nodes_start = -1;
  {
    int version = -1;
    if (!comsol_bin)
    {
      while (nodes_start < 0)
      {
        auto line = GetLineComsol(input);
        if (!line.empty())
        {
          std::istringstream sline(line);
          if (version < 0)
          {
            sline >> version;
          }
          else if (sdim < 0)
          {
            sline >> sdim;
          }
          else if (num_nodes < 0)
          {
            sline >> num_nodes;
          }
          else if (nodes_start < 0)
          {
            sline >> nodes_start;
          }
        }
      }
    }
    else
    {
      ReadComsolBinary(input, &version);
      ReadComsolBinary(input, &sdim);
      ReadComsolBinary(input, &num_nodes);
      ReadComsolBinary(input, &nodes_start);
    }
    MFEM_VERIFY(version == 4, "Only COMSOL files with Mesh version 4 are supported!");
    MFEM_VERIFY(sdim == 2 || sdim == 3,
                "COMSOL mesh nodes are required to be in 2D or 3D space!");
    MFEM_VERIFY(num_nodes > 0, "COMSOL mesh file contains no nodes!");
    MFEM_VERIFY(nodes_start >= 0, "COMSOL mesh nodes have a negative starting tag!");
  }

  // Parse mesh nodes.
  std::vector<double> node_coords;
  {
    // Gmsh nodes are always 3D, so initialize to 0.0 in case z-coordinate isn't set.
    node_coords.resize(ArraySizeComsol(num_nodes, 3, file_size), 0.0);
    int i = 0;
    if (!comsol_bin)
    {
      while (i < num_nodes)
      {
        auto line = GetLineComsol(input);
        if (!line.empty())
        {
          std::istringstream sline(line);
          for (int j = 0; j < sdim; j++)
          {
            sline >> node_coords[3 * i + j];
          }
          MFEM_VERIFY(sline, "Unexpected read failure parsing mesh file!");
          i++;
        }
      }
    }
    else
    {
      // Don't read as a single block in case sdim < 3.
      while (i < num_nodes)
      {
        ReadComsolBinary(input, node_coords.data() + 3 * i, sdim);
        i++;
      }
    }
  }

  // Parse mesh elements. Store for each element of each type: [geometry tag, [node tags]].
  std::unordered_map<int, std::vector<int>> elem_nodes;
  {
    int num_elem_types = -1;
    if (!comsol_bin)
    {
      while (num_elem_types < 0)
      {
        auto line = GetLineComsol(input);
        if (!line.empty())
        {
          std::istringstream sline(line);
          if (num_elem_types < 0)
          {
            sline >> num_elem_types;
          }
        }
      }
    }
    else
    {
      ReadComsolBinary(input, &num_elem_types);
    }
    MFEM_VERIFY(num_elem_types > 0, "COMSOL mesh file contains no elements!");

    int parsed_types = 0;  // COMSOL groups elements by type in file
    int elem_type = -1;
    int num_elem_nodes = -1;
    int num_elem = -1;
    int num_elem_geom = -1;
    bool skip_type = false;
    while (parsed_types < num_elem_types)
    {
      if (!comsol_bin)
      {
        auto line = GetLineComsol(input);
        if (!line.empty())
        {
          std::istringstream sline(line);
          if (elem_type < 0)
          {
            auto elem_str = ReadStringComsol(sline);
            MFEM_VERIFY(!elem_str.empty(),
                        "Unexpected empty element type found in COMSOL mesh file!");
            elem_type = ElemTypeComsol(elem_str);
            skip_type = (elem_type == 0);
            MFEM_VERIFY(skip_type || !elem_nodes.contains(elem_type),
                        "Duplicate element types found in COMSOL mesh file!");
          }
          else if (num_elem_nodes < 0)
          {
            sline >> num_elem_nodes;
            MFEM_VERIFY(num_elem_nodes > 0,
                        "COMSOL element type " << elem_type << " has no nodes!");
            MFEM_VERIFY(skip_type || num_elem_nodes == ElemNumNodes[elem_type - 1],
                        "Mismatch between COMSOL and Gmsh element types!");
          }
          else if (num_elem < 0)
          {
            sline >> num_elem;
            MFEM_VERIFY(num_elem > 0,
                        "COMSOL mesh file has no elements of type " << elem_type << "!");
            std::vector<int> *data = nullptr;
            if (!skip_type)
            {
              data = &elem_nodes[elem_type];
              // Node tags + geometry tag.
              data->resize(ArraySizeComsol(num_elem, num_elem_nodes + 1, file_size));
            }

            // Parse all element nodes.
            int i = 0;
            while (i < num_elem)
            {
              line = GetLineComsol(input);
              if (!line.empty())
              {
                if (!skip_type)
                {
                  std::istringstream isline(line);
                  for (int j = 0; j < num_elem_nodes; j++)
                  {
                    // Permute and reset to 1-based node tags.
                    const int &p = ElemNodesComsol[elem_type - 1][j];
                    int node;
                    isline >> node;
                    MFEM_VERIFY(isline, "Unexpected read failure parsing mesh file!");
                    (*data)[i * (num_elem_nodes + 1) + 1 + p] =
                        NodeTagComsol(node, nodes_start, num_nodes);
                  }
                }
                i++;
              }
            }
          }
          else if (num_elem_geom < 0)
          {
            sline >> num_elem_geom;
            MFEM_VERIFY(num_elem_geom == num_elem,
                        "COMSOL mesh file should have geometry tags for all elements!");
            std::vector<int> *data = nullptr;
            if (!skip_type)
            {
              MFEM_VERIFY(elem_nodes.contains(elem_type),
                          "Can't find expected element type!");
              data = &elem_nodes[elem_type];
              MFEM_VERIFY(data->size() ==
                              static_cast<std::size_t>(num_elem) * (num_elem_nodes + 1),
                          "Unexpected element data size!");
            }

            // Parse all element geometry tags (stored at beginning of element nodes).
            // COMSOL uses 0-based entity indices for boundary elements (lower
            // dimensional than the mesh: edges in 2D, faces in 3D) and 1-based for
            // domain elements. Gmsh requires 1-based, so add +1 for boundary elements.
            int i = 0;
            const int geom_start = (ElemDimComsol(elem_type) < sdim) ? 1 : 0;
            while (i < num_elem)
            {
              line = GetLineComsol(input);
              if (!line.empty())
              {
                if (!skip_type)
                {
                  std::istringstream ssline(line);
                  int geom_tag;
                  ssline >> geom_tag;
                  MFEM_VERIFY(ssline, "Unexpected read failure parsing mesh file!");
                  (*data)[i * (num_elem_nodes + 1)] = GeomTagComsol(geom_tag, geom_start);
                }
                i++;
              }
            }

            // Debug
            // std::cout << "Finished parsing " << num_elem
            //           << " elements with type " << elem_type
            //           << " (parsed types " << parsed_types + 1 << ")\n";

            // Finished with this element type, on to the next.
            parsed_types++;
            elem_type = num_elem_nodes = num_elem = num_elem_geom = -1;
            skip_type = false;
          }
        }
      }
      else
      {
        auto elem_str = ReadStringComsolBinary(input);
        MFEM_VERIFY(!elem_str.empty(),
                    "Unexpected empty element type found in COMSOL mesh file!");
        elem_type = ElemTypeComsol(elem_str);
        skip_type = (elem_type == 0);
        MFEM_VERIFY(skip_type || !elem_nodes.contains(elem_type),
                    "Duplicate element types found in COMSOL mesh file!");
        ReadComsolBinary(input, &num_elem_nodes);
        MFEM_VERIFY(num_elem_nodes > 0,
                    "COMSOL element type " << elem_type << " has no nodes!");
        MFEM_VERIFY(skip_type || num_elem_nodes == ElemNumNodes[elem_type - 1],
                    "Mismatch between COMSOL and Gmsh element types!");

        // Parse all element nodes.
        ReadComsolBinary(input, &num_elem);
        MFEM_VERIFY(num_elem > 0,
                    "COMSOL mesh file has no elements of type " << elem_type << "!");
        std::vector<int> *data = nullptr;
        if (!skip_type)
        {
          data = &elem_nodes[elem_type];
          // Node tags + geometry tag.
          data->resize(ArraySizeComsol(num_elem, num_elem_nodes + 1, file_size));
        }
        int i = 0;
        std::vector<int> nodes(ArraySizeComsol(num_elem_nodes, 1, file_size));
        while (i < num_elem)
        {
          ReadComsolBinary(input, nodes.data(), num_elem_nodes);
          if (!skip_type)
          {
            for (int j = 0; j < num_elem_nodes; j++)
            {
              // Permute and reset to 1-based node tags.
              const int &p = ElemNodesComsol[elem_type - 1][j];
              (*data)[i * (num_elem_nodes + 1) + 1 + p] =
                  NodeTagComsol(nodes[j], nodes_start, num_nodes);
            }
          }
          i++;
        }

        // Parse element geometry tags.
        ReadComsolBinary(input, &num_elem_geom);
        MFEM_VERIFY(num_elem_geom == num_elem,
                    "COMSOL mesh file should have geometry tags for all elements!");

        i = 0;
        // Boundary elements (dim < sdim) use 0-based COMSOL geometry entity indices while
        // domain elements use 1-based. Add +1 for boundary elements to make all 1-based.
        // This must match the text reader logic (which uses elem_dim < sdim).
        const int geom_start = (ElemDimComsol(elem_type) < sdim) ? 1 : 0;
        int geom_tag;
        while (i < num_elem)
        {
          ReadComsolBinary(input, &geom_tag);
          if (!skip_type)
          {
            (*data)[i * (num_elem_nodes + 1)] = GeomTagComsol(geom_tag, geom_start);
          }
          i++;
        }

        // Debug
        // std::cout << "Finished parsing " << num_elem
        //           << " elements with type " << elem_type
        //           << " (parsed types " << parsed_types + 1 << ")\n";

        // Finished with this element type, on to the next.
        parsed_types++;
        elem_type = num_elem_nodes = num_elem = num_elem_geom = -1;
        skip_type = false;
      }
    }

    // Another element type would start with the length of its name. The next object of the
    // file, if any, starts with a zero.
    int next = 0;
    if (!comsol_bin)
    {
      std::string line;
      while (line.empty() && input.peek() != std::ifstream::traits_type::eof())
      {
        line = GetLineComsol(input);
      }
      std::istringstream(line) >> next;
    }
    else
    {
      input.read(reinterpret_cast<char *>(&next), sizeof(int));
    }
    MFEM_VERIFY(next == 0, "COMSOL mesh file has more element types than expected ("
                               << num_elem_types << ")!");
  }

  // Finalize input, write the Gmsh mesh.
  input.close();
  std::vector<int> dummy;
  WriteGmsh(buffer, node_coords, dummy, elem_nodes, remove_curvature);
}

void ConvertMeshNastran(const std::string &filename, std::ostream &buffer,
                        bool remove_curvature)
{
  // Read a Nastran/BDF format mesh.
  MFEM_VERIFY(filename.ends_with(".nas") || filename.ends_with(".NAS") ||
                  filename.ends_with(".bdf") || filename.ends_with(".BDF"),
              "Invalid file extension for Nastran mesh format conversion!");
  std::ifstream input(filename);
  if (!input.is_open())
  {
    MFEM_ABORT("Unable to open mesh file \"" << filename << "\"!");
  }
  const int NASTRAN_CHUNK = 8;  // NASTRAN divides row into 10 columns of 8 spaces
  const int MAX_CHUNK = 9;      // Never read the 10-th chunk

  // Skip the executive and case control sections to the bulk data. A file with no BEGIN
  // BULK line, such as a Gmsh export, is all bulk data.
  std::string line;
  bool begin_bulk = false;
  while (!begin_bulk && GetLineNastran(input, line))
  {
    begin_bulk = line.starts_with("BEGIN BULK");
  }
  if (!begin_bulk)
  {
    input.clear();
    input.seekg(0);
  }

  // Parse mesh nodes and elements. It is expected that node tags start at 1 and are
  // contiguous. Store for each element of each type: [geometry tag, [node tags]].
  std::vector<double> node_coords;
  std::vector<int> node_tags;
  std::unordered_map<int, std::vector<int>> elem_nodes;
  int elem_type;
  while (true)
  {
    MFEM_VERIFY(GetLineNastran(input, line), "Missing ENDDATA at the end of Nastran mesh!");
    if (line.length() > 0)
    {
      if (line.starts_with("ENDDATA"))
      {
        break;  // Done parsing file
      }
      else if (line.starts_with("GRID*"))
      {
        // Coordinates in long field format (8 + 16 * 4 + 8).
        std::string next;
        MFEM_VERIFY(GetLineNastran(input, next) && !next.empty(),
                    "Unexpected empty line parsing Nastran!");

        node_tags.push_back(
            ConvertIntNastran(line.substr(1 * NASTRAN_CHUNK, 2 * NASTRAN_CHUNK)));
        VerifyBasicCoordinatesNastran(line.substr(3 * NASTRAN_CHUNK, 2 * NASTRAN_CHUNK));
        node_coords.insert(
            node_coords.end(),
            {ConvertDoubleNastran(line.substr(5 * NASTRAN_CHUNK, 2 * NASTRAN_CHUNK)),
             ConvertDoubleNastran(line.substr(7 * NASTRAN_CHUNK, 2 * NASTRAN_CHUNK)),
             ConvertDoubleNastran(next.substr(1 * NASTRAN_CHUNK, 2 * NASTRAN_CHUNK))});
      }
      else if (line.starts_with("GRID"))
      {
        // Small or free field format: ID, CP, X1, X2, X3.
        const auto fields = SplitFieldsNastran(line);
        node_tags.push_back(ConvertIntNastran(fields[1]));
        VerifyBasicCoordinatesNastran(fields[2]);
        node_coords.insert(node_coords.end(), {ConvertDoubleNastran(fields[3]),
                                               ConvertDoubleNastran(fields[4]),
                                               ConvertDoubleNastran(fields[5])});
      }
      else if (line.starts_with("GRDSET"))
      {
        // GRDSET's CP is the default for every GRID point with a blank CP field. Bulk data
        // cards can come in any order, so check it here rather than when a GRID uses it.
        // Large field format has CP in columns 25 to 40.
        VerifyBasicCoordinatesNastran(
            line.starts_with("GRDSET*") ? line.substr(3 * NASTRAN_CHUNK, 2 * NASTRAN_CHUNK)
                                        : SplitFieldsNastran(line)[2]);
      }
      else if ((elem_type = ElemTypeNastran(line)))
      {
        // fields[1] is the element ID (unused) and fields[2] the property ID, used as the
        // geometry tag. The nodes follow up to the first blank field, and continue from
        // fields[1] of each continuation line. fields[9] is the continuation marker.
        std::vector<int> nodes;
        auto ReadNodes = [&nodes](const std::array<std::string, 10> &fields, int first)
        {
          for (int i = first; i < MAX_CHUNK; i++)
          {
            if (IsBlankNastran(fields[i]))
            {
              break;
            }
            nodes.push_back(ConvertIntNastran(fields[i]));
          }
        };
        const auto fields = SplitFieldsNastran(line);
        const int geom_tag = ConvertIntNastran(fields[2]);
        ReadNodes(fields, 3);
        while (NextIsContinuationNastran(input))
        {
          std::string next;
          GetLineNastran(input, next);  // Can't be at the end of the file after the peek
          ReadNodes(SplitFieldsNastran(next), 1);
        }

        // Save the element and its geometry tag.
        elem_type = HOElemTypeNastran(elem_type, static_cast<int>(nodes.size()));
        const int &num_elem_nodes = ElemNumNodes[elem_type - 1];
        MFEM_VERIFY(static_cast<std::size_t>(num_elem_nodes) == nodes.size(),
                    "Mismatch between Nastran and Gmsh element types!");
        std::vector<int> &data = elem_nodes[elem_type];
        const int i = static_cast<int>(data.size());
        data.resize(i + 1 + num_elem_nodes);
        data[i] = geom_tag;
        for (int j = 0; j < num_elem_nodes; j++)
        {
          // Permute back to Gmsh ordering.
          const int &p = ElemNodesNastran[elem_type - 1][j];
          data[i + 1 + p] = nodes[j];
        }
      }
    }
  }

  // Finalize input, write the Gmsh mesh.
  input.close();
  WriteGmsh(buffer, node_coords, node_tags, elem_nodes, remove_curvature);
}

}  // namespace mesh

}  // namespace palace
