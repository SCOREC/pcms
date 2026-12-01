#ifndef PCMS_BOUT_GRID_HPP
#define PCMS_BOUT_GRID_HPP

#include <pcms/field/field.hpp>
#include <pcms/field/function_space.hpp>
#include <pcms/utility/arrays.hpp>
#include <pcms/utility/memory_spaces.hpp>
#include <pcms/utility/types.hpp>
#include <memory>
#include <span>
#include <string>
#include <vector>

namespace pcms::bout
{

/// @brief One BOUT++ block in SI units: 2D (x, y) arrays [nx][ny], x guard
///        cells included
struct GridArrays
{
  int nx = 0;
  int ny = 0;
  int nz = 0;
  int mxg = 2;
  Real dz = 0;
  int zperiod = 1;
  Rank2View<const Real, HostMemorySpace> rxy, zxy, hthe, bpxy, dx, dy;
};

/// @brief A scalar Field3D as a PCMS space
struct BoutSpace
{
  /// P1 on the index grid (x, y, z), embedded in (R, phi, Z)
  std::shared_ptr<const FunctionSpace> space;
  /// the Field3D storage index (x * ny + y) * nz + z of each DOF holder
  std::vector<LO> offsets;
};

/// @brief The space of the interior x points of `grid`: y and z periodic, the
///        position (Rxy, z dz, Zxy) in CylindricalRThetaZ(2 pi / zperiod), the
///        metric and volume of the grid
/// @param layout_name the name of the space's layout
[[nodiscard]] BoutSpace MakeSpace(const GridArrays& grid,
                                  const std::string& layout_name);

/// @brief Writes the values of a Field3D at the DOF holders of `bout` into
///        `out`, in the basis of `out`
void CopyIn(std::span<const Real> field3d, const BoutSpace& bout,
            Function<Real>& out);

/// @brief Writes the values of `in` into a Field3D; guard cells are untouched
void CopyOut(const Function<Real>& in, const BoutSpace& bout,
             std::span<Real> field3d);

/// @brief A grid and the arrays its views refer to; movable, not copyable
struct GridFile
{
  GridArrays grid;
  std::vector<std::vector<Real>> storage;

  GridFile() = default;
  GridFile(const GridFile&) = delete;
  GridFile& operator=(const GridFile&) = delete;
  GridFile(GridFile&&) noexcept = default;
  GridFile& operator=(GridFile&&) noexcept = default;
  ~GridFile() = default;
};

/// @brief Reads the arrays of a grid from a text file: '#'
///        comment lines, then per variable `name rank extent...` and its
///        values, row-major
/// @param nz the number of z points
/// @param zperiod the number of toroidal periods in 2 pi
/// @throws pcms_error if the file cannot be read or lacks a variable
[[nodiscard]] GridFile ReadGridArrays(const std::string& path, int nz,
                                      int zperiod = 1);

} // namespace pcms::bout

#endif // PCMS_BOUT_GRID_HPP
