#ifndef PCMS_EQDSK_EQDSK_HPP
#define PCMS_EQDSK_EQDSK_HPP

// EQDSK equilibria as PCMS functions. This API is expected to move to
// FusionIO 2.0, whose core evaluation is the spline below.

#include "pcms/backends/uniform_grid/geometry.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/function_spaces.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/coordinate_systems/cylindrical.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include "pcms/utility/uniform_grid.hpp"
#include <Kokkos_Core.hpp>
#include <string>
#include <utility>
#include <vector>

namespace pcms
{

/**
 * @brief Data structure for EQDSK equilibrium data (simplified for field
 * evaluation)
 *
 * Contains the essential data needed for poloidal flux field evaluation:
 * - Uniform 2D grid structure (R-Z computational domain)
 * - PSIZR: Poloidal flux values on grid points
 * - psi_grid: Normalized poloidal flux grid values
 * - I_psi: Poloidal current function at psi_grid points (F(psi) for G-EQDSK,
 *   I(psi) for EQD format)
 *
 * All grid data is stored in column-major order (R varies fastest).
 */
struct EQDSKData
{
  // Grid structure for the R-Z computational domain
  // grid.divisions[0] = number of R cells (NW - 1)
  // grid.divisions[1] = number of Z cells (NH - 1)
  // grid.edge_length[0] = RDIM (horizontal dimension in meter)
  // grid.edge_length[1] = ZDIM (vertical dimension in meter)
  // grid.bot_left[0] = RLEFT (minimum R in meter)
  // grid.bot_left[1] = Z_min (minimum Z in meter)
  UniformGrid2D grid;

  // PSIZR: Poloidal flux in Weber/rad on the rectangular grid points
  Kokkos::View<Real*, DeviceMemorySpace> PSIZR;

  // Psi grid: Normalized poloidal flux grid values
  Kokkos::View<Real*, DeviceMemorySpace> psi_grid;

  // I_psi: Poloidal current function I(psi) at psi_grid points
  Kokkos::View<Real*, DeviceMemorySpace> I_psi;

  // Constructors
  // Constructor from file
  EQDSKData(const std::string& filename);

  // Manual constructor for programmatic construction
  // grid: UniformGrid2D structure defining the R-Z computational domain
  //   grid.divisions = number of cells in R and Z
  // psirz: 2D flux array (flattened in column-major order, size =
  //   (grid.divisions[0]+1)*(grid.divisions[1]+1))
  // psi_grid_vals: psi grid values (size = npsi)
  // I_psi_vals: poloidal current function values (size = npsi)
  EQDSKData(const UniformGrid2D& grid, const std::vector<Real>& psirz,
            const std::vector<Real>& psi_grid_vals,
            const std::vector<Real>& I_psi_vals);

  // Accessor methods for backward compatibility
  [[nodiscard]] KOKKOS_INLINE_FUNCTION int GetNW() const noexcept
  {
    return grid.divisions[0] + 1;
  }
  [[nodiscard]] KOKKOS_INLINE_FUNCTION int GetNH() const noexcept
  {
    return grid.divisions[1] + 1;
  }
  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetRDIM() const noexcept
  {
    return grid.edge_length[0];
  }
  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetZDIM() const noexcept
  {
    return grid.edge_length[1];
  }
  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetRLEFT() const noexcept
  {
    return grid.bot_left[0];
  }
  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetZMID() const noexcept
  {
    return grid.bot_left[1] + grid.edge_length[1] / 2.0;
  }

  // Grid bounds
  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetZMin() const noexcept
  {
    return grid.bot_left[1];
  }

  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetZMax() const noexcept
  {
    return grid.bot_left[1] + grid.edge_length[1];
  }

  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetRMin() const noexcept
  {
    return grid.bot_left[0];
  }

  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetRMax() const noexcept
  {
    return grid.bot_left[0] + grid.edge_length[0];
  }

  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetDeltaR() const noexcept
  {
    const int num_R_cells = grid.divisions[0];
    return (num_R_cells > 0)
             ? grid.edge_length[0] / static_cast<Real>(num_R_cells)
             : 0.0;
  }

  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetDeltaZ() const noexcept
  {
    const int num_Z_cells = grid.divisions[1];
    return (num_Z_cells > 0)
             ? grid.edge_length[1] / static_cast<Real>(num_Z_cells)
             : 0.0;
  }

  [[nodiscard]] KOKKOS_INLINE_FUNCTION int GetPsiIndex(int i_R,
                                                       int i_Z) const noexcept
  {
    return i_R + i_Z * (grid.divisions[0] + 1);
  }

  /// Reads device memory, as do GetPsiGrid and GetI: call it in a kernel, or
  /// read a host mirror of the view instead.
  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetPsi(int i_R, int i_Z) const
  {
    return PSIZR[GetPsiIndex(i_R, i_Z)];
  }

  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetR(int i_R) const noexcept
  {
    return grid.bot_left[0] + i_R * GetDeltaR();
  }

  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetZ(int i_Z) const noexcept
  {
    return grid.bot_left[1] + i_Z * GetDeltaZ();
  }

  // Accessor for poloidal current data size
  [[nodiscard]] KOKKOS_INLINE_FUNCTION int GetNPsi() const noexcept
  {
    return static_cast<int>(psi_grid.extent(0));
  }

  // Accessor for psi grid value
  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetPsiGrid(int i) const
  {
    return psi_grid[i];
  }

  // Accessor for poloidal current at psi grid point
  [[nodiscard]] KOKKOS_INLINE_FUNCTION Real GetI(int i) const
  {
    return I_psi[i];
  }
};

/// Poloidal flux psi(R, Z) of an EQDSK equilibrium as a cubic-spline function
/// on the EQDSK grid, in cylindrical (R, Z) coordinates. The function owns its
/// space (GetSpace / GetSpacePtr), so it can be evaluated with QueryPoints,
/// Evaluate or an interpolator directly. The flux values are copied.
[[nodiscard]] inline Function<Real> CreateEQDSKFunction(const EQDSKData& eqdsk)
{
  auto space = CreateSplineSpace(
    uniform_grid::CreateGeometry(eqdsk.grid, csys::CreateCylindricalRZ()));
  Function<Real> psi = space->CreateFunction<Real>("psi");
  psi.SetDOFHolderDataUnchecked(Rank2View<const Real, DeviceMemorySpace>(
    eqdsk.PSIZR.data(), eqdsk.PSIZR.extent(0), 1));
  return psi;
}

/// An EQDSK file's data and its psi function.
struct EQDSKFunction
{
  EQDSKData data;
  Function<Real> psi;
};

/// Reads an EQDSK file.
[[nodiscard]] inline EQDSKFunction ReadEQDSK(const std::string& filename)
{
  EQDSKData data(filename);
  Function<Real> psi = CreateEQDSKFunction(data);
  return {std::move(data), std::move(psi)};
}

} // namespace pcms

#endif // PCMS_EQDSK_EQDSK_HPP
