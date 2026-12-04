#ifndef PCMS_BACKENDS_OMEGA_H_DISTRIBUTED_OMEGA_H_GEOMETRY_HPP
#define PCMS_BACKENDS_OMEGA_H_DISTRIBUTED_OMEGA_H_GEOMETRY_HPP

#include "pcms/backends/omega_h/omega_h_geometry.hpp"
#include "pcms/geometry/distributed_geometry.hpp"
#include "pcms/utility/types.hpp"

#include <Omega_h_mesh.hpp>

#include <memory>
#include <vector>

namespace pcms::omega_h
{

namespace detail
{

/**
 * This rank's part of `geometry`'s mesh, for the routing: the bounding box of
 * its vertices (ghosts included), the number of elements it owns and the
 * search tolerance.
 */
[[nodiscard]] LocalPartition PartitionOf(const OmegaHGeometry& geometry);

/**
 * Per point, the element this rank owns that contains it, or -1: the element
 * the geometry's search finds (lifted by the evaluators' rule) when this rank
 * owns it.
 * \param guesses per point, a local element to start from, or -1; empty for
 *        none (verified, see GridPointSearch::Locate)
 */
[[nodiscard]] std::vector<LO> LocateOwnedElements(
  const OmegaHGeometry& geometry,
  Kokkos::View<const Real**, DeviceMemorySpace> points,
  Kokkos::View<const LO*, DeviceMemorySpace> guesses = {});

} // namespace detail

/**
 * \brief The DistributedGeometry of an Omega_h mesh partitioned over ranks:
 * the owner of a query point is the rank that owns the element containing it.
 * Created by CreateDistributedGeometry.
 */
class DistributedOmegaHGeometry final : public DistributedGeometry
{
public:
  /**
   * Collective: publishes this rank's part to the routing.
   * \param local the geometry of this rank's part of the mesh
   * \param grid_divisions cells per axis of the routing grid; 0 derives it
   *        from the global element count. Must be the same on every rank.
   */
  explicit DistributedOmegaHGeometry(
    std::shared_ptr<const OmegaHGeometry> local, LO grid_divisions = 0);

  [[nodiscard]] Omega_h::Mesh& GetMesh() const noexcept { return mesh_; }

  [[nodiscard]] int OwnerEntityDim() const noexcept override
  {
    return mesh_.dim();
  }

protected:
  /**
   * Starts the search of each point from the element its hint gives
   * (ElementGuesses).
   */
  [[nodiscard]] std::vector<LO> LocateOwnedEntities(
    Kokkos::View<const Real**, DeviceMemorySpace> points,
    const OwnerHints& owners) const override;

private:
  Omega_h::Mesh& mesh_;
};

/**
 * The distributed geometry over `local`, the geometry of this rank's part of a
 * partitioned mesh. CreateGeometry returns one for a partitioned mesh.
 * Collective.
 * \param grid_divisions cells per axis of the grid routing points to ranks;
 *        0 derives it from the global element count. The same on every rank.
 * \throws pcms_error if `local` is not an Omega_h geometry
 */
[[nodiscard]] std::shared_ptr<const DistributedGeometry>
CreateDistributedGeometry(std::shared_ptr<const Geometry> local,
                          LO grid_divisions = 0);

} // namespace pcms::omega_h

#endif // PCMS_BACKENDS_OMEGA_H_DISTRIBUTED_OMEGA_H_GEOMETRY_HPP
