#ifndef PCMS_GEOMETRY_DISTRIBUTED_GEOMETRY_HPP
#define PCMS_GEOMETRY_DISTRIBUTED_GEOMETRY_HPP

#include "pcms/geometry/bound_points.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"

#include <Kokkos_Core.hpp>
#include <mpi.h>

#include <memory>
#include <span>
#include <vector>

namespace pcms
{

/** Where a query point lies in a partitioned domain. */
struct PointOwner
{
  /** The rank that answers for the point, -1 if no rank contains it. */
  int rank = -1;
  /**
   * The entity of `rank`'s local geometry containing the point, in that
   * rank's numbering, or -1 if unknown.
   */
  LO entity = -1;
};

/** This rank's part of a partitioned domain, as routing points needs it. */
struct LocalPartition
{
  /** The spatial dimension, 2 or 3. */
  int dim = 0;
  /**
   * Lower and upper corners of a box containing this rank's part, `dim`
   * entries each; both empty when the rank holds nothing.
   */
  std::vector<Real> lower;
  std::vector<Real> upper;
  /** Entities this rank owns; summed over ranks, it sizes the routing grid. */
  GO num_owned_entities = 0;
  /** How far outside its part this rank's search still accepts a point. */
  Real tolerance = 0;
};

/**
 * \brief The geometry of a partitioned domain: binds query points anywhere in
 * the whole decomposition, not only in this rank's part.
 *
 * Wraps the geometry of this rank's part. A kind of partition supplies only
 * what this rank owns (LocateOwnedEntities); finding the owner of a point on
 * another rank is done here. Its Bind is collective: every rank calls it, with
 * its own points (possibly none).
 *
 * Fields are evaluated over it by wrapping the evaluator source of a space on
 * the local geometry, see CreateDistributedEvaluator.
 */
class DistributedGeometry : public Geometry
{
public:
  [[nodiscard]] const std::shared_ptr<const CoordinateSystem>&
  GetCoordinateSystem() const noexcept override
  {
    return local_->GetCoordinateSystem();
  }

  /** The geometry of this rank's part. */
  [[nodiscard]] const std::shared_ptr<const Geometry>& GetLocalGeometry()
    const noexcept
  {
    return local_;
  }

  /** The communicator of the partition. */
  [[nodiscard]] MPI_Comm GetComm() const noexcept { return comm_; }

  /** Hints naming the local geometry: its entities are the ones bound. */
  [[nodiscard]] bool TakesHints(const OwnerHints& owners,
                                LO num_points) const noexcept override
  {
    return owners.Names(*local_, num_points);
  }

  /**
   * The owner of each of `points` (one row per point, in the local
   * geometry's coordinate system). Collective.
   * \param owners claimed owners of `points` naming the local geometry, or
   *        empty; a kind may start its search from them (verified)
   * \return one owner per point
   */
  [[nodiscard]] std::vector<PointOwner> LocateOwners(
    Kokkos::View<const Real**, DeviceMemorySpace> points,
    const OwnerHints& owners) const;

  /** The dimension of the entities LocateOwners returns. */
  [[nodiscard]] virtual int OwnerEntityDim() const noexcept = 0;

  /** \throws pcms_error: not supported on a distributed geometry */
  [[nodiscard]] SupportResults Neighbourhood(
    CoordinateView<DeviceMemorySpace> coords, int site_dim,
    const NeighbourhoodOptions& options,
    const OwnerHints& owners = {}) const override;

protected:
  /**
   * Publishes this rank's part to the routing. Collective.
   * \param grid_divisions cells per axis of the routing grid, 0 for about one
   *        owned entity per cell; the same on every rank
   * \throws pcms_error if `local` is null or `partition.dim` is not 2 or 3
   * \throws std::invalid_argument if `grid_divisions` differs between ranks
   */
  DistributedGeometry(std::shared_ptr<const Geometry> local, MPI_Comm comm,
                      const LocalPartition& partition, LO grid_divisions = 0);

  /**
   * Per point, the entity of dimension OwnerEntityDim() this rank owns that
   * contains it, or -1. Not collective.
   * \param owners claimed owners naming the local geometry, or empty
   */
  [[nodiscard]] virtual std::vector<LO> LocateOwnedEntities(
    Kokkos::View<const Real**, DeviceMemorySpace> points,
    const OwnerHints& owners) const = 0;

  [[nodiscard]] std::shared_ptr<BoundPoints> BindImpl(
    const BindRequest& request) const override;

  /** The local geometry's quadrature, bound here. Collective. */
  [[nodiscard]] Quadrature CreateQuadrature(
    const detail::QuadratureRule& rule) const override;

  /** The local geometry's. */
  [[nodiscard]] Real DomainStart(int axis) const override;

  /** The local geometry's. Collective. */
  void SumOverRanks(std::span<Real> values) const override;

  /** The local geometry's. Collective. */
  void MaxOverRanks(std::span<Real> values) const override;

private:
  struct Routing;

  std::shared_ptr<const Geometry> local_;
  MPI_Comm comm_;
  std::shared_ptr<const Routing> routing_;
};

namespace detail
{

// The local geometry `geometry` wraps if it is distributed, else `geometry`.
[[nodiscard]] std::shared_ptr<const Geometry> UnwrapIfDistributed(
  std::shared_ptr<const Geometry> geometry);

} // namespace detail

} // namespace pcms

#endif // PCMS_GEOMETRY_DISTRIBUTED_GEOMETRY_HPP
