#ifndef PCMS_LOCALIZATION_DISTRIBUTED_LOCALIZATION_HPP
#define PCMS_LOCALIZATION_DISTRIBUTED_LOCALIZATION_HPP

// Private: localization of points over the parts of a partitioned geometry.

#include "pcms/geometry/bound_points.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/utility/bounding_box.hpp"
#include "pcms/utility/coordinate_view.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"

#include <Kokkos_Core.hpp>
#include <mpi.h>

#include <memory>
#include <optional>
#include <span>
#include <vector>

namespace pcms::localization
{

/// @brief The search of a geometry kind over this rank's part.
class LocalSearch
{
public:
  /// @brief Rows of a bind of this search.
  struct Rows
  {
    std::shared_ptr<const BoundPoints> bind;
    Kokkos::View<const LO*, DeviceMemorySpace> rows;
  };

  virtual ~LocalSearch() = default;

  /// @return the points classified on this rank's part, with
  ///         OutOfBoundsMode::FILL
  [[nodiscard]] virtual std::shared_ptr<BoundPoints> Bind(
    CoordinateView<DeviceMemorySpace> points) const = 0;

  /// @return one bind of the rows of `parts`, in order, with the
  ///         classification copied from their binds
  [[nodiscard]] virtual std::shared_ptr<BoundPoints> Select(
    std::span<const Rows> parts) const = 0;
};

/// @brief Which rank evaluates each query point of this rank.
struct PointRouting
{
  /// the communicator of the ranks
  MPI_Comm comm = MPI_COMM_NULL;
  /// whether some rank evaluates points of another
  bool routed = false;
  /// the query points this rank evaluates
  Kokkos::View<LO*, DeviceMemorySpace> here_rows;
  /// the query points other ranks evaluate, grouped by rank
  Kokkos::View<LO*, DeviceMemorySpace> remote_rows;
  /// per rank, how many of remote_rows it evaluates
  std::vector<int> remote_counts;
  /// per rank, how many of its query points this rank evaluates
  std::vector<int> accepted_counts;
};

/// @brief The points a rank evaluates and where its query points are
///        evaluated.
struct DistributedBind
{
  /// the query points of here_rows, then those this rank evaluates for other
  /// ranks, grouped by rank
  std::shared_ptr<const BoundPoints> evaluated;
  PointRouting routing;
};

namespace detail
{

/// @brief Candidate ranks of each item: ranks(offsets(i)) to
///        ranks(offsets(i + 1) - 1), ascending.
struct Candidates
{
  Kokkos::View<LO*, DeviceMemorySpace> offsets;
  Kokkos::View<int*, DeviceMemorySpace> ranks;
};

} // namespace detail

/// @brief How the parts of a partitioned geometry lie over the ranks: the
///        ranks whose part may hold a point or overlap a simplex.
///
/// The answers may include ranks that do not (that costs traffic only) but
/// never miss one that does; which rank finds a point, or which elements a
/// simplex really overlaps, is settled by the caller. The queries are
/// collective: every rank calls them, with no items if it has none.
class RankMap
{
public:
  virtual ~RankMap() = default;

  /// @brief Ranks, this one included, whose part may hold each point of
  ///        `rows`; none for the other points. Collective.
  /// @param points [point][axis]
  [[nodiscard]] virtual detail::Candidates QueryByPoints(
    Rank2View<const Real, DeviceMemorySpace> points,
    Kokkos::View<const LO*, DeviceMemorySpace> rows) const = 0;

  /// @brief Ranks, this one included, whose part may overlap each simplex.
  ///        Collective.
  /// @param coords vertex coordinates, the map's dimension per vertex
  /// @param elem_verts the dimension + 1 vertices of each simplex
  [[nodiscard]] virtual detail::Candidates QueryBySimplices(
    Kokkos::View<const Real*, DeviceMemorySpace> coords,
    Kokkos::View<const LO*, DeviceMemorySpace> elem_verts) const = 0;

  /// @return the communicator of the ranks
  [[nodiscard]] MPI_Comm Comm() const noexcept { return comm_; }

protected:
  explicit RankMap(MPI_Comm comm) : comm_(comm) {}

private:
  MPI_Comm comm_;
};

/// @brief The parts by a box of each rank: a query tests every rank's box.
template <int Dim>
class BoxRankMap final : public RankMap
{
public:
  /// @brief Gathers the boxes of the ranks. Collective.
  /// @param local a box holding this rank's part; none for an empty part
  BoxRankMap(MPI_Comm comm, std::optional<AABBox<Dim>> local);

  [[nodiscard]] detail::Candidates QueryByPoints(
    Rank2View<const Real, DeviceMemorySpace> points,
    Kokkos::View<const LO*, DeviceMemorySpace> rows) const override;

  [[nodiscard]] detail::Candidates QueryBySimplices(
    Kokkos::View<const Real*, DeviceMemorySpace> coords,
    Kokkos::View<const LO*, DeviceMemorySpace> elem_verts) const override;

private:
  Kokkos::View<AABBox<Dim>*, DeviceMemorySpace> boxes_;
};

/// @brief Localization of points over the parts of a partitioned geometry:
///        this rank's search, then the ranks `map` gives for the points it
///        misses, then RouteAndSelect.
class DistributedLocalization
{
public:
  explicit DistributedLocalization(std::shared_ptr<const RankMap> map);

  /// @brief Classifies the points on the rank that finds them: this rank if
  ///        it does, else the lowest rank that does. Collective.
  /// @param here the search over this rank's part
  [[nodiscard]] DistributedBind Localize(
    CoordinateView<DeviceMemorySpace> points, const LocalSearch& here) const;

  [[nodiscard]] const RankMap& Map() const noexcept { return *map_; }

private:
  std::shared_ptr<const RankMap> map_;
};

/// @brief Bound points of a partitioned geometry, each evaluated by the rank
///        that classifies it. Rebind localizes the new points again
///        (collective).
class DistributedBinding final : public BoundPoints
{
public:
  /// @brief Localizes the request's points with `localization`. Collective.
  /// @param localization,here the geometry's; must outlive the binding
  DistributedBinding(std::shared_ptr<const Geometry> geometry,
                     const BindRequest& request,
                     const DistributedLocalization& localization,
                     const LocalSearch& here);

  [[nodiscard]] const DistributedBind& Localization() const noexcept
  {
    return bind_;
  }

protected:
  void RebindImpl() override;

private:
  void Localize();

  const DistributedLocalization& localization_;
  const LocalSearch& here_;
  DistributedBind bind_;
};

namespace detail
{

/// @brief Sends the points `own` misses to their candidate ranks, which bind
///        them with `here`; the lowest rank that finds a point evaluates it.
///        Collective.
/// @param own this rank's query points bound with `here`
/// @param candidates per point of `own`, the ranks that may hold it; none
///        for a point found here; this rank is skipped
[[nodiscard]] DistributedBind RouteAndSelect(
  MPI_Comm comm, std::shared_ptr<const BoundPoints> own,
  const Candidates& candidates, const LocalSearch& here);

} // namespace detail

} // namespace pcms::localization

#endif // PCMS_LOCALIZATION_DISTRIBUTED_LOCALIZATION_HPP
