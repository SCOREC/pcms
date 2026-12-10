#include "pcms/geometry/bound_points.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/field/detail/value_transform.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/assert.hpp"
#include <algorithm>
#include <optional>
#include <numeric>
#include <ranges>
#include <string>

namespace pcms
{
namespace
{

LO CountFound(Kokkos::View<const bool*, DeviceMemorySpace> found)
{
  const auto n = static_cast<LO>(found.extent(0));
  if (pcms::detail::IsSmallHostBatch(found.extent(0))) {
    return static_cast<LO>(std::ranges::count_if(
      std::views::iota(LO{0}, n), [&](LO i) { return found(i); }));
  }
  LO num_found = 0;
  Kokkos::parallel_reduce(
    "BoundPoints::CountFound",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0, n),
    KOKKOS_LAMBDA(const LO i, LO& count) { count += found(i) ? 1 : 0; },
    num_found);
  return num_found;
}

void SplitPoints(Kokkos::View<const bool*, DeviceMemorySpace> found,
                 Kokkos::View<LO*, DeviceMemorySpace> found_points,
                 Kokkos::View<LO*, DeviceMemorySpace> missing_points)
{
  if (pcms::detail::IsSmallHostBatch(found.extent(0))) {
    // the found and missing indices, each in increasing order
    std::ranges::partition_copy(
      std::views::iota(LO{0}, static_cast<LO>(found.extent(0))),
      found_points.data(), missing_points.data(),
      [&](LO i) { return found(i); });
    return;
  }
  Kokkos::parallel_scan(
    "BoundPoints::SplitPoints",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(
      0, static_cast<LO>(found.extent(0))),
    KOKKOS_LAMBDA(const LO i, LO& num_found_before, const bool final) {
      if (final) {
        if (found(i)) {
          found_points(num_found_before) = i;
        } else {
          missing_points(i - num_found_before) = i;
        }
      }
      num_found_before += found(i) ? 1 : 0;
    });
}

/// Copies the query coordinates into the BoundPoints's points, whatever the
/// layouts. (A free function: CUDA does not allow device lambdas in private
/// member functions.)
template <typename PointsView>
void CopyPoints(PointsView points,
                Rank2View<const Real, DeviceMemorySpace> coords)
{
  const auto dim = static_cast<int>(coords.extent(1));
  pcms::detail::ForEach(
    "BoundPoints::CopyPoints", static_cast<LO>(coords.extent(0)),
    KOKKOS_LAMBDA(const LO i) {
      for (int d = 0; d < dim; ++d) {
        points(i, d) = coords(i, d);
      }
    });
}

/// a && b at each point
Kokkos::View<const bool*, DeviceMemorySpace> Both(
  Kokkos::View<const bool*, DeviceMemorySpace> a,
  Kokkos::View<const bool*, DeviceMemorySpace> b)
{
  Kokkos::View<bool*, DeviceMemorySpace> both(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "found_mask"), a.extent(0));
  pcms::detail::ForEach(
    "BoundPoints::SetFound", static_cast<LO>(a.extent(0)),
    KOKKOS_LAMBDA(const LO i) { both(i) = a(i) && b(i); });
  return both;
}

// J or J^-1 of a level
detail::JacobianView Matrices(
  const Kokkos::View<const Real***, DeviceMemorySpace>& j)
{
  return View<3, const Real, DeviceMemorySpace>(j.data(), j.extent(0),
                                                j.extent(1), j.extent(2));
}

} // namespace

BoundPoints::BoundPoints(std::shared_ptr<const Geometry> geometry,
                         const BindRequest& request)
  : geometry_(std::move(geometry))
{
  Reset(request);
}

void BoundPoints::Reset(const BindRequest& request)
{
  policy_ = request.policy;
  levels_ = request.levels;
  levels_found_ = request.found;
  charts_.clear();
  parameter_ = nullptr;
  const auto coords = request.query_coords.GetValues();
  num_points_ = static_cast<LO>(coords.extent(0));
  detail::ReserveRows(points_, "bound_points", num_points_, coords.extent(1));
  CopyPoints(Kokkos::subview(points_, Kokkos::make_pair(LO{0}, num_points_),
                             Kokkos::ALL),
             coords);
  // the points, reduced into the geometry's domain
  const auto& system = *geometry_->GetCoordinateSystem();
  const Rank2View<Real, DeviceMemorySpace> located(points_.data(), num_points_,
                                                   system.Dimension());
  for (const auto& id : system.PeriodicAxes()) {
    detail::ReduceAxis(located, id.axis, geometry_->DomainStart(id.axis),
                       id.length);
  }
  detail::ReserveRows(point_indices_, "bound_point_indices", num_points_);
  num_found_ = num_points_;
  const auto all =
    Kokkos::subview(point_indices_, Kokkos::make_pair(LO{0}, num_points_));
  if (pcms::detail::IsSmallHostBatch(num_points_)) {
    std::iota(all.data(), all.data() + num_points_, LO{0});
  } else {
    pcms::detail::iota_view<LO>(all);
  }
  if (levels_found_.extent(0) > 0) {
    SetFound(levels_found_);
  }
}

const std::shared_ptr<const CoordinateSystem>&
BoundPoints::GetCoordinateSystem() const noexcept
{
  return GetGeometry()->GetCoordinateSystem();
}

CoordinateView<DeviceMemorySpace> BoundPoints::LocatedPoints() const
{
  const auto points =
    levels_.empty() ? LocatedPointValues() : levels_.front().points;
  if (points.extent(1) == 0) {
    throw pcms_error("BoundPoints::LocatedPoints: a bind through a map does "
                     "not keep its points");
  }
  return CoordinateView<DeviceMemorySpace>(GetCoordinateSystem(),
                                           MakeConstRank2View(points));
}

Kokkos::View<const Real**, DeviceMemorySpace> BoundPoints::LocatedPointValues()
  const noexcept
{
  return Kokkos::subview(points_, Kokkos::make_pair(LO{0}, num_points_),
                         Kokkos::ALL);
}

void BoundPoints::Rebind(RebindKey, const BindRequest& request)
{
  Reset(request);
  RebindImpl();
}

bool BoundPoints::Unshared() const noexcept
{
  return points_.use_count() <= 1 && point_indices_.use_count() <= 1 &&
         UnsharedImpl();
}

void BoundPoints::SetFound(Kokkos::View<const bool*, DeviceMemorySpace> found)
{
  PCMS_ALWAYS_ASSERT(static_cast<LO>(found.extent(0)) == NumPoints());
  if (levels_found_.extent(0) > 0 && found != levels_found_) {
    found = Both(found, levels_found_);
  }
  const LO num_found = CountFound(found);
  const LO num_missing = NumPoints() - num_found;
  if (num_missing > 0 && policy_.mode == OutOfBoundsMode::ERROR) {
    throw pcms_error("Bind: " + std::to_string(num_missing) +
                     " query point(s) are outside the source's domain");
  }
  // the found points first, then the missing ones, in the storage Reset sized
  SplitPoints(
    found, Kokkos::subview(point_indices_, Kokkos::make_pair(0, num_found)),
    Kokkos::subview(point_indices_, Kokkos::make_pair(num_found, num_points_)));
  num_found_ = num_found;
}

const CoordinateSystem& BoundPoints::System(std::size_t level) const
{
  return level < levels_.size()
           ? *levels_[level].geometry->GetCoordinateSystem()
           : *geometry_->GetCoordinateSystem();
}

std::optional<std::size_t> BoundPoints::Level(const CoordinateSystem& system,
                                              bool deepest) const
{
  std::optional<std::size_t> found;
  for (std::size_t level = 0; level <= levels_.size(); ++level) {
    if (System(level) == system && (deepest || !found)) {
      found = level;
    }
  }
  return found;
}

BoundPoints::ChartMetric& BoundPoints::Chart(std::size_t level) const
{
  charts_.resize(levels_.size() + 1);
  auto& slot = charts_[level];
  if (slot != nullptr) {
    return *slot;
  }
  // a system without a metric: that of the parameters of the level above
  if (level > 0 && !System(level).HasMetric()) {
    if (auto metric = levels_[level - 1].geometry->ParameterMetric(*this)) {
      slot = std::make_shared<ChartMetric>(ChartMetric{std::move(metric), {}});
      return *slot;
    }
  }
  const auto points =
    level < levels_.size() ? levels_[level].points : LocatedPointValues();
  const auto& system = System(level);
  if (points.extent(1) != 0) {
    if (!system.HasMetric()) {
      throw pcms_error("BoundPoints: coordinate system '" +
                       std::string(system.Kind()) + "' has no metric");
    }
    slot = std::make_shared<ChartMetric>(
      ChartMetric{system.Bind(MakeConstRank2View(points)), {}});
  } else {
    // the pullback J^T g J of the metric of the next level down
    slot = std::make_shared<ChartMetric>(
      ChartMetric{std::make_unique<BoundCoordinateSystem>(
                    num_points_,
                    detail::PullbackMetric(Matrices(levels_[level].jacobian),
                                           Chart(level + 1).system->Metric()),
                    Kokkos::View<const Real*, DeviceMemorySpace>()),
                  {}});
  }
  return *slot;
}

const detail::MetricFactors& BoundPoints::Factors(std::size_t level) const
{
  auto& metric = Chart(level);
  if (!metric.factors) {
    metric.factors = detail::ComputeMetricFactors(metric.system->Metric());
  }
  return *metric.factors;
}

detail::BoundConnection detail::Connection(const BoundPoints& bound)
{
  const auto leaf = bound.levels_.size();
  auto christoffel = detail::Christoffel(
    bound.System(leaf), MakeConstRank2View(bound.LocatedPointValues()));
  if (christoffel.extent(0) == 0) {
    return {};
  }
  return {bound.Factors(leaf).scale, std::move(christoffel)};
}

BoundCoordinateSystem::MetricView BoundPoints::Metric() const
{
  if (parameter_ == nullptr) {
    auto metric = levels_.empty()
                    ? nullptr
                    : levels_.front().geometry->ParameterMetric(*this);
    parameter_ =
      metric != nullptr
        ? std::make_shared<ChartMetric>(ChartMetric{std::move(metric), {}})
        : nullptr;
    if (parameter_ == nullptr) {
      Chart(0);
      parameter_ = charts_[0];
    }
  }
  return parameter_->system->Metric();
}

BoundCoordinateSystem::FactorView BoundPoints::VolumeFactor() const
{
  Metric();
  return parameter_->system->VolumeFactor();
}

void BoundPoints::Convert(const ValueBasis& in, const ValueBasis& out,
                          Rank2View<const Real, DeviceMemorySpace> from,
                          Rank2View<Real, DeviceMemorySpace> to,
                          bool transpose) const
{
  auto plans = detail::PlanConversion(*this, in, out);
  if (from.extent(0) != static_cast<std::size_t>(num_points_)) {
    throw pcms_error("ConvertValues: the values must have one row per point");
  }
  // the level each plan converts from, deepest first
  std::vector<std::size_t> at(plans.size());
  auto level = in.Rank() > 0 ? Level(*in.system).value_or(0) : 0;
  for (std::size_t i = 0; i < plans.size(); ++i) {
    at[i] = level;
    level -= plans[i].pull_back ? 1 : 0;
  }
  if (transpose) {
    std::reverse(plans.begin(), plans.end());
    std::reverse(at.begin(), at.end());
  }
  Rank2View<const Real, DeviceMemorySpace> source = from;
  Kokkos::View<Real**, DeviceMemorySpace> buffer;
  for (std::size_t i = 0; i < plans.size(); ++i) {
    const auto& plan = plans[i];
    const bool last = i + 1 == plans.size();
    const auto& next = transpose ? plan.in : plan.out;
    const auto& prev = transpose ? plan.out : plan.in;
    const auto width = source.extent(1) /
                       static_cast<std::size_t>(prev.ComponentsPerValue()) *
                       static_cast<std::size_t>(next.ComponentsPerValue());
    Rank2View<Real, DeviceMemorySpace> target = to;
    if (!last && width != to.extent(1)) {
      buffer = Kokkos::View<Real**, DeviceMemorySpace>(
        Kokkos::view_alloc(Kokkos::WithoutInitializing, "convert_buffer"),
        source.extent(0), width);
      target = MakeRank2View(buffer);
    }
    const auto lower = at[i];
    const auto upper = plan.pull_back ? lower - 1 : lower;
    detail::JacobianView jacobian;
    detail::JacobianView jacobian_inverse;
    detail::MetricFactors in_metric;
    detail::MetricFactors out_metric;
    if (plan.pull_back) {
      jacobian = Matrices(levels_[upper].jacobian);
      jacobian_inverse = Matrices(levels_[upper].jacobian_inverse);
    }
    if (plan.to_natural) {
      in_metric = Factors(lower);
    }
    if (plan.flip || plan.to_physical) {
      out_metric = Factors(upper);
    }
    detail::ApplyConversion(plan, jacobian, jacobian_inverse, in_metric,
                            out_metric, FoundPoints(), source, target,
                            transpose);
    source = target;
  }
}

void detail::ReduceAxis(Rank2View<Real, DeviceMemorySpace> points, int axis,
                        Real start, Real length)
{
  pcms::detail::ForEach(
    "ReduceAxis", static_cast<LO>(points.extent(0)), KOKKOS_LAMBDA(const LO p) {
      const Real x = points(p, axis);
      if (!Kokkos::isfinite(x) || (x >= start && x <= start + length)) {
        return;
      }
      Real y = x - Kokkos::floor((x - start) / length) * length;
      // rounding can leave y at the upper end or just below the start
      if (y >= start + length) {
        y -= length;
      }
      points(p, axis) = Kokkos::fmax(y, start);
    });
}

void detail::ConvertValues(const BoundPoints& bound,
                           ValueView<const Real, DeviceMemorySpace> in,
                           ValueView<Real, DeviceMemorySpace> out)
{
  bound.Convert(in.GetBasis(), out.GetBasis(), in.GetValues(), out.GetValues(),
                false);
}

void detail::ConvertValuesTranspose(
  const BoundPoints& bound, ValueView<const Real, DeviceMemorySpace> out_side,
  ValueView<Real, DeviceMemorySpace> in_side)
{
  bound.Convert(in_side.GetBasis(), out_side.GetBasis(), out_side.GetValues(),
                in_side.GetValues(), true);
}

} // namespace pcms
