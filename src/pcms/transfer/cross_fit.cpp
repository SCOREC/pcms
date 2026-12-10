#include "pcms/transfer/cross_fit.hpp"
#include "pcms/backends/point_cloud/geometry.hpp"
#include "pcms/configuration.hpp"
#include "pcms/field/detail/field_ops.hpp"
#include "pcms/field/function_spaces.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/transfer/linear_solver.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/assert.hpp"
#include <Kokkos_BitManipulation.hpp>
#include <Kokkos_Core.hpp>
#include <cstdint>
#include <utility>

namespace pcms::transfer::detail
{

namespace
{

using Samples = Kokkos::View<Real**, DeviceMemorySpace>;
using Folds = Kokkos::View<int*, DeviceMemorySpace>;

KOKKOS_INLINE_FUNCTION std::uint64_t Mix(std::uint64_t z)
{
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

// the fold of each point, from the seed and the bits of its coordinates
Folds AssignFolds(CoordinateView<DeviceMemorySpace> points, std::uint64_t seed,
                  int folds)
{
  const auto x = points.GetValues();
  Folds fold("pcms_cross_fit_fold", x.extent(0));
  Kokkos::parallel_for(
    "pcms::transfer::CrossFit::AssignFolds",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(0, x.extent(0)),
    KOKKOS_LAMBDA(const std::size_t p) {
      std::uint64_t z = Mix(seed ^ 0xD1B54A32D192ED03ULL);
      for (std::size_t d = 0; d < x.extent(1); ++d) {
        // + 0.0 makes -0.0 and 0.0 alike
        const Real v = x(p, d) + 0.0;
        z = Mix(z + 0x9E3779B97F4A7C15ULL + Kokkos::bit_cast<std::uint64_t>(v));
      }
      fold(p) = static_cast<int>(z % static_cast<std::uint64_t>(folds));
    });
  return fold;
}

// out = values outside fold k, 0 in it
void MaskFold(const Samples& values, const Folds& fold, int k,
              const Samples& out)
{
  Kokkos::parallel_for(
    "pcms::transfer::CrossFit::MaskFold",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0}, {static_cast<int64_t>(values.extent(0)),
               static_cast<int64_t>(values.extent(1))}),
    KOKKOS_LAMBDA(const int64_t p, const int64_t c) {
      out(p, c) = fold(p) != k ? values(p, c) : 0;
    });
}

// out = values on the points of fold k
void CopyOnFold(Rank2View<const Real, DeviceMemorySpace> values,
                const Folds& fold, int k, const Samples& out)
{
  Kokkos::parallel_for(
    "pcms::transfer::CrossFit::CopyOnFold",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0}, {static_cast<int64_t>(out.extent(0)),
               static_cast<int64_t>(out.extent(1))}),
    KOKKOS_LAMBDA(const int64_t p, const int64_t c) {
      if (fold(p) == k) {
        out(p, c) = values(p, c);
      }
    });
}

// out = values
void Copy(Rank2View<const Real, DeviceMemorySpace> values, const Samples& out)
{
  Kokkos::parallel_for(
    "pcms::transfer::CrossFit::Copy",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0}, {static_cast<int64_t>(out.extent(0)),
               static_cast<int64_t>(out.extent(1))}),
    KOKKOS_LAMBDA(const int64_t p, const int64_t c) {
      out(p, c) = values(p, c);
    });
}

// `function` in `basis`, made anew when its basis differs
Function<Real>& InBasis(std::unique_ptr<Function<Real>>& function,
                        const FunctionSpace& space, const ValueBasis& basis)
{
  const auto& current = function->GetData().GetValueBasis();
  if (current != basis || current.units != basis.units) {
    function =
      std::make_unique<Function<Real>>(space.CreateFunction<Real>("", basis));
  }
  return *function;
}

} // namespace

// the moving least squares fit of a fold: a space on the points outside it,
// their samples and the transfer onto the target space
struct CrossFitControlVariate::Fit
{
  Kokkos::View<LO*, DeviceMemorySpace> points;
  Samples values;
  std::shared_ptr<const FunctionSpace> cloud;
  std::unique_ptr<Function<Real>> function;
  std::unique_ptr<TransferOperator<Real>> to_space;
};

CrossFitControlVariate::CrossFitControlVariate(
  const BilinearForm& right_hand_side, const CrossFit& options)
  : right_hand_side_(right_hand_side), folds_(options.folds)
{
  const auto& quadrature = right_hand_side_.GetQuadrature();
  if (quadrature.degree >= 0) {
    throw pcms_error("CreateProjection: cross-fit needs a sampled integration");
  }
  if (folds_ < 2) {
    throw pcms_error("CreateProjection: cross-fit needs at least 2 folds");
  }
  const auto& space = right_hand_side_.TestSpace();
  const auto located = quadrature.points->LocatedPoints();
  const auto n = static_cast<std::size_t>(located.GetValues().extent(0));
  const auto nc =
    static_cast<std::size_t>(space->GetLayout()->GetNumComponents());
  fold_ = AssignFolds(located, options.seed, folds_);
  samples_ = Samples("pcms_cross_fit_samples", n, nc);
  control_ = Samples("pcms_cross_fit_control", n, nc);
  for (int k = 0; k < folds_; ++k) {
    g_.push_back(space->CreateFunction<Real>());
  }
  if (options.mls_degree < 0) {
    Samples ones("pcms_cross_fit_ones", n, nc);
    Kokkos::deep_copy(ones, Real(1));
    for (int k = 0; k < folds_; ++k) {
      MaskFold(ones, fold_, k, samples_);
      auto denominator = space->CreateFunction<Real>();
      right_hand_side_.Assemble(
        ValueView<const Real, DeviceMemorySpace>(
          denominator.GetData().GetValueBasis(), MakeConstRank2View(samples_)),
        denominator);
      denominators_.push_back(InfinityOnZeros(denominator, false));
    }
    return;
  }
  if (nc != 1) {
    throw pcms_error("CreateProjection: a cross fit by moving least squares "
                     "needs a scalar target");
  }
  if (space->GetLayout()->IsDistributed()) {
    throw pcms_error("CreateProjection: a cross fit by moving least squares "
                     "is not supported in parallel yet");
  }
#ifdef PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION
  const auto x = located.GetValues();
  const auto dim = static_cast<std::size_t>(x.extent(1));
  Samples coordinates("pcms_cross_fit_points", n, dim);
  Copy(x, coordinates);
  const auto host_x =
    Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, coordinates);
  const auto host_fold =
    Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, fold_);
  for (int k = 0; k < folds_; ++k) {
    std::vector<LO> outside;
    for (std::size_t p = 0; p < n; ++p) {
      if (host_fold(p) != k) {
        outside.push_back(static_cast<LO>(p));
      }
    }
    Kokkos::View<LO*, HostMemorySpace> points("pcms_cross_fit_fold_points",
                                              outside.size());
    Kokkos::View<Real**, HostMemorySpace> sites("pcms_cross_fit_sites",
                                                outside.size(), dim);
    for (std::size_t i = 0; i < outside.size(); ++i) {
      points(i) = outside[i];
      for (std::size_t d = 0; d < dim; ++d) {
        sites(i, d) = host_x(outside[i], d);
      }
    }
    Fit fit;
    fit.points =
      Kokkos::create_mirror_view_and_copy(DeviceMemorySpace{}, points);
    fit.values = Samples("pcms_cross_fit_values", outside.size(), 1);
    fit.cloud = CreatePolynomialReconstructionSpace(
      point_cloud::CreateGeometry(CoordinateView<HostMemorySpace>(
        located.GetCoordinateSystem(), MakeConstRank2View(sites))),
      MLSOptions{.degree = static_cast<unsigned>(options.mls_degree)});
    fit.function =
      std::make_unique<Function<Real>>(fit.cloud->CreateFunction<Real>());
    if (space->HasNodalDOFs()) {
      fit.to_space = CreateInterpolator<Real>(fit.cloud, space);
    } else {
      fit.to_space = CreateProjection(fit.cloud, space,
                                      {.integration = space->GetQuadrature(),
                                       .control_variate = NoControlVariate{},
                                       .preserve = std::monostate{}});
    }
    fits_.push_back(std::move(fit));
  }
#else
  throw pcms_error("CreateProjection: a cross fit by moving least squares "
                   "needs PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION");
#endif
}

CrossFitControlVariate::~CrossFitControlVariate() = default;

void CrossFitControlVariate::Apply(const Field<Real>& u,
                                   Field<Real>& functional,
                                   Field<Real>& mean) const
{
  const auto f = right_hand_side_.EvaluateTrial(u);
  Copy(f.GetValues(), samples_);
  const auto& space = *right_hand_side_.TestSpace();
  ValueBasis basis = f.GetBasis();
  basis.units = functional.GetData().GetValueBasis().units;
  pcms::detail::Const(Real(0), mean.GetData());
  for (int k = 0; k < folds_; ++k) {
    auto& g = g_[static_cast<std::size_t>(k)];
    if (g.GetData().GetValueBasis() != basis ||
        g.GetData().GetValueBasis().units != basis.units) {
      g = space.CreateFunction<Real>("", basis);
    }
    if (fits_.empty()) {
      // g_-k = E^T W_-k f / E^T W_-k 1
      MaskFold(samples_, fold_, k, control_);
      right_hand_side_.Assemble(ValueView<const Real, DeviceMemorySpace>(
                                  basis, MakeConstRank2View(control_)),
                                g);
      pcms::detail::Div(g.GetData(),
                        denominators_[static_cast<std::size_t>(k)].GetData(),
                        g.GetData());
    } else {
      Fit& fit = fits_[static_cast<std::size_t>(k)];
      const auto points = fit.points;
      const auto values = fit.values;
      const auto samples = samples_;
      Kokkos::parallel_for(
        "pcms::transfer::CrossFit::Gather",
        Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(
          0, points.extent(0)),
        KOKKOS_LAMBDA(const std::size_t i) {
          values(i, 0) = samples(points(i), 0);
        });
      auto& function = InBasis(fit.function, *fit.cloud, basis);
      function.SetDOFHolderDataUnchecked(MakeConstRank2View(values));
      fit.to_space->Apply(function, g);
    }
    pcms::detail::LinearSum(Real(1) / folds_, g.GetData(), Real(1),
                            mean.GetData(), mean.GetData());
  }
  // c = g_-k on the points of fold k, after every fold's fit
  for (int k = 0; k < folds_; ++k) {
    CopyOnFold(right_hand_side_.EvaluateTest(g_[static_cast<std::size_t>(k)])
                 .GetValues(),
               fold_, k, control_);
  }
  right_hand_side_.ApplyDifference(u,
                                   ValueView<const Real, DeviceMemorySpace>(
                                     basis, MakeConstRank2View(control_)),
                                   functional);
}

} // namespace pcms::transfer::detail
