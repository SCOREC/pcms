#include "pcms/transfer/moments.hpp"
#include "pcms/geometry/detail/quadrature.hpp"
#include <cmath>
#include <cstddef>

namespace pcms::transfer::detail
{

namespace
{

// appends the exponents of `exponent.size()` coordinates from `coordinate` on
// that sum to `remaining`, the first coordinate's highest first
void AppendExponents(int remaining, std::size_t coordinate,
                     std::vector<int>& exponent,
                     std::vector<std::vector<int>>& out)
{
  if (coordinate + 1 == exponent.size()) {
    exponent[coordinate] = remaining;
    out.push_back(exponent);
    return;
  }
  for (int e = remaining; e >= 0; --e) {
    exponent[coordinate] = e;
    AppendExponents(remaining - e, coordinate + 1, exponent, out);
  }
}

// sums over the points p of w(p) u(p, c) g(p, j) at [j * components + c], or,
// `diagonal`, of w(p) u(p, c) g(p, c) at [c]
struct WeightedProducts
{
  using value_type = Real[];
  using size_type = std::size_t;

  size_type value_count;
  Kokkos::View<const Real*, DeviceMemorySpace> weights;
  Rank2View<const Real, DeviceMemorySpace> u;
  Rank2View<const Real, DeviceMemorySpace> g;
  bool diagonal;

  KOKKOS_FUNCTION void operator()(std::size_t p, value_type sums) const
  {
    const LO nc = u.extent(1);
    for (LO j = 0; j < (diagonal ? 1 : g.extent(1)); ++j) {
      for (LO c = 0; c < nc; ++c) {
        sums[j * nc + c] += weights(p) * u(p, c) * g(p, diagonal ? c : j);
      }
    }
  }
};

} // namespace

Monomials CreateMonomials(int dimension, int degree)
{
  std::vector<std::vector<int>> exponents;
  std::vector<int> exponent(dimension);
  Monomials monomials;
  for (int d = 0; d <= degree; ++d) {
    AppendExponents(d, 0, exponent, exponents);
    monomials.degrees.resize(exponents.size(), d);
  }
  monomials.exponents = Kokkos::View<int**, HostMemorySpace>(
    "pcms_monomial_exponents", exponents.size(), dimension);
  for (std::size_t k = 0; k < exponents.size(); ++k) {
    for (int d = 0; d < dimension; ++d) {
      monomials.exponents(k, d) = exponents[k][d];
    }
  }
  return monomials;
}

namespace
{

// the integrals of the products of 1 and the coordinates, [j * (dim + 1) + i]
std::vector<Real> PositionProducts(const BilinearForm& form)
{
  const auto& system = form.TestSpace()->GetCoordinateSystem();
  const int dim = system->Dimension();
  const auto linear = Kokkos::create_mirror_view_and_copy(
    DeviceMemorySpace{}, CreateMonomials(dim, 1).exponents);
  const auto position = CreateAnalyticFunction<Real>(
    MonomialValues{linear}, system, ValueBasis::Scalar(), dim + 1);
  const auto at_points = form.WithTrial(position.GetSpacePtr());
  const auto x = at_points.EvaluateTrial(position).GetValues();
  return Integrals(form, x, x);
}

} // namespace

std::vector<Real> DomainMoments(const BilinearForm& form)
{
  auto sums = PositionProducts(form);
  sums.resize(static_cast<std::size_t>(
                form.TestSpace()->GetCoordinateSystem()->Dimension()) +
              1);
  return sums;
}

MonomialValues CentredMonomials(const BilinearForm& form, const Monomials& set)
{
  // the centroid and the RMS radius from the integrals of 1, x_d and x_d^2
  const int dim = form.TestSpace()->GetCoordinateSystem()->Dimension();
  const auto sums = PositionProducts(form);
  const auto n = static_cast<std::size_t>(dim) + 1;
  MonomialValues out{
    Kokkos::create_mirror_view_and_copy(DeviceMemorySpace{}, set.exponents),
    {},
    0.0};
  for (std::size_t d = 0; d < static_cast<std::size_t>(dim); ++d) {
    out.centre[d] = sums[d + 1] / sums[0];
    out.scale +=
      sums[(d + 1) * n + d + 1] / sums[0] - out.centre[d] * out.centre[d];
  }
  out.scale = out.scale > 0 ? std::sqrt(out.scale) : 1.0;
  return out;
}

std::vector<Real> Integrals(const BilinearForm& form,
                            Rank2View<const Real, DeviceMemorySpace> u,
                            Rank2View<const Real, DeviceMemorySpace> g,
                            bool diagonal)
{
  const auto& quadrature = form.GetQuadrature();
  const auto columns = static_cast<std::size_t>(diagonal ? 1 : g.extent(1));
  const WeightedProducts products{columns *
                                    static_cast<std::size_t>(u.extent(1)),
                                  quadrature.weights, u, g, diagonal};
  std::vector<Real> integrals(products.value_count);
  Kokkos::parallel_reduce(
    "pcms::MomentResiduals",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(
      0, quadrature.weights.extent(0)),
    products,
    Kokkos::View<Real*, HostMemorySpace, Kokkos::MemoryUnmanaged>(
      integrals.data(), integrals.size()));
  pcms::detail::SumOverRanks(*quadrature.points->GetGeometry(), integrals);
  return integrals;
}

} // namespace pcms::transfer::detail
