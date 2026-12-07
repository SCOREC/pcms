// vector-fields: vectors and covectors across Cartesian and cylindrical
// coordinates.
//
// The components of a vector depend on the basis they are written in, and
// PCMS keeps that basis with the values: a ValueBasis names the coordinate
// system, the variance (a vector, or a covector such as a gradient) and the
// scaling of the basis vectors:
//
//   - natural: the coordinate basis, d x / d q^i for a vector and grad q^i
//     for a covector, whose lengths vary (|d x / d theta| = R);
//   - physical: the same directions scaled to unit length (e_R, e_theta, e_Z).
//
// The field here is the gradient of the toroidal angle, grad theta = e_theta
// / R, the shape of a vacuum toroidal magnetic field. In (R, theta, Z) it is
//
//   physical vector (0, 1/R, 0)     natural vector   (0, 1/R^2, 0)
//   physical covector (0, 1/R, 0)   natural covector (0, 1, 0)
//
// and in Cartesian coordinates (-y, x, 0) / R^2 as a vector or a covector.
// The program transfers each cylindrical form to a Cartesian grid, where all
// four agree, then transfers the Cartesian grid fields back to a cylindrical
// grid in two of the forms. main.py next to this file is the same program in
// Python.

#include <pcms/backends/uniform_grid/geometry.hpp>
#include <pcms/field/analytic_function.hpp>
#include <pcms/field/coordinate_map.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/transfer/l2_inner_product.hpp>
#include <pcms/utility/coordinate_systems/cartesian.hpp>
#include <pcms/utility/coordinate_systems/cylindrical.hpp>
#include <pcms/utility/scope_guard.hpp>

#include <Kokkos_Core.hpp>

#include <cstdio>
#include <cstdlib>
#include <exception>
#include <memory>

namespace
{

using pcms::AnalyticPoint;
using pcms::AnalyticValue;
using pcms::Real;
using pcms::ValueBasis;

// Each cylindrical form, converted at the Cartesian DOF holders, gives the
// same values as the Cartesian closed form to round-off.
constexpr Real SameFieldTolerance = 1e-12;
// Back on the cylindrical grid, the error is that of linear interpolation of
// (-y, x, 0) / R^2 on the Cartesian grid, a few 1e-3.
constexpr Real TransferTolerance = 1e-2;

/// Transfers the function of `fn`, which writes components in `basis` of
/// cylindrical coordinates, to a new function of the Cartesian
/// `target_space` in `target_basis`.
template <typename F>
pcms::Function<Real> ToCartesian(
  const F& fn, const ValueBasis& basis,
  const std::shared_ptr<const pcms::FunctionSpace>& target_space,
  const ValueBasis& target_basis)
{
  // A space of closed forms in (R, theta, Z) whose values are in `basis`,
  // seen from Cartesian points: the map carries the points to (R, theta, Z)
  // and the values back to the target's basis.
  const auto space =
    pcms::CreateAnalyticSpace(pcms::csys::CreateCylindricalRThetaZ(), basis, 3);
  auto b = target_space->CreateFunction<Real>("B", target_basis);
  pcms::CreateInterpolator<Real>(
    pcms::CreateMappedSpace(space, pcms::CreateCartesianToCylindrical()),
    target_space)
    ->Apply(space->CreateFunction("grad theta", fn), b);
  return b;
}

bool Run()
{
  // ## The four cylindrical forms and the Cartesian one
  //
  // A vector closed form writes every component: fn(x, v) sets v(c) at the
  // point x.
  const auto physical =
    KOKKOS_LAMBDA(const AnalyticPoint& x, const AnalyticValue& v)
  {
    v(0) = 0.0;
    v(1) = 1.0 / x(0);
    v(2) = 0.0;
  };
  const auto natural_vector =
    KOKKOS_LAMBDA(const AnalyticPoint& x, const AnalyticValue& v)
  {
    v(0) = 0.0;
    v(1) = 1.0 / (x(0) * x(0));
    v(2) = 0.0;
  };
  const auto natural_covector =
    KOKKOS_LAMBDA(const AnalyticPoint&, const AnalyticValue& v)
  {
    v(0) = 0.0;
    v(1) = 1.0;
    v(2) = 0.0;
  };
  const auto cartesian_form =
    KOKKOS_LAMBDA(const AnalyticPoint& x, const AnalyticValue& v)
  {
    const Real r2 = x(0) * x(0) + x(1) * x(1);
    v(0) = -x(1) / r2;
    v(1) = x(0) / r2;
    v(2) = 0.0;
  };

  // ## The Cartesian grid
  //
  // A box away from the axis R = 0, with three components per DOF holder.
  // Cartesian coordinates are orthonormal: natural and physical components
  // are the same, so the Cartesian bases need only the variance.
  const auto cartesian = pcms::csys::CreateCartesian(3);
  const auto cartesian_space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(
      pcms::UniformGrid<3>{.edge_length = {1.0, 1.0, 1.0},
                           .bot_left = {0.5, 0.0, 0.0},
                           .divisions = {10, 10, 2}},
      cartesian),
    1, 3);
  const ValueBasis cartesian_vector{.variance = pcms::values::Vector};
  const ValueBasis cartesian_covector{.variance = pcms::values::Covector};

  // ## Cylindrical to Cartesian
  //
  // Each form is converted at the Cartesian DOF holders; the reference is the
  // Cartesian closed form interpolated there.
  auto vector_reference =
    cartesian_space->CreateFunction<Real>("B", cartesian_vector);
  auto covector_reference =
    cartesian_space->CreateFunction<Real>("B", cartesian_covector);
  pcms::Interpolate(cartesian_form, vector_reference);
  pcms::Interpolate(cartesian_form, covector_reference);

  const auto from_physical_vector = ToCartesian(
    physical, ValueBasis::PhysicalVector(), cartesian_space, cartesian_vector);
  const auto from_natural_vector =
    ToCartesian(natural_vector, ValueBasis::NaturalVector(), cartesian_space,
                cartesian_vector);
  const auto from_physical_covector =
    ToCartesian(physical, ValueBasis::PhysicalCovector(), cartesian_space,
                cartesian_covector);
  const auto from_natural_covector =
    ToCartesian(natural_covector, ValueBasis::NaturalCovector(),
                cartesian_space, cartesian_covector);
  const Real differences[] = {
    pcms::L2NormDifference(from_physical_vector, vector_reference),
    pcms::L2NormDifference(from_natural_vector, vector_reference),
    pcms::L2NormDifference(from_physical_covector, covector_reference),
    pcms::L2NormDifference(from_natural_covector, covector_reference)};
  const char* names[] = {"physical vector", "natural vector",
                         "physical covector", "natural covector"};
  bool ok = true;
  std::printf("cylindrical form     difference from (-y, x, 0) / R^2\n");
  for (int i = 0; i < 4; ++i) {
    std::printf("  %-17s  %.2e\n", names[i], differences[i]);
    ok = ok && differences[i] < SameFieldTolerance;
  }

  // ## Cartesian to cylindrical
  //
  // The reverse direction maps cylindrical points to Cartesian ones: the
  // Cartesian space seen from (R, theta, Z). The target functions choose the
  // form they receive; the closed form in the error is in their basis.
  const auto cylindrical_space = pcms::CreateLagrangeSpace(
    pcms::uniform_grid::CreateGeometry(
      pcms::UniformGrid<3>{.edge_length = {0.8, 0.4, 1.0},
                           .bot_left = {0.6, 0.1, 0.0},
                           .divisions = {8, 4, 2}},
      pcms::csys::CreateCylindricalRThetaZ()),
    1, 3);
  const auto from_cartesian = pcms::CreateInterpolator<Real>(
    pcms::CreateMappedSpace(cartesian_space,
                            pcms::CreateCylindricalToCartesian()),
    cylindrical_space);
  auto physical_back =
    cylindrical_space->CreateFunction<Real>("B", ValueBasis::PhysicalVector());
  auto natural_back =
    cylindrical_space->CreateFunction<Real>("B", ValueBasis::NaturalCovector());
  from_cartesian->Apply(vector_reference, physical_back);
  from_cartesian->Apply(covector_reference, natural_back);
  const Real physical_error = pcms::L2NormDifference(physical_back, physical);
  const Real natural_error =
    pcms::L2NormDifference(natural_back, natural_covector);
  std::printf("back in (R, theta, Z)  L2 error\n");
  std::printf("  physical vector    %.2e\n", physical_error);
  std::printf("  natural covector   %.2e\n", natural_error);
  return ok && physical_error < TransferTolerance &&
         natural_error < TransferTolerance;
}

} // namespace

int main(int argc, char** argv)
{
  const pcms::ScopeGuard guard(argc, argv);
  try {
    if (!Run()) {
      std::fprintf(stderr, "FAILED: error above tolerance\n");
      return EXIT_FAILURE;
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
