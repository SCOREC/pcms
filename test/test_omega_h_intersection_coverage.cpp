
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <Omega_h_build.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_mesh.hpp>
#include <Omega_h_shape.hpp>

#include <pcms/field/function_spaces.hpp>
#include <pcms/transfer/mass_matrix_type.hpp>
#include <pcms/transfer/projection.hpp>
#include <pcms/utility/arrays.hpp>

#include <cstddef>
#include <vector>

#include "field_test_utils.hpp"

namespace pcms
{
} // namespace pcms

namespace
{

// Per-target-element fraction of its volume that the intersection quadrature
// accounted for, obtained by projecting u == 1 onto a P0 target space.
std::vector<pcms::Real> CoveragePerTargetElement(Omega_h::Mesh& source_mesh,
                                                 Omega_h::Mesh& target_mesh)
{
  auto source_space = pcms::test::MakeP0Space(source_mesh);
  auto target_space = pcms::test::MakeP0Space(target_mesh);

  auto source = source_space->CreateFunction<pcms::Real>();
  auto target = target_space->CreateFunction<pcms::Real>();
  const auto one = KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/)
  {
    return 1.0;
  };
  pcms::Interpolate(one, source);

  // Lumped: for a P0 target the mass matrix is diagonal either way, so this
  // is an exact division by the element volume and adds no error of its own.
  auto projection =
    pcms::CreateProjection(source_space, target_space,
                           {.integration = pcms::Intersection{},
                            .mass = {.type = pcms::MassMatrixType::Lumped}});
  projection->Apply(source, target);

  const auto values =
    pcms::detail::FlattenToRank1View(target.GetDOFHolderDataHost().GetValues());
  std::vector<pcms::Real> coverage(values.size());
  for (std::size_t i = 0; i < coverage.size(); ++i) {
    coverage[i] = values[i];
  }
  return coverage;
}

} // namespace

TEST_CASE("mesh intersection covers every target element",
          "[transfer][mesh_intersection][3d][regression]")
{
  Omega_h::Library lib;

  // 10 -> 5 is the smallest nested pair that reproduces it. 12 -> 6, 12 -> 7,
  // 12 -> 9, 12 -> 10 and 12 -> 11 fail too, with 1 to 7 empty elements.
  const int source_divisions = 10;
  const int target_divisions = 5;

  Omega_h::Mesh source_mesh = pcms::test::BuildUnitCube(lib, source_divisions);
  Omega_h::Mesh target_mesh = pcms::test::BuildUnitCube(lib, target_divisions);

  const auto coverage = CoveragePerTargetElement(source_mesh, target_mesh);
  REQUIRE(static_cast<Omega_h::LO>(coverage.size()) == target_mesh.nelems());

  const auto sizes_h = Omega_h::HostRead<Omega_h::Real>(
    Omega_h::measure_elements_real(&target_mesh));

  // Report every miss rather than just the first, so a change in how many
  // elements are affected is visible in the failure output.
  std::vector<Omega_h::LO> empty;
  pcms::Real covered_volume = 0.0;
  pcms::Real total_volume = 0.0;
  for (Omega_h::LO e = 0; e < target_mesh.nelems(); ++e) {
    covered_volume += coverage[e] * sizes_h[e];
    total_volume += sizes_h[e];
    if (coverage[e] <= 1e-12) {
      empty.push_back(e);
    }
  }
  CAPTURE(empty.size(), covered_volume, total_volume);
  CHECK(empty.empty());

  for (Omega_h::LO e = 0; e < target_mesh.nelems(); ++e) {
    CAPTURE(e, coverage[e]);
    REQUIRE(coverage[e] == Catch::Approx(1.0).margin(1e-9));
  }
  REQUIRE(covered_volume == Catch::Approx(total_volume).margin(1e-9));
}
