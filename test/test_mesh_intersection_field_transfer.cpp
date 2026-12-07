#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_file.hpp>
#include <Omega_h_library.hpp>
#include <Omega_h_shape.hpp>

#include <pcms/transfer/projection.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/utility/mesh_geometry.hpp>
#include "field_test_utils.hpp"

#include <algorithm>
#include <cmath>
#include "pcms/backends/omega_h/omega_h.hpp"

namespace pcms
{
using utility::get_entity_centroids;
} // namespace pcms

namespace
{

void AddReorderedVertexGlobalIds(Omega_h::Mesh& mesh)
{
  mesh.add_tag<Omega_h::GO>(
    0, "reordered_global", 1,
    Omega_h::Read<Omega_h::GO>({2, 0, 3, 1}, "reordered_global"));
}

void AddSparseVertexGlobalIds(Omega_h::Mesh& mesh)
{
  mesh.add_tag<Omega_h::GO>(
    0, "sparse_global", 1,
    Omega_h::Read<Omega_h::GO>({102, 7, 41, 19}, "sparse_global"));
}

} // namespace

// Fields that are in the target order-1 space (constants and affine
// functions) should be reproduced exactly by the L2 projection, and the
// integral must be conserved.
TEST_CASE("OmegaHConservativeProjection reproduces constant and linear fields",
          "[transfer][mesh_intersection]")
{
  Omega_h::Library lib;

  // Source and target triangulate the same square along opposite diagonals.
  Omega_h::Mesh source_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 2, 0, 2, 3}));
  Omega_h::Mesh target_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 3, 1, 2, 3}));

  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);

  auto source = source_space->CreateFunction<pcms::Real>();
  auto target = target_space->CreateFunction<pcms::Real>();

  auto projection =
    pcms::CreateConservativeProjection(source_space, target_space);

  SECTION("constant field is preserved and conserved")
  {
    const double c = 2.0;
    pcms::Interpolate(
      pcms::test::AnalyticLike(
        KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return c; }, source),
      source);

    projection->Apply(source, target);

    REQUIRE(
      pcms::L2NormDifference(
        target, pcms::test::AnalyticLike(
                  KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return c; },
                  target)) < 1e-10);
    REQUIRE(pcms::test::Integral(target) ==
            Catch::Approx(pcms::test::Integral(source)).margin(1e-10));
  }

  SECTION("linear field is reproduced on target vertices and conserved")
  {
    pcms::Interpolate(
      pcms::test::AnalyticLike(
        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) { return x(0) + x(1); },
        source),
      source);

    projection->Apply(source, target);

    REQUIRE(pcms::L2NormDifference(
              target, pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                          return x(0) + x(1);
                        },
                        target)) < 1e-9);
    REQUIRE(pcms::test::Integral(target) ==
            Catch::Approx(pcms::test::Integral(source)).margin(1e-9));
  }
}

TEST_CASE("OmegaHConservativeProjection conserves the integral",
          "[transfer][mesh_intersection]")
{
  Omega_h::Library lib;

  Omega_h::Mesh source_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 2, 0, 2, 3}));
  Omega_h::Mesh target_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 3, 1, 2, 3}));

  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);

  auto source = source_space->CreateFunction<pcms::Real>();
  auto target = target_space->CreateFunction<pcms::Real>();

  const auto mass_type =
    GENERATE(pcms::MassMatrixType::Consistent, pcms::MassMatrixType::Lumped);
  CAPTURE(static_cast<int>(mass_type));

  auto projection = pcms::CreateConservativeProjection(
    source_space, target_space, {.mass_matrix_type = mass_type});

  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return x(0) * x(0) + x(0) * x(1) + 0.5 * x(1) * x(1);
                      },
                      source),
                    source);
  projection->Apply(source, target);
  REQUIRE(pcms::test::Integral(target) ==
          Catch::Approx(pcms::test::Integral(source)).margin(1e-12));

  // Second Apply with a different source field — verifies cached state is
  // reused correctly and is not stale.
  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return 2.0 * x(0) - x(1) + 0.5;
                      },
                      source),
                    source);
  projection->Apply(source, target);
  REQUIRE(pcms::test::Integral(target) ==
          Catch::Approx(pcms::test::Integral(source)).margin(1e-12));
}

// Row-sum lumping preserves constants and integral. It also bounds the values.
TEST_CASE("OmegaHConservativeProjection with lumped mass reproduces constants, "
          "not linears, and stays bounded",
          "[transfer][mesh_intersection]")
{
  Omega_h::Library lib;

  Omega_h::Mesh source_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 2, 0, 2, 3}));
  Omega_h::Mesh target_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 3, 1, 2, 3}));

  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);

  auto source = source_space->CreateFunction<pcms::Real>();
  auto target = target_space->CreateFunction<pcms::Real>();

  auto projection = pcms::CreateConservativeProjection(
    source_space, target_space,
    {.mass_matrix_type = pcms::MassMatrixType::Lumped});

  SECTION("constant field is preserved and conserved")
  {
    const double c = 2.0;
    pcms::Interpolate(
      pcms::test::AnalyticLike(
        KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return c; }, source),
      source);

    projection->Apply(source, target);

    REQUIRE(
      pcms::L2NormDifference(
        target, pcms::test::AnalyticLike(
                  KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return c; },
                  target)) < 1e-10);
    REQUIRE(pcms::test::Integral(target) ==
            Catch::Approx(pcms::test::Integral(source)).margin(1e-10));
  }

  SECTION("linear field conserves the integral but is not nodally exact")
  {
    pcms::Interpolate(
      pcms::test::AnalyticLike(
        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) { return x(0) + x(1); },
        source),
      source);

    projection->Apply(source, target);

    REQUIRE(pcms::test::Integral(target) ==
            Catch::Approx(pcms::test::Integral(source)).margin(1e-9));

    // On this mesh the lumped solution at the corner vertices is the
    // phi-weighted patch average of x + y, which is off by 0.5 — far above
    // solver tolerance. A consistent mass matrix reproduces the field to
    // 1e-9 (see the exact-reproduction test above), so a large error here
    // proves the lumped path was actually taken.
    CHECK(pcms::L2NormDifference(target,
                                 pcms::test::AnalyticLike(
                                   KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                                     return x(0) + x(1);
                                   },
                                   target)) > 1e-3);

    pcms::test::RequireBoundedBy(target, source);
  }

  SECTION("hat function stays inside source field range")
  {
    // A hat centered on v0: nodal values (1, 0, 0, 0).
    // This function can cause overshoot/undershoot with
    // L2 projection
    pcms::Interpolate(pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                          return (1.0 - x(0)) * (1.0 - x(1));
                        },
                        source),
                      source);

    projection->Apply(source, target);

    pcms::test::RequireBoundedBy(target, source);
    REQUIRE(pcms::test::Integral(target) ==
            Catch::Approx(pcms::test::Integral(source)).margin(1e-9));
  }
}

TEST_CASE("OmegaHConservativeProjection writes reordered target GIDs in local "
          "DOF order",
          "[transfer][mesh_intersection]")
{
  Omega_h::Library lib;

  Omega_h::Mesh source_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 2, 0, 2, 3}));
  Omega_h::Mesh target_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 3, 1, 2, 3}));
  AddReorderedVertexGlobalIds(target_mesh);

  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh, "reordered_global");

  auto source = source_space->CreateFunction<pcms::Real>();
  auto target = target_space->CreateFunction<pcms::Real>();

  pcms::Interpolate(
    pcms::test::AnalyticLike(
      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) { return x(0) + 2.0 * x(1); },
      source),
    source);

  auto projection =
    pcms::CreateConservativeProjection(source_space, target_space);
  projection->Apply(source, target);

  pcms::test::CheckAtHolders(
    target,
    [](const auto& x, size_t i, int /*c*/) { return x(i, 0) + 2.0 * x(i, 1); },
    1e-9);
}

TEST_CASE("OmegaHConservativeProjection maps sparse target GIDs to active "
          "PETSc rows",
          "[transfer][mesh_intersection]")
{
  Omega_h::Library lib;

  Omega_h::Mesh source_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 2, 0, 2, 3}));
  Omega_h::Mesh target_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 3, 1, 2, 3}));
  AddSparseVertexGlobalIds(target_mesh);

  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh, "sparse_global");

  auto source = source_space->CreateFunction<pcms::Real>();
  auto target = target_space->CreateFunction<pcms::Real>();

  pcms::Interpolate(
    pcms::test::AnalyticLike(
      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) { return x(0) + 2.0 * x(1); },
      source),
    source);

  auto projection =
    pcms::CreateConservativeProjection(source_space, target_space);
  projection->Apply(source, target);

  pcms::test::CheckAtHolders(
    target,
    [](const auto& x, size_t i, int /*c*/) { return x(i, 0) + 2.0 * x(i, 1); },
    1e-9);
}

// P0 (piecewise-constant) source -> P1 target. A constant lives in P1, so it is
// reproduced exactly; a non-constant P0 source is not reproduced but its
// integral must still be conserved.
TEST_CASE("OmegaHConservativeProjection P0 source to P1 target",
          "[transfer][mesh_intersection]")
{
  Omega_h::Library lib;

  Omega_h::Mesh source_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 2, 0, 2, 3}));
  Omega_h::Mesh target_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 3, 1, 2, 3}));

  auto source_space = pcms::test::MakeP0Space(source_mesh);
  auto target_space = pcms::test::MakeP1Space(target_mesh);

  auto source = source_space->CreateFunction<pcms::Real>();
  auto target = target_space->CreateFunction<pcms::Real>();

  auto projection =
    pcms::CreateConservativeProjection(source_space, target_space);

  SECTION("constant field is preserved and conserved")
  {
    const double c = 3.5;
    pcms::Interpolate(
      pcms::test::AnalyticLike(
        KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return c; }, source),
      source);

    projection->Apply(source, target);

    REQUIRE(
      pcms::L2NormDifference(
        target, pcms::test::AnalyticLike(
                  KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return c; },
                  target)) < 1e-10);
    REQUIRE(pcms::test::Integral(target) ==
            Catch::Approx(pcms::test::Integral(source)).margin(1e-10));
  }

  SECTION("non-constant P0 source conserves the integral")
  {
    pcms::Interpolate(pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                          return x(0) + 2.0 * x(1);
                        },
                        source),
                      source);

    projection->Apply(source, target);

    REQUIRE(pcms::test::Integral(target) ==
            Catch::Approx(pcms::test::Integral(source)).margin(1e-10));
  }
}

// P1 source -> P0 (piecewise-constant) target. A constant is reproduced
// exactly; a linear source projects to its cell average, which for a linear
// function equals the value at each element centroid. The integral is conserved
// in every case.
TEST_CASE("OmegaHConservativeProjection P1 source to P0 target",
          "[transfer][mesh_intersection]")
{
  Omega_h::Library lib;

  Omega_h::Mesh source_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 2, 0, 2, 3}));
  Omega_h::Mesh target_mesh =
    pcms::test::BuildUnitSquare(lib, Omega_h::LOs({0, 1, 3, 1, 2, 3}));

  auto source_space = pcms::test::MakeP1Space(source_mesh);
  auto target_space = pcms::test::MakeP0Space(target_mesh);

  auto source = source_space->CreateFunction<pcms::Real>();
  auto target = target_space->CreateFunction<pcms::Real>();

  auto projection =
    pcms::CreateConservativeProjection(source_space, target_space);

  SECTION("constant field is preserved and conserved")
  {
    const double c = -1.25;
    pcms::Interpolate(
      pcms::test::AnalyticLike(
        KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return c; }, source),
      source);

    projection->Apply(source, target);

    REQUIRE(
      pcms::L2NormDifference(
        target, pcms::test::AnalyticLike(
                  KOKKOS_LAMBDA(const pcms::AnalyticPoint& /*x*/) { return c; },
                  target)) < 1e-10);
    REQUIRE(pcms::test::Integral(target) ==
            Catch::Approx(pcms::test::Integral(source)).margin(1e-10));
  }

  SECTION("linear field projects to cell average and conserves the integral")
  {
    const auto f = [](double x, double y) { return x + 2.0 * y; };
    pcms::Interpolate(pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                          return x(0) + 2.0 * x(1);
                        },
                        source),
                      source);

    projection->Apply(source, target);

    const auto target_values = pcms::detail::FlattenToRank1View(
      target.GetDOFHolderDataHost().GetValues());
    const auto centroids_h = Omega_h::HostRead<Omega_h::Real>(
      pcms::get_entity_centroids(target_mesh, target_mesh.dim()));
    REQUIRE(static_cast<Omega_h::LO>(target_values.size()) ==
            target_mesh.nelems());
    for (Omega_h::LO e = 0; e < target_mesh.nelems(); ++e) {
      const double expected = f(centroids_h[2 * e + 0], centroids_h[2 * e + 1]);
      REQUIRE(target_values[e] == Catch::Approx(expected).margin(1e-9));
    }
    REQUIRE(pcms::test::Integral(target) ==
            Catch::Approx(pcms::test::Integral(source)).margin(1e-9));
  }
}
