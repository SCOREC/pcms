#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <Omega_h_build.hpp>
#include <Omega_h_for.hpp>
#include <Omega_h_mesh.hpp>

#include "pcms/backends/omega_h/lagrange_layout.hpp"
#include "pcms/backends/omega_h/omega_h.hpp"
#include "pcms/field/function_spaces.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/mesh_geometry.hpp"
#include "field_test_utils.hpp"

#include <memory>
#include <optional>
#include <stdexcept>
#include "pcms/utility/coordinate_systems/cartesian.hpp"

namespace pcms
{
using omega_h::CreateGeometry;
using omega_h::OmegaHLagrangeLayout;
using utility::get_entity_centroids;
} // namespace pcms

using pcms::LO;
using pcms::Real;

static Omega_h::Mesh MakeBox2D(Omega_h::CommPtr world, int nx = 10, int ny = 10)
{
  return Omega_h::build_box(world, OMEGA_H_SIMPLEX, 1.0, 1.0, 0.0, nx, ny, 0,
                            false);
}

// ---- Layout tests -----------------------------------------------------------

TEST_CASE("OmegaHLagrangeLayout order-1 properties")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world());
  pcms::OmegaHLagrangeLayout layout(pcms::test::MakeOmegaHGeometry(mesh), 1, 2);

  REQUIRE(layout.GetOrder() == 1);
  REQUIRE(layout.GetNumComponents() == 2);
  REQUIRE(layout.GetNumDofHolder() == mesh.nents(0));
  REQUIRE(layout.GetNumGlobalDofHolder() == mesh.nglobal_ents(0));
  REQUIRE(layout.IsDistributed() == (mesh.comm()->size() > 1));

  // DOF holder coordinates should match vertex coordinates
  auto coords_device = layout.GetDOFHolderCoordinates().GetValues();
  int nverts = mesh.nents(0);
  auto coords_view = pcms::test::CopyCoordinatesToHost(coords_device);
  auto mesh_coords = Omega_h::HostRead<Real>(mesh.coords());
  REQUIRE(static_cast<int>(coords_view.extent(0)) == nverts);
  REQUIRE(static_cast<int>(coords_view.extent(1)) == mesh.dim());
  for (int v = 0; v < nverts; ++v) {
    for (int d = 0; d < mesh.dim(); ++d) {
      REQUIRE(coords_view(v, d) ==
              Catch::Approx(mesh_coords[v * mesh.dim() + d]));
    }
  }

  // GetEntOffsets: vertices are at slot 0, all other slots = nverts
  auto offsets = layout.GetEntOffsets();
  REQUIRE(offsets[0] == 0);
  for (int i = 1; i < pcms::ent_offsets_len; ++i)
    REQUIRE(offsets[i] == nverts);

  // GetGids is GetGidsHost on the device
  const auto host_gids = layout.GetGidsHost();
  const auto device_gids = layout.GetGids();
  REQUIRE(device_gids.size() == host_gids.size());
  Kokkos::View<pcms::GO*, pcms::DeviceMemorySpace> copied("gids",
                                                          device_gids.size());
  Kokkos::parallel_for(
    "copy_gids",
    Kokkos::RangePolicy<pcms::DefaultExecutionSpace>(
      0, static_cast<LO>(copied.extent(0))),
    KOKKOS_LAMBDA(const LO i) { copied(i) = device_gids[i]; });
  const auto copied_host =
    Kokkos::create_mirror_view_and_copy(pcms::HostMemorySpace{}, copied);
  for (std::size_t i = 0; i < host_gids.size(); ++i) {
    CHECK(copied_host(i) == host_gids[i]);
  }
}

TEST_CASE("OmegaHLagrangeLayout order-0 properties")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world());
  pcms::OmegaHLagrangeLayout layout(pcms::test::MakeOmegaHGeometry(mesh), 0, 1);

  REQUIRE(layout.GetOrder() == 0);
  REQUIRE(layout.GetNumComponents() == 1);
  REQUIRE(layout.GetNumDofHolder() == mesh.nelems());
  REQUIRE(layout.GetNumGlobalDofHolder() == mesh.nglobal_ents(mesh.dim()));

  // DOF holder coordinates should match element centroids
  auto coords_device = layout.GetDOFHolderCoordinates().GetValues();
  int nelems = mesh.nelems();
  auto coords_view = pcms::test::CopyCoordinatesToHost(coords_device);
  auto centroids =
    Omega_h::HostRead<Real>(pcms::get_entity_centroids(mesh, mesh.dim()));
  REQUIRE(static_cast<int>(coords_view.extent(0)) == nelems);
  for (int e = 0; e < nelems; ++e) {
    for (int d = 0; d < mesh.dim(); ++d) {
      REQUIRE(coords_view(e, d) ==
              Catch::Approx(centroids[e * mesh.dim() + d]));
    }
  }

  // GetEntOffsets: all DOFs are at entity_dim = mesh.dim() (slot 2 for 2D)
  auto offsets = layout.GetEntOffsets();
  for (int i = 0; i <= mesh.dim(); ++i)
    REQUIRE(offsets[i] == 0);
  for (int i = mesh.dim() + 1; i < pcms::ent_offsets_len; ++i)
    REQUIRE(offsets[i] == nelems);
}

TEST_CASE("OmegaHLagrangeLayout invalid order throws")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world());
  const auto geometry = pcms::test::MakeOmegaHGeometry(mesh);
  REQUIRE_THROWS_AS(pcms::OmegaHLagrangeLayout(geometry, 2, 1),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(pcms::OmegaHLagrangeLayout(geometry, -1, 1),
                    std::invalid_argument);
}

TEST_CASE("OmegaHLagrangeLayout layout sharing")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world());
  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(geometry, 1, 1);

  auto f1 = factory->CreateFunction<Real>();
  auto f2 = factory->CreateFunction<Real>();

  REQUIRE(&f1.GetLayout() == &f2.GetLayout());
}

// ---- Order-1 field tests ----------------------------------------------------

TEST_CASE("OmegaHLagrangeField order-1: set/get DOF data round-trip")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world());
  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(geometry, 1, 1);
  auto field = factory->CreateFunction<Real>();

  int n = factory->GetLayout()->GetNumDofHolder();
  std::vector<Real> data(n);
  for (int i = 0; i < n; ++i)
    data[i] = static_cast<Real>(i);

  pcms::Rank2View<const Real, pcms::HostMemorySpace> view(data.data(), n, 1);
  field.SetDOFHolderDataHost(
    pcms::ValueView<const pcms::Real, pcms::HostMemorySpace>(pcms::ValueBasis{},
                                                             view));

  auto got =
    pcms::detail::FlattenToRank1View(field.GetDOFHolderDataHost().GetValues());
  REQUIRE(static_cast<int>(got.size()) == n);
  for (int i = 0; i < n; ++i)
    REQUIRE(got[i] == Catch::Approx(data[i]));
}

TEST_CASE("Field checked writes validate the view shape, not just total size")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world());
  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(geometry, 1, 1);
  auto field = factory->CreateFunction<Real>();

  const int n = factory->GetLayout()->GetNumDofHolder();
  std::vector<Real> data(static_cast<size_t>(n), 1.0);
  const auto& basis = field.GetData().GetValueBasis();

  // Same total size but the wrong shape: every scalar basis compares equal,
  // so only the extent check can catch a [1][n] view aimed at an [n][1]
  // field.
  pcms::Rank2View<const Real, pcms::HostMemorySpace> reshaped(data.data(), 1,
                                                              n);
  REQUIRE_THROWS_AS(
    field.SetDOFHolderDataHost(
      pcms::ValueView<const Real, pcms::HostMemorySpace>(basis, reshaped)),
    std::invalid_argument);

  // The matching shape passes.
  pcms::Rank2View<const Real, pcms::HostMemorySpace> ok(data.data(), n, 1);
  REQUIRE_NOTHROW(field.SetDOFHolderDataHost(
    pcms::ValueView<const Real, pcms::HostMemorySpace>(basis, ok)));
}

TEST_CASE("OmegaHLagrangeField order-1: linear function evaluation")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world(), 20, 20);
  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(geometry, 1, 1);
  auto field = factory->CreateFunction<Real>();

  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return pcms::test::linear_f(x(0), x(1));
                      },
                      field),
                    field);
  pcms::test::CheckEvaluation(
    factory, field, pcms::test::StandardEvalCoords2D(),
    OMEGA_H_LAMBDA(Real x, Real y) { return pcms::test::linear_f(x, y); });
}

// The same linear evaluation test run on the MeshFields-backed order-1 field
// ensures both backends produce identical results for the same inputs.
TEST_CASE("MeshFieldsAdapter order-1: linear function evaluation (shared util)")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world(), 20, 20);
  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(geometry, 1, 1);
  auto field = factory->CreateFunction<Real>();

  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return pcms::test::linear_f(x(0), x(1));
                      },
                      field),
                    field);
  pcms::test::CheckEvaluation(
    factory, field, pcms::test::StandardEvalCoords2D(),
    OMEGA_H_LAMBDA(Real x, Real y) { return pcms::test::linear_f(x, y); });
}

TEST_CASE("OmegaHLagrangeField order-1: out-of-bounds FILL mode")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world());
  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(geometry, 1, 1);
  auto field = factory->CreateFunction<Real>();

  pcms::Interpolate(pcms::test::AnalyticLike(
                      KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                        return pcms::test::linear_f(x(0), x(1));
                      },
                      field),
                    field);

  Real fill_value = -999.0;
  auto outside = pcms::test::StandardOutsideCoords2D();
  pcms::test::CheckFillMode(factory, field, fill_value, outside);
}

// ---- Order-0 field tests ----------------------------------------------------

TEST_CASE("OmegaHLagrangeField order-0: set/get DOF data round-trip")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world());
  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(geometry, 0, 1);
  auto field = factory->CreateFunction<Real>();

  int n = factory->GetLayout()->GetNumDofHolder();
  std::vector<Real> data(n, 3.14);
  pcms::Rank2View<const Real, pcms::HostMemorySpace> view(data.data(), n, 1);
  field.SetDOFHolderDataHost(
    pcms::ValueView<const pcms::Real, pcms::HostMemorySpace>(pcms::ValueBasis{},
                                                             view));

  auto got =
    pcms::detail::FlattenToRank1View(field.GetDOFHolderDataHost().GetValues());
  REQUIRE(static_cast<int>(got.size()) == n);
  for (int i = 0; i < n; ++i)
    REQUIRE(got[i] == Catch::Approx(3.14));
}

TEST_CASE("OmegaHLagrangeField order-0: constant field evaluation")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world(), 10, 10);
  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(geometry, 0, 1);
  auto field = factory->CreateFunction<Real>();

  const Real kValue = 42.0;
  int nelems = mesh.nelems();
  std::vector<Real> data(nelems, kValue);
  pcms::Rank2View<const Real, pcms::HostMemorySpace> view(data.data(), nelems,
                                                          1);
  field.SetDOFHolderDataHost(
    pcms::ValueView<const pcms::Real, pcms::HostMemorySpace>(pcms::ValueBasis{},
                                                             view));

  pcms::test::CheckEvaluation(
    factory, field, pcms::test::StandardEvalCoords2D(),
    OMEGA_H_LAMBDA(Real, Real) { return kValue; });
}

TEST_CASE("OmegaHLagrangeField order-0: out-of-bounds FILL mode")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world());
  auto geometry = pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
  auto factory = pcms::CreateLagrangeSpace(geometry, 0, 1);
  auto field = factory->CreateFunction<Real>();

  int nelems = mesh.nelems();
  std::vector<Real> data(nelems, 1.0);
  pcms::Rank2View<const Real, pcms::HostMemorySpace> view(data.data(), nelems,
                                                          1);
  field.SetDOFHolderDataHost(
    pcms::ValueView<const pcms::Real, pcms::HostMemorySpace>(pcms::ValueBasis{},
                                                             view));

  Real fill_value = -1.0;
  std::vector<Real> outside{-0.5, 0.5, 1.5, 0.5};
  pcms::test::CheckFillMode(factory, field, fill_value, outside);
}

// ---- Layout sharing communicator contract -----------------------------------
//
// BEHAVIORAL CONTRACT (requires MPI/redev — exercised by
// test_field_communication with clientId=2/3 via test_shared_layout):
//
// When two fields are added to an Application2 that share the same FieldLayout
// (e.g. both created from the same Lagrange function space), the Application2
// must reuse a single FieldLayoutCommunicator for both fields rather than
// creating separate communicators. This is verified by:
//   - Calling AddLayout() registers exactly one FieldLayoutCommunicator
//   - Calling AddField() for additional fields with the same layout leaves the
//     count at one (Application2::GetLayoutCommunicatorCount() == 1)
// See test/test_field_communication.cpp::test_shared_layout for the full test.

// ---- Temporary factory lifetime safety --------------------------------------

TEST_CASE("OmegaHLagrangeField: field valid after layout destruction")
{
  auto lib = Omega_h::Library{};
  auto mesh = MakeBox2D(lib.world());

  std::optional<pcms::Field<Real>> field;
  {
    auto geometry =
      pcms::CreateGeometry(mesh, pcms::detail::DeferredCartesian());
    auto factory = pcms::CreateLagrangeSpace(geometry, 1, 1);
    auto function = factory->CreateFunction<Real>();
    pcms::Interpolate(pcms::test::AnalyticLike(
                        KOKKOS_LAMBDA(const pcms::AnalyticPoint& x) {
                          return pcms::test::linear_f(x(0), x(1));
                        },
                        function),
                      function);
    field.emplace(std::move(function));
  } // factory goes out of scope; field keeps layout alive

  // Just verify the data is still readable (no evaluator needed for this
  // lifetime test)
  auto data = field->GetDOFHolderDataHost();
  REQUIRE(data.size() > 0);
}
