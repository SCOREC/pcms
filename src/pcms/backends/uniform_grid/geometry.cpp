#include "pcms/backends/uniform_grid/uniform_grid_geometry.hpp"
#include "pcms/field/detail/description.hpp"
#include "pcms/geometry/detail/geometry.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/memory_spaces.hpp"
#include "pcms/utility/detail/profile.hpp"
#include <cmath>
#include <numbers>
#include <utility>
#include <variant>
#include <vector>

namespace pcms::uniform_grid
{

namespace
{

template <typename T>
using DeviceView = Kokkos::View<T, DeviceMemorySpace>;

/// @brief The Gauss-Legendre rule on [-1, 1] exact for polynomials of degree
///        `order`: order / 2 + 1 nodes, ascending, and their weights.
std::pair<std::vector<Real>, std::vector<Real>> GaussLegendre(int order)
{
  const int n = order / 2 + 1;
  std::vector<Real> nodes(n);
  std::vector<Real> weights(n);
  for (int i = 0; i < n; ++i) {
    Real x = std::cos(std::numbers::pi_v<Real> * (i + 0.75) / (n + 0.5));
    Real dp = 1;
    for (int it = 0; it < 100; ++it) {
      Real p0 = 1;
      Real p1 = x;
      for (int k = 2; k <= n; ++k) {
        const Real p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k;
        p0 = p1;
        p1 = p2;
      }
      dp = n * (x * p1 - p0) / (x * x - 1);
      const Real dx = p1 / dp;
      x -= dx;
      if (std::abs(dx) < 1e-16) {
        break;
      }
    }
    nodes[n - 1 - i] = x;
    weights[n - 1 - i] = 2 / ((1 - x * x) * dp * dp);
  }
  return {nodes, weights};
}

/// @brief Fills the tensor rule of `nodes` and `rule_weights` on [-1, 1] over
///        each cell of the grid.
/// @param xi the points, cell by cell
/// @param weights their weights in the coordinate measure
template <unsigned Dim>
void FillCellRule(UniformGrid<Dim> grid, DeviceView<const Real*> nodes,
                  DeviceView<const Real*> rule_weights, DeviceView<Real**> xi,
                  DeviceView<Real*> weights)
{
  const int n = nodes.extent(0);
  int per_cell = 1;
  for (unsigned d = 0; d < Dim; ++d) {
    per_cell *= n;
  }
  pcms::detail::ForEach(
    "uniform_grid_cell_rule", static_cast<LO>(weights.extent(0)),
    KOKKOS_LAMBDA(const LO i) {
      const LO cell = i / per_cell;
      int digits = i % per_cell;
      const auto box = grid.GetCellBBOX(cell);
      Real weight = 1;
      for (unsigned d = 0; d < Dim; ++d) {
        const int k = digits % n;
        digits /= n;
        xi(i, d) = box.center[d] + box.half_width[d] * nodes(k);
        weight *= box.half_width[d] * rule_weights(k);
      }
      weights(i) = weight;
    });
}

struct UniformGridArguments
{
  std::shared_ptr<const CoordinateSystem> system;
  std::vector<Real> bot_left;
  std::vector<Real> edge_length;
  std::vector<LO> divisions;
};

template <typename V>
void Fields(V& v, UniformGridArguments& a)
{
  v("system", a.system);
  v("bot_left", a.bot_left);
  v("edge_length", a.edge_length);
  v("divisions", a.divisions);
}

template <unsigned Dim>
std::shared_ptr<const Geometry> CreateGrid(const UniformGridArguments& a)
{
  UniformGrid<Dim> grid{};
  for (unsigned d = 0; d < Dim; ++d) {
    grid.bot_left[d] = a.bot_left[d];
    grid.edge_length[d] = a.edge_length[d];
    grid.divisions[d] = a.divisions[d];
  }
  return CreateGeometry(grid, a.system);
}

std::shared_ptr<const Geometry> CreateUniformGridKind(
  pcms::detail::DescriptionReader& reader)
{
  UniformGridArguments a;
  Fields(reader, a);
  const auto dim = a.bot_left.size();
  if (a.edge_length.size() != dim || a.divisions.size() != dim) {
    throw pcms_error("uniform_grid: bot_left, edge_length and divisions must "
                     "have one entry per dimension");
  }
  switch (dim) {
    case 1: return CreateGrid<1>(a);
    case 2: return CreateGrid<2>(a);
    case 3: return CreateGrid<3>(a);
    default: throw pcms_error("uniform_grid: the dimension must be 1, 2 or 3");
  }
}

} // namespace

template <unsigned Dim>
pcms::detail::DescriptionKind UniformGridGeometry<Dim>::DescribedKind() const
{
  return {"uniform_grid", 1};
}

template <unsigned Dim>
void UniformGridGeometry<Dim>::Describe(
  pcms::detail::DescriptionWriter& writer) const
{
  UniformGridArguments a{system_, {}, {}, {}};
  for (unsigned d = 0; d < Dim; ++d) {
    a.bot_left.push_back(grid_.bot_left[d]);
    a.edge_length.push_back(grid_.edge_length[d]);
    a.divisions.push_back(grid_.divisions[d]);
  }
  Fields(writer, a);
}

template <unsigned Dim>
std::shared_ptr<BoundPoints> UniformGridGeometry<Dim>::BindImpl(
  const BindRequest& request) const
{
  PCMS_FUNCTION_TIMER;
  return std::make_shared<pcms::detail::UniformGridBinding<Dim>>(
    shared_from_this(), request, grid_);
}

template <unsigned Dim>
std::pair<Kokkos::View<Real**, DeviceMemorySpace>,
          Kokkos::View<Real*, DeviceMemorySpace>>
UniformGridGeometry<Dim>::CellRule(int order) const
{
  if (order < 0) {
    throw pcms_error("CreateQuadrature: the order must not be negative");
  }
  const auto [nodes_host, weights_host] = GaussLegendre(order);
  const auto per_axis = static_cast<int>(nodes_host.size());
  DeviceView<Real*> nodes("gauss_nodes", per_axis);
  DeviceView<Real*> rule("gauss_weights", per_axis);
  Kokkos::deep_copy(nodes,
                    Kokkos::View<const Real*, HostMemorySpace,
                                 Kokkos::MemoryTraits<Kokkos::Unmanaged>>(
                      nodes_host.data(), per_axis));
  Kokkos::deep_copy(rule, Kokkos::View<const Real*, HostMemorySpace,
                                       Kokkos::MemoryTraits<Kokkos::Unmanaged>>(
                            weights_host.data(), per_axis));
  size_t num_points = grid_.GetNumCells();
  for (unsigned d = 0; d < Dim; ++d) {
    num_points *= per_axis;
  }
  DeviceView<Real**> xi("quadrature_xi", num_points, Dim);
  DeviceView<Real*> weights("quadrature_weights", num_points);
  FillCellRule<Dim>(grid_, nodes, rule, xi, weights);
  return {xi, weights};
}

template <unsigned Dim>
Quadrature UniformGridGeometry<Dim>::CreateQuadrature(
  const pcms::detail::QuadratureRule& rule) const
{
  const auto* gauss = std::get_if<pcms::detail::GaussRule>(&rule);
  if (gauss == nullptr) {
    return Geometry::CreateQuadrature(rule);
  }
  auto [xi, weights] = CellRule(gauss->order);
  auto quadrature = pcms::detail::BindQuadrature(
    *this, CoordinateView<DeviceMemorySpace>(system_, MakeConstRank2View(xi)),
    weights);
  quadrature.degree = gauss->order;
  return quadrature;
}

template class UniformGridGeometry<1>;
template class UniformGridGeometry<2>;
template class UniformGridGeometry<3>;

template <unsigned Dim>
std::shared_ptr<const Geometry> CreateGeometry(
  UniformGrid<Dim> grid, std::shared_ptr<const CoordinateSystem> system)
{
  return std::make_shared<UniformGridGeometry<Dim>>(grid, std::move(system));
}

template std::shared_ptr<const Geometry> CreateGeometry(
  UniformGrid<1>, std::shared_ptr<const CoordinateSystem>);
template std::shared_ptr<const Geometry> CreateGeometry(
  UniformGrid<2>, std::shared_ptr<const CoordinateSystem>);
template std::shared_ptr<const Geometry> CreateGeometry(
  UniformGrid<3>, std::shared_ptr<const CoordinateSystem>);

} // namespace pcms::uniform_grid

void pcms::detail::RegisterUniformGridKinds()
{
  RegisterKind<Geometry>({"uniform_grid", 1},
                         uniform_grid::CreateUniformGridKind);
}
