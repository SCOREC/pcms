#ifndef PCMS_BACKENDS_UNIFORM_GRID_EVALUATOR_HPP
#define PCMS_BACKENDS_UNIFORM_GRID_EVALUATOR_HPP

#include "pcms/backends/uniform_grid/uniform_grid_geometry.hpp"
#include "pcms/backends/uniform_grid/layout.hpp"
#include "pcms/field/point_rows.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>

#include <memory>
#include <set>

namespace pcms::uniform_grid
{

namespace detail
{

/// @brief The rows of the order 0 or 1 Lagrange fields of a uniform grid at
///        points.
/// @param nodes the vertices along each axis (the layout's NodesPerAxis)
/// @param cells the cell of each point
/// @param t the position of each point in its cell
/// @param missing points whose rows are zero
/// @return the rows
template <unsigned Dim>
pcms::detail::PointRows BuildGridRows(
  UniformGrid<Dim> grid, Kokkos::Array<LO, Dim> nodes, int order, bool gradient,
  Kokkos::View<const LO*, DeviceMemorySpace> cells,
  Kokkos::View<const Real**, DeviceMemorySpace> t,
  Kokkos::View<const LO*, DeviceMemorySpace> missing)
{
  const int stride = order == 0 ? 1 : 1 << Dim;
  const int num_out = gradient ? static_cast<int>(Dim) : 1;
  const auto num_points = static_cast<LO>(cells.extent(0));
  const auto size = static_cast<std::size_t>(num_points) * num_out * stride;
  Kokkos::View<LO*, DeviceMemorySpace> holders(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "uniform_grid_holders"),
    size);
  Kokkos::View<Real*, DeviceMemorySpace> weights(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "uniform_grid_weights"),
    size);
  pcms::detail::ForEach(
    "uniform_grid_rows", num_points, KOKKOS_LAMBDA(const LO i) {
      if (order == 0) {
        for (int r = 0; r < num_out; ++r) {
          holders(i * num_out + r) = cells(i);
          weights(i * num_out + r) = gradient ? 0 : 1;
        }
        return;
      }
      // cell indices in axis order (GetDimensionedIndex gives them reversed),
      // and the vertex numbering with the first axis fastest
      const auto reversed = grid.GetDimensionedIndex(cells(i));
      LO vertex_stride[Dim];
      Real h[Dim];
      LO next = 1;
      for (unsigned d = 0; d < Dim; ++d) {
        vertex_stride[d] = next;
        next *= nodes[d];
        h[d] = grid.edge_length[d] / grid.divisions[d];
      }
      for (int corner = 0; corner < stride; ++corner) {
        LO vertex = 0;
        for (unsigned d = 0; d < Dim; ++d) {
          const LO node = reversed[Dim - 1 - d] + ((corner >> d) & 1);
          vertex += node % nodes[d] * vertex_stride[d];
        }
        for (int r = 0; r < num_out; ++r) {
          Real weight = 1;
          for (unsigned d = 0; d < Dim; ++d) {
            const bool upper = (corner >> d) & 1;
            weight *= gradient && static_cast<int>(d) == r
                        ? (upper ? 1 : -1) / h[d]
                        : (upper ? t(i, d) : 1 - t(i, d));
          }
          const auto k =
            (static_cast<std::size_t>(i) * num_out + r) * stride + corner;
          holders(k) = vertex;
          weights(k) = weight;
        }
      }
    });
  const auto block = static_cast<std::size_t>(num_out) * stride;
  pcms::detail::ForEach(
    "uniform_grid_rows_missing", static_cast<LO>(missing.extent(0)),
    KOKKOS_LAMBDA(const LO m) {
      const auto first = static_cast<std::size_t>(missing(m)) * block;
      for (std::size_t k = first; k < first + block; ++k) {
        weights(k) = 0;
      }
    });
  return {pcms::detail::StrideOffsets(num_points * num_out, stride), holders,
          weights, num_out};
}

} // namespace detail

/// @brief Point evaluation of order 0 (cell value) or order 1 (multilinear)
///        fields on a uniform grid and of their partial derivatives.
template <unsigned Dim>
std::shared_ptr<const PointEvaluatorFactory> CreateLagrangeEvaluatorFactory(
  std::shared_ptr<const UniformGridGeometry<Dim>> geometry,
  std::shared_ptr<const UniformGridFieldLayout<Dim>> layout)
{
  using Bound = pcms::detail::UniformGridBinding<Dim>;
  // an identified seam breaks the polynomials across it
  int degree = layout->GetOrder();
  for (unsigned d = 0; d < Dim; ++d) {
    if (layout->GetOrder() == 1 &&
        layout->NodesPerAxis()[d] != layout->GetGrid().divisions[d] + 1) {
      degree = -1;
    }
  }
  return std::make_shared<pcms::detail::RowsEvaluatorFactory<Bound>>(
    std::move(geometry), layout,
    std::set{DifferentialOperator::PartialDerivative},
    [grid = layout->GetGrid(), nodes = layout->NodesPerAxis(),
     order = layout->GetOrder()](const Bound& bound, DifferentialOperator op) {
      return detail::BuildGridRows<Dim>(
        grid, nodes, order, op == DifferentialOperator::PartialDerivative,
        bound.CellIndices(), bound.Parametric(),
        bound.Policy().mode == OutOfBoundsMode::FILL
          ? bound.MissingPoints()
          : Kokkos::View<const LO*, DeviceMemorySpace>{});
    },
    true, degree);
}

} // namespace pcms::uniform_grid

#endif // PCMS_BACKENDS_UNIFORM_GRID_EVALUATOR_HPP
