#ifndef PCMS_BACKENDS_OMEGA_H_SIMPLEX_QUADRATURE_HPP
#define PCMS_BACKENDS_OMEGA_H_SIMPLEX_QUADRATURE_HPP

#include "pcms/utility/assert.hpp"
#include <Omega_h_defines.hpp>
#include <Kokkos_Core.hpp>
#include <cmath>
#include <string>

namespace pcms::omega_h::detail
{

/// @brief The Gauss rule of a simplex on the device: Dim + 1 barycentric
///        coordinates and a weight per point; the weights sum to the
///        reference measure 1 / Dim!. Order 1 is the centroid, order 2 the
///        3-point triangle and 4-point tetrahedron rules.
template <int Dim>
struct IntegrationData
{
  Kokkos::View<Omega_h::Real * [Dim + 1]> bary_coords;
  Kokkos::View<Omega_h::Real*> weights;

  /// @param order the degree the rule integrates exactly
  /// @throws pcms_error if the order is not 1 or 2
  explicit IntegrationData(int order)
  {
    if (order != 1 && order != 2) {
      throw pcms_error("IntegrationData: no simplex rule of order " +
                       std::to_string(order) + " (orders 1 and 2 exist)");
    }
    constexpr Omega_h::Real ReferenceMeasure = Dim == 3 ? 1.0 / 6.0 : 0.5;
    const int n = order == 1 ? 1 : Dim + 1;
    // point i: barycentric coordinate `own` at vertex i, `other` elsewhere
    const Omega_h::Real own = order == 1 ? 1.0 / (Dim + 1)
                              : Dim == 2 ? 2.0 / 3.0
                                         : (5.0 + 3.0 * std::sqrt(5.0)) / 20.0;
    const Omega_h::Real other = (1.0 - own) / Dim;
    bary_coords = Kokkos::View<Omega_h::Real * [Dim + 1]>("bary_coords", n);
    weights = Kokkos::View<Omega_h::Real*>("weights", n);
    auto bary_coords_host = Kokkos::create_mirror_view(bary_coords);
    auto weights_host = Kokkos::create_mirror_view(weights);
    for (int i = 0; i < n; ++i) {
      for (int k = 0; k <= Dim; ++k) {
        bary_coords_host(i, k) = k == i ? own : other;
      }
      weights_host(i) = ReferenceMeasure / n;
    }
    Kokkos::deep_copy(bary_coords, bary_coords_host);
    Kokkos::deep_copy(weights, weights_host);
  }

  int size() const { return bary_coords.extent(0); }
};

} // namespace pcms::omega_h::detail

#endif // PCMS_BACKENDS_OMEGA_H_SIMPLEX_QUADRATURE_HPP
