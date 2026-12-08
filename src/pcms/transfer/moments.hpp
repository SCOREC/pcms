#ifndef PCMS_TRANSFER_MOMENTS_HPP
#define PCMS_TRANSFER_MOMENTS_HPP

#include "pcms/field/analytic_function.hpp"
#include "pcms/transfer/forms.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>
#include <vector>

namespace pcms::transfer::detail
{

/// @brief The exponents of the monomials of degree at most a degree,
///        [monomial][coordinate] in graded order, and their degrees.
struct Monomials
{
  Kokkos::View<int**, HostMemorySpace> exponents;
  std::vector<int> degrees;
};

[[nodiscard]] Monomials CreateMonomials(int dimension, int degree);

/// @brief v(c) = monomial c of (x - centre) / scale, or monomial `monomial`
///        in every component (only in `component`, 0 elsewhere, if it is not
///        -1) if it is not -1.
struct MonomialValues
{
  Kokkos::View<const int**, Kokkos::LayoutRight, DeviceMemorySpace> exponents;
  Kokkos::Array<Real, 3> centre{};
  Real scale = 1;
  int monomial = -1;
  int component = -1;

  KOKKOS_FUNCTION void operator()(const AnalyticPoint& x,
                                  const AnalyticValue& v) const
  {
    for (std::size_t c = 0; c < v.extent(0); ++c) {
      if (component >= 0 && static_cast<int>(c) != component) {
        v(c) = 0;
        continue;
      }
      const int k = monomial < 0 ? static_cast<int>(c) : monomial;
      Real m = 1;
      for (std::size_t d = 0; d < exponents.extent(1); ++d) {
        const Real xi = (x(d) - centre[d]) / scale;
        for (int e = 0; e < exponents(k, d); ++e) {
          m *= xi;
        }
      }
      v(c) = m;
    }
  }
};

/// @return the monomials of `set`, centred at the centroid of the domain of
///         `form`'s quadrature and scaled by its RMS distance from it, on the
///         test space's coordinates (collective)
[[nodiscard]] MonomialValues CentredMonomials(const BilinearForm& form,
                                              const Monomials& set);

/// @return the measure of the domain of `form`'s quadrature and its first
///         moments, the integrals of 1 and of each coordinate of the test
///         space's system (collective)
[[nodiscard]] std::vector<Real> DomainMoments(const BilinearForm& form);

/// @return the integrals of u(c) g(j) by the form's quadrature,
///         [j * components + c], or of u(c) g(c), [c], if `diagonal`, over the
///         ranks of its geometry (collective)
[[nodiscard]] std::vector<Real> Integrals(
  const BilinearForm& form, Rank2View<const Real, DeviceMemorySpace> u,
  Rank2View<const Real, DeviceMemorySpace> g, bool diagonal = false);

} // namespace pcms::transfer::detail

#endif // PCMS_TRANSFER_MOMENTS_HPP
