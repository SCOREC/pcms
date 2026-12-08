#ifndef PCMS_TRANSFER_PRESERVED_FUNCTIONALS_HPP
#define PCMS_TRANSFER_PRESERVED_FUNCTIONALS_HPP

#include "pcms/field/field.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/field/preserve.hpp"
#include "pcms/geometry/quadrature.hpp"
#include "pcms/transfer/forms.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>
#include <memory>
#include <vector>

namespace pcms::transfer::detail
{

/// @brief Functionals a_j = M q_j of a target space imposed on a result x
///        in the L2 norm: x += P G^-1 (l(u) - A^T x), with M the target's
///        consistent mass, P_j = M^-1 a_j (q_j itself when it is of the
///        target space), G = A^T P and l_j(u) the source's integrals.
class PreservedFunctionals
{
public:
  /// @throws pcms_error if the target space has no quadrature, the
  ///         constraints have different source integrations, the source has
  ///         no integrals of the functionals, covers another domain than the
  ///         target without a source integration or is in another coordinate
  ///         system, a preserved function is not of the target space, or the
  ///         functionals are linearly dependent on the target space
  PreservedFunctionals(const std::vector<LinearConstraint>& constraints,
                       std::shared_ptr<const PointEvaluatorFactory> source,
                       const std::shared_ptr<const FunctionSpace>& target);

  /// @brief x += P G^-1 (l(u) - A^T x) (collective)
  /// @throws pcms_error if the source's values are in another basis than x,
  ///         units aside
  void Correct(const Field<Real>& u, Field<Real>& x) const;

  /// @return whether the source's evaluation has the transpose
  [[nodiscard]] bool SupportsTranspose() const noexcept;

  /// @return mu = G^-T P^T v (collective)
  [[nodiscard]] std::vector<Real> Multipliers(const Field<Real>& v) const;

  /// @brief v -= A mu
  void SubtractFunctionals(const std::vector<Real>& mu, Field<Real>& v) const;

  /// @brief functional += L^T mu, a functional of the source's layout, for
  ///        mu in the basis `basis` of the transpose's source
  void AddSourceTranspose(const std::vector<Real>& mu, const ValueBasis& basis,
                          Field<Real>& functional) const;

private:
  /// @return samples_, shaped [points][components]
  const Kokkos::View<Real**, DeviceMemorySpace>& Samples(
    std::size_t points, std::size_t components) const;

  BilinearForm source_form_;
  // w_j at the source's points, [point][functional][component]
  Kokkos::View<Real***, Kokkos::LayoutRight, DeviceMemorySpace> weights_;
  // a_j and P_j, of the target space
  std::vector<Function<Real>> functionals_;
  std::vector<Function<Real>> shapes_;
  // G, row-major
  std::vector<Real> gram_;
  mutable Kokkos::View<Real**, DeviceMemorySpace> samples_;
};

/// @return whether `source` is a space with a quadrature of its own in the
///         target's coordinate system, on the target's domain: the same
///         measure and centroid (collective)
[[nodiscard]] bool SameDomain(
  const std::shared_ptr<const PointEvaluatorFactory>& source,
  const std::shared_ptr<const FunctionSpace>& target);

} // namespace pcms::transfer::detail

#endif // PCMS_TRANSFER_PRESERVED_FUNCTIONALS_HPP
