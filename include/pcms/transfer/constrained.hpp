#ifndef PCMS_TRANSFER_CONSTRAINED_HPP
#define PCMS_TRANSFER_CONSTRAINED_HPP

#include "pcms/field/preserve.hpp"
#include "pcms/transfer/transfer_operator.hpp"
#include "pcms/utility/types.hpp"
#include <memory>
#include <vector>

namespace pcms
{

/// @brief The orthogonal projection, in L2, of `transfer`'s result onto the
///        fields of the target space that satisfy `constraints` jointly:
///        x = T u + Q G^-1 (l(u) - A^T T u), with a_j = M q_j, Q_j = M^-1 a_j,
///        G = A^T Q, M the target's consistent mass matrix and l_j(u) the
///        source's integrals, by the source space's quadrature or the
///        constraints' `source_integration`. Wrapping the result again adds a
///        stage that acts on this one's result. The stage is skipped when
///        `transfer` already preserves every constraint (Moments of no higher
///        degree, or the same functions, none with a source_integration).
///        Transposed when `transfer` and the source's evaluation are.
/// @throws pcms_error if `transfer` is null, or, unless
///         the stage is skipped, the target space has no quadrature, the
///         constraints have different source integrations, the source has no
///         quadrature and no source_integration is given, the source covers
///         another domain than the target (measure or centroid) and no
///         source_integration is given, the source is in another coordinate
///         system, a preserved function is not of the target space, or the
///         functionals are linearly dependent on the target space
[[nodiscard]] std::unique_ptr<TransferOperator<Real>> CreateConstrained(
  std::shared_ptr<const TransferOperator<Real>> transfer,
  std::vector<LinearConstraint> constraints);

} // namespace pcms

#endif // PCMS_TRANSFER_CONSTRAINED_HPP
