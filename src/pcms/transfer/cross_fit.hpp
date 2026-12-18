#ifndef PCMS_TRANSFER_CROSS_FIT_HPP
#define PCMS_TRANSFER_CROSS_FIT_HPP

#include "pcms/field/field.hpp"
#include "pcms/transfer/forms.hpp"
#include "pcms/transfer/projection.hpp"
#include "pcms/transfer/transfer_operator.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/types.hpp"
#include <Kokkos_Core.hpp>
#include <memory>
#include <vector>

namespace pcms::transfer::detail
{

/// @brief The cross-fitted control variate of a sampled right-hand side:
///        the samples of fold k take c = g_-k at their points, g_-k fitted to
///        the samples outside fold k, and h = (1/K) sum_k g_-k. A sample's
///        fold depends only on the seed and its coordinates.
class CrossFitControlVariate
{
public:
  /// Holds a reference to `right_hand_side`, which must outlive it.
  /// @throws pcms_error if the rule is polynomial-exact, there are fewer than
  ///         2 folds, or for a moving least squares fit, the target is not
  ///         scalar or is partitioned over several ranks, or the build has no
  ///         PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION
  CrossFitControlVariate(const BilinearForm& right_hand_side,
                         const CrossFit& options);
  ~CrossFitControlVariate();

  /// @brief functional = E^T W (f - scale c) and mean = h
  void Apply(const Field<Real>& u, Field<Real>& functional,
             Field<Real>& mean, Real scale) const;

private:
  struct Fit;

  const BilinearForm& right_hand_side_;
  int folds_;
  Kokkos::View<int*, DeviceMemorySpace> fold_;
  // Shepard: E^T W_-k 1 of each fold, +infinity where it is 0
  std::vector<Function<Real>> denominators_;
  // moving least squares: the fit of each fold, whose values Apply sets
  mutable std::vector<Fit> fits_;
  mutable std::vector<Function<Real>> g_;
  mutable Kokkos::View<Real**, DeviceMemorySpace> samples_;
  mutable Kokkos::View<Real**, DeviceMemorySpace> control_;
};

} // namespace pcms::transfer::detail

#endif // PCMS_TRANSFER_CROSS_FIT_HPP
