#include "derivative_families.hpp"
#include "pcms/field/field.hpp"
#include "pcms/geometry/bound_points.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/small_matrix.hpp"
#include <Kokkos_Core.hpp>
#include <cstdint>
#include <optional>
#include <string>

namespace pcms::detail
{

namespace
{

using Policy =
  Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>;

bool IsSecondOrder(DifferentialOperator op) noexcept
{
  return op == DifferentialOperator::SecondCovariantDerivative ||
         op == DifferentialOperator::SecondPartialDerivative;
}

bool IsCovariant(DifferentialOperator op) noexcept
{
  return op == DifferentialOperator::CovariantDerivative ||
         op == DifferentialOperator::SecondCovariantDerivative;
}

// the operator of the same order of the other family, or `op`
DifferentialOperator Other(DifferentialOperator op) noexcept
{
  switch (op) {
    case DifferentialOperator::CovariantDerivative:
      return DifferentialOperator::PartialDerivative;
    case DifferentialOperator::SecondCovariantDerivative:
      return DifferentialOperator::SecondPartialDerivative;
    case DifferentialOperator::PartialDerivative:
      return DifferentialOperator::CovariantDerivative;
    case DifferentialOperator::SecondPartialDerivative:
      return DifferentialOperator::SecondCovariantDerivative;
    default: return op;
  }
}

// a first derivative `source` evaluates, partial if it evaluates both
std::optional<DifferentialOperator> FirstDerivative(
  const PointEvaluatorFactory& source) noexcept
{
  for (const auto op : {DifferentialOperator::PartialDerivative,
                        DifferentialOperator::CovariantDerivative}) {
    if (source.Supports(op)) {
      return op;
    }
  }
  return std::nullopt;
}

// First derivatives of values of rank 1, in place at the rows: partial to
// covariant (`to_covariant`) or back. Natural components: (nabla v)^c_d =
// d_d v^c + Gamma^c_dk v^k, (nabla w)_cd = d_d w_c - Gamma^k_dc w_k. Physical
// components are natural ones times f_c = h_c (vectors) or 1 / h_c
// (covectors), the covariant index divided by h_d; d_d f_c / f_c is
// +-Gamma^c_dc on an orthogonal system.
template <int Dim>
void FirstOrder(bool to_covariant, bool vector, bool physical,
                const BoundConnection& connection,
                Kokkos::View<const LO*, DeviceMemorySpace> rows,
                Rank2View<const Real, DeviceMemorySpace> values,
                Rank2View<Real, DeviceMemorySpace> derivatives)
{
  const auto scale = connection.scale;
  const auto gamma = connection.christoffel;
  const auto blocks = static_cast<int64_t>(values.extent(1)) / Dim;
  Kokkos::parallel_for(
    "pcms::DerivedFirstDerivative",
    Policy({0, 0}, {static_cast<int64_t>(rows.extent(0)), blocks}),
    KOKKOS_LAMBDA(const int64_t i, const int64_t b) {
      const LO p = rows(i);
      Kokkos::Array<Real, Dim> u{};
      Kokkos::Array<Real, Dim> v{};
      Kokkos::Array<Real, Dim> f{};
      for (int c = 0; c < Dim; ++c) {
        const Real h = scale(p, c);
        f[c] = !physical ? Real(1) : vector ? h : 1 / h;
        u[c] = values(p, b * Dim + c);
        v[c] = u[c] / f[c];
      }
      for (int c = 0; c < Dim; ++c) {
        for (int d = 0; d < Dim; ++d) {
          Real connection_term = 0;
          for (int k = 0; k < Dim; ++k) {
            connection_term +=
              vector ? gamma(p, c, d, k) * v[k] : -gamma(p, k, d, c) * v[k];
          }
          const Real scale_term =
            physical ? (vector ? 1 : -1) * gamma(p, c, d, c) * u[c] : 0;
          const Real to_natural = physical ? scale(p, d) / f[c] : 1;
          Real& x = derivatives(p, (b * Dim + c) * Dim + d);
          if (to_covariant) {
            x = ((x - scale_term) / f[c] + connection_term) / to_natural;
          } else {
            x = f[c] * (x * to_natural - connection_term) + scale_term;
          }
        }
      }
    });
}

// Second derivatives of scalars, in place at the rows: (nabla nabla f)_ac =
// d_a d_c f - Gamma^k_ac d_k f, or back (`to_covariant` false).
template <int Dim>
void SecondOrder(bool to_covariant,
                 Kokkos::View<const Real****, DeviceMemorySpace> gamma,
                 Kokkos::View<const LO*, DeviceMemorySpace> rows,
                 Rank2View<const Real, DeviceMemorySpace> first,
                 Rank2View<Real, DeviceMemorySpace> second)
{
  const auto blocks = static_cast<int64_t>(first.extent(1)) / Dim;
  const Real sign = to_covariant ? -1 : 1;
  Kokkos::parallel_for(
    "pcms::DerivedSecondDerivative",
    Policy({0, 0}, {static_cast<int64_t>(rows.extent(0)), blocks}),
    KOKKOS_LAMBDA(const int64_t i, const int64_t b) {
      const LO p = rows(i);
      for (int a = 0; a < Dim; ++a) {
        for (int c = 0; c < Dim; ++c) {
          Real term = 0;
          for (int k = 0; k < Dim; ++k) {
            term += gamma(p, k, a, c) * first(p, b * Dim + k);
          }
          second(p, (b * Dim + a) * Dim + c) += sign * term;
        }
      }
    });
}

// Evaluates a covariant or partial derivative from the evaluator of the
// other family, and the values or the first derivative it needs.
class DerivedEvaluator final : public PointEvaluator<Real>
{
public:
  DerivedEvaluator(std::shared_ptr<const PointEvaluatorFactory> source,
                   std::shared_ptr<const BoundPoints> bound,
                   DifferentialOperator op)
    : DerivedEvaluator(source, bound, op,
                       source->CreatePointEvaluator<Real>(bound, Other(op)))
  {
  }

protected:
  void EvaluateImpl(const Field<Real>& field,
                    ValueView<Real, DeviceMemorySpace> values) const override
  {
    const ValueBasis& stored = field.GetData().GetValueBasis();
    const auto& system = LeafGeometry(Bound()).GetCoordinateSystem();
    const auto out = values.GetValues();
    native_->EvaluateInBasis(
      field, ValueView<Real, DeviceMemorySpace>(
               DerivativeBasis(native_->Operator(), stored, system), out));
    const bool second = IsSecondOrder(Operator());
    if (stored.Rank() == 0 && !second) {
      return;
    }
    if (!connection_) {
      connection_ = Connection(Bound());
    }
    if (connection_->christoffel.extent(0) == 0) {
      return;
    }
    const int dim = system->Dimension();
    const auto rows = Bound().FoundPoints();
    const bool to_covariant = IsCovariant(Operator());
    const auto in = Buffer(out.extent(0), out.extent(1) / dim);
    if (!second) {
      if (helper_ == nullptr) {
        helper_ = source_->CreatePointEvaluator<Real>(points_);
      }
      helper_->EvaluateInBasis(field,
                               ValueView<Real, DeviceMemorySpace>(stored, in));
      VisitDimension(dim, [&](auto d) {
        FirstOrder<decltype(d)::value>(
          to_covariant, stored.variance[0] == Variance::Contravariant,
          stored.scaling == ComponentScaling::Physical, *connection_, rows, in,
          out);
      });
      return;
    }
    const auto first = FirstDerivative(*source_);
    if (!first) {
      throw pcms_error("the source evaluates no first derivative");
    }
    if (helper_ == nullptr) {
      helper_ = source_->CreatePointEvaluator<Real>(points_, *first);
    }
    helper_->EvaluateInBasis(field,
                             ValueView<Real, DeviceMemorySpace>(
                               DerivativeBasis(*first, stored, system), in));
    VisitDimension(dim, [&](auto d) {
      SecondOrder<decltype(d)::value>(to_covariant, connection_->christoffel,
                                      rows, in, out);
    });
  }

private:
  DerivedEvaluator(std::shared_ptr<const PointEvaluatorFactory> source,
                   std::shared_ptr<const BoundPoints> bound,
                   DifferentialOperator op,
                   std::unique_ptr<PointEvaluator<Real>> native)
    : PointEvaluator(bound, op, native->AcceptedLayout()),
      source_(std::move(source)),
      points_(std::move(bound)),
      native_(std::move(native))
  {
  }

  // [rows][columns] storage reused across calls
  Rank2View<Real, DeviceMemorySpace> Buffer(std::size_t rows,
                                            std::size_t columns) const
  {
    if (buffer_.extent(0) != rows || buffer_.extent(1) != columns) {
      buffer_ = Kokkos::View<Real**, DeviceMemorySpace>(
        Kokkos::view_alloc(Kokkos::WithoutInitializing, "derived_derivative"),
        rows, columns);
    }
    return MakeRank2View(buffer_);
  }

  std::shared_ptr<const PointEvaluatorFactory> source_;
  std::shared_ptr<const BoundPoints> points_;
  // the other family's evaluator of the same order
  std::unique_ptr<PointEvaluator<Real>> native_;
  // the values (first order) or a first derivative (second order)
  mutable std::unique_ptr<PointEvaluator<Real>> helper_;
  mutable std::optional<BoundConnection> connection_;
  mutable Kokkos::View<Real**, DeviceMemorySpace> buffer_;
};

} // namespace

bool DerivesOperator(const PointEvaluatorFactory& source,
                     DifferentialOperator op) noexcept
{
  if (Other(op) == op || !source.Supports(Other(op))) {
    return false;
  }
  return IsSecondOrder(op) ? FirstDerivative(source).has_value()
                           : source.Supports(DifferentialOperator::Value);
}

std::unique_ptr<PointEvaluator<Real>> CreateDerivedEvaluator(
  std::shared_ptr<const PointEvaluatorFactory> source,
  std::shared_ptr<const BoundPoints> bound, DifferentialOperator op)
{
  if (source == nullptr || !DerivesOperator(*source, op)) {
    throw pcms_error("CreatePointEvaluator: " + std::string(ToString(op)) +
                     " is not derived from the operators of this source");
  }
  return std::make_unique<DerivedEvaluator>(std::move(source), std::move(bound),
                                            op);
}

} // namespace pcms::detail
