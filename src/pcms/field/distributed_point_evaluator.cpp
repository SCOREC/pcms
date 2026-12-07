#include "pcms/field/field.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/localization/distributed_localization.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/detail/arrays.hpp"
#include "pcms/utility/detail/types.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/mpi_utilities.hpp"
#include "pcms/utility/types.hpp"

#include <Kokkos_Core.hpp>

#include <memory>
#include <string>
#include <vector>

namespace pcms
{

namespace
{

// rows of values on the device and their host copy, for the exchange
template <typename T>
struct ExchangeBuffer
{
  using Device = Kokkos::View<T**, Kokkos::LayoutRight, DeviceMemorySpace>;

  ExchangeBuffer() = default;
  ExchangeBuffer(const std::string& label, size_t rows, size_t components)
    : device(Kokkos::view_alloc(Kokkos::WithoutInitializing, label), rows,
             components),
      host(Kokkos::create_mirror_view(
        Kokkos::view_alloc(HostMemorySpace{}, Kokkos::WithoutInitializing),
        device))
  {
  }

  Device device;
  typename Device::HostMirror host;
};

// the rows of `send` to each rank by `send_counts`, into `recv` by
// `recv_counts`, through the host. Collective.
template <typename T>
void ExchangeRows(MPI_Comm comm, const ExchangeBuffer<T>& send,
                  const std::vector<int>& send_counts,
                  const ExchangeBuffer<T>& recv,
                  const std::vector<int>& recv_counts)
{
  const auto nc = static_cast<int>(send.device.extent(1));
  Kokkos::deep_copy(send.host, send.device);
  detail::ExchangeRecordsWithKnownCounts(
    comm, detail::Scaled(send_counts, nc), send.host.data(),
    detail::Scaled(recv_counts, nc), recv.host.data());
  Kokkos::deep_copy(recv.device, recv.host);
}

/// @brief Evaluates at bound points localized over ranks: one evaluation of
///        the points this rank evaluates, the values of other ranks'
///        exchanged. Collective when the points are routed.
template <typename T>
class DistributedPointEvaluator final : public PointEvaluator<T>
{
public:
  DistributedPointEvaluator(
    std::shared_ptr<const localization::DistributedBinding> bound,
    std::unique_ptr<PointEvaluator<T>> evaluated, DifferentialOperator op)
    : PointEvaluator<T>(bound, op, evaluated->AcceptedLayout()),
      routing_(bound->Localization().routing),
      evaluated_(std::move(evaluated))
  {
  }

  [[nodiscard]] bool SupportsTranspose() const noexcept override
  {
    return evaluated_->SupportsTranspose();
  }

protected:
  [[nodiscard]] ValueBasis NativeBasis(const ValueBasis& stored) const override
  {
    // the evaluated points are bound without levels
    return evaluated_->OutputBasis(stored);
  }

  void EvaluateImpl(const Field<T>& field,
                    ValueView<T, DeviceMemorySpace> values) const override
  {
    if (!routing_.routed) {
      evaluated_->EvaluateInBasis(field, values);
      return;
    }
    const auto out = values.GetValues();
    Reserve(out.extent(1));
    evaluated_->EvaluateInBasis(
      field, ValueView<T, DeviceMemorySpace>(values.GetBasis(),
                                             MakeRank2View(evaluated_values_)));
    detail::ScatterRows(MakeConstRank2View(evaluated_values_),
                        routing_.here_rows, out);
    Kokkos::deep_copy(accepted_.device, Tail());
    ExchangeRows(routing_.comm, accepted_, routing_.accepted_counts, remote_,
                 routing_.remote_counts);
    detail::ScatterRows(MakeConstRank2View(remote_.device),
                        routing_.remote_rows, out);
  }

  void EvaluateTransposeImpl(Rank2View<const T, DeviceMemorySpace> values,
                             Field<T>& functional, T beta) const override
  {
    const ValueBasis basis = NativeBasis(functional.GetData().GetValueBasis());
    if (!routing_.routed) {
      detail::EvaluateTranspose(
        *evaluated_, ValueView<const T, DeviceMemorySpace>(basis, values),
        functional, beta);
      return;
    }
    Reserve(values.extent(1));
    detail::GatherRows(values, routing_.here_rows,
                       MakeRank2View(evaluated_values_));
    detail::GatherRows(values, routing_.remote_rows,
                       MakeRank2View(remote_.device));
    ExchangeRows(routing_.comm, remote_, routing_.remote_counts, accepted_,
                 routing_.accepted_counts);
    Kokkos::deep_copy(Tail(), accepted_.device);
    detail::EvaluateTranspose(*evaluated_,
                              ValueView<const T, DeviceMemorySpace>(
                                basis, MakeConstRank2View(evaluated_values_)),
                              functional, beta);
  }

private:
  // the buffers for values of `components` components, kept between calls
  // (not thread-safe)
  void Reserve(size_t components) const
  {
    if (evaluated_values_.extent(1) == components) {
      return;
    }
    evaluated_values_ = Kokkos::View<T**, DeviceMemorySpace>(
      Kokkos::view_alloc(Kokkos::WithoutInitializing, "evaluated_values"),
      evaluated_->NumPoints(), components);
    accepted_ = ExchangeBuffer<T>(
      "accepted_values", evaluated_->NumPoints() - routing_.here_rows.extent(0),
      components);
    remote_ = ExchangeBuffer<T>("remote_values", routing_.remote_rows.extent(0),
                                components);
  }

  // the rows of evaluated_values_ of the points of other ranks
  [[nodiscard]] auto Tail() const
  {
    return Kokkos::subview(evaluated_values_,
                           Kokkos::make_pair(routing_.here_rows.extent(0),
                                             evaluated_values_.extent(0)),
                           Kokkos::ALL);
  }

  const localization::PointRouting& routing_;
  std::unique_ptr<PointEvaluator<T>> evaluated_;
  mutable Kokkos::View<T**, DeviceMemorySpace> evaluated_values_;
  mutable ExchangeBuffer<T> accepted_;
  mutable ExchangeBuffer<T> remote_;
};

} // namespace

std::optional<PointEvaluatorVariant> detail::CreateDistributedPointEvaluator(
  const PointEvaluatorFactory& factory, Type value_type,
  const std::shared_ptr<const BoundPoints>& bound, DifferentialOperator op)
{
  auto binding =
    std::dynamic_pointer_cast<const localization::DistributedBinding>(bound);
  if (binding == nullptr ||
      factory.GetGeometry().get() != &LeafGeometry(*binding)) {
    return std::nullopt;
  }
  return apply_to_type(value_type, [&](auto tag) -> PointEvaluatorVariant {
    using T = typename decltype(tag)::type;
    return std::unique_ptr<PointEvaluator<T>>(
      std::make_unique<DistributedPointEvaluator<T>>(
        binding,
        factory.CreatePointEvaluator<T>(binding->Localization().evaluated, op),
        op));
  });
}

} // namespace pcms
