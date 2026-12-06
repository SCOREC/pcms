#include "pcms/field/field.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/geometry/distributed_geometry.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/detail/arrays.hpp"
#include "pcms/utility/detail/types.hpp"
#include "pcms/utility/memory_spaces.hpp"
#include "pcms/utility/mpi_utilities.hpp"
#include "pcms/utility/types.hpp"

#include <Kokkos_Core.hpp>

#include <memory>
#include <vector>

namespace pcms
{

namespace
{

template <typename T>
using DeviceRows = Kokkos::View<T**, DeviceMemorySpace>;

// rows(k) of `src`, on the device
template <typename T>
DeviceRows<T> GatherRows(Rank2View<const T, DeviceMemorySpace> src,
                         Kokkos::View<const LO*, DeviceMemorySpace> rows)
{
  DeviceRows<T> out(Kokkos::view_alloc(Kokkos::WithoutInitializing, "rows"),
                    rows.extent(0), src.extent(1));
  Kokkos::parallel_for(
    "pcms::GatherRows",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0}, {out.extent(0), out.extent(1)}),
    KOKKOS_LAMBDA(size_t k, size_t c) { out(k, c) = src(rows(k), c); });
  return out;
}

// `send_counts[r]` rows of `rows` to each rank r, `recv_counts[r]` rows from
// it. Collective.
template <typename T>
DeviceRows<T> ExchangeRows(MPI_Comm comm, const DeviceRows<T>& rows,
                           const std::vector<int>& send_counts,
                           const std::vector<int>& recv_counts)
{
  const auto nc = rows.extent(1);
  std::vector<T> send(rows.extent(0) * nc);
  Kokkos::View<T**, Kokkos::LayoutRight, HostMemorySpace,
               Kokkos::MemoryUnmanaged>
    send_h(send.data(), rows.extent(0), nc);
  DeepCopyMismatchLayouts(send_h, rows);
  auto recv = detail::ExchangeRecordsWithKnownCounts(
    comm, detail::Scaled(send_counts, static_cast<int>(nc)), send,
    detail::Scaled(recv_counts, static_cast<int>(nc)));
  const Kokkos::View<const T**, Kokkos::LayoutRight, HostMemorySpace,
                     Kokkos::MemoryUnmanaged>
    recv_h(recv.data(), nc > 0 ? recv.size() / nc : 0, nc);
  DeviceRows<T> out(Kokkos::view_alloc(Kokkos::WithoutInitializing, "rows"),
                    recv_h.extent(0), nc);
  DeepCopyMismatchLayouts(out, recv_h);
  return out;
}

/// @brief Evaluates at bound points routed over ranks: the local evaluator at
///        every query point, the incoming one at the points other ranks sent,
///        and the values of the routed points exchanged. Collective when the
///        binding is routed.
template <typename T>
class DistributedPointEvaluator final : public PointEvaluator<T>
{
public:
  DistributedPointEvaluator(std::shared_ptr<const DistributedBinding> bound,
                            std::unique_ptr<PointEvaluator<T>> local,
                            std::unique_ptr<PointEvaluator<T>> incoming,
                            DifferentialOperator op)
    : PointEvaluator<T>(bound, op, local->AcceptedLayout()),
      binding_(*bound),
      local_(std::move(local)),
      incoming_(std::move(incoming))
  {
  }

  [[nodiscard]] bool SupportsTranspose() const noexcept override
  {
    return local_->SupportsTranspose() && incoming_->SupportsTranspose();
  }

protected:
  [[nodiscard]] ValueBasis NativeBasis(const ValueBasis& stored) const override
  {
    // the incoming points are bound without levels
    return incoming_->OutputBasis(stored);
  }

  void EvaluateImpl(const Field<T>& field,
                    ValueView<T, DeviceMemorySpace> values) const override
  {
    const auto& basis = values.GetBasis();
    local_->EvaluateInBasis(field, values);
    if (!binding_.Routed()) {
      return;
    }
    const auto out = values.GetValues();
    DeviceRows<T> incoming("incoming_values", incoming_->NumPoints(),
                           out.extent(1));
    incoming_->EvaluateInBasis(
      field, ValueView<T, DeviceMemorySpace>(basis, MakeRank2View(incoming)));
    const auto remote = ExchangeRows(
      binding_.GetComm(),
      GatherRows<T>(MakeConstRank2View(incoming), binding_.AcceptedRows()),
      binding_.AcceptedCounts(), binding_.RemoteCounts());
    detail::ScatterRows<T>(MakeConstRank2View(remote), binding_.RemoteRows(),
                           out);
  }

  void EvaluateTransposeImpl(Rank2View<const T, DeviceMemorySpace> values,
                             Field<T>& functional, T beta) const override
  {
    const ValueBasis basis = NativeBasis(functional.GetData().GetValueBasis());
    if (!binding_.Routed()) {
      detail::EvaluateTranspose(
        *local_, ValueView<const T, DeviceMemorySpace>(basis, values),
        functional, beta);
      return;
    }
    // the rows other ranks answer for go to them
    const auto remote = GatherRows<T>(values, binding_.RemoteRows());
    const auto received =
      ExchangeRows(binding_.GetComm(), remote, binding_.RemoteCounts(),
                   binding_.AcceptedCounts());
    DeviceRows<T> incoming("incoming_values", incoming_->NumPoints(),
                           values.extent(1));
    detail::ScatterRows<T>(MakeConstRank2View(received),
                           binding_.AcceptedRows(), MakeRank2View(incoming));
    DeviceRows<T> here(Kokkos::view_alloc(Kokkos::WithoutInitializing, "here"),
                       values.extent(0), values.extent(1));
    detail::CopyDeviceRank2ViewToDeviceView(here, values);
    detail::FillRows(MakeRank2View(here), binding_.RemoteRows(), T{0});
    detail::EvaluateTranspose(
      *local_,
      ValueView<const T, DeviceMemorySpace>(basis, MakeConstRank2View(here)),
      functional, beta);
    detail::EvaluateTranspose(*incoming_,
                              ValueView<const T, DeviceMemorySpace>(
                                basis, MakeConstRank2View(incoming)),
                              functional, T{1});
  }

private:
  const DistributedBinding& binding_;
  std::unique_ptr<PointEvaluator<T>> local_;
  std::unique_ptr<PointEvaluator<T>> incoming_;
};

} // namespace

std::optional<PointEvaluatorVariant> detail::CreateDistributedPointEvaluator(
  const PointEvaluatorFactory& factory, Type value_type,
  const std::shared_ptr<const BoundPoints>& bound, DifferentialOperator op)
{
  auto binding = std::dynamic_pointer_cast<const DistributedBinding>(bound);
  if (binding == nullptr ||
      factory.GetGeometry().get() != &LeafGeometry(*binding)) {
    return std::nullopt;
  }
  return apply_to_type(value_type, [&](auto tag) -> PointEvaluatorVariant {
    using T = typename decltype(tag)::type;
    return std::unique_ptr<PointEvaluator<T>>(
      std::make_unique<DistributedPointEvaluator<T>>(
        binding, factory.CreatePointEvaluator<T>(binding->LocalBound(), op),
        factory.CreatePointEvaluator<T>(binding->IncomingBound(), op), op));
  });
}

} // namespace pcms
