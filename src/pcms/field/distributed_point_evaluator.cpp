#include "pcms/field/field.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/geometry/distributed_geometry.hpp"
#include "pcms/utility/arrays.hpp"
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

using Rows2D =
  Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>;

// (row, component) over `rows` rows, tiled along the rows
Rows2D RowsPolicy(size_t rows, size_t components)
{
  return Rows2D({0, 0}, {rows, components}, {256, 1});
}

// dest(k, c) = src(rows(k), c) for each row k of `rows`
template <typename Src, typename Dest>
void GatherRows(const Src& src, Kokkos::View<const LO*, DeviceMemorySpace> rows,
                const Dest& dest)
{
  Kokkos::parallel_for(
    "DistributedPointEvaluator::GatherRows",
    RowsPolicy(rows.extent(0), dest.extent(1)),
    KOKKOS_LAMBDA(size_t k, size_t c) { dest(k, c) = src(rows(k), c); });
}

// dest(rows(k), c) = src(k, c) for each row k of `rows`
template <typename Src, typename Dest>
void ScatterRows(const Src& src,
                 Kokkos::View<const LO*, DeviceMemorySpace> rows,
                 const Dest& dest)
{
  Kokkos::parallel_for(
    "DistributedPointEvaluator::ScatterRows",
    RowsPolicy(rows.extent(0), dest.extent(1)),
    KOKKOS_LAMBDA(size_t k, size_t c) { dest(rows(k), c) = src(k, c); });
}

// rows [begin, end) of `rows`
template <typename T>
auto RowBlock(const DeviceRows<T>& rows, size_t begin, size_t end)
{
  return Kokkos::subview(rows, Kokkos::make_pair(begin, end), Kokkos::ALL);
}

// `send_counts[r]` rows of `send` to each rank r, `recv_counts[r]` rows from
// it into `recv`. Collective.
template <typename T, typename SendRows, typename RecvRows>
void ExchangeRows(MPI_Comm comm, const SendRows& send,
                  const std::vector<int>& send_counts, const RecvRows& recv,
                  const std::vector<int>& recv_counts)
{
  using HostRows = Kokkos::View<T**, Kokkos::LayoutRight, HostMemorySpace,
                                Kokkos::MemoryUnmanaged>;
  const auto nc = send.extent(1);
  std::vector<T> send_h(send.extent(0) * nc);
  HostRows send_rows(send_h.data(), send.extent(0), nc);
  DeepCopyMismatchLayouts(send_rows, send);
  auto recv_h = detail::ExchangeRecordsWithKnownCounts(
    comm, detail::Scaled(send_counts, static_cast<int>(nc)), send_h,
    detail::Scaled(recv_counts, static_cast<int>(nc)));
  const HostRows recv_rows(recv_h.data(), recv.extent(0), nc);
  auto dest = recv;
  DeepCopyMismatchLayouts(dest, recv_rows);
}

/// @brief Evaluates at bound points routed over ranks: the local evaluator at
///        the points this rank answers for, its values for other ranks
///        exchanged. Collective when the binding is routed.
template <typename T>
class DistributedPointEvaluator final : public PointEvaluator<T>
{
public:
  DistributedPointEvaluator(std::shared_ptr<const DistributedBinding> bound,
                            std::unique_ptr<PointEvaluator<T>> evaluated,
                            DifferentialOperator op)
    : PointEvaluator<T>(bound, op, evaluated->AcceptedLayout()),
      binding_(*bound),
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
    const auto out = values.GetValues();
    const auto nc = out.extent(1);
    const auto here_rows = binding_.HereRows();
    const auto num_here = here_rows.extent(0);
    const auto num = static_cast<size_t>(evaluated_->NumPoints());
    DeviceRows<T> evaluated(
      Kokkos::view_alloc(Kokkos::WithoutInitializing, "evaluated_values"), num,
      nc);
    evaluated_->EvaluateInBasis(
      field, ValueView<T, DeviceMemorySpace>(values.GetBasis(),
                                             MakeRank2View(evaluated)));
    ScatterRows(evaluated, here_rows, out);
    if (!binding_.Routed()) {
      return;
    }
    const auto remote_rows = binding_.RemoteRows();
    DeviceRows<T> remote(
      Kokkos::view_alloc(Kokkos::WithoutInitializing, "remote_values"),
      remote_rows.extent(0), nc);
    ExchangeRows<T>(binding_.GetComm(), RowBlock(evaluated, num_here, num),
                    binding_.AcceptedCounts(), remote, binding_.RemoteCounts());
    ScatterRows(remote, remote_rows, out);
  }

  void EvaluateTransposeImpl(Rank2View<const T, DeviceMemorySpace> values,
                             Field<T>& functional, T beta) const override
  {
    const ValueBasis basis = NativeBasis(functional.GetData().GetValueBasis());
    const auto nc = values.extent(1);
    const auto here_rows = binding_.HereRows();
    const auto num_here = here_rows.extent(0);
    const auto num = static_cast<size_t>(evaluated_->NumPoints());
    DeviceRows<T> evaluated(
      Kokkos::view_alloc(Kokkos::WithoutInitializing, "evaluated_values"), num,
      nc);
    GatherRows(values, here_rows, evaluated);
    if (binding_.Routed()) {
      // the rows other ranks answer for go to them
      const auto remote_rows = binding_.RemoteRows();
      DeviceRows<T> remote(
        Kokkos::view_alloc(Kokkos::WithoutInitializing, "remote_values"),
        remote_rows.extent(0), nc);
      GatherRows(values, remote_rows, remote);
      ExchangeRows<T>(binding_.GetComm(), remote, binding_.RemoteCounts(),
                      RowBlock(evaluated, num_here, num),
                      binding_.AcceptedCounts());
    }
    detail::EvaluateTranspose(*evaluated_,
                              ValueView<const T, DeviceMemorySpace>(
                                basis, MakeConstRank2View(evaluated)),
                              functional, beta);
  }

private:
  const DistributedBinding& binding_;
  std::unique_ptr<PointEvaluator<T>> evaluated_;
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
        binding, factory.CreatePointEvaluator<T>(binding->EvaluatedBound(), op),
        op));
  });
}

} // namespace pcms
