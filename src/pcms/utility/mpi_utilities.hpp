#ifndef PCMS_UTILITY_MPI_UTILITIES_HPP
#define PCMS_UTILITY_MPI_UTILITIES_HPP

#include "pcms/utility/assert.hpp"
#include "pcms/utility/mpi_type.hpp"

#include <mpi.h>

#include <cstddef>
#include <numeric>
#include <string>
#include <type_traits>
#include <vector>

namespace pcms::detail
{

/// @return the offset of each rank's block for per-rank `counts`
[[nodiscard]] inline std::vector<int> DisplacementsOf(
  const std::vector<int>& counts)
{
  std::vector<int> displs(counts.size(), 0);
  for (size_t r = 1; r < counts.size(); ++r) {
    displs[r] = displs[r - 1] + counts[r - 1];
  }
  return displs;
}

/// @return `counts` times `factor`
[[nodiscard]] inline std::vector<int> Scaled(const std::vector<int>& counts,
                                             int factor)
{
  std::vector<int> out(counts.size());
  for (size_t r = 0; r < counts.size(); ++r) {
    out[r] = counts[r] * factor;
  }
  return out;
}

/// @brief Gathers `count` values from every rank, rank-major. Collective.
template <typename T>
[[nodiscard]] std::vector<T> AllGatherAllRanks(MPI_Comm comm, const T* values,
                                               int count)
{
  int size = 0;
  MPI_Comm_size(comm, &size);
  std::vector<T> gathered(static_cast<size_t>(size) *
                          static_cast<size_t>(count));
  MPI_Allgather(values, count, utility::GetMPIType(T{}), gathered.data(), count,
                utility::GetMPIType(T{}), comm);
  return gathered;
}

/// @brief Gathers a varying number of values from every rank, in rank order.
///        Collective.
/// @param counts if not null, set to the number of values of each rank
template <typename T>
[[nodiscard]] std::vector<T> AllGatherVAllRanks(
  MPI_Comm comm, const std::vector<T>& values,
  std::vector<int>* counts = nullptr)
{
  const int count = static_cast<int>(values.size());
  const auto per_rank = AllGatherAllRanks(comm, &count, 1);
  const auto displs = DisplacementsOf(per_rank);
  std::vector<T> gathered(
    static_cast<size_t>(std::accumulate(per_rank.begin(), per_rank.end(), 0)));
  MPI_Allgatherv(values.data(), count, utility::GetMPIType(T{}),
                 gathered.data(), per_rank.data(), displs.data(),
                 utility::GetMPIType(T{}), comm);
  if (counts != nullptr) {
    *counts = per_rank;
  }
  return gathered;
}

/// @brief Sends `send_counts[r]` records to each rank r and receives
///        `recv_counts[r]` from it. Collective.
/// @param send the records, grouped by destination rank in rank order
/// @param recv the records received, grouped by source rank in rank order
template <typename Rec>
void ExchangeRecordsWithKnownCounts(MPI_Comm comm,
                                    const std::vector<int>& send_counts,
                                    const Rec* send,
                                    const std::vector<int>& recv_counts,
                                    Rec* recv)
{
  static_assert(std::is_trivially_copyable_v<Rec>,
                "ExchangeRecords sends records as raw bytes");
  const auto send_bytes = Scaled(send_counts, static_cast<int>(sizeof(Rec)));
  const auto recv_bytes = Scaled(recv_counts, static_cast<int>(sizeof(Rec)));
  const auto send_displs = DisplacementsOf(send_bytes);
  const auto recv_displs = DisplacementsOf(recv_bytes);
  MPI_Alltoallv(send, send_bytes.data(), send_displs.data(), MPI_BYTE, recv,
                recv_bytes.data(), recv_displs.data(), MPI_BYTE, comm);
}

/// @brief ExchangeRecordsWithKnownCounts into a new vector. Collective.
/// @return the records received, grouped by source rank in rank order
template <typename Rec>
[[nodiscard]] std::vector<Rec> ExchangeRecordsWithKnownCounts(
  MPI_Comm comm, const std::vector<int>& send_counts,
  const std::vector<Rec>& send, const std::vector<int>& recv_counts)
{
  std::vector<Rec> recv(static_cast<size_t>(
    std::accumulate(recv_counts.begin(), recv_counts.end(), 0)));
  ExchangeRecordsWithKnownCounts(comm, send_counts, send.data(), recv_counts,
                                 recv.data());
  return recv;
}

/// @brief ExchangeRecordsWithKnownCounts, telling each rank first how many
///        records to expect. Collective.
/// @param recv_counts set to the number of records from each rank
template <typename Rec>
[[nodiscard]] std::vector<Rec> ExchangeRecords(
  MPI_Comm comm, const std::vector<int>& send_counts,
  const std::vector<Rec>& send, std::vector<int>& recv_counts)
{
  recv_counts.assign(send_counts.size(), 0);
  MPI_Alltoall(send_counts.data(), 1, MPI_INT, recv_counts.data(), 1, MPI_INT,
               comm);
  return ExchangeRecordsWithKnownCounts(comm, send_counts, send, recv_counts);
}

/// @brief Throws on every rank if `error` is not empty on some rank.
///        Collective.
inline void ThrowIfAnyRankFailed(MPI_Comm comm, const std::string& context,
                                 const std::string& error)
{
  const int local = error.empty() ? 0 : 1;
  int failed = 0;
  MPI_Allreduce(&local, &failed, 1, MPI_INT, MPI_MAX, comm);
  if (failed != 0) {
    throw pcms_error(context + ": " +
                     (error.empty() ? "failed on another rank" : error));
  }
}

} // namespace pcms::detail

#endif // PCMS_UTILITY_MPI_UTILITIES_HPP
