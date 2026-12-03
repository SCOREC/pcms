#include "pcms/coupler/coupler.hpp"
#include "description.hpp"
#include "pcms/coupler/detail/global_communicator.hpp"
#include "pcms/utility/types.hpp"
#include "redev.h"
#include <algorithm>
#include <cstdint>
#include <type_traits>

namespace pcms
{
// pcms and redev exchange data without conversion
static_assert(std::is_same_v<Real, redev::Real>,
              "pcms and redev real types must match");
static_assert(std::is_same_v<LO, redev::LO>,
              "pcms and redev LO types must match");
static_assert(std::is_same_v<GO, redev::GO>,
              "pcms and redev GO types must match");

detail::FieldLayoutCommunicator& ApplicationComm::GetOrCreateLayoutCommunicator(
  const FieldLayout& layout, bool participates)
{
  PCMS_FUNCTION_TIMER;
  const std::string& name = layout.GetName();
  if (name.empty()) {
    throw pcms_error(
      "Application: the field's layout has no name; name it at construction "
      "(From*(..., layout_name)) before registering it with a coupler");
  }

  // Fields whose layouts share a name share one GID-exchange communicator.
  auto it = field_layout_communicators_.find(name);
  if (it != field_layout_communicators_.end()) {
    return *it->second;
  }

  MPI_Comm mpi_comm_subset = MPI_COMM_NULL;
  bool own_mpi_comm = false;
  PCMS_ALWAYS_ASSERT((mpi_comm_ == MPI_COMM_NULL) ? (!participates) : true);
  if (mpi_comm_ != MPI_COMM_NULL) {
    int rank = -1;
    MPI_Comm_rank(mpi_comm_, &rank);
    MPI_Comm_split(mpi_comm_, participates ? 0 : MPI_UNDEFINED, rank,
                   &mpi_comm_subset);
    own_mpi_comm = true;
  }

  const OverlapMask* overlap_mask = nullptr;
  auto mask_it = layout_overlap_masks_.find(name);
  if (mask_it != layout_overlap_masks_.end()) {
    overlap_mask = mask_it->second.get();
  }

  auto [it2, inserted] = field_layout_communicators_.emplace(
    name, std::make_unique<detail::FieldLayoutCommunicator>(
            name, mpi_comm_subset, redev_, channel_, layout,
            std::make_unique<detail::GenericFieldExchangePlanner>(),
            own_mpi_comm, overlap_mask));
  return *it2->second;
}

void ApplicationComm::SetLayoutOverlapMask(
  const std::string& layout_name, std::unique_ptr<OverlapMask> overlap_mask)
{
  layout_overlap_masks_[layout_name] = std::move(overlap_mask);
}

void ApplicationComm::RequireSetUp() const
{
  if (!set_up_) {
    throw pcms_error("Application: call Setup() before exchanging");
  }
}

namespace
{

std::vector<std::int8_t> Bytes(const std::string& text)
{
  return {text.begin(), text.end()};
}

/// The communicators of Setup: each message is sent by the first rank, its
/// size first
struct SetupMessages
{
  SetupMessages(MPI_Comm comm, redev::Channel& channel, bool sender)
    : sizes("pcms_setup_sizes", comm, channel),
      text("pcms_setup_text", comm, channel),
      values("pcms_setup_values", comm, channel),
      sender(sender),
      member(comm != MPI_COMM_NULL)
  {
  }

  template <typename T>
  void Send(detail::GlobalCommunicator<T>& comm, std::vector<T> message,
            const std::string& name)
  {
    if (sender) {
      std::vector<GO> size{static_cast<GO>(message.size())};
      sizes.Send(detail::make_array_view(size), name + "_size");
      if (!message.empty()) {
        comm.Send(detail::make_array_view(message), name);
      }
    }
  }

  template <typename T>
  std::vector<T> Receive(detail::GlobalCommunicator<T>& comm,
                         const std::string& name)
  {
    std::vector<GO> size(1);
    if (member) {
      sizes.Receive(detail::make_array_view(size), name + "_size");
    }
    std::vector<T> message(size[0]);
    if (!message.empty()) {
      comm.Receive(detail::make_array_view(message), name);
    }
    return message;
  }

  detail::GlobalCommunicator<GO> sizes;
  detail::GlobalCommunicator<std::int8_t> text;
  detail::GlobalCommunicator<Real> values;
  bool sender;
  // a rank without the application's communicator goes through the phases
  // only
  bool member;
};

} // namespace

std::vector<std::string> ApplicationComm::DescribeFunctions()
{
  int rank = 0;
  int size = 1;
  if (mpi_comm_ != MPI_COMM_NULL) {
    MPI_Comm_rank(mpi_comm_, &rank);
    MPI_Comm_size(mpi_comm_, &size);
  }
  SetupMessages m(mpi_comm_, channel_, mpi_comm_ != MPI_COMM_NULL && rank == 0);
  std::vector<std::string> names;
  std::vector<GO> rebuild;
  if (redev_.GetProcessType() == redev::ProcessType::Client) {
    std::vector<const FunctionVariant*> functions;
    for (const auto& [name, participates] : added_functions_) {
      names.push_back(name);
      functions.push_back(&functions_.at(name));
    }
    channel_.SendPhase([&] {
      m.Send(m.sizes, {size}, "pcms_setup_ranks");
      m.Send(m.text, Bytes(detail::Describe(functions).text),
             "pcms_setup_light");
    });
    std::vector<std::int8_t> error;
    channel_.ReceivePhase([&] {
      error = m.Receive(m.text, "pcms_setup_error");
      rebuild = m.Receive(m.sizes, "pcms_setup_rebuild");
    });
    if (!error.empty()) {
      throw pcms_error("Application::Setup: " +
                       std::string(error.begin(), error.end()));
    }
    std::vector<const FunctionVariant*> rebuilt;
    for (std::size_t i = 0; i < rebuild.size(); ++i) {
      if (rebuild[i] != 0) {
        rebuilt.push_back(functions[i]);
      }
    }
    if (!rebuilt.empty()) {
      auto heavy = detail::Describe(rebuilt);
      channel_.SendPhase([&] {
        m.Send(m.text, Bytes(heavy.text), "pcms_setup_full");
        m.Send(m.values, std::move(heavy.values), "pcms_setup_values");
      });
    }
    return names;
  }

  std::vector<GO> client_size;
  std::vector<std::int8_t> light;
  channel_.ReceivePhase([&] {
    client_size = m.Receive(m.sizes, "pcms_setup_ranks");
    light = m.Receive(m.text, "pcms_setup_light");
  });
  std::string error;
  try {
    const auto matched =
      m.member ? detail::Match(std::string(light.begin(), light.end()),
                               functions_, client_size.at(0) == 1 && size == 1)
               : std::vector<std::pair<std::string, bool>>{};
    for (const auto& [name, mirror] : matched) {
      names.push_back(name);
      rebuild.push_back(mirror ? 1 : 0);
    }
    for (const auto& [name, participates] : added_functions_) {
      if (m.member &&
          std::find(names.begin(), names.end(), name) == names.end()) {
        throw pcms_error("the server added function '" + name +
                         "', which the client did not");
      }
    }
    if (std::count(rebuild.begin(), rebuild.end(), 1) > 0 &&
        (client_size.at(0) > 1 || size > 1)) {
      throw pcms_error("functions the server rebuilds need a client and a "
                       "server of one rank each; the client has " +
                       std::to_string(client_size.at(0)) + " and the server " +
                       std::to_string(size));
    }
  } catch (const pcms_error& e) {
    error = e.what();
  }
  int failed = error.empty() ? 0 : 1;
  if (m.member) {
    MPI_Allreduce(MPI_IN_PLACE, &failed, 1, MPI_INT, MPI_MAX, mpi_comm_);
  }
  if (failed != 0 && error.empty()) {
    error = "the description does not fit another server rank";
  }
  channel_.SendPhase([&] {
    m.Send(m.text, Bytes(error), "pcms_setup_error");
    m.Send(m.sizes, failed != 0 ? std::vector<GO>{} : rebuild,
           "pcms_setup_rebuild");
  });
  if (failed != 0) {
    throw pcms_error("Application::Setup: " + error);
  }
  if (std::count(rebuild.begin(), rebuild.end(), 1) > 0) {
    detail::Description heavy;
    channel_.ReceivePhase([&] {
      const auto text = m.Receive(m.text, "pcms_setup_full");
      heavy.text.assign(text.begin(), text.end());
      heavy.values = m.Receive(m.values, "pcms_setup_values");
    });
    for (auto& function : detail::Rebuild(heavy)) {
      std::visit(
        [&](auto& f) {
          const auto name = f.GetName();
          CheckExchangeable(f);
          functions_.emplace(name, std::move(f));
          mirrors_.insert(name);
        },
        function);
    }
  }
  if (!m.member) {
    for (const auto& [name, participates] : added_functions_) {
      names.push_back(name);
    }
  }
  return names;
}

void ApplicationComm::Setup()
{
  PCMS_FUNCTION_TIMER;
  if (set_up_ || InSendPhase() || InReceivePhase()) {
    throw pcms_error("Application::Setup: called twice or in a phase");
  }
  const auto add = [this](auto& variant, bool participates) {
    std::visit(
      [&](auto& field) {
        using T = typename std::decay_t<decltype(field.GetData())>::value_type;
        RegisterFieldCommunicator<T>(field, participates);
      },
      variant);
  };
  for (const auto& name : DescribeFunctions()) {
    const auto added =
      std::find_if(added_functions_.begin(), added_functions_.end(),
                   [&](const auto& a) { return a.first == name; });
    add(functions_.at(name), added == added_functions_.end() || added->second);
  }
  for (const auto& [name, participates] : added_fields_) {
    add(fields_.at(name), participates);
  }
  for (const auto& [name, add_data] : added_data_) {
    add_data();
  }
  set_up_ = true;
}

} // namespace pcms
