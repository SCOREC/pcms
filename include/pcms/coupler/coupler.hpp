#ifndef PCMS_COUPLER_COUPLER_HPP
#define PCMS_COUPLER_COUPLER_HPP

#include "pcms/coupler/coupler_types.hpp"
#include "pcms/field/detail/description.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/field_layout.hpp"
#include "pcms/coupler/detail/field_layout_communicator.hpp"
#include "pcms/coupler/detail/field_communicator.hpp"
#include "pcms/coupler/detail/field_exchange_planner.hpp"
#include "pcms/coupler/overlap_mask.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/common.hpp"
#include "pcms/utility/detail/profile.hpp"
#include "pcms/coupler/detail/global_data_interface.hpp"
#include <functional>
#include <memory>
#include <map>
#include <set>
#include <string>
#include <variant>
#include <vector>

namespace pcms
{
class ApplicationComm;

/// A field added to an ApplicationComm (AddField); its Send and Receive
/// exchange the field through the application.
template <typename T>
class FieldHandle
{
public:
  void Send(Mode mode = Mode::Synchronous) const;
  void Receive(Mode mode = Mode::Synchronous) const;
  [[nodiscard]] Field<T>& GetField() const;

protected:
  FieldHandle(ApplicationComm* app, std::string name)
    : app_(app), name_(std::move(name))
  {
  }

private:
  friend class ApplicationComm;

  ApplicationComm* app_;
  std::string name_;
};
/// Global data added to an ApplicationComm (AddData).
template <typename T>
class DataHandle
{
public:
  void Send(Mode mode = Mode::Synchronous) const;
  void Receive(Mode mode = Mode::Synchronous) const;

  [[nodiscard]] const std::string& GetName() const noexcept { return name_; }

private:
  friend class ApplicationComm;

  DataHandle(ApplicationComm* app, std::string name)
    : app_(app), name_(std::move(name))
  {
  }

  ApplicationComm* app_;
  std::string name_;
};

// FunctionHandle is a FieldHandle that additionally carries the function space,
// so it can be evaluated / used to build transfer operators. Only AddFunction
// produces one; CreateTransfer accepts FunctionHandle (not FieldHandle), which
// makes passing a comm-only field to a transfer a compile error.
template <typename T>
class FunctionHandle : public FieldHandle<T>
{
public:
  [[nodiscard]] const FunctionSpace& GetSpace() const noexcept
  {
    return *space_;
  }
  [[nodiscard]] std::shared_ptr<const FunctionSpace> GetSpacePtr()
    const noexcept
  {
    return space_;
  }

  /// @return the registered Function
  [[nodiscard]] Function<T>& GetFunction() const;

private:
  friend class ApplicationComm;

  FunctionHandle(ApplicationComm* app, std::string name,
                 std::shared_ptr<const FunctionSpace> space)
    : FieldHandle<T>(app, std::move(name)), space_(std::move(space))
  {
  }

  std::shared_ptr<const FunctionSpace> space_;
};

/// An application's connection, from CouplerComm::AddApplication.
class ApplicationComm
{
public:
  // Set the overlap mask for a field's layout by name, before Setup().
  void SetLayoutOverlapMask(const std::string& layout_name,
                            std::unique_ptr<OverlapMask> overlap_mask);

  // Register a comm-only field, identified by its own name; Setup() creates
  // its communicator. Fields and functions whose layouts have the same name
  // share one. The field's data must provide DOFAccess: values are exchanged
  // through it, and receiving writes them back through it on every rank,
  // including ranks that do not participate, so backends that keep replicas
  // can synchronize them.
  /// @throws pcms_error after Setup(), or if the field or its layout has no
  ///         name, the name is taken, or the data provides no DOFAccess
  template <typename T>
  FieldHandle<T> AddField(Field<T>&& field, bool participates = true);
  // Registers a reference to user-owned data, for Setup(). The Application
  // does not take ownership; it uses the registered reference for subsequent
  // send and receive operations.
  /// @throws pcms_error after Setup() or if the name is taken
  template <typename T>
  DataHandle<T> AddData(std::string name, Rank1View<T, HostMemorySpace> data,
                        MPI_Comm mpi_comm);
  // Register a transferable field: like AddField but retains the function space
  // (via the stored Function) and returns a FunctionHandle usable in transfers.
  // At Setup(), the client describes it to the server.
  /// @throws pcms_error as AddField
  template <typename T>
  FunctionHandle<T> AddFunction(Function<T>&& function,
                                bool participates = true);

  /// @brief Creates the communicators of what was added. Collective over the
  ///        client and the server: both call it once, after their Add* calls
  ///        and before any exchange.
  ///
  /// The client describes its functions to the server. A function the server
  /// also added must be the same: the same kinds, creation arguments, layout
  /// name and basis (for a space no kind describes, the same layout name,
  /// basis and sizes). One the server did not add is rebuilt there from the
  /// description; it holds the values the client sends, and reductions on it
  /// cover only those. A rebuilt function needs a client and a server of one
  /// rank each.
  /// @throws pcms_error if called twice or in a phase; on every rank of both
  ///         sides if a function differs from the server's (naming the first
  ///         key path that does), the server added a function the client did
  ///         not or lacks one whose space no kind describes, or a function is
  ///         rebuilt and a side has more than one rank
  void Setup();

  /// @return the handle of function `name`: added or, on the server after
  ///         Setup(), rebuilt
  /// @throws pcms_error if there is no function `name` of value type T
  template <typename T>
  [[nodiscard]] FunctionHandle<T> GetFunctionHandle(const std::string& name);

  void SendField(const std::string& name, Mode mode = Mode::Synchronous)
  {
    PCMS_FUNCTION_TIMER;
    RequireSetUp();
    PCMS_ALWAYS_ASSERT(InSendPhase());
    detail::FieldCommunicator2Ptr& communicator =
      detail::find_or_error(name, field_communicators_);
    std::visit(
      [mode](auto& field_communicator) { field_communicator->Send(mode); },
      communicator);
  };
  void ReceiveField(const std::string& name, Mode mode = Mode::Synchronous)
  {
    PCMS_FUNCTION_TIMER;
    RequireSetUp();
    PCMS_ALWAYS_ASSERT(InReceivePhase());
    std::visit(
      [mode](auto& field_communicator) { field_communicator->Receive(); },
      detail::find_or_error(name, field_communicators_));
  };
  void SendData(const std::string& name, Mode mode = Mode::Synchronous)
  {
    PCMS_FUNCTION_TIMER;
    RequireSetUp();
    PCMS_ALWAYS_ASSERT(InSendPhase());

    std::visit([mode](auto& data_interface) { data_interface.Send(mode); },
               detail::find_or_error(name, global_data_interfaces_));
  }

  void ReceiveData(const std::string& name, Mode mode = Mode::Synchronous)
  {
    PCMS_FUNCTION_TIMER;
    RequireSetUp();
    PCMS_ALWAYS_ASSERT(InReceivePhase());

    std::visit([mode](auto& data_interface) { data_interface.Receive(mode); },
               detail::find_or_error(name, global_data_interfaces_));
  }
  [[nodiscard]] bool InSendPhase() const noexcept
  {
    PCMS_FUNCTION_TIMER;
    return channel_.InSendCommunicationPhase();
  }
  [[nodiscard]] bool InReceivePhase() const noexcept
  {
    PCMS_FUNCTION_TIMER;
    return channel_.InReceiveCommunicationPhase();
  }
  void BeginSendPhase()
  {
    PCMS_FUNCTION_TIMER;
    channel_.BeginSendCommunicationPhase();
  }
  void EndSendPhase()
  {
    PCMS_FUNCTION_TIMER;
    channel_.EndSendCommunicationPhase();
  }
  void BeginReceivePhase()
  {
    PCMS_FUNCTION_TIMER;
    channel_.BeginReceiveCommunicationPhase();
  }
  void EndReceivePhase()
  {
    PCMS_FUNCTION_TIMER;
    channel_.EndReceiveCommunicationPhase();
  }

  template <typename Func, typename... Args>
  auto SendPhase(const Func& func, Args&&... args)
  {
    PCMS_FUNCTION_TIMER;
    return channel_.SendPhase(func, std::forward<Args>(args)...);
  }
  template <typename Func, typename... Args>
  auto ReceivePhase(const Func& func, Args&&... args)
  {
    PCMS_FUNCTION_TIMER;
    return channel_.ReceivePhase(func, std::forward<Args>(args)...);
  }

  [[nodiscard]] std::size_t GetLayoutCommunicatorCount() const noexcept
  {
    return field_layout_communicators_.size();
  }

  template <typename T>
  [[nodiscard]] Field<T>& GetField(const std::string& name);

private:
  friend class CouplerComm;

  ApplicationComm(std::string name, MPI_Comm comm, redev::Redev& redev,
                  adios2::Params params, redev::TransportType transport_type,
                  std::string path)
    : mpi_comm_(comm),
      redev_(redev),
      channel_{redev_.CreateAdiosChannel(std::move(name), std::move(params),
                                         transport_type, std::move(path))}
  {
    PCMS_FUNCTION_TIMER;
  }

  // Returns the communicator for `layout`, creating it (MPI split + overlap
  // mask lookup + planner) on first use and reusing it for any later
  // field/function whose layout has the same name.
  detail::FieldLayoutCommunicator& GetOrCreateLayoutCommunicator(
    const FieldLayout& layout, bool participates);

  template <typename T>
  void RegisterFieldCommunicator(Field<T>& field_obj, bool participates);

  // throws unless Setup() was called
  void RequireSetUp() const;

  // throws unless `field` can be exchanged
  template <typename T>
  void CheckExchangeable(const Field<T>& field) const;

  // Setup()'s exchange of the description: the client's function names, in
  // its order, and on the server the rebuilt functions
  std::vector<std::string> DescribeFunctions();

  MPI_Comm mpi_comm_;
  redev::Redev& redev_;
  redev::Channel channel_;
  std::map<std::string, FieldVariant> fields_;
  std::map<std::string, FunctionVariant> functions_;
  std::vector<std::unique_ptr<detail::FieldLayoutCommunicator>>
    owned_field_layout_communicators_;
  // map is used rather than unordered_map because we give pointers to the
  // internal data and rehash of unordered_map can cause pointer invalidation.
  // map is less cache friendly, but pointers are not invalidated.
  std::map<std::string, detail::FieldCommunicator2Ptr> field_communicators_;
  std::map<std::string, std::unique_ptr<detail::FieldLayoutCommunicator>>
    field_layout_communicators_;
  std::map<std::string, std::unique_ptr<OverlapMask>> layout_overlap_masks_;
  std::map<std::string, detail::GlobalDataVariant> global_data_interfaces_;
  bool set_up_ = false;
  // the fields and functions added, with their participation, and the data,
  // in the order added: Setup() registers them
  std::vector<std::pair<std::string, bool>> added_fields_;
  std::vector<std::pair<std::string, bool>> added_functions_;
  std::map<std::string, std::function<void()>> added_data_;
  // the functions rebuilt from the client's description (server)
  std::set<std::string> mirrors_;
};

template <typename T>
DataHandle<T> ApplicationComm::AddData(std::string name,
                                       Rank1View<T, HostMemorySpace> data,
                                       MPI_Comm mpi_comm)
{
  PCMS_FUNCTION_TIMER;
  if (set_up_ || added_data_.contains(name)) {
    throw pcms_error("Application::AddData: after Setup(), or global data '" +
                     name + "' already exists");
  }
  added_data_.emplace(name, [this, name, data, mpi_comm] {
    global_data_interfaces_.try_emplace(
      name, std::in_place_type<detail::GlobalDataInterface<T>>, name, data,
      mpi_comm, channel_);
  });
  return DataHandle<T>{this, std::move(name)};
}

template <typename T>
void DataHandle<T>::Send(Mode mode) const
{
  PCMS_ALWAYS_ASSERT(app_ != nullptr);

  app_->SendData(name_, mode);
}
template <typename T>
void DataHandle<T>::Receive(Mode mode) const
{
  PCMS_ALWAYS_ASSERT(app_ != nullptr);

  app_->ReceiveData(name_, mode);
}

class CouplerComm
{
private:
  redev::Redev SetUpRedev(bool isServer, redev::Partition partition)
  {
    if (isServer)
      return redev::Redev(mpi_comm_, std::move(partition), ProcessType::Server);
    else
      return redev::Redev(mpi_comm_);
  }

public:
  CouplerComm(std::string name, MPI_Comm comm, bool isServer,
              redev::Partition partition)
    : name_(std::move(name)),
      mpi_comm_(comm),
      redev_(SetUpRedev(isServer, std::move(partition)))
  {
    PCMS_FUNCTION_TIMER;
    detail::RegisterBuiltinKinds();
  }
  ApplicationComm* AddApplication(
    std::string name, std::string path = "",
    redev::TransportType transport_type = redev::TransportType::BP4,
    adios2::Params params = {{"Streaming", "On"}, {"OpenTimeoutSecs", "60"}})
  {
    PCMS_FUNCTION_TIMER;
    auto key = path + name;
    if (applications_.count(key) != 0) {
      std::cerr << "Application with name " << name << "already exists!\n";
      std::terminate();
    }
    // the constructor is private, so the map holds the applications by
    // pointer; the pointers handed out stay valid
    auto& app = applications_[key];
    app.reset(new ApplicationComm(std::move(name), mpi_comm_, redev_,
                                  std::move(params), transport_type,
                                  std::move(path)));
    return app.get();
  }

  [[nodiscard]] const redev::Partition& GetPartition() const noexcept
  {
    return redev_.GetPartition();
  }

private:
  std::string name_;
  MPI_Comm mpi_comm_;
  redev::Redev redev_;
  // gather and scatter operations have reference to internal fields
  std::map<std::string, std::unique_ptr<ApplicationComm>> applications_;
};

} // namespace pcms

template <typename T>
void pcms::FieldHandle<T>::Send(pcms::Mode mode) const
{
  PCMS_ALWAYS_ASSERT(app_ != nullptr);
  app_->SendField(name_, mode);
}

template <typename T>
void pcms::FieldHandle<T>::Receive(pcms::Mode mode) const
{
  PCMS_ALWAYS_ASSERT(app_ != nullptr);
  app_->ReceiveField(name_, mode);
}

template <typename T>
pcms::Field<T>& pcms::FieldHandle<T>::GetField() const
{
  PCMS_ALWAYS_ASSERT(app_ != nullptr);
  return app_->GetField<T>(name_);
}

template <typename T>
pcms::Function<T>& pcms::FunctionHandle<T>::GetFunction() const
{
  // a FunctionHandle names a Function
  return static_cast<Function<T>&>(this->GetField());
}

template <typename T>
pcms::FunctionHandle<T> pcms::ApplicationComm::GetFunctionHandle(
  const std::string& name)
{
  const auto it = functions_.find(name);
  const auto* function =
    it == functions_.end() ? nullptr : std::get_if<Function<T>>(&it->second);
  if (function == nullptr) {
    throw pcms_error("Application::GetFunctionHandle: no function '" + name +
                     "' of this value type");
  }
  return FunctionHandle<T>{this, name, function->GetSpacePtr()};
}

template <typename T>
pcms::Field<T>& pcms::ApplicationComm::GetField(const std::string& name)
{
  auto field_it = fields_.find(name);
  if (field_it != fields_.end()) {
    auto* field = std::get_if<Field<T>>(&field_it->second);
    if (field == nullptr) {
      throw pcms_error("Field stored with different type than requested");
    }
    return *field;
  }
  auto fn_it = functions_.find(name);
  if (fn_it != functions_.end()) {
    auto* function = std::get_if<Function<T>>(&fn_it->second);
    if (function == nullptr) {
      throw pcms_error("Field stored with different type than requested");
    }
    return *function;
  }
  throw pcms_error("Field '" + name + "' not found");
}

template <typename T>
void pcms::ApplicationComm::RegisterFieldCommunicator(Field<T>& field_obj,
                                                      bool participates)
{
  const std::string& name = field_obj.GetName();
  detail::FieldLayoutCommunicator& layout_communicator =
    GetOrCreateLayoutCommunicator(field_obj.GetLayout(), participates);
  detail::FieldCommunicator2Ptr field_communicator =
    std::make_unique<detail::FieldCommunicator<T>>(name, layout_communicator,
                                                   field_obj);
  auto [it, inserted] =
    field_communicators_.emplace(name, std::move(field_communicator));
  if (!inserted) {
    throw pcms_error("Field with this name already exists");
  }
}

template <typename T>
void pcms::ApplicationComm::CheckExchangeable(const Field<T>& field) const
{
  const std::string& name = field.GetName();
  if (name.empty() || set_up_ || fields_.contains(name) ||
      functions_.contains(name)) {
    throw pcms_error("Application: field '" + name +
                     "' has no name, is taken or is added after Setup()");
  }
  if (field.GetLayout().GetName().empty()) {
    throw pcms_error(
      "Application: the layout of field '" + name +
      "' has no name; name it at construction (From*(..., layout_name)) "
      "before registering it with a coupler");
  }
  if (field.GetData().GetDOFAccess() == nullptr) {
    throw pcms_error("Application: field '" + name +
                     "' cannot be exchanged: its values are not accessible "
                     "through PCMS (the field data provides no DOFAccess)");
  }
}

template <typename T>
pcms::FieldHandle<T> pcms::ApplicationComm::AddField(Field<T>&& field,
                                                     bool participates)
{
  PCMS_FUNCTION_TIMER;
  CheckExchangeable(field);
  std::string name = field.GetName();
  fields_.emplace(name, std::move(field));
  added_fields_.emplace_back(name, participates);
  return FieldHandle<T>{this, std::move(name)};
}

template <typename T>
pcms::FunctionHandle<T> pcms::ApplicationComm::AddFunction(
  Function<T>&& function, bool participates)
{
  PCMS_FUNCTION_TIMER;
  CheckExchangeable(function);
  std::string name = function.GetName();
  auto space = function.GetSpacePtr();
  functions_.emplace(name, std::move(function));
  added_functions_.emplace_back(name, participates);
  return FunctionHandle<T>{this, std::move(name), std::move(space)};
}

#endif // PCMS_COUPLER_COUPLER_HPP
