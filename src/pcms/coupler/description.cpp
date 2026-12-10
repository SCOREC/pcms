#include "description.hpp"
#include "pcms/field/detail/description.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/version.hpp"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <array>
#include <memory>
#include <set>
#include <variant>

namespace pcms::detail
{

namespace
{

using Json = nlohmann::json;

template <typename E, std::size_t N>
using Names = std::array<std::pair<E, std::string_view>, N>;

constexpr Names<ValueKind, 3> KindNames{
  {{ValueKind::Tensor, "tensor"},
   {ValueKind::Coordinates, "coordinates"},
   {ValueKind::Components, "components"}}};
constexpr Names<ComponentScaling, 2> ScalingNames{
  {{ComponentScaling::Physical, "physical"},
   {ComponentScaling::Natural, "natural"}}};
constexpr Names<Variance, 2> VarianceNames{
  {{Variance::Contravariant, "contravariant"},
   {Variance::Covariant, "covariant"}}};
constexpr Names<Parity, 2> ParityNames{
  {{Parity::Even, "even"}, {Parity::Odd, "odd"}}};
constexpr Names<Duality, 2> DualityNames{
  {{Duality::Primal, "primal"}, {Duality::Dual, "dual"}}};
constexpr Names<Type, 5> TypeNames{{{Type::Real, "float64"},
                                    {Type::LO, "int32"},
                                    {Type::GO, "int64"},
                                    {Type::Int8, "int8"},
                                    {Type::Float, "float32"}}};

template <typename E, std::size_t N>
std::string Name(const Names<E, N>& names, E value)
{
  const auto it = std::find_if(names.begin(), names.end(),
                               [&](const auto& n) { return n.first == value; });
  return std::string(it->second);
}

template <typename E, std::size_t N>
E FromName(const Names<E, N>& names, const Json& name, const std::string& path)
{
  for (const auto& [e, n] : names) {
    if (name == n) {
      return e;
    }
  }
  throw pcms_error("description: unknown value " + name.dump() + " at " + path);
}

using Key = std::string_view;
template <typename T>
using Ptr = std::shared_ptr<const T>;

/// the collection and id prefix of a kind
std::pair<const char*, char> Collection(const CoordinateSystem*)
{
  return {"systems", 'c'};
}
std::pair<const char*, char> Collection(const Geometry*)
{
  return {"geometries", 'g'};
}
std::pair<const char*, char> Collection(const FunctionSpace*)
{
  return {"spaces", 's'};
}
std::pair<const char*, char> Collection(const Function<Real>*)
{
  return {"functions", 'f'};
}

template <typename T>
Json Shape(const Field<T>& field)
{
  return Json::array({field.GetLayout().GetNumDofHolder(),
                      field.GetLayout().GetNumComponents()});
}

// ---- writing --------------------------------------------------------------

/// Writes objects into the collections of a description, or, inline, each
/// reference as the node it names (no ids, no values)
class Writer
{
public:
  explicit Writer(bool inline_references = false) : inline_(inline_references)
  {
  }

  template <typename Base>
  Json Reference(const Base& object);

  Json Basis(const ValueBasis& basis)
  {
    Json variance = Json::array();
    for (int i = 0; i < basis.Rank(); ++i) {
      variance.push_back(Name(VarianceNames, basis.variance[i]));
    }
    Json node{{"kind", Name(KindNames, basis.kind)},
              {"variance", variance},
              {"parity", Name(ParityNames, basis.parity)}};
    if (basis.system) {
      node["system"] = Reference(*basis.system);
    }
    if (basis.scaling) {
      node["scaling"] = Name(ScalingNames, *basis.scaling);
    }
    if (basis.units) {
      node["units"] = basis.units->ToString();
    }
    return node;
  }

  Json Exchanged(const FunctionVariant& variant)
  {
    return std::visit(
      [&](const auto& function) {
        if (function.GetName().empty() ||
            function.GetLayout().GetName().empty()) {
          throw pcms_error("Describe: function '" + function.GetName() +
                           "' or its layout has no name; name it at "
                           "creation (e.g. LagrangeOptions::layout_name)");
        }
        auto node = FunctionNode(function);
        try {
          node["space"] = Reference(function.GetSpace());
        } catch (const pcms_error& e) {
          // a space no kind describes: its layout's name and sizes
          node["layout"] = {{"name", function.GetLayout().GetName()},
                            {"shape", Shape(function)}};
          node["extra"] = {{"reason", e.what()}};
        }
        return Insert(&function, std::move(node), {"functions", 'f'});
      },
      variant);
  }

  Description Finish(const std::vector<Json>& exchanged)
  {
    root_["exchanged"] = exchanged;
    root_["heavy"] = {{"dtype", "float64"}, {"count", values_.size()}};
    return {root_.dump(), std::move(values_)};
  }

private:
  template <typename T>
  Json FunctionNode(const Function<T>& function)
  {
    Json node{{"kind", "function"},
              {"version", 1},
              {"name", function.GetName()},
              {"type", Name(TypeNames, TypeEnumFromType<T>())},
              {"basis", Basis(function.GetData().GetValueBasis())}};
    if (const auto& duality = function.GetMetadata().duality) {
      node["duality"] = Name(DualityNames, *duality);
    }
    return node;
  }

  Json Insert(const void* object, Json node,
              std::pair<const char*, char> collection)
  {
    if (inline_) {
      return node;
    }
    auto& nodes = root_[collection.first];
    const std::string id = collection.second + std::to_string(nodes.size());
    nodes[id] = std::move(node);
    return ids_[object] = id;
  }

  bool inline_;
  Json root_{
    {"pcms_description", 1},     {"extra", {{"pcms_version", pcms_version()}}},
    {"systems", Json::object()}, {"geometries", Json::object()},
    {"spaces", Json::object()},  {"functions", Json::object()}};
  std::vector<Real> values_;
  std::map<const void*, Json> ids_;
};

class NodeWriter final : public DescriptionWriter
{
public:
  NodeWriter(Writer& writer, Json& node) : writer_(writer), node_(node) {}

  void operator()(Key k, int v) override { Set(k, v); }
  void operator()(Key k, Real v) override { Set(k, v); }
  void operator()(Key k, bool v) override { Set(k, v); }
  void operator()(Key k, const std::string& v) override { Set(k, v); }
  void operator()(Key k, const std::vector<int>& v) override { Set(k, v); }
  void operator()(Key k, const std::vector<Real>& v) override { Set(k, v); }
  void operator()(Key k, const std::vector<PeriodicAxis>& v) override
  {
    Json axes = Json::array();
    for (const auto& a : v) {
      axes.push_back({{"axis", a.axis}, {"length", a.length}});
    }
    Set(k, axes);
  }
  void operator()(Key k, const ValueBasis& v) override
  {
    Set(k, writer_.Basis(v));
  }
  void operator()(Key k, const Ptr<CoordinateSystem>& v) override { Ref(k, v); }
  void operator()(Key k, const Ptr<Geometry>& v) override { Ref(k, v); }
  void operator()(Key k, const Ptr<FunctionSpace>& v) override { Ref(k, v); }
  void operator()(Key k, const Ptr<Function<Real>>& v) override { Ref(k, v); }

private:
  void Set(Key key, Json value) { node_[std::string(key)] = std::move(value); }

  template <typename T>
  void Ref(Key key, const Ptr<T>& value)
  {
    if (value) {
      Set(key, writer_.Reference(*value));
    }
  }

  Writer& writer_;
  Json& node_;
};

template <typename Base>
Json Writer::Reference(const Base& object)
{
  if (const auto it = ids_.find(&object); it != ids_.end()) {
    return it->second;
  }
  Json node;
  if constexpr (std::is_same_v<Base, Function<Real>>) {
    node = FunctionNode(object);
    node["space"] = Reference(object.GetSpace());
    node["values"] = {{"offset", values_.size()}, {"shape", Shape(object)}};
    const auto values = object.GetDOFHolderDataHost().GetValues();
    for (std::size_t i = 0; i < values.extent(0) && !inline_; ++i) {
      for (std::size_t j = 0; j < values.extent(1); ++j) {
        values_.push_back(values(i, j));
      }
    }
  } else {
    const auto kind = DescriptionAccess::Kind(object);
    node = {{"kind", kind.name}, {"version", kind.version}};
    NodeWriter writer(*this, node);
    DescriptionAccess::Describe(object, writer);
  }
  return Insert(&object, std::move(node), Collection(&object));
}

// ---- reading --------------------------------------------------------------

class Rebuilder;

class NodeReader final : public DescriptionReader
{
public:
  NodeReader(Rebuilder& rebuilder, const Json& node, std::string path)
    : rebuilder_(rebuilder), node_(node), path_(std::move(path))
  {
    if (!node_.is_object()) {
      throw pcms_error("description: " + path_ + " is not an object");
    }
  }

  [[nodiscard]] const Json& At(std::string_view key)
  {
    visited_.emplace(key);
    const auto it = node_.find(key);
    if (it == node_.end()) {
      throw pcms_error("description: missing key '" + std::string(key) +
                       "' in " + path_);
    }
    return *it;
  }
  [[nodiscard]] bool Has(std::string_view key) const
  {
    return node_.contains(key);
  }
  [[nodiscard]] std::string Path(std::string_view key) const
  {
    return path_ + "." + std::string(key);
  }

  /// @throws pcms_error for a key not read, except kind, version and extra
  void Finish() const
  {
    for (const auto& item : node_.items()) {
      const auto& key = item.key();
      if (!visited_.contains(key) && key != "kind" && key != "version" &&
          key != "extra") {
        throw pcms_error("description: unknown key '" + key + "' in " + path_);
      }
    }
  }

  void operator()(Key k, int& v) override { Get(k, v); }
  void operator()(Key k, Real& v) override { Get(k, v); }
  void operator()(Key k, bool& v) override { Get(k, v); }
  void operator()(Key k, std::string& v) override { Get(k, v); }
  void operator()(Key k, std::vector<int>& v) override { Get(k, v); }
  void operator()(Key k, std::vector<Real>& v) override { Get(k, v); }
  void operator()(Key k, std::vector<PeriodicAxis>& v) override
  {
    v.clear();
    for (const auto& entry : At(k)) {
      NodeReader axis(rebuilder_, entry, Path(k));
      v.push_back({axis.At("axis").get<int>(), axis.At("length").get<Real>()});
      axis.Finish();
    }
  }
  void operator()(Key k, ValueBasis& v) override;
  void operator()(Key k, Ptr<CoordinateSystem>& v) override { Ref(k, v); }
  void operator()(Key k, Ptr<Geometry>& v) override { Ref(k, v); }
  void operator()(Key k, Ptr<FunctionSpace>& v) override { Ref(k, v); }
  void operator()(Key k, Ptr<Function<Real>>& v) override { Ref(k, v); }

private:
  template <typename T>
  void Get(std::string_view key, T& value)
  {
    value = At(key).get<T>();
  }

  template <typename T>
  void Ref(Key key, Ptr<T>& value);

  Rebuilder& rebuilder_;
  const Json& node_;
  std::string path_;
  std::set<std::string, std::less<>> visited_;
};

/// The arguments of FunctionSpace::CreateFunction a function node holds
struct FunctionArguments
{
  FieldMetadata metadata;
  Type type = Type::Real;
  ValueBasis basis;
  std::shared_ptr<const FunctionSpace> space;
};

FunctionArguments ReadFunction(NodeReader& reader)
{
  FunctionArguments a;
  reader("name", a.metadata.name);
  if (reader.Has("duality")) {
    a.metadata.duality =
      FromName(DualityNames, reader.At("duality"), reader.Path("duality"));
  }
  a.type = FromName(TypeNames, reader.At("type"), reader.Path("type"));
  reader("basis", a.basis);
  if (reader.Has("layout")) {
    throw pcms_error("description: the space of function '" + a.metadata.name +
                     "' was not described");
  }
  reader("space", a.space);
  if (a.space == nullptr) {
    throw pcms_error("description: missing key 'space' in " +
                     reader.Path(a.metadata.name));
  }
  return a;
}

class Rebuilder
{
public:
  Rebuilder(const Json& root, std::span<const Real> values)
    : root_(root), values_(values)
  {
  }

  /// @return the object `id` of `collection`, created once
  template <typename T>
  std::shared_ptr<const T> Get(const std::string& id)
  {
    const char* collection = Collection(static_cast<const T*>(nullptr)).first;
    const std::string path = std::string(collection) + "." + id;
    auto& object = objects_[path];
    if (object == nullptr) {
      const auto& nodes = root_.at(collection);
      if (!nodes.contains(id)) {
        throw pcms_error("description: no " + path);
      }
      NodeReader reader(*this, nodes.at(id), path);
      object = Create<T>(reader, path);
      reader.Finish();
    }
    return std::static_pointer_cast<const T>(object);
  }

  FunctionVariant Exchanged(const std::string& id)
  {
    NodeReader reader(*this, root_.at("functions").at(id), "functions." + id);
    const auto a = ReadFunction(reader);
    reader.Finish();
    return apply_to_type(a.type, [&](auto tag) -> FunctionVariant {
      using T = typename decltype(tag)::type;
      return a.space->CreateFunction<T>(a.metadata, a.basis);
    });
  }

private:
  template <typename T>
  std::shared_ptr<const T> Create(NodeReader& reader, const std::string& path)
  {
    if constexpr (std::is_same_v<T, Function<Real>>) {
      // the slices tile the block, and the write checks their shape and tag
      const auto a = ReadFunction(reader);
      auto function = std::make_shared<Function<Real>>(
        a.space->CreateFunction<Real>(a.metadata, a.basis));
      const auto& slice = reader.At("values");
      const auto shape = slice.at("shape").get<std::vector<std::size_t>>();
      function->SetDOFHolderDataHost(ValueView<const Real, HostMemorySpace>(
        a.basis, Rank2View<const Real, HostMemorySpace>(
                   values_.data() + slice.at("offset").get<std::size_t>(),
                   shape[0], shape[1])));
      return function;
    } else {
      const auto name = reader.At("kind").get<std::string>();
      const int version = reader.At("version").get<int>();
      const auto create = FindKind<T>({name, version});
      if (create == nullptr) {
        throw pcms_error("description: " + path + " has kind '" + name +
                         "' of version " + std::to_string(version) +
                         ", which this build does not know");
      }
      return create(reader);
    }
  }

  const Json& root_;
  std::span<const Real> values_;
  std::map<std::string, std::shared_ptr<const void>> objects_;
};

template <typename T>
void NodeReader::Ref(Key key, Ptr<T>& value)
{
  visited_.emplace(key);
  value =
    Has(key) ? rebuilder_.Get<T>(node_.at(key).get<std::string>()) : nullptr;
}

void NodeReader::operator()(Key key, ValueBasis& value)
{
  NodeReader reader(rebuilder_, At(key), Path(key));
  value = ValueBasis{};
  value.kind = FromName(KindNames, reader.At("kind"), reader.Path("kind"));
  reader("system", value.system);
  if (reader.Has("scaling")) {
    value.scaling =
      FromName(ScalingNames, reader.At("scaling"), reader.Path("scaling"));
  }
  std::vector<Variance> v;
  for (const auto& entry : reader.At("variance")) {
    v.push_back(FromName(VarianceNames, entry, reader.Path("variance")));
  }
  switch (v.size()) {
    case 0: value.variance = {}; break;
    case 1: value.variance = {v[0]}; break;
    case 2: value.variance = {v[0], v[1]}; break;
    case 3: value.variance = {v[0], v[1], v[2]}; break;
    case 4: value.variance = {v[0], v[1], v[2], v[3]}; break;
    default:
      throw pcms_error("description: the rank at " + reader.Path("variance") +
                       " is above 4");
  }
  value.parity =
    FromName(ParityNames, reader.At("parity"), reader.Path("parity"));
  if (reader.Has("units")) {
    value.units = Units::Parse(reader.At("units").get<std::string>());
  }
  reader.Finish();
}

/// @return the root, its version and keys checked and, with `values`, its
///         value slices tiling them
Json Parse(std::string_view text, const std::vector<Real>* values = nullptr)
{
  auto root = Json::parse(text);
  if (!root.is_object() || root.value("pcms_description", 0) != 1) {
    throw pcms_error("description: pcms_description must be 1");
  }
  static const std::set<std::string, std::less<>> keys{
    "pcms_description", "extra",     "systems",   "geometries",
    "spaces",           "functions", "exchanged", "heavy"};
  for (const auto& item : root.items()) {
    if (!keys.contains(item.key())) {
      throw pcms_error("description: unknown key '" + item.key() +
                       "' in the root");
    }
  }
  if (values == nullptr) {
    return root;
  }
  if (root.at("heavy") !=
      Json{{"dtype", "float64"}, {"count", values->size()}}) {
    throw pcms_error("description: heavy must be float64 of " +
                     std::to_string(values->size()) + " values");
  }
  std::vector<std::pair<std::size_t, std::size_t>> slices;
  for (const auto& item : root.at("functions").items()) {
    if (const auto it = item.value().find("values"); it != item.value().end()) {
      const auto shape = it->at("shape").get<std::vector<std::size_t>>();
      slices.emplace_back(it->at("offset").get<std::size_t>(),
                          shape.size() == 2 ? shape[0] * shape[1] : 0);
    }
  }
  std::sort(slices.begin(), slices.end());
  std::size_t end = 0;
  for (const auto& [offset, size] : slices) {
    end = offset == end && size > 0 ? end + size : values->size() + 1;
  }
  if (end != values->size()) {
    throw pcms_error("description: the value slices do not tile the block");
  }
  return root;
}

// ---- matching -------------------------------------------------------------

[[noreturn]] void Differ(const std::string& path)
{
  throw pcms_error("the function differs from the server's at " + path);
}

/// Compares the client's node `a` with the server's inline node `b`; where
/// `b` has a node, `a` has the id of one in its collections
void Compare(const Json& root, const Json& a, const Json& b,
             const std::string& path, bool sizes)
{
  if (b.is_object() && a.is_string()) {
    static const std::map<char, const char*> collections{{'c', "systems"},
                                                         {'g', "geometries"},
                                                         {'s', "spaces"},
                                                         {'f', "functions"}};
    const auto id = a.get<std::string>();
    const auto collection = collections.find(id.empty() ? ' ' : id[0]);
    if (collection == collections.end() ||
        !root.at(collection->second).contains(id)) {
      Differ(path);
    }
    return Compare(root, root.at(collection->second).at(id), b, path, sizes);
  }
  if (!a.is_object() || !b.is_object()) {
    if (a != b) {
      Differ(path);
    }
    return;
  }
  // units where both have them, as units; unset matches any
  if (a.contains("units") && b.contains("units")) {
    const auto client = Units::Parse(a.at("units").get<std::string>());
    const auto server = Units::Parse(b.at("units").get<std::string>());
    if (!(client == server)) {
      throw pcms_error("the function differs from the server's at " + path +
                       ".units" +
                       UnitsMismatch(ValueBasis{.units = client},
                                     ValueBasis{.units = server}));
    }
  }
  const auto skipped = [&](const std::string& key) {
    return key == "extra" || key == "offset" || key == "units" ||
           (!sizes && key == "shape");
  };
  for (const auto& item : a.items()) {
    if (!skipped(item.key()) && !b.contains(item.key())) {
      Differ(path + "." + item.key());
    }
  }
  for (const auto& item : b.items()) {
    if (skipped(item.key())) {
      continue;
    }
    if (!a.contains(item.key())) {
      Differ(path + "." + item.key());
    }
    Compare(root, a.at(item.key()), item.value(), path + "." + item.key(),
            sizes);
  }
}

template <typename F>
auto Guarded(F f)
{
  try {
    return f();
  } catch (const Json::exception& e) {
    throw pcms_error(std::string("description: ") + e.what());
  }
}

} // namespace

Description Describe(std::span<const FunctionVariant* const> functions)
{
  Writer writer;
  std::vector<Json> exchanged;
  for (const auto* function : functions) {
    exchanged.push_back(writer.Exchanged(*function));
  }
  return writer.Finish(exchanged);
}

std::vector<std::pair<std::string, bool>> Match(
  std::string_view text, const std::map<std::string, FunctionVariant>& own,
  bool sizes)
{
  return Guarded([&] {
    const auto root = Parse(text);
    std::vector<std::pair<std::string, bool>> names;
    for (const auto& id : root.at("exchanged")) {
      const auto& node = root.at("functions").at(id.get<std::string>());
      const auto name = node.at("name").get<std::string>();
      const auto it = own.find(name);
      if (it == own.end() && node.contains("layout")) {
        throw pcms_error(
          "the server has no function '" + name +
          "' and its space cannot be described: " +
          node.value("extra", Json::object()).value("reason", ""));
      }
      if (it != own.end()) {
        Compare(root, node, Writer(true).Exchanged(it->second), name, sizes);
      }
      names.emplace_back(name, it == own.end());
    }
    return names;
  });
}

std::vector<FunctionVariant> Rebuild(const Description& description)
{
  RegisterBuiltinKinds();
  return Guarded([&] {
    const auto root = Parse(description.text, &description.values);
    Rebuilder rebuilder(root, description.values);
    std::vector<FunctionVariant> functions;
    for (const auto& id : root.at("exchanged")) {
      functions.push_back(rebuilder.Exchanged(id.get<std::string>()));
    }
    return functions;
  });
}

} // namespace pcms::detail
