#include <memory>
#include <optional>
#include <string>
#include <vector>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "pcms/utility/coordinate_system.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/pythonapi/py_value_types.hpp"

namespace py = pybind11;

namespace pcms
{

namespace
{

VarianceSignature MakeVarianceSignature(const std::vector<Variance>& v)
{
  switch (v.size()) {
    case 0: return VarianceSignature{};
    case 1: return VarianceSignature{v[0]};
    case 2: return VarianceSignature{v[0], v[1]};
    case 3: return VarianceSignature{v[0], v[1], v[2]};
    case 4: return VarianceSignature{v[0], v[1], v[2], v[3]};
    default: break;
  }
  throw py::value_error("VarianceSignature: rank must be 0.." +
                        std::to_string(VarianceSignature::max_rank) + ", got " +
                        std::to_string(v.size()));
}

std::string Repr(const VarianceSignature& v)
{
  std::string s = "[";
  for (int i = 0; i < v.Rank(); ++i) {
    s += (i > 0 ? ", " : "");
    s += v[i] == Variance::Contravariant ? "Contravariant" : "Covariant";
  }
  return s + "]";
}

std::string Repr(const ValueBasis& b)
{
  if (b.kind == ValueKind::Coordinates) {
    return "<pcms.ValueBasis coordinates " +
           (b.system ? std::string(b.system->Kind()) : std::string("None")) +
           ">";
  }
  if (b.Rank() == 0) {
    return "<pcms.ValueBasis scalar>";
  }
  return "<pcms.ValueBasis " +
         std::string(b.kind == ValueKind::Components ? "components " : "") +
         (b.system ? std::string(b.system->Kind()) : std::string("None")) +
         " " +
         (!b.scaling                                 ? "unset"
          : *b.scaling == ComponentScaling::Physical ? "Physical"
                                                     : "Natural") +
         " " + Repr(b.variance) + ">";
}

// a ValueBasis shorthand of an optional system; None leaves it unset
template <ValueBasis (*Shorthand)(std::shared_ptr<const CoordinateSystem>)>
ValueBasis WithSystem(const std::optional<Immutable<CoordinateSystem>>& system)
{
  return Shorthand(system ? system->ptr : nullptr);
}

} // namespace

void bind_value_view_module(py::module& m)
{
  py::enum_<Variance>(m, "Variance",
                      "Index variance: Contravariant components are on the "
                      "basis dx/dq^i, Covariant on the dual grad q^i")
    .value("Contravariant", Variance::Contravariant)
    .value("Covariant", Variance::Covariant);

  py::enum_<ComponentScaling>(
    m, "ComponentScaling",
    "How components are scaled relative to the coordinate-induced basis")
    .value("Physical", ComponentScaling::Physical,
           "Components on the unit basis; all have the same units")
    .value("Natural", ComponentScaling::Natural,
           "Components on the unscaled coordinate basis");

  py::enum_<ValueKind>(m, "ValueKind", "What the components of a value are")
    .value("Tensor", ValueKind::Tensor)
    .value("Coordinates", ValueKind::Coordinates)
    .value("Components", ValueKind::Components);

  py::enum_<FieldValueType>(m, "FieldValueType")
    .value("Scalar", FieldValueType::Scalar)
    .value("Vector", FieldValueType::Vector)
    .value("Tensor", FieldValueType::Tensor);

  py::class_<VarianceSignature>(m, "VarianceSignature",
                                "The variance of each index of a value")
    .def(py::init<>(), "Rank 0 (scalar)")
    .def(py::init(&MakeVarianceSignature), py::arg("variance"),
         "From a list of Variance, one per index")
    .def("rank", &VarianceSignature::Rank)
    .def("__len__", &VarianceSignature::Rank)
    .def("__getitem__",
         [](const VarianceSignature& self, int i) {
           if (i < 0) {
             i += self.Rank();
           }
           if (i < 0 || i >= self.Rank()) {
             throw py::index_error("VarianceSignature index out of range");
           }
           return self[i];
         })
    .def(
      "__eq__",
      [](const VarianceSignature& a, const VarianceSignature& b) {
        return a == b;
      },
      py::is_operator())
    .def("__repr__", [](const VarianceSignature& self) {
      return "<pcms.VarianceSignature " + Repr(self) + ">";
    });

  auto values = m.def_submodule("values", "Common variance signatures");
  values.attr("Scalar") = values::Scalar;
  values.attr("Vector") = values::Vector;
  values.attr("Covector") = values::Covector;
  values.attr("Tensor") = values::Tensor;
  values.def("Of", &MakeVarianceSignature, py::arg("variance"),
             "Variance signature with the given variance per index");

  py::enum_<UnitSyntax>(m, "UnitSyntax", "The convention of a unit string")
    .value("Default", UnitSyntax::Default)
    .value("CF", UnitSyntax::CF)
    .value("IMAS", UnitSyntax::IMAS);

  py::class_<Units>(m, "Units",
                    "Physical units; without the units feature, the text "
                    "given, never compared or converted")
    .def_static("parse", &Units::Parse, py::arg("text"),
                py::arg("syntax") = UnitSyntax::Default)
    .def("__str__", &Units::ToString)
    .def(
      "__repr__",
      [](const Units& self) { return "<pcms.Units " + self.ToString() + ">"; })
    .def(
      "__eq__", [](const Units& a, const Units& b) { return a == b; },
      py::is_operator());

  py::class_<ValueBasis>(
    m, "ValueBasis",
    "The basis a value's components are expressed in. The default is the "
    "scalar basis; vectors and tensors state their scaling.")
    .def(py::init([](const std::optional<Immutable<CoordinateSystem>>& system,
                     std::optional<ComponentScaling> scaling,
                     VarianceSignature variance, ValueKind kind,
                     std::optional<Units> units) {
           return ValueBasis{.system = system ? system->ptr : nullptr,
                             .scaling = scaling,
                             .variance = variance,
                             .kind = kind,
                             .units = std::move(units)};
         }),
         py::arg("system") = py::none(), py::arg("scaling") = py::none(),
         py::arg("variance") = VarianceSignature{},
         py::arg("kind") = ValueKind::Tensor, py::arg("units") = py::none())
    .def_property(
      "system", [](const ValueBasis& self) { return ToPython(self.system); },
      [](ValueBasis& self,
         const std::optional<Immutable<CoordinateSystem>>& system) {
        self.system = system ? system->ptr : nullptr;
      })
    .def_readwrite("scaling", &ValueBasis::scaling)
    .def_readwrite("variance", &ValueBasis::variance)
    .def_readwrite("kind", &ValueBasis::kind)
    .def_readwrite("units", &ValueBasis::units)
    .def("rank", &ValueBasis::Rank)
    .def_static("scalar", &ValueBasis::Scalar)
    .def_static("natural_vector", WithSystem<&ValueBasis::NaturalVector>,
                py::arg("system") = py::none())
    .def_static("physical_vector", WithSystem<&ValueBasis::PhysicalVector>,
                py::arg("system") = py::none())
    .def_static("natural_covector", WithSystem<&ValueBasis::NaturalCovector>,
                py::arg("system") = py::none())
    .def_static("physical_covector", WithSystem<&ValueBasis::PhysicalCovector>,
                py::arg("system") = py::none())
    .def(
      "__eq__", [](const ValueBasis& a, const ValueBasis& b) { return a == b; },
      py::is_operator(), "Whether the two bases describe the same components")
    .def("__repr__", [](const ValueBasis& self) { return Repr(self); });

  py::class_<PyValueView>(m, "ValueView",
                          "Values (num_points × num_components) tagged with "
                          "the basis their components are in")
    .def(py::init([](const ValueBasis& basis, const py::object& values) {
           py::array array = py::array::ensure(values);
           if (!array) {
             throw py::type_error("ValueView: values must be array-like");
           }
           if (array.ndim() != 2) {
             throw py::value_error("ValueView: expected a 2D array, got a " +
                                   std::to_string(array.ndim()) + "D array");
           }
           detail::ValidateValueSemantics(basis,
                                          static_cast<int>(array.shape(1)));
           return PyValueView{basis, array};
         }),
         py::arg("basis"), py::arg("values"),
         "Tag a 2D array with a basis. The array is not copied: a ValueView "
         "passed as an output is written in place.")
    .def("get_basis", [](const PyValueView& self) { return self.basis; })
    .def("get_values", [](const PyValueView& self) { return self.values; })
    .def("rank", [](const PyValueView& self) { return self.basis.Rank(); })
    .def("get_value_type",
         [](const PyValueView& self) {
           return pcms::detail::ValueTypeOfRank(self.basis.Rank());
         })
    .def(
      "extent",
      [](const PyValueView& self, int r) {
        if (r < 0 || r > 1) {
          throw py::index_error("ValueView.extent: rank must be 0 or 1");
        }
        return self.values.shape(r);
      },
      py::arg("r"))
    .def("size", [](const PyValueView& self) { return self.values.size(); })
    .def(
      "__array__",
      [](const PyValueView& self, const py::object& dtype,
         const py::object& copy) {
        auto np = py::module_::import("numpy");
        if (!copy.is_none() && copy.cast<bool>()) {
          return np.attr("array")(self.values, dtype);
        }
        return np.attr("asarray")(self.values, dtype);
      },
      py::arg("dtype") = py::none(), py::arg("copy") = py::none(),
      "The values, so numpy functions accept a ValueView")
    .def("__repr__", [](const PyValueView& self) {
      return "<pcms.ValueView " + std::to_string(self.values.shape(0)) + "x" +
             std::to_string(self.values.shape(1)) + " " + Repr(self.basis) +
             ">";
    });
}

} // namespace pcms
