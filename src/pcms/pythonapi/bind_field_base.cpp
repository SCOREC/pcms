#include <algorithm>
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "pcms/field/analytic_function.hpp"
#include "pcms/field/coordinate_map.hpp"
#include "pcms/utility/coordinate_system.hpp"
#include "pcms/utility/coordinate_systems/cartesian.hpp"
#include "pcms/utility/coordinate_view.hpp"
#include "pcms/geometry/bound_points.hpp"
#include "pcms/field/differential_operator.hpp"
#include "pcms/backends/uniform_grid/geometry.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/field_data.hpp"
#include "pcms/field/field_layout.hpp"
#include "pcms/field/field_ops.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/function_spaces.hpp"
#include "pcms/field/derivative_source.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/field/query_points.hpp"
#include "pcms/field/value_view.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/utility/arrays.hpp"
#include "pcms/utility/detail/arrays.hpp"
#include "pcms/utility/uniform_grid.hpp"
#include "pcms/pythonapi/numpy_array_transform.hpp"
#include "pcms/pythonapi/py_value_types.hpp"

namespace py = pybind11;

namespace pcms
{

namespace
{

void SetDOFHolderData(Field<Real>& self, const PyValueView& v)
{
  auto array = NumpyInput<Real>::ensure(v.values);
  if (!array) {
    throw py::type_error("set_dof_holder_data: values must be float64");
  }
  self.SetDOFHolderDataHost(ValueView<const Real, HostMemorySpace>(
    v.basis, NumpyToHostView<2, Real>(array)));
}

/// Return the Python handle of a geometry (None for a null geometry).
py::object GeometryToPython(const std::shared_ptr<const Geometry>& geometry)
{
  if (geometry == nullptr) {
    return py::none();
  }
  return py::cast(Immutable<Geometry>{geometry});
}

/// The methods a source of evaluators has, on the handle of a
/// PointEvaluatorFactory or of a FunctionSpace (which is one, and converts to
/// it where a source is taken).
template <typename Handle>
void BindEvaluatorFactoryMethods(py::class_<Handle>& cls)
{
  cls
    .def(
      "get_geometry",
      [](const Handle& self) {
        return GeometryToPython(self.ptr->GetGeometry());
      },
      "The geometry whose BoundPoints this source accepts; bind query points "
      "with its bind()")
    .def(
      "create_point_evaluator",
      [](const Handle& self, const Immutable<BoundPoints>& bound,
         DifferentialOperator op) {
        return self.ptr->template CreatePointEvaluator<Real>(bound.ptr, op);
      },
      py::arg("bound"), py::arg("op") = DifferentialOperator::Value,
      "Create an evaluator at the points of `bound` (a result of bind() on "
      "this source's geometry) that applies `op`: the values for "
      "DifferentialOperator.Value, the covariant derivative for "
      "DifferentialOperator.CovariantDerivative")
    .def(
      "supports",
      [](const Handle& self, DifferentialOperator op) {
        return self.ptr->Supports(op);
      },
      py::arg("op"), "Whether create_point_evaluator accepts `op`");
}

/// The data of an analytic function given by a Python callable fn(x): one
/// call per evaluation with the found points copied to the host as an
/// (n, dim) float64 array; the (n,) or (n, num_components) result is copied
/// back.
class PyAnalyticData final : public detail::AnalyticDataBase<Real>
{
public:
  PyAnalyticData(py::function fn, ValueBasis basis)
    : AnalyticDataBase<Real>(std::move(basis)), fn_(std::move(fn))
  {
  }

  PyAnalyticData(const PyAnalyticData&) = delete;
  PyAnalyticData& operator=(const PyAnalyticData&) = delete;

  ~PyAnalyticData() noexcept override
  {
    py::gil_scoped_acquire gil;
    fn_ = py::function();
  }

  void Evaluate(Rank2View<const Real, DeviceMemorySpace> x,
                Rank1View<const LO, DeviceMemorySpace> found,
                Rank2View<Real, DeviceMemorySpace> v) const override
  {
    const auto num_found = static_cast<py::ssize_t>(found.extent(0));
    const auto dim = static_cast<py::ssize_t>(x.extent(1));
    const auto num_components = static_cast<py::ssize_t>(v.extent(1));
    Kokkos::View<Real**, DeviceMemorySpace> staged_points(
      Kokkos::view_alloc(Kokkos::WithoutInitializing, "analytic_points"),
      x.extent(0), x.extent(1));
    detail::CopyDeviceRank2ViewToDeviceView(staged_points, x);
    const auto points =
      Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, staged_points);
    const Kokkos::View<const LO*, DeviceMemorySpace> rows_device(
      found.data_handle(), found.extent(0));
    const auto rows =
      Kokkos::create_mirror_view_and_copy(HostMemorySpace{}, rows_device);

    py::gil_scoped_acquire gil;
    py::array_t<Real> x_host({num_found, dim});
    auto x_out = x_host.mutable_unchecked<2>();
    for (py::ssize_t k = 0; k < num_found; ++k) {
      for (py::ssize_t d = 0; d < dim; ++d) {
        x_out(k, d) = points(rows(k), d);
      }
    }
    const py::object returned = fn_(x_host);
    const py::array result = py::array::ensure(returned);
    if (!result ||
        (result.dtype().kind() != 'f' && result.dtype().kind() != 'i' &&
         result.dtype().kind() != 'u')) {
      throw py::type_error("analytic function: fn(x) must return a real "
                           "numeric array, got " +
                           std::string(py::str(py::type::of(returned))));
    }
    const bool fits = (result.ndim() == 1 && num_components == 1) ||
                      (result.ndim() == 2 && result.shape(1) == num_components);
    if (!fits || result.shape(0) != num_found) {
      throw py::value_error(
        "analytic function: fn(x) returned shape " +
        detail::ShapeString(result) + " for " + std::to_string(num_found) +
        " points, expected (" + std::to_string(num_found) + ", " +
        std::to_string(num_components) + ")" +
        (num_components == 1 ? " or (" + std::to_string(num_found) + ",)"
                             : ""));
    }
    const auto values = NumpyInput<Real>::ensure(result);
    Kokkos::View<Real**, DeviceMemorySpace> found_values(
      Kokkos::view_alloc(Kokkos::WithoutInitializing, "analytic_values"),
      num_found, num_components);
    detail::CopyHostRank2ViewToDeviceView(
      found_values,
      NumpyToHostComponentView(values, static_cast<LO>(num_components)));
    detail::ScatterRows(MakeConstRank2View(found_values), rows_device, v);
  }

private:
  py::function fn_;
};

Function<Real> CreatePyAnalyticFunction(const AnalyticSpace& space,
                                        py::function fn, std::string name)
{
  return space.CreateFunction<Real>(
    FieldMetadata{.name = std::move(name)},
    std::unique_ptr<FieldData<Real>>(
      std::make_unique<PyAnalyticData>(std::move(fn), space.GetValueBasis())));
}

const AnalyticSpace& AsAnalyticSpace(const Immutable<FunctionSpace>& space)
{
  const auto* analytic = dynamic_cast<const AnalyticSpace*>(space.ptr.get());
  if (analytic == nullptr) {
    throw pcms_error("create_function(fn): only an analytic space "
                     "(create_analytic_space) creates functions from a "
                     "callable");
  }
  return *analytic;
}

} // namespace

Function<Real> CreatePyAnalyticLike(py::function fn, const Function<Real>& like)
{
  return CreatePyAnalyticFunction(
    *CreateAnalyticSpace(like.GetSpace().GetCoordinateSystem(),
                         like.GetData().GetValueBasis(),
                         like.GetLayout().GetNumComponents()),
    std::move(fn), "analytic");
}

void bind_create_field_module(py::module& m)
{
  ImmutableClass<FieldLayout>(m, "FieldLayout",
                              "How a field's DOF holders are laid out")
    .def("get_num_components",
         [](const Immutable<FieldLayout>& self) {
           return self.ptr->GetNumComponents();
         })
    .def(
      "get_num_dof_holder",
      [](const Immutable<FieldLayout>& self) {
        return self.ptr->GetNumDofHolder();
      },
      "Number of DOF holders this rank owns")
    .def("get_num_global_dof_holder",
         [](const Immutable<FieldLayout>& self) {
           return self.ptr->GetNumGlobalDofHolder();
         })
    .def("get_dimension",
         [](const Immutable<FieldLayout>& self) {
           return self.ptr->GetDimension();
         })
    .def("is_distributed",
         [](const Immutable<FieldLayout>& self) {
           return self.ptr->IsDistributed();
         })
    .def(
      "get_coordinate_system",
      [](const Immutable<FieldLayout>& self) {
        return ToPython(self.ptr->GetCoordinateSystem());
      },
      "What this layout's DOF-holder coordinates mean")
    .def(
      "get_dof_holder_coordinates",
      [](py::object self) {
        return ToPyCoordinateView(self.cast<const Immutable<FieldLayout>&>()
                                    .ptr->GetDOFHolderCoordinates(),
                                  self);
      },
      "The owned DOF-holder coordinates (num_dof_holders × dim), read-only");

  py::class_<FieldData<Real>>(m, "FieldData", "A field's stored values")
    .def("get_value_type", &FieldData<Real>::GetValueType)
    .def("get_value_basis", &FieldData<Real>::GetValueBasis,
         "The basis the stored components are in");

  py::class_<Field<Real>>(
    m, "Field", "DOF-holder values together with the layout that orders them")
    .def("get_name", &Field<Real>::GetName)
    .def("get_layout",
         [](const Field<Real>& self) {
           return Immutable<FieldLayout>{self.GetLayoutPtr()};
         })
    .def(
      "get_data",
      [](Field<Real>& self) -> FieldData<Real>& { return self.GetData(); },
      py::return_value_policy::reference_internal)
    .def(
      "get_dof_holder_data",
      [](py::object self) {
        return ToPyValueView(self.cast<const Field<Real>&>().GetDOFHolderData(),
                             self);
      },
      "The DOF-holder values (num_dof_holders × num_components) as a "
      "ValueView whose array is read-only. When the field's data is in host "
      "memory the array shares it, so it reflects later writes; otherwise it "
      "is a copy.")
    .def("set_dof_holder_data", &SetDOFHolderData, py::arg("data"),
         "Set the DOF-holder values from a ValueView (num_dof_holders × "
         "num_components) whose basis must match the field's")
    .def(
      "set_dof_holder_data",
      [](Field<Real>& self, const NumpyInput<Real>& data) {
        const ValueBasis& basis = self.GetData().GetValueBasis();
        RequireScalarForPlainArray("set_dof_holder_data", basis);
        self.SetDOFHolderDataHost(ValueView<const Real, HostMemorySpace>(
          basis,
          NumpyToHostComponentView<Real>(data, PerEntityComponents(data))));
      },
      py::arg("data"),
      "Set a scalar field's DOF-holder values from a plain 2D array "
      "(num_dof_holders × num_components). A 1D array (num_dof_holders,) is "
      "accepted when the field has one component.")
    .def(
      "set_dof_holder_data_unchecked",
      [](Field<Real>& self, const NumpyInput<Real>& data) {
        const auto& layout = self.GetLayout();
        const LO num_dof_holders = layout.GetNumDofHolder();
        auto view =
          NumpyToHostComponentView<Real>(data, layout.GetNumComponents());
        if (view.extent(0) != static_cast<size_t>(num_dof_holders)) {
          throw std::invalid_argument(
            "set_dof_holder_data_unchecked: data must have " +
            std::to_string(num_dof_holders) + " rows, got " +
            std::to_string(view.extent(0)));
        }
        self.SetDOFHolderDataUncheckedHost(view);
      },
      py::arg("data"),
      "Set the DOF-holder values without checking their basis (the shape is "
      "still checked). A 1D array (num_dof_holders,) is accepted when the "
      "field has one component.");

  py::class_<Function<Real>, Field<Real>>(
    m, "Function", "A Field that knows its FunctionSpace")
    .def("get_space", [](const Function<Real>& self) {
      return Immutable<FunctionSpace>{self.GetSpacePtr()};
    });

  m.def(
    "min", [](const Field<Real>& x) { return Min(x); }, py::arg("field"),
    "The smallest coefficient of the field over the coefficients every rank "
    "owns, all components together; collective over the field's ranks");
  m.def(
    "max", [](const Field<Real>& x) { return Max(x); }, py::arg("field"),
    "The largest coefficient of the field, as min");
  m.def(
    "min_max", [](const Field<Real>& x) { return MinMax(x); }, py::arg("field"),
    "(min(field), max(field)), with one reduction");

  ImmutableClass<Geometry>(
    m, "Geometry",
    "The coordinates of a set of entities (a mesh, a grid, a point cloud) and "
    "the point search; function spaces are created on it")
    .def("get_coordinate_system",
         [](const Immutable<Geometry>& g) {
           return ToPython(g.ptr->GetCoordinateSystem());
         })
    .def(
      "bind",
      [](const Immutable<Geometry>& g, const PyCoordinateView& coords,
         OutOfBoundsPolicy policy) {
        // the BoundPoints copies the points
        auto device = CopyCoordinatesToDevice(coords);
        return Immutable<BoundPoints>{g.ptr->Bind(device.view, policy)};
      },
      py::arg("coordinates"), py::arg("policy") = OutOfBoundsPolicy{},
      "Localize the points of a CoordinateView in get_coordinate_system() "
      "(points in another system: bind the geometry of a mapped space, "
      "create_mapped_space); the search is done once here")
    .def(
      "bind",
      [](const Immutable<Geometry>& g, const Immutable<FunctionSpace>& space,
         OutOfBoundsPolicy policy) {
        return Immutable<BoundPoints>{
          g.ptr->Bind(space.ptr->GetDOFHolderCoordinates(),
                      DOFHolderOwners(*space.ptr->GetLayout()), policy)};
      },
      py::arg("space"), py::arg("policy") = OutOfBoundsPolicy{},
      "Bind the DOF-holder coordinates of `space`; a space whose DOF holders "
      "are entities of this geometry binds them with owner hints, which are "
      "verified");

  // one submodule per backend namespace (pcms::uniform_grid ->
  // pcms.uniform_grid); the others are in their own files
  auto uniform_grid_module =
    m.def_submodule("uniform_grid", "Uniform-grid backend");

  auto def_create_geometry = [&](auto dim) {
    using Grid = UniformGrid<decltype(dim)::value>;
    uniform_grid_module.def(
      "create_geometry",
      [](const Grid& grid,
         const std::optional<Immutable<CoordinateSystem>>& system) {
        return Immutable<Geometry>{
          uniform_grid::CreateGeometry(grid, CartesianIfNone(system))};
      },
      py::arg("grid"), py::arg("system") = py::none(),
      "Create the geometry of a 1D, 2D or 3D uniform grid; the coordinate "
      "system defaults to Cartesian");
  };
  def_create_geometry(std::integral_constant<unsigned, 1>{});
  def_create_geometry(std::integral_constant<unsigned, 2>{});
  def_create_geometry(std::integral_constant<unsigned, 3>{});

  ImmutableClass<BoundPoints>(
    m, "BoundPoints",
    "A set of query points localized on a geometry; evaluators created from "
    "it share its search")
    .def(
      "get_geometry",
      [](const Immutable<BoundPoints>& self) {
        return GeometryToPython(self.ptr->GetGeometry());
      },
      "The geometry the points were localized on")
    .def(
      "num_points",
      [](const Immutable<BoundPoints>& self) { return self.ptr->NumPoints(); })
    .def_property_readonly(
      "policy",
      [](const Immutable<BoundPoints>& self) { return self.ptr->Policy(); })
    .def(
      "found_points",
      [](py::object self) {
        return IndicesToNumpy(
          self.cast<const Immutable<BoundPoints>&>().ptr->FoundPoints(), self);
      },
      "Indices of the query points the source evaluates, read-only")
    .def(
      "missing_points",
      [](py::object self) {
        return IndicesToNumpy(
          self.cast<const Immutable<BoundPoints>&>().ptr->MissingPoints(),
          self);
      },
      "Indices of the query points the source does not evaluate, read-only");

  py::enum_<DifferentialOperator>(m, "DifferentialOperator",
                                  "The quantity a point evaluator computes")
    .value("Value", DifferentialOperator::Value)
    .value("CovariantDerivative", DifferentialOperator::CovariantDerivative)
    .value("SecondCovariantDerivative",
           DifferentialOperator::SecondCovariantDerivative)
    .value("PartialDerivative", DifferentialOperator::PartialDerivative)
    .value("SecondPartialDerivative",
           DifferentialOperator::SecondPartialDerivative)
    .value("Divergence", DifferentialOperator::Divergence)
    .value("Curl", DifferentialOperator::Curl);

  auto factory = ImmutableClass<PointEvaluatorFactory>(
    m, "PointEvaluatorFactory",
    "Creates evaluators at the points of BoundPoints of its geometry");
  BindEvaluatorFactoryMethods(factory);

  py::class_<QueryPoints>(
    m, "QueryPoints",
    "Evaluation at points that move between calls: locate() binds the points "
    "and rebinds them in place after; evaluate() creates the evaluator of a "
    "function on first use after each locate()")
    .def(py::init(
           [](const Immutable<Geometry>& geometry, OutOfBoundsPolicy policy) {
             return std::make_unique<QueryPoints>(geometry.ptr, policy);
           }),
         py::arg("geometry"), py::arg("policy") = OutOfBoundsPolicy{})
    .def(
      "locate",
      [](QueryPoints& self, const PyCoordinateView& coords) {
        // the BoundPoints copies the points
        auto device = CopyCoordinatesToDevice(coords);
        self.Locate(device.view);
      },
      py::arg("coordinates"),
      "Locate the points of a CoordinateView (as Geometry.bind takes them), "
      "reusing the previous points' storage when nothing else holds it")
    .def(
      "evaluate",
      [](QueryPoints& self, const Function<Real>& function, PyValueView output,
         DifferentialOperator op) {
        WithDeviceOutput(output.values, [&](auto out) {
          self.Evaluate(function,
                        ValueView<Real, DeviceMemorySpace>(output.basis, out),
                        op);
        });
      },
      py::arg("function"), py::arg("output"),
      py::arg("op") = DifferentialOperator::Value,
      "Evaluate `op` of the function at the located points into `output`, a "
      "ValueView as PointEvaluator.evaluate takes it")
    .def(
      "evaluate",
      [](QueryPoints& self, const Function<Real>& function, py::array output,
         DifferentialOperator op) {
        const ValueBasis basis = function.GetData().GetValueBasis();
        RequireScalarForPlainArray("evaluate", basis);
        WithDeviceOutput(output, [&](auto out) {
          self.Evaluate(function,
                        ValueView<Real, DeviceMemorySpace>(basis, out), op);
        });
      },
      py::arg("function"), py::arg("output").noconvert(),
      py::arg("op") = DifferentialOperator::Value,
      "Evaluate the values of a scalar function at the located points into a "
      "writeable C-contiguous float64 array (num_points × num_components)")
    .def(
      "evaluate",
      [](QueryPoints& self, const Function<Real>& function,
         DifferentialOperator op) {
        return CopyToPython(self.Evaluate(function, op));
      },
      py::arg("function"), py::arg("op") = DifferentialOperator::Value,
      "`op` of the function at the located points, a ValueView")
    .def(
      "create_output",
      [](QueryPoints& self, const Function<Real>& function,
         DifferentialOperator op) {
        return CopyToPython(self.CreateOutput(function, op));
      },
      py::arg("function"), py::arg("op") = DifferentialOperator::Value,
      "Zeros shaped and tagged as the output of evaluate(function, output, "
      "op); a locate() that changes the number of points needs a new one")
    .def_property_readonly(
      "bound",
      [](const QueryPoints& self) -> std::optional<Immutable<BoundPoints>> {
        if (self.Bound() == nullptr) {
          return std::nullopt;
        }
        return Immutable<BoundPoints>{self.Bound()};
      },
      "The BoundPoints of the located points, or None before locate(); while "
      "it is held, the next locate() binds anew instead of reusing it");

  m.def(
    "evaluate",
    [](const Function<Real>& function, const PyCoordinateView& points,
       PyValueView output, DifferentialOperator op, OutOfBoundsPolicy policy) {
      auto device = CopyCoordinatesToDevice(points);
      WithDeviceOutput(output.values, [&](auto out) {
        Evaluate(function, device.view,
                 ValueView<Real, DeviceMemorySpace>(output.basis, out), op,
                 policy);
      });
    },
    py::arg("function"), py::arg("points"), py::arg("output"),
    py::arg("op") = DifferentialOperator::Value,
    py::arg("policy") = OutOfBoundsPolicy{},
    "Evaluate `op` of the function at the points of a CoordinateView into "
    "`output`, a ValueView; binds the points on every call (use QueryPoints "
    "for repeated evaluation)");
  m.def(
    "evaluate",
    [](const Function<Real>& function, const PyCoordinateView& points,
       py::array output, DifferentialOperator op, OutOfBoundsPolicy policy) {
      const ValueBasis basis = function.GetData().GetValueBasis();
      RequireScalarForPlainArray("evaluate", basis);
      auto device = CopyCoordinatesToDevice(points);
      WithDeviceOutput(output, [&](auto out) {
        Evaluate(function, device.view,
                 ValueView<Real, DeviceMemorySpace>(basis, out), op, policy);
      });
    },
    py::arg("function"), py::arg("points"), py::arg("output").noconvert(),
    py::arg("op") = DifferentialOperator::Value,
    py::arg("policy") = OutOfBoundsPolicy{},
    "Evaluate the values of a scalar function at the points of a "
    "CoordinateView into a writeable C-contiguous float64 array; binds the "
    "points on every call (use QueryPoints for repeated evaluation)");
  m.def(
    "evaluate",
    [](const Function<Real>& function, const PyCoordinateView& points,
       DifferentialOperator op, OutOfBoundsPolicy policy) {
      auto device = CopyCoordinatesToDevice(points);
      return CopyToPython(Evaluate(function, device.view, op, policy));
    },
    py::arg("function"), py::arg("points"),
    py::arg("op") = DifferentialOperator::Value,
    py::arg("policy") = OutOfBoundsPolicy{},
    "`op` of the function at the points of a CoordinateView, a ValueView; "
    "binds the points on every call (use QueryPoints for repeated "
    "evaluation)");

  m.def(
    "covariant_derivative",
    [](const Immutable<PointEvaluatorFactory>& source) {
      return Immutable<PointEvaluatorFactory>{
        pcms::CovariantDerivative(source.ptr)};
    },
    py::arg("source"),
    "A source whose evaluators write the covariant derivative of the field "
    "they are given; "
    "it accepts the BoundPoints of `source`'s geometry");

  m.def(
    "divergence",
    [](const Immutable<PointEvaluatorFactory>& source) {
      return Immutable<PointEvaluatorFactory>{pcms::Divergence(source.ptr)};
    },
    py::arg("source"),
    "A source whose evaluators write the divergence of the field they are "
    "given; it accepts the BoundPoints of `source`'s geometry");

  m.def(
    "curl",
    [](const Immutable<PointEvaluatorFactory>& source) {
      return Immutable<PointEvaluatorFactory>{pcms::Curl(source.ptr)};
    },
    py::arg("source"),
    "A source whose evaluators write the curl of the field they are given; it "
    "accepts the BoundPoints of `source`'s geometry");

  auto space = ImmutableClass<FunctionSpace>(m, "FunctionSpace");
  BindEvaluatorFactoryMethods(space);
  // a FunctionSpace is accepted where a PointEvaluatorFactory is
  factory.def(py::init([](const Immutable<FunctionSpace>& s) {
    return Immutable<PointEvaluatorFactory>{s.ptr};
  }));
  py::implicitly_convertible<Immutable<FunctionSpace>,
                             Immutable<PointEvaluatorFactory>>();
  space
    .def(
      "create_function",
      [](const Immutable<FunctionSpace>& self, std::string name,
         VarianceSignature variance,
         const std::optional<Immutable<CoordinateSystem>>& system,
         std::optional<ComponentScaling> scaling, std::optional<Units> units) {
        return self.ptr->CreateFunction<Real>(
          std::move(name), {.system = system ? system->ptr : nullptr,
                            .scaling = scaling,
                            .variance = variance,
                            .units = std::move(units)});
      },
      py::arg("name") = "", py::arg("variance") = values::Scalar,
      py::arg("system") = py::none(), py::arg("scaling") = py::none(),
      py::arg("units") = py::none(),
      "Create a Function in this space. Vector and tensor values are in "
      "`system`'s basis (default: this space's coordinate system), with "
      "`scaling` required when that system admits both scalings.")
    .def(
      "create_function",
      [](const Immutable<FunctionSpace>& self, std::string name,
         const ValueBasis& basis) {
        return self.ptr->CreateFunction<Real>(std::move(name), basis);
      },
      py::arg("name"), py::arg("basis"),
      "Create a Function in this space whose values are in `basis`; an unset "
      "system is this space's, an unset scaling Physical on an orthonormal "
      "system.")
    .def(
      "create_function",
      [](const Immutable<FunctionSpace>& self, std::string name,
         py::function fn) {
        return CreatePyAnalyticFunction(AsAnalyticSpace(self), std::move(fn),
                                        std::move(name));
      },
      py::arg("name"), py::arg("fn"),
      "Create the function `name` of an analytic space given by fn(x): x is "
      "an (n, dim) float64 array of points in the space's coordinate system, "
      "and fn returns their values, shaped (n,) or (n, num_components). "
      "Called once per evaluation, on the host.")
    .def(
      "create_function",
      [](const Immutable<FunctionSpace>& self, py::function fn) {
        return CreatePyAnalyticFunction(AsAnalyticSpace(self), std::move(fn),
                                        "");
      },
      py::arg("fn"), "create_function('', fn)")
    .def("get_layout",
         [](const Immutable<FunctionSpace>& self) {
           return Immutable<FieldLayout>{self.ptr->GetLayout()};
         })
    .def(
      "get_coordinate_system",
      [](const Immutable<FunctionSpace>& self) {
        return ToPython(self.ptr->GetCoordinateSystem());
      },
      "The coordinate system of the space's geometry");

  // Backend selecting the underlying field layout. The conservative-projection
  // transfer operators require the native Omega_h backend.
  py::enum_<LagrangeBackend>(m, "LagrangeBackend")
    .value("MeshFields", LagrangeBackend::MeshFields,
           "MeshFields-backed layout (default when MeshFields is enabled)")
    .value("OmegaH", LagrangeBackend::OmegaH,
           "Native Omega_h Lagrange layout (required by the conservative and "
           "Monte Carlo projection transfer operators)");

  // The spaces keep their geometry alive, and with it the mesh of an Omega_h
  // geometry.
  m.def(
    "create_lagrange_space",
    [](const Immutable<Geometry>& geometry, int order, int num_components,
       LagrangeBackend backend, std::string layout_name, bool identify_seams) {
      return Immutable<FunctionSpace>{CreateLagrangeSpace(
        geometry.ptr, order, num_components,
        LagrangeOptions{.backend = backend,
                        .layout_name = std::move(layout_name),
                        .identify_seams = identify_seams})};
    },
    py::arg("geometry"), py::arg("order"), py::arg("num_components"),
    py::arg("backend") = DefaultLagrangeBackend, py::arg("layout_name") = "",
    py::arg("identify_seams") = true,
    "Create a Lagrange FunctionSpace of order `order` on an Omega_h geometry "
    "(backend OmegaH: orders 0 and 1; MeshFields: orders 1 and 2) or a "
    "uniform-grid geometry (orders 0 and 1, `backend` ignored); spaces on one "
    "geometry accept each other's BoundPoints. identify_seams: on a uniform "
    "grid, the end nodes along a periodic axis it spans are one node.");

  m.def(
    "create_mapped_space",
    [](const Immutable<FunctionSpace>& space,
       const Immutable<CoordinateMap>& to_source) {
      return Immutable<FunctionSpace>{
        CreateMappedSpace(space.ptr, to_source.ptr)};
    },
    py::arg("space"), py::arg("to_source"),
    "The fields of `space` seen from the source system of `to_source`: its "
    "geometry binds points in that system; use it as the source of a "
    "transfer across coordinate systems");

  m.def(
    "create_analytic_space",
    [](const Immutable<CoordinateSystem>& system,
       const std::optional<ValueBasis>& basis, int num_components) {
      return Immutable<FunctionSpace>{CreateAnalyticSpace(
        system.ptr, basis.value_or(ValueBasis{}), num_components)};
    },
    py::arg("system"), py::arg("basis") = py::none(),
    py::arg("num_components") = 1,
    "The space of evaluation-only functions on all of `system`'s space, in "
    "`basis` (default scalar); create_function(name, fn) creates one. Transfer "
    "its "
    "functions with create_interpolator or create_projection.");

  m.def(
    "create_analytic_function",
    [](py::function fn, const Immutable<CoordinateSystem>& system,
       const std::optional<ValueBasis>& basis, int num_components) {
      return CreatePyAnalyticFunction(
        *CreateAnalyticSpace(system.ptr, basis.value_or(ValueBasis{}),
                             num_components),
        std::move(fn), "analytic");
    },
    py::arg("fn"), py::arg("system"), py::arg("basis") = py::none(),
    py::arg("num_components") = 1,
    "create_analytic_space(system, basis, num_components)"
    ".create_function('analytic', fn)");

  m.def(
    "create_spline_space",
    [](const Immutable<Geometry>& geometry) {
      return Immutable<FunctionSpace>{CreateSplineSpace(geometry.ptr)};
    },
    py::arg("geometry"),
    "Create a cubic (1D) or bicubic (2D) spline FunctionSpace on a "
    "uniform-grid geometry");
}

} // namespace pcms
