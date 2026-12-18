#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
#include "pcms/configuration.hpp"
#include "pcms/transfer/constrained.hpp"
#include "pcms/transfer/copy.hpp"
#include "pcms/field/coordinate_map.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/field/point_evaluator.hpp"
#include "pcms/transfer/interpolator.hpp"
#include "pcms/transfer/l2_inner_product.hpp"
#include "pcms/transfer/projection.hpp"
#include "pcms/field/out_of_bounds_policy.hpp"
#include "pcms/pythonapi/numpy_array_transform.hpp"
#include "pcms/pythonapi/py_value_types.hpp"
#include "pcms/field/point_evaluator_factory.hpp"
#include "pcms/transfer/transfer_operator.hpp"
#include "pcms/utility/types.hpp"
#include "pcms/geometry/quadrature.hpp"
#include "pcms/transfer/mass_matrix_type.hpp"
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>
#if defined(PCMS_ENABLE_OMEGA_H)
#include "pcms/transfer/omega_h_intersection_quadrature.hpp"
#endif

namespace py = pybind11;

namespace pcms
{

// Defined in bind_field_base.cpp: the analytic function of a callable fn(x)
// in the coordinate system, value basis and components of `like`.
Function<Real> CreatePyAnalyticLike(py::function fn,
                                    const Function<Real>& like);

namespace
{

ControlVariateMethod ToControlVariateMethod(const py::object& value)
{
  if (py::isinstance<NoControlVariate>(value)) {
    return NoControlVariate{};
  }
  if (py::isinstance<CrossFit>(value)) {
    return value.cast<CrossFit>();
  }
  return std::shared_ptr<const TransferOperator<Real>>(
    value.cast<std::shared_ptr<TransferOperator<Real>>>());
}

} // namespace

void bind_transfer_field_module(py::module& m)
{
  py::class_<PointEvaluator<Real>, std::unique_ptr<PointEvaluator<Real>>>(
    m, "PointEvaluator",
    "Evaluates fields at the query points it was created for")
    .def(
      "evaluate",
      [](const PointEvaluator<Real>& self, const Field<Real>& field,
         PyValueView output) {
        WithDeviceOutput(output.values, [&](auto out) {
          self.Evaluate(field,
                        ValueView<Real, DeviceMemorySpace>(output.basis, out));
        });
      },
      py::arg("field"), py::arg("output"),
      "Evaluate the field into `output`, a ValueView over a writeable "
      "C-contiguous float64 array (num_points × num_components) whose basis "
      "must be output_basis() of the field's stored basis")
    .def(
      "evaluate",
      [](const PointEvaluator<Real>& self, const Field<Real>& field,
         py::array output) {
        const ValueBasis basis =
          self.OutputBasis(field.GetData().GetValueBasis());
        RequireScalarForPlainArray("evaluate", basis);
        WithDeviceOutput(output, [&](auto out) {
          self.Evaluate(field, ValueView<Real, DeviceMemorySpace>(basis, out));
        });
      },
      py::arg("field"), py::arg("output").noconvert(),
      "Evaluate a scalar field into a writeable C-contiguous float64 array "
      "(num_points × num_components). A 1D array (num_points,) is accepted "
      "when the output has one component.")
    .def(
      "evaluate_in_basis",
      [](const PointEvaluator<Real>& self, const Field<Real>& field,
         PyValueView output) {
        WithDeviceOutput(output.values, [&](auto out) {
          self.EvaluateInBasis(
            field, ValueView<Real, DeviceMemorySpace>(output.basis, out));
        });
      },
      py::arg("field"), py::arg("output"),
      "Evaluate the field into `output`, a ValueView over a writeable "
      "C-contiguous float64 array (num_points × num_components), in the "
      "basis `output` declares")
    .def(
      "evaluate",
      [](const PointEvaluator<Real>& self, const Field<Real>& field) {
        return CopyToPython(self.Evaluate(field));
      },
      py::arg("field"),
      "The field's values at the query points, a ValueView in "
      "output_basis(field)")
    .def(
      "evaluate_in_basis",
      [](const PointEvaluator<Real>& self, const Field<Real>& field,
         ValueBasis basis) {
        return CopyToPython(self.EvaluateInBasis(field, std::move(basis)));
      },
      py::arg("field"), py::arg("basis"),
      "The field's values at the query points, a ValueView in `basis`; an "
      "unset system is the query points'")
    .def(
      "create_output",
      [](const PointEvaluator<Real>& self, const Field<Real>& field,
         const std::optional<ValueBasis>& basis) {
        return CopyToPython(basis ? self.CreateOutput(field, *basis)
                                  : self.CreateOutput(field));
      },
      py::arg("field"), py::arg("basis") = py::none(),
      "Zeros shaped as the output for the field, a ValueView in `basis` (an "
      "unset system is the query points') or by default in "
      "output_basis(field)")
    .def("num_points", &PointEvaluator<Real>::NumPoints)
    .def("output_basis",
         py::overload_cast<const ValueBasis&>(
           &PointEvaluator<Real>::OutputBasis, py::const_),
         py::arg("stored"),
         "The basis this evaluator writes for a field stored in `stored`")
    .def("output_basis",
         py::overload_cast<const Field<Real>&>(
           &PointEvaluator<Real>::OutputBasis, py::const_),
         py::arg("field"), "The basis this evaluator writes for the field")
    .def(
      "filled_points",
      [](py::object self) {
        return IndicesToNumpy(
          self.cast<const PointEvaluator<Real>&>().FilledPoints(), self);
      },
      "Indices of the query points that get the out-of-bounds fill value, "
      "read-only");

  py::class_<TransferOperator<Real>, std::shared_ptr<TransferOperator<Real>>>(
    m, "TransferOperator")
    .def("apply", &TransferOperator<Real>::Apply, py::arg("source"),
         py::arg("target"), "Transfer the source field onto the target")
    .def(
      "get_target_space",
      [](const TransferOperator<Real>& self) {
        return Immutable<FunctionSpace>{self.GetTargetSpace()};
      },
      "The space of the functions this operator transfers onto")
    .def_property_readonly(
      "properties",
      [](const TransferOperator<Real>& self) { return self.GetProperties(); },
      "What the result guarantees");

  m.def(
    "create_interpolator",
    [](const Immutable<PointEvaluatorFactory>& source,
       const Immutable<FunctionSpace>& target_space, OutOfBoundsPolicy policy) {
      return std::shared_ptr<TransferOperator<Real>>(
        CreateInterpolator<Real>(source.ptr, target_space.ptr, policy));
    },
    py::arg("source"), py::arg("target_space"),
    py::arg("policy") = OutOfBoundsPolicy{},
    "Create an interpolator from any PointEvaluatorFactory (a FunctionSpace or "
    "an operator source such as gradient()) to the target space's DOF "
    "holders. Localization is performed here and cached; call apply() "
    "repeatedly. To transfer across coordinate systems, wrap the source "
    "(create_mapped_space).");

  m.def(
    "interpolate",
    [](const Function<Real>& source, Function<Real>& target) {
      Interpolate(source, target);
    },
    py::arg("source"), py::arg("target"),
    "Interpolate `source` onto `target` once: "
    "create_interpolator(source.get_space(), target.get_space())"
    ".apply(source, target). For repeated transfers, create the interpolator "
    "once.");
  m.def(
    "interpolate",
    [](py::function fn, Function<Real>& target) {
      Interpolate(CreatePyAnalyticLike(std::move(fn), target), target);
    },
    py::arg("source"), py::arg("target"),
    "Interpolate the callable fn(x) onto `target` once: x is an (n, dim) "
    "array of points in target's coordinate system, and fn returns their "
    "values in target's value basis.");

  m.def(
    "create_copy",
    [](const Immutable<FunctionSpace>& source_space,
       const Immutable<FunctionSpace>& target_space) {
      return std::shared_ptr<TransferOperator<Real>>(
        CreateCopy<Real>(source_space.ptr, target_space.ptr));
    },
    py::arg("source_space"), py::arg("target_space"),
    "Create a copy operator for function spaces sharing a layout.");

  // Bound before the projections, which take it as a default argument value.
  py::enum_<MassMatrixType>(m, "MassMatrixType")
    .value("Consistent", MassMatrixType::Consistent,
           "Full Galerkin mass matrix")
    .value("Lumped", MassMatrixType::Lumped,
           "Row-sum lumped diagonal mass matrix (exact diagonal solve; "
           "conserves the integral but adds lumping error)")
    .export_values();

  py::class_<Quadrature>(m, "Quadrature",
                         "Points bound on a geometry, with one weight each")
    .def("num_points",
         [](const Quadrature& self) { return self.points->NumPoints(); });

  m.def(
    "create_gauss_quadrature",
    [](const Immutable<Geometry>& geometry, int order) {
      return CreateGaussQuadrature(geometry.ptr, order);
    },
    py::arg("geometry"), py::arg("order"),
    "The Gauss rule of each cell of the geometry, exact for polynomials of "
    "degree `order`.");

  m.def(
    "create_monte_carlo_quadrature",
    [](const Immutable<Geometry>& geometry, int samples_per_cell,
       std::uint64_t seed) {
      return CreateMonteCarloQuadrature(geometry.ptr, samples_per_cell, seed);
    },
    py::arg("geometry"), py::arg("samples_per_cell"),
    py::arg("seed") = DefaultQuadratureSeed,
    "Uniform random samples in each cell of the geometry.");

#if defined(PCMS_ENABLE_OMEGA_H)
  m.def(
    "create_intersection_quadrature",
    [](const Immutable<Geometry>& source, const Immutable<Geometry>& target,
       int order) {
      return omega_h::CreateIntersectionQuadrature(source.ptr, target.ptr,
                                                   order);
    },
    py::arg("source"), py::arg("target"), py::arg("order"),
    "The quadrature of the intersection of two Omega_h meshes, bound on the "
    "target geometry, exact for polynomials of degree `order` on the pieces.");
#endif

  py::class_<L2Integral>(
    m, "L2Integral",
    "Integrals of the fields of a space by quadrature; collective over the "
    "ranks of the quadrature's geometry")
    .def(
      py::init([](const Immutable<FunctionSpace>& space,
                  const std::optional<Immutable<PointEvaluatorFactory>>& other,
                  std::optional<Quadrature> quadrature) {
        return std::make_unique<L2Integral>(
          space.ptr,
          other ? other->ptr : std::shared_ptr<const PointEvaluatorFactory>{},
          std::move(quadrature));
      }),
      py::arg("space"), py::arg("other") = py::none(),
      py::arg("quadrature") = py::none(),
      "Integrals of fields u of `space` and v of `other` (a space or an "
      "operator on one; None for `space`), by `quadrature` on the space's "
      "geometry (None for the space's own)")
    .def("apply", &L2Integral::Apply, py::arg("u"),
         "The integral of a scalar field")
    .def("inner", &L2Integral::Inner, py::arg("u"), py::arg("v"),
         "The integral of u . v")
    .def("norm_difference", &L2Integral::NormDifference, py::arg("u"),
         py::arg("v"), "The L2 norm of the difference between u and v")
    .def("norm", &L2Integral::Norm, py::arg("u"), "The L2 norm of u")
    .def("measure", &L2Integral::Measure,
         "The measure of the domain by the quadrature, in the physical measure")
    .def("rms", &L2Integral::RMS, py::arg("u"), py::arg("v"),
         "The root mean square of the difference between u and v");

  py::class_<Gauss>(m, "Gauss", "The Gauss rule of each cell of a geometry")
    .def(py::init([](int order) { return Gauss{order}; }),
         py::arg("order") = -1, "-1: chosen by the consumer")
    .def_readwrite("order", &Gauss::order);
  py::class_<MonteCarlo>(m, "MonteCarlo",
                         "Uniform random samples in each cell of a geometry")
    .def(py::init([](int samples_per_cell, std::uint64_t seed) {
           return MonteCarlo{samples_per_cell, seed};
         }),
         py::arg("samples_per_cell") = 1,
         py::arg("seed") = DefaultQuadratureSeed)
    .def_readwrite("samples_per_cell", &MonteCarlo::samples_per_cell)
    .def_readwrite("seed", &MonteCarlo::seed);
  py::class_<Intersection>(
    m, "Intersection",
    "The exact intersection of the cells of two Omega_h geometries")
    .def(py::init<>());
  py::class_<NoControlVariate>(m, "NoControlVariate", "No control variate")
    .def(py::init<>());
  py::class_<CrossFit>(m, "CrossFit",
                       "The cross-fitted control variate of a sampled "
                       "projection")
    .def(py::init([](int folds, std::uint64_t seed, int mls_degree) {
           return CrossFit{folds, seed, mls_degree};
         }),
         py::arg("folds") = 5, py::arg("seed") = DefaultQuadratureSeed,
         py::arg("mls_degree") = -1,
         "mls_degree -1: the Shepard fit E^T W_-k f / E^T W_-k 1; else the "
         "moving least squares fit of that degree")
    .def_readwrite("folds", &CrossFit::folds)
    .def_readwrite("seed", &CrossFit::seed)
    .def_readwrite("mls_degree", &CrossFit::mls_degree);

  py::class_<ControlVariateOptions>(
    m, "ControlVariateOptions",
    "Scale the control field in the sampled residual and the correction "
    "added after the solve. A scale of zero disables the control variate.")
    .def(py::init([](std::optional<ControlVariateMethod> method, Real scale) {
           return ControlVariateOptions{std::move(method), scale};
         }),
         py::arg("method") = py::none(), py::arg("scale") = 1.0,
         "The method is None for automatic selection, NoControlVariate, "
         "CrossFit, or a transfer operator.")
    .def_readwrite("method", &ControlVariateOptions::method)
    .def_readwrite("scale", &ControlVariateOptions::scale);

  py::class_<Moments>(m, "Moments",
                      "The moments of a function: the integrals of u m over "
                      "the monomials m of degree at most `degree` in the "
                      "coordinates of the target, in graded order")
    .def(
      py::init([](int degree, std::optional<Integration> source_integration) {
        return Moments{degree, std::move(source_integration)};
      }),
      py::arg("degree") = -1, py::arg("source_integration") = py::none(),
      "-1: the polynomial degree the target space reproduces, or 0. "
      "`source_integration`: the rule of the source integrals "
      "on the target's geometry; None: the source space's own")
    .def_readwrite("degree", &Moments::degree)
    .def_readwrite("source_integration", &Moments::source_integration);
  py::class_<PreservedFunctions>(
    m, "PreservedFunctions",
    "The integrals of u . q over functions q of the target space")
    .def(py::init([](const std::vector<const Function<Real>*>& functions,
                     std::optional<Integration> source_integration) {
           // the functions are read when a constrained transfer is created
           PreservedFunctions preserved{.source_integration =
                                          std::move(source_integration)};
           for (const auto* f : functions) {
             preserved.functions.emplace_back(f, [](const Function<Real>*) {});
           }
           return preserved;
         }),
         py::arg("functions"), py::arg("source_integration") = py::none(),
         py::keep_alive<1, 2>());
  py::class_<TransferProperties>(m, "TransferProperties",
                                 "What a transfer's result guarantees")
    .def_readonly("preserves", &TransferProperties::preserves,
                  "The Moments and PreservedFunctions the result holds to "
                  "round-off")
    .def_readonly("bounded", &TransferProperties::bounded,
                  "Whether the result stays within the bounds of the "
                  "source's coefficients");

  py::enum_<MomentMonomials>(m, "MomentMonomials")
    .value("Interpolated", MomentMonomials::Interpolated,
           "The monomials interpolated in the target space: the functionals "
           "a constraint on a transfer into it preserves")
    .value("Exact", MomentMonomials::Exact, "The monomials themselves");

  py::class_<MomentResidualValues>(
    m, "MomentResidualValues", "Differences of the moments of two functions")
    .def_property_readonly(
      "residuals",
      [](const MomentResidualValues& self) {
        return PyValueView{self.residuals.GetBasis(),
                           ToNumpy(self.residuals.GetValues())};
      },
      "[monomial][component], in the value basis of the functions")
    .def_property_readonly(
      "exponents",
      [](const MomentResidualValues& self) {
        return ToNumpy(MakeConstRank2View(self.exponents));
      },
      "[monomial][coordinate]: the exponent of each coordinate in each "
      "monomial");

  m.def("moment_residuals", &MomentResiduals, py::arg("source"),
        py::arg("target"), py::arg("moments") = Moments{},
        py::arg("monomials") = MomentMonomials::Interpolated,
        "The differences of the moments of the source and the target, each "
        "integral by its space's quadrature");
  m.def("moment_error", &MomentError, py::arg("source"), py::arg("target"),
        py::arg("moments") = Moments{},
        py::arg("monomials") = MomentMonomials::Interpolated,
        "The 2-norm of moment_residuals");

  py::enum_<LinearSolveOptions::Method>(m, "LinearSolveMethod")
    .value("Automatic", LinearSolveOptions::Method::Automatic,
           "Assembled with PETSc on one rank, MatrixFree otherwise")
    .value("MatrixFree", LinearSolveOptions::Method::MatrixFree,
           "Conjugate gradients preconditioned by the lumped mass")
    .value("Assembled", LinearSolveOptions::Method::Assembled,
           "PETSc KSP on the assembled matrix");
  py::class_<LinearSolveOptions>(m, "LinearSolveOptions",
                                 "How the mass system of a projection is "
                                 "solved")
    .def(py::init([](LinearSolveOptions::Method method, Real relative_tolerance,
                     int max_iterations, std::string petsc_options_prefix) {
           return LinearSolveOptions{method, relative_tolerance, max_iterations,
                                     std::move(petsc_options_prefix)};
         }),
         py::arg("method") = LinearSolveOptions::Method::Automatic,
         py::arg("relative_tolerance") = 1e-12, py::arg("max_iterations") = 0,
         py::arg("petsc_options_prefix") = "")
    .def_readwrite("method", &LinearSolveOptions::method)
    .def_readwrite("relative_tolerance",
                   &LinearSolveOptions::relative_tolerance)
    .def_readwrite("max_iterations", &LinearSolveOptions::max_iterations)
    .def_readwrite("petsc_options_prefix",
                   &LinearSolveOptions::petsc_options_prefix);
  py::class_<MassMatrix>(m, "MassMatrix", "The mass matrix of a projection")
    .def(
      py::init([](MassMatrixType type, std::optional<Integration> integration,
                  LinearSolveOptions solve) {
        return MassMatrix{type, std::move(integration), std::move(solve)};
      }),
      py::arg("type") = MassMatrixType::Consistent,
      py::arg("integration") = py::none(),
      py::arg("solve") = LinearSolveOptions{},
      "`integration`: the rule on the target's geometry (Gauss, "
      "MonteCarlo, Intersection or a Quadrature); None: the target "
      "space's own")
    .def_readwrite("type", &MassMatrix::type)
    .def_readwrite("integration", &MassMatrix::integration)
    .def_readwrite("solve", &MassMatrix::solve);

  m.def(
    "create_projection",
    [](const Immutable<PointEvaluatorFactory>& source,
       const Immutable<FunctionSpace>& target_space, Integration integration,
       const py::object& control_variate, MassMatrix mass,
       OutOfBoundsPolicy policy) {
      ProjectionOptions options{.integration = std::move(integration),
                                .mass = std::move(mass),
                                .policy = policy};
      if (py::isinstance<ControlVariateOptions>(control_variate)) {
        options.control_variate = control_variate.cast<ControlVariateOptions>();
      } else if (!control_variate.is_none()) {
        options.control_variate = ControlVariateOptions{
          .method = ToControlVariateMethod(control_variate)};
      }
      return std::shared_ptr<TransferOperator<Real>>(
        CreateProjection(source.ptr, target_space.ptr, std::move(options)));
    },
    py::arg("source"), py::arg("target_space"),
    py::arg("integration") = Gauss{}, py::arg("control_variate") = py::none(),
    py::arg("mass") = MassMatrix{}, py::arg("policy") = OutOfBoundsPolicy{},
    "Create a Galerkin projection of `source` onto the target space. "
    "`integration`: the right-hand side's rule on the target's geometry "
    "(Gauss, MonteCarlo, Intersection or a Quadrature). `control_variate`: "
    "None (the default: on for a sampled integration), NoControlVariate, "
    "CrossFit, an operator from the source onto the target space, or "
    "ControlVariateOptions to set the method and its scale. "
    "`mass`: a "
    "MassMatrix. The source is evaluated in the target's coordinate system. "
    "Setup is cached; call apply() repeatedly.");

  m.def(
    "create_constrained",
    [](const std::shared_ptr<TransferOperator<Real>>& transfer,
       std::vector<LinearConstraint> constraints) {
      return std::shared_ptr<TransferOperator<Real>>(
        CreateConstrained(transfer, std::move(constraints)));
    },
    py::arg("transfer"), py::arg("constraints"), py::keep_alive<0, 2>(),
    "The orthogonal projection, in L2, of the transfer's result onto the "
    "fields that satisfy `constraints` (a list of Moments and "
    "PreservedFunctions) jointly. Skipped when the transfer already "
    "preserves them.");

  m.def(
    "project",
    [](const Function<Real>& source, Function<Real>& target) {
      Project(source, target);
    },
    py::arg("source"), py::arg("target"),
    "Project `source` onto `target` once: "
    "create_projection(source.get_space(), target.get_space())"
    ".apply(source, target). For repeated transfers, create the projection "
    "once.");
  m.def(
    "project",
    [](py::function fn, Function<Real>& target) {
      Project(CreatePyAnalyticLike(std::move(fn), target), target);
    },
    py::arg("source"), py::arg("target"),
    "Project the callable fn(x) onto `target` once: x is an (n, dim) array of "
    "points in target's coordinate system, and fn returns their values in "
    "target's value basis.");

  m.def(
    "l2_norm_difference",
    [](const Function<Real>& u, const Function<Real>& v) {
      return L2NormDifference(u, v);
    },
    py::arg("u"), py::arg("v"),
    "The L2 norm of u - v on the quadrature of u's space");
  m.def(
    "l2_norm_difference",
    [](const Function<Real>& u, py::function fn) {
      return L2NormDifference(u, CreatePyAnalyticLike(std::move(fn), u));
    },
    py::arg("u"), py::arg("v"),
    "The L2 norm of u - fn on the quadrature of u's space: fn(x) takes an "
    "(n, dim) array of points in u's coordinate system and returns their "
    "values in u's value basis.");
}

} // namespace pcms
