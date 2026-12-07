#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
#include "pcms/configuration.hpp"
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
#include <utility>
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

  py::class_<TransferOperator<Real>>(m, "TransferOperator")
    .def("apply", &TransferOperator<Real>::Apply, py::arg("source"),
         py::arg("target"), "Transfer the source field onto the target");

  m.def(
    "create_interpolator",
    [](const Immutable<PointEvaluatorFactory>& source,
       const Immutable<FunctionSpace>& target_space, OutOfBoundsPolicy policy) {
      return CreateInterpolator<Real>(source.ptr, target_space.ptr, policy);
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
      return CreateCopy<Real>(source_space.ptr, target_space.ptr);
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
         py::arg("v"), "sqrt of the integral of |u - v|^2")
    .def("norm", &L2Integral::Norm, py::arg("u"),
         "sqrt of the integral of |u|^2")
    .def("measure", &L2Integral::Measure,
         "The measure of the domain by the quadrature, in the physical measure")
    .def("rms", &L2Integral::RMS, py::arg("u"), py::arg("v"),
         "sqrt of the integral of |u - v|^2 over the measure");

  py::class_<Moments>(m, "Moments",
                      "The moments of a function: the integrals of u m over "
                      "the monomials m of degree at most `degree` in the "
                      "coordinates of the target, in graded order")
    .def(py::init([](int degree) { return Moments{degree}; }),
         py::arg("degree") = -1,
         "-1: the polynomial degree the target space reproduces, or 0")
    .def_readwrite("degree", &Moments::degree);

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
      "monomial")
    .def_readonly("centre", &MomentResidualValues::centre,
                  "The monomials are of (x - centre) / scale")
    .def_readonly("scale", &MomentResidualValues::scale);

  m.def("moment_residuals", &MomentResiduals, py::arg("source"),
        py::arg("target"), py::arg("moments") = Moments{},
        py::arg("monomials") = MomentMonomials::Interpolated,
        "The differences of the moments of the source and the target, each "
        "integral by its space's quadrature");
  m.def("moment_error", &MomentError, py::arg("source"), py::arg("target"),
        py::arg("moments") = Moments{},
        py::arg("monomials") = MomentMonomials::Interpolated,
        "The 2-norm of moment_residuals");

  m.def(
    "create_projection",
    [](const Immutable<PointEvaluatorFactory>& source,
       const Immutable<FunctionSpace>& target_space) {
      return CreateProjection(source.ptr, target_space.ptr);
    },
    py::arg("source"), py::arg("target_space"),
    "Create a Galerkin projection of `source` onto the target space, with "
    "the right-hand side on a Gauss rule of the target space's geometry. The "
    "source is evaluated in the target's coordinate system. Setup is cached; "
    "call apply() repeatedly.");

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

#ifdef PCMS_ENABLE_OMEGA_H

  m.def(
    "create_conservative_projection",
    [](const Immutable<FunctionSpace>& source_space,
       const Immutable<FunctionSpace>& target_space,
       MassMatrixType mass_matrix_type) {
      return CreateConservativeProjection(
        source_space.ptr, target_space.ptr,
        ConservativeProjectionOptions{.mass_matrix_type = mass_matrix_type});
    },
    py::arg("source_space"), py::arg("target_space"),
    py::arg("mass_matrix_type") = MassMatrixType::Consistent,
    "Create a mesh-intersection conservative projection between order-1 "
    "Lagrange spaces on Omega_h meshes. Mesh intersection, quadrature setup, "
    "and mass-matrix factorization happen here and are cached; call apply() "
    "repeatedly.");

  m.def(
    "create_control_variate_projection",
    [](const Immutable<PointEvaluatorFactory>& source,
       const Immutable<FunctionSpace>& target_space, int samples_per_element,
       std::uint64_t seed, MassMatrixType mass_matrix_type) {
      return CreateControlVariateProjection(
        source.ptr, target_space.ptr,
        ControlVariateProjectionOptions{.samples_per_element =
                                          samples_per_element,
                                        .seed = seed,
                                        .mass_matrix_type = mass_matrix_type});
    },
    py::arg("source"), py::arg("target_space"), py::arg("samples_per_element"),
    py::arg("seed") = DefaultQuadratureSeed,
    py::arg("mass_matrix_type") = MassMatrixType::Consistent,
    "Create a Monte Carlo (control-variate) conservative projection onto an "
    "order-1 Omega_h Lagrange space. Sample-point generation, the "
    "control-variate interpolator, and the mass-matrix factorization are "
    "cached; call apply() repeatedly.");
#endif
}

} // namespace pcms
