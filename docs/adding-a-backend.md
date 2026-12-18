# Adding a backend

Start with one scalar field in Cartesian coordinates on a single rank. A first
test is to evaluate the field at a few known points and interpolate it onto a
uniform grid. The grid gives you a target that already works, so you can check
the new source independently. The
[hello-field example](examples/fields/hello-field/README.md) shows both
operations.

## Use an existing field or geometry when it fits

If your code can evaluate a field at arbitrary coordinates from a Kokkos device
functor, wrap it with {cpp:func}`pcms::CreateAnalyticFunction`. The functor can
read simulation data through device-accessible views. Once wrapped, the field
can be used as a source for `CreateInterpolator` or `CreateProjection`. The
[analytic function tests](https://github.com/SCOREC/pcms/blob/develop/test/test_analytic_function.cpp) show
evaluation and interpolation into existing spaces.

If your library needs its own field storage or basis, add an evaluator. Reuse
an existing geometry when its binding provides the locations your evaluator
needs. Implement a {cpp:class}`pcms::Geometry` when the backend needs its own
point location. Use {cpp:class}`pcms::FunctionSpace` to describe how fields on
the geometry are stored and evaluated. Several spaces can share one geometry
and reuse its search results. See [Point localization](methods/point-localization.md)
for how PCMS finds a point and computes its element coordinates.

## Implement the source

1. **Locate the points.** For a new {cpp:class}`pcms::Geometry`, implement
   {cpp:func}`GetCoordinateSystem <pcms::Geometry::GetCoordinateSystem>` and
   {cpp:func}`BindImpl <pcms::Geometry::BindImpl>`. Own the geometry by
   `std::shared_ptr` so `BindImpl` can pass `shared_from_this()` to the
   {cpp:class}`pcms::BoundPoints` subclass it returns. The binding
   stores what evaluation needs, such as a cell ID and reference coordinates
   for each point. Mark misses with
   {cpp:func}`SetFound <pcms::BoundPoints::SetFound>` so PCMS can apply the
   requested out-of-bounds policy. Implement
   {cpp:func}`RebindImpl <pcms::BoundPoints::RebindImpl>` to refresh the search
   results when the query points change. See `UniformGridBinding` in the
   [uniform-grid geometry](https://github.com/SCOREC/pcms/blob/develop/src/pcms/backends/uniform_grid/uniform_grid_geometry.hpp).
2. **Evaluate the field.** Implement a
   {cpp:class}`pcms::PointEvaluatorFactory` that shares the same geometry
   instance and advertises `DifferentialOperator::Value` through
   {cpp:func}`Supports <pcms::PointEvaluatorFactory::Supports>`.
   {cpp:func}`CreatePointEvaluatorImpl <pcms::PointEvaluatorFactory::CreatePointEvaluatorImpl>`
   returns a {cpp:class}`pcms::PointEvaluator` for the requested value type.
   In {cpp:func}`EvaluateImpl <pcms::PointEvaluator::EvaluateImpl>`, write
   the rows indexed by {cpp:func}`FoundPoints <pcms::BoundPoints::FoundPoints>`
   using the cached locations. PCMS handles the missing rows.
   The [uniform-grid evaluator](https://github.com/SCOREC/pcms/blob/develop/src/pcms/backends/uniform_grid/evaluator.hpp)
   shows how a nodal evaluator reads coefficients and applies basis weights.
3. **Put the pieces together.** Construct a {cpp:class}`pcms::FunctionSpace`
   from the layout, evaluator factory, and geometry. Use
   {cpp:func}`pcms::CreateEmptyLayout` for a source that only evaluates and has
   no DOFs exposed to PCMS. If the evaluator needs to read a solver-specific
   field object, implement {cpp:class}`pcms::FieldData` for `pcms::Real` to
   wrap it and pass the wrapper to
   {cpp:func}`FunctionSpace::CreateFunction <pcms::FunctionSpace::CreateFunction>`.
   A space with a DOF layout can use the default
   {cpp:func}`CreateFieldData <pcms::FunctionSpace::CreateFieldData>` to allocate
   PCMS-owned coefficients.

### A complete value evaluator

This evaluator returns $f(x)=x$ for a scalar field on a 1D Cartesian geometry.
The value comes from the bound coordinate, so the evaluator has no coefficients
to read from the field. `FoundPoints()` gives the original row indices. If
point 1 is outside the domain, the value at point 2 still goes in row 2.

```cpp
#include <pcms/field/point_evaluator.hpp>
#include <Kokkos_Core.hpp>
#include <memory>
#include <utility>

class XCoordinateEvaluator final : public pcms::PointEvaluator<pcms::Real>
{
public:
  XCoordinateEvaluator(std::shared_ptr<const pcms::BoundPoints> bound,
                       std::shared_ptr<const pcms::FieldLayout> layout)
    : PointEvaluator(std::move(bound), pcms::DifferentialOperator::Value,
                     std::move(layout))
  {
  }

protected:
  void EvaluateImpl(
    const pcms::Field<pcms::Real>&,
    pcms::ValueView<pcms::Real, pcms::DeviceMemorySpace> values) const override
  {
    const auto points = Bound().LocatedPoints().GetValues();
    const auto found = Bound().FoundPoints();
    const auto out = values.GetValues();
    Kokkos::parallel_for(
      "evaluate_x", found.extent(0), KOKKOS_LAMBDA(const pcms::LO i) {
        const auto row = found(i);
        out(row, 0) = points(row, 0);
      });
  }
};
```

Construct it from the geometry's binding and the scalar space's layout. In a
backend, return it from `CreatePointEvaluatorImpl` for `pcms::Real`.

```cpp
const auto bound = space->GetGeometry()->Bind(points, policy);
const XCoordinateEvaluator evaluator(bound, space->GetLayout());
evaluator.Evaluate(field, values);
```

Here `points` is a device coordinate view, `field` belongs to the scalar
space, and `values` is a device value view with one column and one row per
query point. Use a fill policy to see the missing rows in the output.

Keep field values out of the binding so one set of located points works for
multiple fields and time steps.

First check interior and out-of-domain points. Then bind a second set of
points and compare the interpolation result to a known field. The
[1D uniform-grid tests](https://github.com/SCOREC/pcms/blob/develop/test/test_uniform_grid_1d.cpp) cover
these cases with small grids.

## Support transfers into the backend

- **Interpolation.** Implement a {cpp:class}`pcms::FieldLayout` with
  {cpp:func}`GetDOFHolderCoordinates <pcms::FieldLayout::GetDOFHolderCoordinates>`.
  Report {cpp:func}`HasNodalDOFs <pcms::PointEvaluatorFactory::HasNodalDOFs>`
  when the coefficients are values at those points, and provide writable
  coefficient storage through {cpp:class}`pcms::DOFAccess`.
  Test with a constant or linear field the target space can represent.
- **Galerkin projection.** Provide a quadrature rule that integrates products
  of target basis functions for the mass matrix, and a rule for the load, such
  as Gauss quadrature through
  {cpp:func}`Geometry::CreateQuadrature <pcms::Geometry::CreateQuadrature>`.
  Implement {cpp:func}`EvaluateTransposeImpl <pcms::PointEvaluator::EvaluateTransposeImpl>`
  to accumulate point contributions into coefficients and advertise it through
  {cpp:func}`SupportsTranspose <pcms::PointEvaluator::SupportsTranspose>`.
  The target's {cpp:class}`pcms::FieldData` also needs the coefficient
  operations used by the solver. The
  [uniform-grid projection tests](https://github.com/SCOREC/pcms/blob/develop/test/test_uniform_grid_adjoint.cpp)
  check the evaluator transpose and the integral after a transfer on a common
  domain.

Add derivatives, distributed ownership and routing, coordinate maps, or
additional integration rules as the use case calls for them.

## Add an in-tree backend

Put the factory declarations in `include/pcms/backends/<name>/` and the
implementation in `src/pcms/backends/<name>/`. Add the directory to
`src/pcms/backends/CMakeLists.txt` and register the sources and public headers
with the existing PCMS target that uses them. For a field backend, follow the
[uniform-grid CMake file](https://github.com/SCOREC/pcms/blob/develop/src/pcms/backends/uniform_grid/CMakeLists.txt)
for `pcms_field`. Gate an external dependency with a `PCMS_ENABLE_*` option.
An adapter that lives in an application can construct its space there and
pass it directly to the transfer API.
