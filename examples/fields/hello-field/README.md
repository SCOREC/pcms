# hello-field

The smallest end-to-end program: a linear Lagrange space on a uniform grid, a
function set from a closed form, its values at a few points, and the check
against the closed form at the points and over the square (L2 error).

APIs: `csys::CreateCartesian`, `UniformGrid`, `uniform_grid::CreateGeometry`,
`CreateLagrangeSpace`, `FunctionSpace::CreateFunction`, `AnalyticPoint`,
`Interpolate` (from a functor), `CoordinateView`, `Evaluate`, `CopyToHost`,
`CreateAnalyticFunction`, `L2NormDifference`, `ScopeGuard`. Python:
`pcms.csys.create_cartesian`, `pcms.UniformGrid2D`,
`pcms.uniform_grid.create_geometry`, `pcms.create_lagrange_space`,
`pcms.interpolate`, `pcms.CoordinateView`, `pcms.evaluate`,
`pcms.l2_norm_difference`.

Run: `ctest -R example_hello_field` in the build, or
`python3 examples/fields/hello-field/main.py`.
