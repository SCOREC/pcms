# Evaluate a field on a grid

Interpolate a function onto a uniform grid and evaluate it at five points.

## Setup

We use a 16 × 16 grid of the unit square. The geometry locates points on the
grid. The linear Lagrange space places degrees of freedom at the vertices,
and the field holds a value at each vertex.

Interpolate $u = \sin(\pi x) \cos(\pi y)$, then compare the interpolated field
with the analytic function at the same five points. The example checks both
the largest pointwise error and the L2 error over the square against $10^{-2}$.

See the [C++ example](https://github.com/SCOREC/pcms/blob/develop/examples/fields/hello-field/main.cpp) or the [Python example](https://github.com/SCOREC/pcms/blob/develop/examples/fields/hello-field/main.py).

## Running

Run on one rank. This example only needs PCMS.

```console
ctest -R example_hello_field
python3 examples/fields/hello-field/main.py
```

## Results

The last two lines give the largest error at the sample points and the L2
error over the grid.

```text
      x       y        u    exact
  0.100   0.990  -0.3067  -0.3089
  0.300   0.910  -0.7709  -0.7769
  0.500   0.750  -0.7071  -0.7071
  0.700   0.510  -0.0252  -0.0254
  0.900   0.190   0.2543   0.2556

max error at the points: 5.99e-03
L2 error: 3.36e-03
```

## API used

| C++ | Python |
|---|---|
| `csys::CreateCartesian` | `pcms.csys.create_cartesian` |
| `UniformGrid`, `uniform_grid::CreateGeometry` | `pcms.UniformGrid2D`, `pcms.uniform_grid.create_geometry` |
| `CreateLagrangeSpace`, `FunctionSpace::CreateFunction` | `pcms.create_lagrange_space`, `pcms.FunctionSpace.create_function` |
| `Interpolate` from a functor of `AnalyticPoint` | `pcms.interpolate` from a callable of an (n, dim) array |
| `CoordinateView`, `Evaluate`, `CopyToHost` | `pcms.CoordinateView`, `pcms.evaluate` |
| `CreateAnalyticFunction` | `pcms.create_analytic_function` |
| `L2NormDifference` | `pcms.l2_norm_difference` |
