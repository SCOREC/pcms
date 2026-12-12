# fields/hello-field

The smallest end-to-end program with PCMS: a function on a uniform grid,
evaluated at a few points.

## Introduction

PCMS describes a field in three layers:

- a *geometry*: entities (cells, vertices, points) with coordinates in a
  coordinate system, and a search that locates points among them;
- a *function space* on the geometry: which functions it holds and where
  their degrees of freedom (DOFs) live, the DOF holders;
- a *Function*: one member of the space, with values at its DOF holders.

The program builds a linear Lagrange space on a 16 × 16 uniform grid of the
unit square, sets a function in it from the closed form
$u = \sin(\pi x) \cos(\pi y)$, evaluates it at 5 points and compares the
values with the closed form's. It checks the largest error at the points and
the L2 error over the square against $10^{-2}$, the accuracy of linear
interpolation on cells of width $1/16$ for this function.

The program's steps, as the sections of
[main.cpp](https://github.com/SCOREC/pcms/blob/develop/examples/fields/hello-field/main.cpp)
and
[main.py](https://github.com/SCOREC/pcms/blob/develop/examples/fields/hello-field/main.py):

1. **The geometry**: a Cartesian coordinate system and a uniform grid in it.
2. **The space and a function in it**: linear Lagrange functions with one
   component, whose DOF holders are the grid's vertices.
3. **A closed form**: a function of a point's coordinates, interpolated into
   the space.
4. **Evaluate at points**: the function and the closed form evaluated at the
   same points, printed side by side.
5. **The error over the whole square**: the L2 error, integrated with the
   space's quadrature.

## Running

Needs PCMS only. Runs on one rank.

```console
ctest -R example_hello_field
python3 examples/fields/hello-field/main.py
```

## Results

Output:

```
      x       y        u    exact
  0.100   0.990  -0.3067  -0.3089
  0.300   0.910  -0.7709  -0.7769
  0.500   0.750  -0.7071  -0.7071
  0.700   0.510  -0.0252  -0.0254
  0.900   0.190   0.2543   0.2556

max error at the points: 5.99e-03
L2 error: 3.36e-03
```

## APIs

| C++ | Python |
|---|---|
| `csys::CreateCartesian` | `pcms.csys.create_cartesian` |
| `UniformGrid`, `uniform_grid::CreateGeometry` | `pcms.UniformGrid2D`, `pcms.uniform_grid.create_geometry` |
| `CreateLagrangeSpace`, `FunctionSpace::CreateFunction` | `pcms.create_lagrange_space`, `space.create_function` |
| `Interpolate` from a functor of `AnalyticPoint` | `pcms.interpolate` from a callable of an (n, dim) array |
| `CoordinateView`, `Evaluate`, `CopyToHost` | `pcms.CoordinateView`, `pcms.evaluate` |
| `CreateAnalyticFunction` | `pcms.create_analytic_function` |
| `L2NormDifference` | `pcms.l2_norm_difference` |
