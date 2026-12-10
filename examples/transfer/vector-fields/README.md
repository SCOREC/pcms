# transfer/vector-fields

Vectors and covectors transferred between Cartesian and cylindrical
coordinates, in natural and physical components.

## Introduction

The components of a vector depend on the basis they are written in, and PCMS
keeps that basis with the values: a `ValueBasis` names the coordinate system,
the variance (a vector, or a covector such as a gradient) and the scaling of
the basis vectors:

- *natural*: the coordinate basis, $\partial \mathbf{x} / \partial q^i$ for a
  vector and $\nabla q^i$ for a covector, whose lengths vary
  ($|\partial \mathbf{x} / \partial \theta| = R$);
- *physical*: the same directions scaled to unit length
  ($\mathbf{e}_R, \mathbf{e}_\theta, \mathbf{e}_Z$).

The field is the gradient of the toroidal angle,
$\nabla \theta = \mathbf{e}_\theta / R$. In $(R, \theta, Z)$ it is

| form | components |
|---|---|
| physical vector | $(0, 1/R, 0)$ |
| natural vector | $(0, 1/R^2, 0)$ |
| physical covector | $(0, 1/R, 0)$ |
| natural covector | $(0, 1, 0)$ |

and in Cartesian coordinates $(-y, x, 0) / R^2$, as a vector or a covector.

The program transfers each cylindrical form to a Cartesian grid,
$[0.5, 1.5] \times [0, 1] \times [0, 1]$, and checks that each agrees with
the Cartesian closed form to round-off. It then transfers the Cartesian
fields back to a cylindrical grid ($R \in [0.6, 1.4]$,
$\theta \in [0.1, 0.5]$, $Z \in [0, 1]$) as a physical vector and as a
natural covector, and checks the L2 error against the closed forms in those
bases against $10^{-2}$.

The program's steps, as the sections of
[main.cpp](https://github.com/SCOREC/pcms/blob/develop/examples/transfer/vector-fields/main.cpp)
and
[main.py](https://github.com/SCOREC/pcms/blob/develop/examples/transfer/vector-fields/main.py):

1. **The four cylindrical forms and the Cartesian one**: the closed forms, each
   writing all three components.
2. **The Cartesian grid**: a linear Lagrange space with three components per
   DOF holder.
3. **Cylindrical to Cartesian**: each cylindrical form, seen from Cartesian
   points through a mapped analytic space, interpolated onto the Cartesian
   grid and compared with the Cartesian closed form.
4. **Cartesian to cylindrical**: the Cartesian fields, seen from cylindrical
   points through a mapped space, interpolated onto the cylindrical grid as a
   physical vector and a natural covector, and their L2 errors.

## Running

Needs PCMS only. Runs on one rank.

```console
ctest -R example_vector_fields
python3 examples/transfer/vector-fields/main.py
```

## Results

Output:

```
cylindrical form      difference
physical vector          < 1e-13
natural vector           < 1e-13
physical covector        < 1e-13
natural covector         < 1e-13

back in (R, theta, Z)   L2 error
physical vector          1.5e-03
natural covector         6.8e-04
```

`< 1e-13` is round-off.

## APIs

| C++ | Python |
|---|---|
| `ValueBasis::PhysicalVector`, `NaturalVector`, `PhysicalCovector`, `NaturalCovector` | `pcms.ValueBasis.physical_vector` and the other three |
| `ValueBasis{.variance = values::Vector}`, `FunctionSpace::CreateFunction(name, basis)` | `pcms.ValueBasis(variance=pcms.values.Vector)`, `space.create_function(name, basis)` |
| a vector closed form `fn(x, v)` with `AnalyticValue` | a callable returning an (n, 3) array |
| `CreateAnalyticSpace` with a basis | `pcms.create_analytic_space(system, basis, num_components)` |
| `CreateCartesianToCylindrical`, `CreateCylindricalToCartesian`, `CreateMappedSpace` | `pcms.create_cartesian_to_cylindrical`, `pcms.create_cylindrical_to_cartesian`, `pcms.create_mapped_space` |
| `CreateInterpolator`, `Interpolate` | `pcms.create_interpolator`, `pcms.interpolate` |
| `L2NormDifference` | `pcms.l2_norm_difference` |
