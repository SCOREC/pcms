# Transfer vectors and covectors

Transfer the gradient of the angle $\theta$ between cylindrical and
Cartesian grids.

## Setup

In a natural basis, the basis vectors are $\partial \mathbf{x}/\partial q^i$
for a vector and $\nabla q^i$ for a covector. Their lengths depend on
position. In a physical basis, the basis vectors have unit length.
`ValueBasis` specifies how the field's components are expressed.

The field $\nabla \theta = \mathbf{e}_\theta/R$ has these cylindrical
components.

| Form | Components |
|---|---|
| Physical vector | $(0, 1/R, 0)$ |
| Natural vector | $(0, 1/R^2, 0)$ |
| Physical covector | $(0, 1/R, 0)$ |
| Natural covector | $(0, 1, 0)$ |

All four forms represent $(-y, x, 0)/R^2$ in Cartesian coordinates. The
example transfers each form to a Cartesian grid, then transfers the
Cartesian fields back as a physical vector and a natural covector.

See the [C++ example](https://github.com/SCOREC/pcms/blob/develop/examples/transfer/vector-fields/main.cpp) or the [Python example](https://github.com/SCOREC/pcms/blob/develop/examples/transfer/vector-fields/main.py).

## Running

Run on one rank. This example only needs PCMS.

```console
ctest -R example_vector_fields
python3 examples/transfer/vector-fields/main.py
```

## Results

The four transfers to Cartesian agree to round-off. The two transfers back
to cylindrical have L2 errors below $10^{-2}$.

```text
cylindrical form      difference
physical vector          < 1e-13
natural vector           < 1e-13
physical covector        < 1e-13
natural covector         < 1e-13

back in (R, theta, Z)   L2 error
physical vector         1.63e-03
natural covector        6.83e-04
```

## API used

| C++ | Python |
|---|---|
| `ValueBasis::PhysicalVector`, `ValueBasis::NaturalVector`, `ValueBasis::PhysicalCovector`, `ValueBasis::NaturalCovector` | `pcms.ValueBasis.physical_vector`, `pcms.ValueBasis.natural_vector`, `pcms.ValueBasis.physical_covector`, `pcms.ValueBasis.natural_covector` |
| `ValueBasis` with vector variance, `FunctionSpace::CreateFunction` | `pcms.ValueBasis` with vector variance, `pcms.FunctionSpace.create_function` |
| a vector closed form `fn(x, v)` with `AnalyticValue` | a callable returning an (n, 3) array |
| `CreateAnalyticSpace` with a basis | `pcms.create_analytic_space(system, basis, num_components)` |
| `CreateCartesianToCylindrical`, `CreateCylindricalToCartesian`, `CreateMappedSpace` | `pcms.create_cartesian_to_cylindrical`, `pcms.create_cylindrical_to_cartesian`, `pcms.create_mapped_space` |
| `CreateInterpolator`, `Interpolate` | `pcms.create_interpolator`, `pcms.interpolate` |
| `L2NormDifference` | `pcms.l2_norm_difference` |
