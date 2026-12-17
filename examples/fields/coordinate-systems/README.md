# Transfer a field between coordinate systems

Transfer a rotating temperature from a cylindrical grid to a Cartesian grid.

## Setup

The same temperature has two analytic forms.

$$
T = R^2 \cos(2 (\theta - t)) + Z
  = (x^2 - y^2) \cos 2t + 2 x y \sin 2t + z.
$$

To evaluate the cylindrical field on the Cartesian grid, the mapped space
converts each target point from $(x, y, z)$ to $(R, \theta, Z)$ before
evaluating the source. The example first checks that both formulas give the
same field on the Cartesian grid. It then transfers the discrete cylindrical
field at four times using one interpolator built before the time loop.

See the [C++ example](https://github.com/SCOREC/pcms/blob/develop/examples/fields/coordinate-systems/main.cpp) or the [Python example](https://github.com/SCOREC/pcms/blob/develop/examples/fields/coordinate-systems/main.py).

## Running

Run on one rank. This example only needs PCMS.

```console
ctest -R example_coordinate_systems
python3 examples/fields/coordinate-systems/main.py
```

## Results

The analytic forms agree to round-off. The grid-to-grid transfer has an L2
error below $10^{-2}$ at each time.

```text
difference of the two closed forms: < 1e-13

    t  L2 error
 0.00  4.05e-03
 0.25  5.33e-03
 0.50  5.70e-03
 0.75  5.00e-03
```

## API used

| C++ | Python |
|---|---|
| `csys::CreateCylindricalRThetaZ`, `csys::CreateCartesian` | `pcms.csys.create_cylindrical_r_theta_z`, `pcms.csys.create_cartesian` |
| `CreateCartesianToCylindrical`, `CreateMappedSpace` | `pcms.create_cartesian_to_cylindrical`, `pcms.create_mapped_space` |
| `CreateAnalyticSpace`, `AnalyticSpace::CreateFunction` (one per time) | `pcms.create_analytic_space`, `pcms.FunctionSpace.create_function` (one per time) |
| `CreateInterpolator`, `TransferOperator::Apply`, `Interpolate` | `pcms.create_interpolator`, `pcms.TransferOperator.apply`, `pcms.interpolate` |
| `L2Integral::NormDifference`, `L2NormDifference` | `pcms.L2Integral.norm_difference`, `pcms.l2_norm_difference` |
