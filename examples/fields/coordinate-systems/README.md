# fields/coordinate-systems

One function written in two coordinate systems, and a transfer from a
cylindrical grid to a Cartesian one in a time loop.

## Introduction

Every geometry has a coordinate system, and the points of a transfer are in
the coordinate system of the target. A field stored in cylindrical
coordinates $(R, \theta, Z)$ reaches a target in Cartesian coordinates
$(x, y, z)$ through a mapped space: the source space seen from Cartesian
points, which a coordinate map carries to $(R, \theta, Z)$ first.

The function is a rotating temperature, written once in each system:

$$
T = R^2 \cos(2 (\theta - t)) + Z
  = (x^2 - y^2) \cos 2t + 2 x y \sin 2t + z.
$$

The program interpolates both closed forms onto a Cartesian grid, the
cylindrical one through a mapped space, and checks that they agree to
round-off. Then, for $t = 0, 0.25, 0.5, 0.75$, it sets $T$ on a cylindrical
grid ($R \in [0.25, 2]$, $\theta \in [-0.5, 2]$, $Z \in [0, 1]$) and
transfers it to the Cartesian grid $[0.5, 1.5] \times [0, 1] \times [0, 1]$,
with the operators built once before the loop, and checks the L2 error
against the Cartesian closed form against $10^{-2}$.

The program's steps, as the sections of
[main.cpp](https://github.com/SCOREC/pcms/blob/develop/examples/fields/coordinate-systems/main.cpp)
and
[main.py](https://github.com/SCOREC/pcms/blob/develop/examples/fields/coordinate-systems/main.py):

1. **The closed forms**: $T$ in each system, with the time as a parameter the
   loop changes.
2. **Two grids in two coordinate systems**: a linear Lagrange space on a
   cylindrical grid and one on a Cartesian grid.
3. **Spaces seen from Cartesian points**: the map from $(x, y, z)$ to
   $(R, \theta, Z)$.
4. **The same function in both systems**: both closed forms on the Cartesian
   grid, and their difference.
5. **A transfer in a time loop**: the interpolations and the error integral
   built once, then applied at each time.

## Running

Needs PCMS only. Runs on one rank.

```console
ctest -R example_coordinate_systems
python3 examples/fields/coordinate-systems/main.py
```

## Results

Output:

```
difference of the two closed forms: < 1e-13

    t  L2 error
 0.00   3.9e-03
 0.25   5.3e-03
 0.50   5.7e-03
 0.75   5.0e-03
```

`< 1e-13` is round-off.

## APIs

| C++ | Python |
|---|---|
| `csys::CreateCylindricalRThetaZ`, `csys::CreateCartesian` | `pcms.csys.create_cylindrical_r_theta_z`, `pcms.csys.create_cartesian` |
| `CreateCartesianToCylindrical`, `CreateMappedSpace` | `pcms.create_cartesian_to_cylindrical`, `pcms.create_mapped_space` |
| `CreateAnalyticSpace`, `AnalyticSpace::CreateFunction` | `pcms.create_analytic_space`, `space.create_function(name, fn)` |
| `AnalyticFunctor` (the time of a closed form) | a callable reading the time from its closure |
| `CreateInterpolator`, `TransferOperator::Apply`, `Interpolate` | `pcms.create_interpolator`, `transfer.apply`, `pcms.interpolate` |
| `L2Integral::NormDifference`, `L2NormDifference` | `pcms.L2Integral.norm_difference`, `pcms.l2_norm_difference` |
