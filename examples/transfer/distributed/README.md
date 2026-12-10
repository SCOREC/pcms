# transfer/distributed

Transfers between two meshes partitioned differently over several MPI ranks,
with the same calls as in serial code.

## Introduction

The source (40 × 40 cells) and the target (27 × 33 cells) are Omega_h
triangle meshes of the unit square, each partitioned over all ranks by
`build_box`, and differently: the target is turned half a turn,
$(x, y) \to (1 - x, 1 - y)$, so that the target points a rank holds lie
mostly in source cells other ranks own. The transfer code is the same as for
serial meshes: PCMS finds the rank that owns each point itself. Every call is
collective over the ranks; rank 0 prints the results and checks them.

The program interpolates the linear field $u = 1 + 2x + 3y + t$ for
$t = 0, 0.1, \ldots, 0.9$, with the operators built once before the loop, and
checks that the interpolation is exact to round-off. It then projects the
wave $u = \sin(6x) \cos(4y) + xy$, constrained to the source's moments
(the integrals of $u$, $xu$ and $yu$), and checks the L2 error against
$5 \cdot 10^{-3}$ and the moments to round-off. It prints the integral of the
projection to 12 digits, the same on any number of ranks.

The program's steps, as the sections of
[main.cpp](https://github.com/SCOREC/pcms/blob/develop/examples/transfer/distributed/main.cpp)
and
[main.py](https://github.com/SCOREC/pcms/blob/develop/examples/transfer/distributed/main.py):

1. **The closed forms**: the wave, and the linear field with the time as a
   parameter; each time gets a function of its own.
2. **Two meshes, partitioned differently**: both meshes partitioned over all
   ranks, the target turned half a turn.
3. **The spaces, as in serial code**: a linear Lagrange space on each mesh.
4. **Interpolation in a time loop**: the interpolations and the error
   integral built once, then applied at each time.
5. **Projection with exact moments**: the constrained projection of the wave,
   its L2 error, its moment error and its integral.

## Running

Needs PCMS with Omega_h. Runs on any number of ranks; ctest runs it on 1 and
on 4.

```console
ctest -R example_transfer_distributed
mpiexec -n 4 ./transfer_distributed
mpiexec -n 4 python3 examples/transfer/distributed/main.py
```

## Results

Output on 4 ranks:

```
ranks: 4
interpolation, largest L2 error over 10 steps: < 1e-13
projection, L2 error: 1.74e-03
projection, moment error: < 1e-13
projection, integral: 0.248823581533
```

`< 1e-13` is round-off. On 1 rank, only the first line differs.

## APIs

| C++ | Python |
|---|---|
| `omega_h::CreateGeometry` on a partitioned mesh | `pcms.omega_h.create_geometry` |
| `CreateLagrangeSpace` | `pcms.create_lagrange_space` |
| `CreateAnalyticSpace`, `AnalyticSpace::CreateFunction` (one per time) | `pcms.create_analytic_space`, `space.create_function(name, fn)` (one per time) |
| `CreateInterpolator`, `Interpolate` | `pcms.create_interpolator`, `pcms.interpolate` |
| `CreateProjection`, `CreateConstrained` with `Moments` | `pcms.create_projection`, `pcms.create_constrained` |
| `L2Integral`, `L2NormDifference`, `MomentError` | `pcms.L2Integral`, `pcms.l2_norm_difference`, `pcms.moment_error` |
