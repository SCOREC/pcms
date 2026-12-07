# distributed

Transfers between two Omega_h meshes partitioned over several MPI ranks. The
source (40 x 40) and the target (27 x 33) are triangle meshes of the unit
square, each partitioned over all ranks by `build_box`, and differently: the
target is turned half a turn, so that the target points a rank holds lie
mostly in source cells other ranks own. The transfer code is the same as in
serial: PCMS finds the owning rank of each point itself.

The program interpolates a linear field that changes in time, with the
operators built once outside the loop, and checks that the interpolation is
exact; then it projects a wave with `CreateProjection` constrained to the
source's moments (`CreateConstrained`), the same calls as in serial, and
checks that the integrals of u, x u and y u are those of the source to
round-off. The printed results are the same on any number of ranks, and in C++
and Python:

```console
$ mpiexec -n 4 ./transfer_distributed
on 4 rank(s)
interpolation, 10 steps: L2 error < 1e-13
projection: L2 error 1.737705e-03, moment error < 1e-13
integral of the projection: 0.248823581533
```

APIs: `omega_h::CreateGeometry` on partitioned meshes, `CreateLagrangeSpace`,
`CreateAnalyticSpace`, `AnalyticFunctor`, `CreateInterpolator`,
`CreateProjection`, `CreateConstrained`, `L2Integral`, `L2NormDifference`,
`MomentError`. Python: `pcms.omega_h.create_geometry`,
`pcms.create_interpolator`, `pcms.create_projection`,
`pcms.create_constrained`, `pcms.L2Integral`, `pcms.l2_norm_difference`,
`pcms.moment_error`.

Run: `ctest -R example_transfer_distributed` in the build (on 1 and on 4
ranks), or `mpiexec -n 4 transfer_distributed` in its build directory, or
`mpiexec -n 4 python3 examples/transfer/distributed/main.py`.
