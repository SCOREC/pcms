# fields/mesh-fields

Lagrange functions of order 0, 1 and 2 on an unstructured triangle mesh, and
how fast their interpolation error falls with the mesh size.

## Introduction

The geometry is an Omega_h mesh of triangles. On one geometry, spaces of
different orders put their DOF holders on different entities: order 0 on the
cells (one value per triangle), order 1 on the vertices, order 2 on the
vertices and the edges.

The program interpolates the closed form $u = \sin(2\pi x) \sin(\pi y)$ into
Lagrange spaces of order 0, 1 and 2 on meshes of the unit square with 4, 8, 16
and 32 cells per side, partitioned over all ranks, and prints the L2 error on
each mesh with its convergence rate. It checks that the rate between the two
finest meshes is within 0.2 of $p + 1$ for order $p$. The code is the same on
any number of ranks; rank 0 prints the results and checks them. Order 2 needs
PCMS with MeshFields (`PCMS_ENABLE_OMEGA_H_MESHFIELDS`) and is left out
otherwise.

The program's steps, as the sections of
[main.cpp](https://github.com/SCOREC/pcms/blob/develop/examples/fields/mesh-fields/main.cpp)
and
[main.py](https://github.com/SCOREC/pcms/blob/develop/examples/fields/mesh-fields/main.py):

1. **The closed form, as a function**: the closed form as a Function of an
   analytic space, the source the error integrals evaluate.
2. **The mesh and its geometry**: for each mesh size, an Omega_h mesh of the
   unit square and its geometry.
3. **A quadrature for the error**: the order 2 Gauss rule of the mesh, used
   for the error of every order.
4. **One space per order, on the same geometry**: a Lagrange space of each
   order, the closed form interpolated into it, and its L2 error.
5. **The convergence table**: the errors and the rates between consecutive
   meshes, and the checks.

## Running

Needs PCMS with Omega_h; order 2 also needs MeshFields. Runs on any number of
ranks; ctest runs it on 1 and on 4.

```console
ctest -R example_mesh_fields
python3 examples/fields/mesh-fields/main.py
mpiexec -n 4 python3 examples/fields/mesh-fields/main.py
```

## Results

Output on 1 rank:

```
ranks: 1

order     n  L2 error  rate
    0     4   2.0e-01
    0     8   1.0e-01  0.99
    0    16   5.2e-02  1.00
    0    32   2.6e-02  1.00
    1     4   1.3e-01
    1     8   3.5e-02  1.88
    1    16   8.8e-03  1.97
    1    32   2.2e-03  1.99
    2     4   2.1e-02
    2     8   2.7e-03  2.93
    2    16   3.5e-04  2.98
    2    32   4.3e-05  3.00
```

On 4 ranks only the first line differs.

## APIs

| C++ | Python |
|---|---|
| `Omega_h::build_box`, `omega_h::CreateGeometry` | `PyOmega_h.build_box`, `pcms.omega_h.create_geometry` |
| `CreateLagrangeSpace` with `LagrangeOptions::backend` | `pcms.create_lagrange_space(..., backend=)` |
| `PCMS_ENABLE_OMEGA_H_MESHFIELDS` | `pcms.features["omega_h_meshfields"]` |
| `CreateAnalyticFunction`, `Function::GetSpacePtr` | `pcms.create_analytic_function`, `function.get_space()` |
| `Interpolate` | `pcms.interpolate` |
| `CreateGaussQuadrature`, `L2Integral::NormDifference` | `pcms.create_gauss_quadrature`, `pcms.L2Integral.norm_difference` |
