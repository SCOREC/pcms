# Interpolate on a triangular mesh

Refine a mesh of the unit square and measure how the interpolation error falls.

## Setup

We build Omega_h meshes with 4, 8, 16, and 32 subdivisions along each side
and interpolate $u = \sin(2\pi x) \sin(\pi y)$ on each mesh. Order 0 uses
one degree of freedom per triangle. Order 1 uses the vertices. Order 2 uses
the vertices and edges.

See the [C++ example](https://github.com/SCOREC/pcms/blob/develop/examples/fields/mesh-fields/main.cpp) or the [Python example](https://github.com/SCOREC/pcms/blob/develop/examples/fields/mesh-fields/main.py).

## Running

Enable Omega_h in PCMS. Enable MeshFields with
`PCMS_ENABLE_OMEGA_H_MESHFIELDS=ON` to include order 2. CTest runs the C++
example on one and four MPI ranks.

```console
ctest -R example_mesh_fields
python3 examples/fields/mesh-fields/main.py
mpiexec -n 4 python3 examples/fields/mesh-fields/main.py
```

## Results

The last two mesh sizes should give rates within 0.2 of $p+1$ for order $p$.
Rank zero prints the table.

```text
ranks: 1

order     n  L2 error  rate
    0     4  2.04e-01
    0     8  1.03e-01  0.99
    0    16  5.17e-02  1.00
    0    32  2.59e-02  1.00
    1     4  1.37e-01
    1     8  3.70e-02  1.89
    1    16  9.42e-03  1.97
    1    32  2.37e-03  1.99
    2     4  1.58e-02
    2     8  2.07e-03  2.94
    2    16  2.61e-04  2.98
    2    32  3.27e-05  3.00
```

## API used

| C++ | Python |
|---|---|
| `Omega_h::build_box`, `omega_h::CreateGeometry` | `PyOmega_h.build_box`, `pcms.omega_h.create_geometry` |
| `CreateLagrangeSpace` with `LagrangeOptions::backend` | `pcms.create_lagrange_space` with `backend` |
| `PCMS_ENABLE_OMEGA_H_MESHFIELDS` | `pcms.features["omega_h_meshfields"]` |
| `CreateAnalyticFunction`, `Function::GetSpacePtr` | `pcms.create_analytic_function`, `pcms.Function.get_space` |
| `Interpolate` | `pcms.interpolate` |
| `L2NormDifference` | `pcms.l2_norm_difference` |
