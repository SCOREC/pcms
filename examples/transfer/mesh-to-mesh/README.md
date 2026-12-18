# Project a field onto another mesh

Transfer a scalar field from a fine triangular mesh to a coarse one.

## Setup

Both meshes cover the unit square. We interpolate $x^2 + y^2$ into a linear
Lagrange space on the fine mesh, then project the resulting field onto the
coarse mesh with `Project` in C++ or `pcms.project` in Python. For repeated
transfers between the same spaces, build the operator once with
`CreateProjection` or `pcms.create_projection`.

See the [C++ example](https://github.com/SCOREC/pcms/blob/develop/examples/transfer/mesh-to-mesh/main.cpp) or the [Python example](https://github.com/SCOREC/pcms/blob/develop/examples/transfer/mesh-to-mesh/main.py).

## Running

Enable Omega_h in PCMS. CTest runs the C++ example on one and four MPI ranks.

```console
ctest -R example_transfer_mesh_to_mesh
python3 examples/transfer/mesh-to-mesh/main.py
mpiexec -n 4 python3 examples/transfer/mesh-to-mesh/main.py
```

## Results

Rank zero prints the L2 difference between the fine and coarse fields.
The example passes if the difference is below 0.02.

```text
L2 transfer error = 2.134e-03
```

## API used

| C++ | Python |
|---|---|
| `Omega_h::build_box`, `pcms::omega_h::CreateGeometry` | `PyOmega_h.build_box`, `pcms.omega_h.create_geometry` |
| `pcms::CreateLagrangeSpace`, `FunctionSpace::CreateFunction` | `pcms.create_lagrange_space`, `pcms.FunctionSpace.create_function` |
| `pcms::Interpolate` | `pcms.interpolate` |
| `pcms::Project` | `pcms.project` |
| `pcms::L2NormDifference` | `pcms.l2_norm_difference` |
