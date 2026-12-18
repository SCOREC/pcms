# PCMS examples

[Build and run the examples](../docs/installation.md#build-and-run-the-examples).

Use [hello-field](fields/hello-field/README.md) to build and evaluate your first field.
For a first transfer, run [mesh-to-mesh](transfer/mesh-to-mesh/README.md). Each example
includes commands and expected results. The field and transfer examples have
C++ and Python versions. The coupling examples use C++.

| example | what you learn |
|---|---|
| [fields/hello-field](fields/hello-field/README.md) | Build a field on a uniform grid and evaluate it at points. |
| [fields/mesh-fields](fields/mesh-fields/README.md) | Measure how the interpolation error falls as the mesh is refined. |
| [transfer/mesh-to-mesh](transfer/mesh-to-mesh/README.md) | Project from a fine mesh to a coarse mesh and measure the transfer error. |
| [fields/coordinate-systems](fields/coordinate-systems/README.md) | Transfer a field from cylindrical to Cartesian coordinates. |
| [transfer/vector-fields](transfer/vector-fields/README.md) | Transfer vectors and covectors between coordinate systems. |
| [transfer/compare](transfer/compare/README.md) | Compare interpolation, projection, and moment constraints on the same field. |
| [coupling/client-server](coupling/client-server/README.md) | Send a field to a server and transfer it onto the server's mesh. |
| [coupling/distributed](coupling/distributed/README.md) | Exchange a field between two programs with different MPI partitions. |
