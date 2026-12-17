# PCMS examples

Start with [hello-field](fields/hello-field/README.md) to build and evaluate a field.
For a first transfer, run [mesh-to-mesh](transfer/mesh-to-mesh/README.md). Each example
includes commands and expected results. The field and transfer examples have
C++ and Python versions. The coupling examples use C++.

## Reading order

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

## Building and running

Configure with `-DPCMS_ENABLE_EXAMPLES=ON` or use a PCMS preset. Run the
CTest commands from your build directory and the Python commands from the
repository root.

To build the examples against an installed PCMS, run these commands from
the repository root.

```console
cmake -S examples -B build-examples -Dpcms_DIR=<prefix>/lib/cmake/pcms
cmake --build build-examples
ctest --test-dir build-examples
```

Make the `pcms` module available on `PYTHONPATH` to run the Python examples.
The mesh examples also use `PyOmega_h`.

```console
python3 examples/fields/hello-field/main.py
pytest test/python/test_examples.py
```

## Using PCMS from your project

This directory is a CMake project that uses an installed PCMS, as yours
would: [CMakeLists.txt](https://github.com/SCOREC/pcms/blob/develop/examples/CMakeLists.txt) finds the package and each example
links its target.

```cmake
find_package(pcms REQUIRED)
add_executable(my_code main.cpp)
target_link_libraries(my_code PRIVATE pcms::pcms)
```

Link `Omega_h::omega_h` too when your code calls Omega_h itself, as the
examples on Omega_h meshes do to build their meshes. Configure with
`-Dpcms_DIR=<prefix>/lib/cmake/pcms`, and with the prefixes of PCMS's
dependencies in `CMAKE_PREFIX_PATH`.
