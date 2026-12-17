# Installation

Use a container to run PCMS with its dependencies, or build it from
source with Spack or the SCOREC system modules.

## Run PCMS in a container

```{include} ../README.md
:start-after: '## Run PCMS in a container'
:end-before: '## Creating Archive for Release'
```

## Build and run the examples

When building PCMS from source, configure with
`-DPCMS_ENABLE_EXAMPLES=ON` or use one of the CMake presets above.
Run each example's CTest command from the build directory.

To build the examples against an installed PCMS, run these commands from
the repository root.

```console
cmake -S examples -B build-examples -Dpcms_DIR=<prefix>/lib/cmake/pcms
cmake --build build-examples
ctest --test-dir build-examples
```

For the Python examples, use a Python environment that can import
`pcms`. The Omega_h examples also import `PyOmega_h`. Run the scripts
from the repository root.

```console
python3 examples/fields/hello-field/main.py
pytest test/python/test_examples.py
```

See the [examples index](examples/README.md) for individual commands and
the expected output.

## Use PCMS from your project

The [examples' CMake project](https://github.com/SCOREC/pcms/blob/develop/examples/CMakeLists.txt)
shows how to use an installed PCMS package.

```cmake
find_package(pcms REQUIRED)
add_executable(my_code main.cpp)
target_link_libraries(my_code PRIVATE pcms::pcms)
```

Link `Omega_h::omega_h` too if your code calls Omega_h directly.
Use `-Dpcms_DIR=<prefix>/lib/cmake/pcms` to locate the PCMS package
and `CMAKE_PREFIX_PATH` to specify the prefixes of its dependencies.
