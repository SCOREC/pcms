# PCMS: Parallel Coupler For Multimodel Simulations
 PCMS provides infrastructure to couple multiple simulation codes at scale on exascale systems. It uses scalable methodologies for transferring data between distributed applications. PCMS takes a hierarchical approach to field transfer using as much information as possible, such as mesh topology, to accommodate conservation and other physical constraints. In the context of limited information, alternative strategies, such as radial basis functions, are used to support field transfer. PCMS has been demonstrated on coupled fusion simulations that make use of volume coupling of high-dimensional data and complex coordinate systems.

## Versions

Released versions are on the `main` branch, tagged `vX.Y.Z`; their changes are
in [docs/release-notes](docs/release-notes). `develop` is the development
branch: it has the latest features and may break APIs between releases. Pull
requests go to `develop` (see [MAINTAINER.md](MAINTAINER.md)).

## Run PCMS in a container

PCMS provides pre-built containers for x86\_64 and arm64. To use these containers, with docker you cand do the following:

```console
$ docker pull ghcr.io/scorec/pcms:develop
$ docker run --rm -it ghcr.io/scorec/pcms:develop bash
```

| Tag | Contents |
|---|---|
| `develop` | Latest build of `develop` |
| `develop-YYYY-MM-DD` | build from specific date |

To run the Python examples ([examples/README.md](examples/README.md)), mount
a checkout of this repository:

```console
$ git clone https://github.com/SCOREC/pcms.git
$ docker run --rm -v $PWD/pcms:/pcms -w /pcms ghcr.io/scorec/pcms:develop \
    python3 examples/fields/hello-field/main.py
```

If you run into issues due to containers running as root, you may need to use the following environment variables for OpenMPI to work.
As with any container running as root, exercise caution.
`mpirun`:

```console
$ docker run --rm -e OMPI_ALLOW_RUN_AS_ROOT=1 -e OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 \
    ghcr.io/scorec/pcms:develop mpirun -n 2 python3 -c "import pcms"
```

More details about the container build process can be found here
[scorec-spack-packages](https://github.com/SCOREC/scorec-spack-packages#pcms-container-image).

## Build Instructions

There are two supported ways to build PCMS from source:

- [Spack](#build-with-spack) works on any Linux or macOS system.
- On [SCOREC systems](#build-on-scorec-systems), use the module-based scripts.

A plain CMake configure builds the core and needs only Kokkos and MPI. Every
optional capability (Omega_h, MeshFields, the PETSc projection solve, unit
checks with [LLNL units](https://github.com/LLNL/units), polynomial
reconstruction, XGC, MFEM, the coupler, the C and Fortran APIs, Python, examples) is
a `PCMS_ENABLE_<NAME>` flag that is off by default; see
[MIGRATION.md](MIGRATION.md#building-and-linking) for the list.

### Build configurations

[`CMakePresets.json`](CMakePresets.json) names the configurations CI builds
and tests (Ninja, Release, tests and examples on):

| Preset | Capabilities |
| --- | --- |
| `minimal` | none: Kokkos and MPI only |
| `polynomial-reconstruction` | `POLYNOMIAL_RECONSTRUCTION` |
| `unstructured` | `OMEGA_H`, `OMEGA_H_MESHFIELDS` |
| `conservative` | `unstructured` and `PETSC` |
| `coupling-core` | `COUPLER` |
| `coupling` | `COUPLER`, `OMEGA_H`, `XGC`, `C`, `FORTRAN` |
| `full` | everything except `MFEM` |
| `full-static` | `full` without `PYTHON`, static libraries and static PETSc |

Every preset except `minimal` also enables `UNITS`.

The presets hold no dependency paths; pass them at configure time. Configure,
build and test in one step, or configure only (into `build/<preset>`):

```console
$ CMAKE_PREFIX_PATH=<dependency prefixes> cmake --workflow --preset unstructured
$ cmake --preset unstructured -DCMAKE_PREFIX_PATH="<dependency prefixes>"
```

## Build with Spack

The environment in [`spack/spack.yaml`](spack/spack.yaml) builds PCMS from
your checkout. It fetches the PCMS
recipes from [scorec-spack-packages](https://github.com/SCOREC/scorec-spack-packages),
pins the version of the Spack package repository, and installs prebuilt
dependencies from the SCOREC build cache when they match your system
(Ubuntu 24.04 on x86\_64 or arm64). Elsewhere, Spack builds the dependencies
from source the first time.

1. Install Spack 1.2 or newer:
   ```console
   $ git clone --depth=2 -b releases/v1.2 https://github.com/spack/spack.git
   $ . spack/share/spack/setup-env.sh
   ```
2. Spack needs C, C++, and Fortran compilers. On Ubuntu, install them with
   `sudo apt install gcc g++ gfortran`. Spack finds them on the first build;
   `spack compiler list` shows what it found.
3. Build and install PCMS:
   ```console
   $ git clone https://github.com/SCOREC/pcms.git
   $ cd pcms
   $ spack env activate ./spack
   $ spack install
   ```

This environment has PCMS in *develop* mode after changing the source, you can run
`spack install` again to rebuild it. With the environment active, its view is on your `PATH`, so
`python3 -c "import pcms"` uses the Python bindings.

To build a different configuration, edit the spec in `spack/spack.yaml` and
run `spack concretize -f` before `spack install`. For example:

- `pcms@develop` builds without the optional features (Python, PETSc, NetCDF).
- `+cuda cuda_arch=80` (or `+rocm amdgpu_target=gfx90a`) builds for GPUs.
  Also add `~tests` if the build machine has no GPU, because the tests are
  run during the build.

`spack info pcms` lists available variants.

On the SCOREC RHEL9 machines, PCMS and its dependencies are built with the
system modules and the scripts in
[laces-lab/software-dependencies](https://github.com/laces-lab/software-dependencies).
Follow the instructions there.

## Python API

```python
source_space = pcms.create_lagrange_space(
    pcms.omega_h.create_geometry(source_mesh), 1, 1)
target_space = pcms.create_lagrange_space(
    pcms.omega_h.create_geometry(target_mesh), 1, 1)
source = source_space.create_function()
target = target_space.create_function()

bound = source_space.get_geometry().bind(pcms.CoordinateView(eval_coords))
values = source_space.create_point_evaluator(bound)
# for sources that evaluate derivatives
gradient = source_space.create_point_evaluator(
    bound, op=pcms.DifferentialOperator.CovariantDerivative)

bound = source_space.get_geometry().bind(target_space)
pcms.create_interpolator(source_space, target_space, bound).apply(source, target)
```

## Creating Archive for Release
`git archive --format=tar.gz -o /tmp/pcms.tar.gz --prefix=pcms/ develop`

## Running clang format on SCOREC
```console
module use /opt/scorec/spack/rhel9/v0222_2/lmod/linux-rhel9-x86_64/Core/
module load clang-format
module load llvm
find . -regex '.*\.\(cpp\|cxx\|cc\|c\|hpp\|h\)' -exec clang-format -style=file -i {} \;
```
