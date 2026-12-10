# PCMS examples

Each example is one short program that tells one story, in C++ (`main.cpp`)
and Python (`main.py`) side by side, with the same name and the same checked
result. Each example's README.md describes the program, its steps (the
sections of the sources), how to run it and its output. Every example
generates its own data, runs in a few seconds and checks its result, so each
one is also a test. They use only the public PCMS API, and the examples on
Omega_h meshes run unchanged on any number of ranks.

## Reading order

| example | what you learn |
|---|---|
| [fields/hello-field](fields/hello-field) | geometry, space and function; a closed form; evaluation at points |
| [fields/mesh-fields](fields/mesh-fields) | Lagrange spaces of order 0, 1 and 2 on an Omega_h mesh; convergence of the interpolation error; the same code and results on any number of ranks |
| [fields/coordinate-systems](fields/coordinate-systems) | one function in Cartesian and cylindrical coordinates; mapped spaces; operators built once in a time loop |
| [transfer/vector-fields](transfer/vector-fields) | vectors and covectors; natural and physical components; transfers between coordinate systems |
| [transfer/compare](transfer/compare) | interpolation and every projection option side by side: Gauss, Intersection, MonteCarlo, control variates, mass matrices, CreateConstrained (exact moments, global fix-up, bounds); L2 and moment errors; the same code and results on any number of ranks |
| [coupling/client-server](coupling/client-server) | two programs coupled through PCMS: a server transfers a client's field it knows only by description (C++ only) |
| [coupling/distributed](coupling/distributed) | a client on 2 ranks and a server on 4, partitioned differently; conservative projections in the exchange loop (C++ only) |

hello-field comes first. mesh-fields and coordinate-systems each build on it,
vector-fields builds on coordinate-systems, and compare on mesh-fields.
client-server uses the transfers of all of them, and coupling/distributed
puts client-server on several ranks.

## Building and running

In the PCMS build, configure with `-DPCMS_ENABLE_EXAMPLES=ON` (the presets
do) and run `ctest -R example_`. Against an installed PCMS, build this
directory as a project of its own:

```console
cmake -S examples -B build-examples -Dpcms_DIR=<prefix>/lib/cmake/pcms
cmake --build build-examples
ctest --test-dir build-examples
```

The Python examples need the `pcms` module on `PYTHONPATH` (and `PyOmega_h`
for those on Omega_h meshes): `python3 examples/fields/hello-field/main.py`.
`pytest test/python/test_examples.py` runs them all.

An example that needs a capability PCMS was built without (Omega_h for
mesh-fields and compare, the coupler for the coupling track) is not built; in
Python it is skipped by the test. mesh-fields and compare run as tests on 1
and on 4 ranks; `pytest` runs their Python twins on one rank, and
`mpiexec -n 4 python3 main.py` on four.

`python-api-example` and `external-usage-example` are older examples, to be
replaced by the transfer track; transfer/compare replaces
`python-api-example/example_conservative_transfer.py`.
