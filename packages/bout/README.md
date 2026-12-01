# pcms::bout

BOUT++ grids as PCMS spaces, without BOUT++. A BOUT++ block's 2D arrays
(`GridArrays`) become a P1 space on its index grid, embedded in
(R, phi, Z) with the grid's metric and volume (`MakeSpace`); `CopyIn` and
`CopyOut` move a Field3D's values in and out of a `Function`.

```cpp
const auto file = pcms::bout::ReadGridArrays(path, nz, zperiod);
const auto bout = pcms::bout::MakeSpace(file.grid, "bout_p");
auto p = app->AddFunction(bout.space->CreateFunction<pcms::Real>(
  "P", {.units = pcms::Units::Parse("Pa")}));
app->Setup();
pcms::bout::CopyIn(field3d, bout, p.GetFunction());
app->SendPhase([&] { p.Send(); });
app->ReceivePhase([&] { p.Receive(); });
pcms::bout::CopyOut(p.GetFunction(), bout, field3d);
```

The package builds against an installed PCMS:

```sh
cmake -S packages/bout -B build-bout -Dpcms_DIR=<pcms>/lib/cmake/pcms
cmake --build build-bout
```

Examples (with the coupler): `bout_proxy_client` stands in for BOUT++. It
reads a grid's arrays (the text format of `ReadGridArrays`), sends a
pressure on that grid and receives it back three times. `bout_server`
rebuilds the space from the client's description, interpolates the pressure
onto a 2x refined space and projects it back. The client fails if the
integral of the pressure changes by more than 1e-12 relative.

```sh
mpirun -n 1 bout_server &
mpirun -n 1 bout_proxy_client grid_arrays.txt
```
