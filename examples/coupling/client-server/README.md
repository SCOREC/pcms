# Couple a client and server

Send a field to a server, transfer it onto the server's mesh, and return it
to the client.

## Setup

The [client](https://github.com/SCOREC/pcms/blob/develop/examples/coupling/client-server/client.cpp) defines a piecewise-linear field $u$ on an 8 × 8
uniform grid of the unit square. During `Setup`, the server uses the
description sent by the client to construct its copy of $u$.

The [server](https://github.com/SCOREC/pcms/blob/develop/examples/coupling/client-server/server.cpp) builds an interpolator from the client grid onto its
own triangular mesh and a projection back to the client grid. It reuses
both operators for each exchange.

## Running

Build PCMS with the coupler and Omega_h. The client and server each run on one
MPI rank. The run script starts both jobs and prints their output. Run it in
a directory where it can write the ADIOS2 streams. It replaces the
`client_server_c2s.bp` and `client_server_s2c.bp` streams from an earlier run.

```console
ctest -R example_client_server
```

CTest runs the script in a separate directory. To run it directly from the
repository root after building with the `full` preset, use the built client
and server paths.

```console
sh examples/coupling/client-server/run.sh \
  build/full/examples/coupling/client-server/client_server_server \
  build/full/examples/coupling/client-server/client_server_client
```

## Results

The client compares the field before and after the round trip with the
analytic function. The round-trip L2 error must be within a factor of two
of the error before sending.

```text
---- server
step integral on the mesh
   0             0.391444
   1             0.463658
   2             0.422353
---- client
    t error sent error received
 0.00   1.33e-02       1.84e-02
 0.50   1.17e-02       1.59e-02
 1.00   7.20e-03       9.48e-03
```

## API used

| C++ |
|---|
| `CouplerComm`, `CouplerComm::AddApplication` with `redev::TransportType::BP4` |
| `ApplicationComm::AddFunction`, `ApplicationComm::Setup`, `ApplicationComm::GetFunctionHandle` |
| `FieldHandle::Send`, `FieldHandle::Receive`, `FunctionHandle::GetFunction`, `FunctionHandle::GetSpacePtr` |
| `ApplicationComm::SendPhase`, `ApplicationComm::ReceivePhase` |
| `LagrangeOptions::layout_name` |
| `CreateInterpolator`, `CreateProjection`, `L2Integral` |
| `CreateAnalyticSpace`, `AnalyticSpace::CreateFunction` (one per time) |
