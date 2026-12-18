# Couple programs on multiple MPI ranks

Exchange a field between a two-rank client and a four-rank server. Each
program partitions the mesh differently.

## Setup

The [client](https://github.com/SCOREC/pcms/blob/develop/examples/coupling/distributed/client.cpp) defines a piecewise-linear field $u$ on a triangular
mesh with 16 subdivisions along each side of the unit square. The
[server](https://github.com/SCOREC/pcms/blob/develop/examples/coupling/distributed/server.cpp) divides the exchange by quadrant. It provides its own
copy of the client mesh with the same global vertex IDs and owns each
vertex on the rank assigned to that quadrant. The coupler routes values
by position and matches them to degrees of freedom by global ID. If the
receiving rank does not own a vertex, its value is dropped.

The server projects $u$ onto its own finer mesh and back. Both projections
preserve the integrals of $u$, $xu$, and $yu$ by applying an explicit moment
constraint.

## Running

Build PCMS with the coupler and Omega_h. Use redev 7331d7c or later so that
all client ranks receive the dimension of the server partition during
`Setup`. Run the script in a directory where it can write the ADIOS2
streams. It replaces the `coupling_distributed_c2s.bp` and
`coupling_distributed_s2c.bp` streams from an earlier run.

```console
ctest -R example_coupling_distributed
```

CTest runs the script in a separate directory. To run it directly from the
repository root after building with the `full` preset, use the built client
and server paths.

```console
sh examples/coupling/distributed/run.sh \
  build/full/examples/coupling/distributed/coupling_distributed_server \
  build/full/examples/coupling/distributed/coupling_distributed_client
```

## Results

The client checks that the round trip preserves the three moments to
round-off and that its L2 error stays within twice the error before sending.

```text
---- server
ranks: 4

step integral on the mesh
   0       0.402683081718
   1       0.473400098136
   2       0.428212260125
---- client
ranks: 2

    t   integral sent error sent error received moment error
 0.00  0.402683081718   3.92e-03       3.99e-03      < 1e-13
 0.50  0.473400098136   3.32e-03       3.39e-03      < 1e-13
 1.00  0.428212260125   1.92e-03       1.96e-03      < 1e-13
```

## API used

| C++ |
|---|
| `CouplerComm` with a `redev::Partition` (`redev::RCBPtn`), `CouplerComm::AddApplication` |
| `ApplicationComm::AddFunction`, `ApplicationComm::Setup` |
| `FieldHandle::Send`, `FieldHandle::Receive`, `FunctionHandle::GetFunction` |
| `ApplicationComm::SendPhase`, `ApplicationComm::ReceivePhase` |
| `omega_h::CreateGeometry` on a partitioned mesh, `LagrangeOptions::layout_name` |
| `CreateProjection`, `CreateConstrained` with `Moments` |
| `CreateInterpolator`, `L2Integral`, `MomentError` |
| `CreateAnalyticSpace`, `AnalyticSpace::CreateFunction` (one per time) |
