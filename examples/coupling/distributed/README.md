# coupling/distributed

Two programs coupled through PCMS, each an MPI job on several ranks with its
own partition: a client on 2 ranks and a server on 4. The client has a
function u on a 16 x 16 triangle mesh of the unit square, partitioned over
its ranks by `build_box`. The server splits the exchange by quadrant (a redev
recursive coordinate bisection, one quadrant per rank), holds a copy of the
client's mesh partitioned the same way, and a finer mesh of its own (24 x
24) partitioned otherwise. It builds two projections once: from the client's
mesh onto its own and back, both keeping the moments of their source (the
integrals of u, x u and y u).

Each step the client sets u from a time-dependent closed form and sends it;
every client rank sends the values it owns to the server ranks that own them.
The server projects u onto its mesh and back, and sends it; the client checks
that the round trip keeps the moments to round-off and the error within a
small factor of its own interpolation error:

```console
---- server
server on 4 ranks
step 0: the integral of u on the server's mesh is 0.402683081718
step 1: the integral of u on the server's mesh is 0.473400098136
step 2: the integral of u on the server's mesh is 0.428212260125
---- client
client on 2 ranks
     t   integral sent   error sent   error received   moment error
  0.00  0.402683081718     3.68e-03         3.76e-03       3.89e-16
  0.50  0.473400098136     3.11e-03         3.18e-03       2.11e-16
  1.00  0.428212260125     1.80e-03         1.84e-03       1.01e-16
```

C++ only (`client.cpp`, `server.cpp`): the coupler has no Python binding.
Needs PCMS with the coupler and Omega_h, and redev with the fix of
`RCBPtn::Broadcast` (SCOREC/redev 7331d7c or later): with an older redev
the client ranks other than 0 do not receive the partition's dimension.

What a partitioned server needs today, beyond client-server:

- The server adds the client's function itself, on a copy of the client's
  mesh, since functions the server rebuilds from the client's description
  need one rank on each side.
- That copy must be partitioned to fit the redev partition: the coupler
  matches the values a client rank sends to the DOF holders the receiving
  server rank owns, by global id, so each server rank must own exactly the
  vertices of its quadrant. A value no rank owns is dropped without an
  error. PCMS has no helper for this; `ClientMeshByQuadrant` in server.cpp
  migrates the cells and sets the vertex owners with Omega_h.
- The coupler's API takes redev and ADIOS2 types: `redev::Partition`
  (`redev::RCBPtn`, its cut tree breadth first from index 1),
  `redev::TransportType` and `adios2::Params`.

APIs: `CouplerComm`, `ApplicationComm::AddFunction`, `Setup`,
`FunctionHandle::Send`/`Receive`/`GetFunction`, `SendPhase`, `ReceivePhase`,
`omega_h::CreateGeometry` on partitioned meshes, `CreateProjection`,
`CreateConstrained`, `CreateInterpolator`, `L2Integral`, `MomentError`,
`AnalyticFunctor`.

Run: `ctest -R example_coupling_distributed` in the build, or, in the build
directory of this example, `sh <source>/run.sh`, which starts
`mpiexec -n 4 coupling_distributed_server` and
`mpiexec -n 2 coupling_distributed_client` together and prints both outputs.
