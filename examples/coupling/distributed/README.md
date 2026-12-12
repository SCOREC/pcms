# coupling/distributed

Two programs coupled through PCMS, each an MPI job on several ranks with its
own partition: a client on 2 ranks and a server on 4.

## Introduction

The client has a function $u$, linear Lagrange on a 16 × 16 triangle mesh of
the unit square, partitioned over its 2 ranks by `build_box`. The server
splits the exchange by quadrant (a redev recursive coordinate bisection, one
quadrant per rank), holds a copy of the client's mesh partitioned by those
quadrants, and a finer mesh of its own (24 × 24 cells) partitioned otherwise.
It builds two projections once, from the client's mesh onto its own and
back, both constrained to the moments of their source (the integrals of
$u$, $xu$ and $yu$).

For $t = 0, 0.5, 1$ the client sets $u$ from the closed form
$\cos t \, \sin(\pi x) \sin(\pi y) + \sin t \, xy$ and sends it; every client
rank sends the values it owns to the server ranks that own them. The server
projects $u$ onto its mesh and back, prints the integral on its mesh, and
sends $u$ back. The client checks that the L2 error of the round trip against
the closed form is within a factor 2 of the error of $u$ as sent, and that
the moments of the round trip are those of $u$ as sent to round-off. On each
side, rank 0 prints the results and checks them.

The programs' steps, as the sections of
[client.cpp](https://github.com/SCOREC/pcms/blob/develop/examples/coupling/distributed/client.cpp):

1. **The closed form**: the client's field, with the time as a parameter;
   each time gets a function of its own.
2. **The client's mesh and space**: the partitioned mesh and a linear
   Lagrange space on it, with a layout name for the coupler.
3. **Connecting to the server**: the client's coupler, its application and
   $u$, and `Setup`.
4. **The exchange loop**: set, send, receive and check $u$ at each time.

and of
[server.cpp](https://github.com/SCOREC/pcms/blob/develop/examples/coupling/distributed/server.cpp):

1. **The partition of the exchange**: the quadrant of a point and the redev
   partition that says the same.
2. **The client's mesh, partitioned by quadrant**: the server's copy of the
   client's mesh, each rank owning the vertices of its quadrant.
3. **The client's function and the server's mesh**: the copy of the client's
   space, and the server's own mesh and space.
4. **Accepting the client**: the server's coupler with the partition, and
   $u$ added on the copy of the client's space, and `Setup`.
5. **The operators, once**: the two constrained projections.
6. **The exchange loop**: receive $u$, project it there and back, and send
   it.

## Running

C++ only: the coupler has no Python binding. Needs PCMS with the coupler and
Omega_h, and redev with the fix of `RCBPtn::Broadcast` (SCOREC/redev 7331d7c
or later): with an older redev the client ranks other than 0 do not receive
the partition's dimension. The server runs on 4 ranks and the client on 2.
`run.sh` starts both in the current directory, where the coupler writes its
ADIOS2 streams (`coupling_distributed_c2s.bp` and
`coupling_distributed_s2c.bp`, removed first if an earlier run left them), and
prints both outputs.

```console
ctest -R example_coupling_distributed
sh examples/coupling/distributed/run.sh <server> <client> [mpiexec [-n flag]]
```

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

## Results

Output:

```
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

`< 1e-13` is round-off.

## APIs

| C++ |
|---|
| `CouplerComm` with a `redev::Partition` (`redev::RCBPtn`), `AddApplication` |
| `ApplicationComm::AddFunction`, `Setup` |
| `FunctionHandle::Send`, `Receive`, `GetFunction` |
| `SendPhase`, `ReceivePhase` |
| `omega_h::CreateGeometry` on a partitioned mesh, `LagrangeOptions::layout_name` |
| `CreateProjection`, `CreateConstrained` with `Moments` |
| `CreateInterpolator`, `L2Integral`, `MomentError` |
| `CreateAnalyticSpace`, `AnalyticSpace::CreateFunction` (one per time) |
