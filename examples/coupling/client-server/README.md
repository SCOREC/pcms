# coupling/client-server

Two programs coupled through PCMS: a server transfers a client's field that
it knows only by its description.

## Introduction

The client and the server are two programs, each its own MPI job, connected
through the PCMS coupler. The client has a function $u$, linear Lagrange on an
8 × 8 uniform grid of the unit square. It adds $u$ to the coupler, which
describes it to the server at `Setup`: its coordinate system, its geometry and
its space. The server rebuilds a mirror of $u$ from that description, with no
code of its own for the client's grid, and builds two operators once: an
interpolator from the client's grid onto its own Omega_h mesh (12 × 12
cells), and a projection from the mesh back onto the grid.

For $t = 0, 0.5, 1$ the client sets $u$ from the closed form
$\cos t \, \sin(\pi x) \sin(\pi y) + \sin t \, xy$ and sends it; the server
receives it, carries it onto its mesh and projects it back into $u$, prints
the integral of the mesh field, and sends $u$ back. The client receives it and
checks that the L2 error of the round trip against the closed form is within
a factor 2 of the error of $u$ as sent.

The programs' steps, as the sections of
[client.cpp](https://github.com/SCOREC/pcms/blob/develop/examples/coupling/client-server/client.cpp):

1. **The closed form**: the client's field, with the time as a parameter; each
   time gets a function of its own.
2. **The client's space**: a linear Lagrange space on the uniform grid, with
   a layout name for the coupler.
3. **Connecting to the server**: the client's coupler, its application and
   $u$, and `Setup`.
4. **The exchange loop**: set, send, receive and check $u$ at each time.

and of
[server.cpp](https://github.com/SCOREC/pcms/blob/develop/examples/coupling/client-server/server.cpp):

1. **The server's mesh**: a linear Lagrange space on an Omega_h mesh of the
   square.
2. **Accepting the client**: the server's coupler, with the partition of the
   exchanged data over its ranks, and `Setup`.
3. **The mirror of u and the operators**: the mirror rebuilt from the
   client's description, the interpolator onto the mesh and the projection
   back.
4. **The exchange loop**: receive $u$, transfer it there and back, and send
   it.

## Running

C++ only. Needs PCMS with the coupler and Omega_h. Each program runs on one
rank. `run.sh` starts both in the current directory, where the coupler
writes its ADIOS2 streams (`client_server_c2s.bp` and `client_server_s2c.bp`,
removed first if an earlier run left them), and prints both outputs.

```console
ctest -R example_client_server
sh examples/coupling/client-server/run.sh <server> <client> [mpiexec]
```

## Results

Output:

```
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

## APIs

| C++ |
|---|
| `CouplerComm`, `AddApplication` with `redev::TransportType::BP4` |
| `ApplicationComm::AddFunction`, `Setup`, `GetFunctionHandle` |
| `FunctionHandle::Send`, `Receive`, `GetFunction`, `GetSpacePtr` |
| `SendPhase`, `ReceivePhase` |
| `LagrangeOptions::layout_name` |
| `CreateInterpolator`, `CreateProjection`, `L2Integral` |
| `CreateAnalyticSpace`, `AnalyticSpace::CreateFunction` (one per time) |
