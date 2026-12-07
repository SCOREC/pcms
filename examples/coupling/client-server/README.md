# client-server

Two programs coupled through PCMS, each its own MPI job. The client has a
function on a uniform grid; it adds it to the coupler, which describes it to
the server at `Setup`. The server rebuilds a mirror of the function from the
description, with no code for the client's grid, and builds two operators
once: an interpolator onto its Omega_h mesh and a Galerkin projection back.
Each step the client sets its function from a time-dependent closed form and
sends it; the server carries it onto the mesh and projects it back; the
client receives the result and checks that the round trip keeps the error
within a small factor of its own interpolation error.

C++ only: `client.cpp` and `server.cpp`. Needs PCMS with the coupler and
Omega_h. A coupler server whose functions are rebuilt from descriptions runs
on one rank, as does its client.

APIs: `CouplerComm`, `ApplicationComm::AddFunction`, `Setup`,
`GetFunctionHandle`, `FunctionHandle::Send`/`Receive`/`GetFunction`/
`GetSpacePtr`, `SendPhase`, `ReceivePhase`, `CreateInterpolator`,
`CreateProjection`, `L2Integral`, `AnalyticFunctor`.

Run: `ctest -R example_client_server` in the build, or, in the build
directory of this example, `sh <source>/run.sh`, which starts
`mpiexec -n 1 client_server_server` and `mpiexec -n 1 client_server_client`
together and prints both outputs.
