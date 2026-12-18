```{include} ../../../../examples/coupling/client-server/README.md
:relative-docs: ./
:end-before: '## Running'
```

```{figure} client-server.svg
:alt: The client sends a field on a uniform grid. The server interpolates onto its triangular mesh and projects back onto the client grid.

One exchange. The server performs both transfers and returns the field on the client grid.
```

## Key code

After setup, the server receives the client field, transfers it onto its own mesh, and projects it back before sending the reply.

### C++ server

```{literalinclude} ../../../../examples/coupling/client-server/server.cpp
:language: cpp
:start-at: app->ReceivePhase([&] { u.Receive(); });
:end-at: app->SendPhase([&] { u.Send(); });
:dedent: 4
```

## Running

```{include} ../../../../examples/coupling/client-server/README.md
:relative-docs: ./
:start-after: '## Running'
```
