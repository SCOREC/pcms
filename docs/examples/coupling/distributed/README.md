```{include} ../../../../examples/coupling/distributed/README.md
:relative-docs: ./
:end-before: '## Running'
```

```{figure} distributed.svg
:alt: The two client ranks and four server ranks own different sets of triangles on the same mesh.

Triangle ownership on the client and on the server’s copy of the client mesh. Omega_h partitions the client mesh across two ranks. The server splits its copy at $x=0.5$ and $y=0.5$. The coupler routes vertices by position and matches them by global ID.
```

## Key code

The server registers the client field and builds both projections once. Each projection explicitly preserves the moments requested by the example.

### C++ server

```{literalinclude} ../../../../examples/coupling/distributed/server.cpp
:language: cpp
:start-at: const auto u = app->AddFunction
:end-at: const pcms::L2Integral integral(mesh_space);
:dedent: 2
```

## Running

```{include} ../../../../examples/coupling/distributed/README.md
:relative-docs: ./
:start-after: '## Running'
```
