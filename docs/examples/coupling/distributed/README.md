```{include} ../../../../examples/coupling/distributed/README.md
:relative-docs: ./
:end-before: '## Running'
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
