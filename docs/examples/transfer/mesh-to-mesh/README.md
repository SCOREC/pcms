```{include} ../../../../examples/transfer/mesh-to-mesh/README.md
:relative-docs: ./
:end-before: '## Running'
```

```{figure} mesh-to-mesh.svg
:alt: The field on a fine triangular mesh and its projection on a coarser mesh, shown using the same color scale.

The source and projected fields on their respective meshes. Both panels use the same color scale.
```

## Key code

Create a field on each mesh. Interpolate the analytic function onto the source, then project that field onto the target.

### C++

```{literalinclude} ../../../../examples/transfer/mesh-to-mesh/main.cpp
:language: cpp
:start-at: const auto source_space =
:end-at: const auto error = pcms::L2NormDifference(target, source);
:dedent: 2
```

### Python

```{literalinclude} ../../../../examples/transfer/mesh-to-mesh/main.py
:language: python
:start-at: source_space = pcms.create_lagrange_space
:end-at: pcms.project(source, target)
:dedent: 4
```

## Running

```{include} ../../../../examples/transfer/mesh-to-mesh/README.md
:relative-docs: ./
:start-after: '## Running'
```
