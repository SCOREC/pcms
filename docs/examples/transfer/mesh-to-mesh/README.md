```{include} ../../../../examples/transfer/mesh-to-mesh/README.md
:relative-docs: ./
:end-before: '## Running'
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
:end-at: error = pcms.l2_norm_difference(target, source)
:dedent: 4
```

## Running

```{include} ../../../../examples/transfer/mesh-to-mesh/README.md
:relative-docs: ./
:start-after: '## Running'
```
