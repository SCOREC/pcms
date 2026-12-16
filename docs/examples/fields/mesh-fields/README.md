```{include} ../../../../examples/fields/mesh-fields/README.md
:relative-docs: ./
:end-before: '## Running'
```

## Key code

Wrap the triangular mesh as a PCMS geometry, choose a Lagrange order and backend, then measure the interpolation error.

### C++

```{literalinclude} ../../../../examples/fields/mesh-fields/main.cpp
:language: cpp
:start-at: const auto geometry = pcms::omega_h::CreateGeometry
:end-at: errors[o][k] = pcms::L2NormDifference(u, exact_function);
:dedent: 4
```

### Python

```{literalinclude} ../../../../examples/fields/mesh-fields/main.py
:language: python
:start-at: geometry = pcms.omega_h.create_geometry
:end-at: errors[o].append(pcms.l2_norm_difference(u, exact_function))
:dedent: 8
```

## Running

```{include} ../../../../examples/fields/mesh-fields/README.md
:relative-docs: ./
:start-after: '## Running'
```
