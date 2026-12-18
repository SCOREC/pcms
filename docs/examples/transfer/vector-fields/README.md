```{include} ../../../../examples/transfer/vector-fields/README.md
:relative-docs: ./
:end-before: '## Running'
```

```{figure} vector-fields.svg
:alt: Arrows for the same field on a polar sampling grid and on the Cartesian target.

The gradient of $\theta$ in the slice $z=0.5$. Both panels draw arrows in Cartesian coordinates on the same scale. The source is sampled along radii and arcs, and the transferred values are shown at selected target vertices.
```

## Key code

Describe the cylindrical components with a value basis, then map the evaluation coordinates to the cylindrical source. The interpolator returns components in the target field’s basis.

### C++

```{literalinclude} ../../../../examples/transfer/vector-fields/main.cpp
:language: cpp
:start-at: const auto space =
:end-at: ->Apply(space->CreateFunction("grad theta", fn), b);
:dedent: 2
```

### Python

```{literalinclude} ../../../../examples/transfer/vector-fields/main.py
:language: python
:start-at: space = pcms.create_analytic_space
:end-at: target_space).apply(space.create_function("grad theta", fn), b)
:dedent: 4
```

## Running

```{include} ../../../../examples/transfer/vector-fields/README.md
:relative-docs: ./
:start-after: '## Running'
```
