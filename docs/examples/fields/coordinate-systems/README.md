```{include} ../../../../examples/fields/coordinate-systems/README.md
:relative-docs: ./
:end-before: '## Running'
```

```{figure} coordinate-systems.svg
:alt: A cylindrical source grid with the Cartesian target outlined, beside the transferred temperature on the target grid.

A temperature slice at $z=0.5$. The dashed outline on the source shows the target footprint.
```

## Key code

Wrap the cylindrical source with a coordinate map so the transfer can evaluate it at Cartesian target points. Reuse the operators at each time step.

### C++

```{literalinclude} ../../../../examples/fields/coordinate-systems/main.cpp
:language: cpp
:start-at: const auto set_source =
:end-at: transfer->Apply(source, target);
:dedent: 2
```

### Python

```{literalinclude} ../../../../examples/fields/coordinate-systems/main.py
:language: python
:start-at: set_source = pcms.create_interpolator
:end-at: transfer.apply(source, target)
:dedent: 4
```

## Running

```{include} ../../../../examples/fields/coordinate-systems/README.md
:relative-docs: ./
:start-after: '## Running'
```
