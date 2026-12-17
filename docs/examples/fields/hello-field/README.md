```{include} ../../../../examples/fields/hello-field/README.md
:relative-docs: ./
:end-before: '## Running'
```

```{figure} hello-field.svg
:alt: A scalar field on a square grid with five query locations marked.

The interpolated field on the 16 × 16 grid. The white circles mark the five points evaluated in the example.
```

## Key code

Create a field, interpolate a function into it, and evaluate it at the requested points.

### C++

```{literalinclude} ../../../../examples/fields/hello-field/main.cpp
:language: cpp
:start-at: const auto space = pcms::CreateLagrangeSpace
:end-at: const auto values = pcms::CopyToHost(pcms::Evaluate(u, at));
:dedent: 2
```

### Python

```{literalinclude} ../../../../examples/fields/hello-field/main.py
:language: python
:start-at: space = pcms.create_lagrange_space
:end-at: pcms.interpolate(exact, u)
:dedent: 4
```

```{literalinclude} ../../../../examples/fields/hello-field/main.py
:language: python
:start-at: points = query_points()
:end-at: values = pcms.evaluate(u, at).get_values()[:, 0]
:dedent: 4
```

## Running

```{include} ../../../../examples/fields/hello-field/README.md
:relative-docs: ./
:start-after: '## Running'
```
