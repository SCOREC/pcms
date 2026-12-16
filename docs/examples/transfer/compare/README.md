```{include} ../../../../examples/transfer/compare/README.md
:relative-docs: ./
:end-before: '## Introduction'
```

## Key code

Choose the integration rule when building the transfer operator. These two Monte Carlo cases share the same sampling rule. The second uses the default interpolated control variate.

### C++

```{literalinclude} ../../../../examples/transfer/compare/main.cpp
:language: cpp
:start-at: const pcms::MonteCarlo monte_carlo{Samples, Seed};
:end-before: // Any transfer operator onto the target space
:dedent: 2
```

### Python

```{literalinclude} ../../../../examples/transfer/compare/main.py
:language: python
:start-at: monte_carlo = pcms.MonteCarlo(SAMPLES, seed=SEED)
:end-before: '# Any transfer operator onto the target space'
:dedent: 4
```

## Introduction

```{include} ../../../../examples/transfer/compare/README.md
:relative-docs: ./
:start-after: '## Introduction'
```
