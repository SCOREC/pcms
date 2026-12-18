# transfer/compare

Every way PCMS transfers a field onto another mesh, side by side, with the L2
error and the moment errors of each.

## Introduction

A smooth field, $u = e^x \sin(\pi y)$, is interpolated into linear Lagrange
on a fine triangle mesh of the unit square (24 × 24 cells), and transferred
onto linear Lagrange on a coarser mesh (10 × 10) whose vertices do not line up
with the fine one. On several ranks, each mesh is partitioned over all of
them, the two differently; the code is the same, and rank 0 prints the
results and checks them. `Intersection` needs both meshes on one rank, so on
several ranks the rows that use it are left out.

Each transfer is one row of a table: the L2 error of its result against the
closed form, and the errors of its 0th and 1st moments (the integrals of the
field times $1$, $x$ and $y$) against the source. Each row also prints the
smallest and the largest coefficient of the result over all ranks. The
program checks a loose
bound on each L2 error, the moments each constrained row asks for to
round-off, whether each transfer reports itself `bounded`, and that the
results of those that do stay within the source's range.

The [C++ example](https://github.com/SCOREC/pcms/blob/develop/examples/transfer/compare/main.cpp) and [Python example](https://github.com/SCOREC/pcms/blob/develop/examples/transfer/compare/main.py) run through
these methods.

1. **The meshes, the spaces and the source**: the two meshes, partitioned over
   all ranks, a linear Lagrange space on each, and the source set from the
   closed form.
2. **Interpolation**: the baseline. Each transfer is made once and kept in a
   list of rows, with what its result is checked against. Making an
   operator locates the points where it evaluates the source, and a
   projection also sets up its mass matrix and solver; applying it later
   only evaluates and solves.
3. **Projection with the default options**: Gauss integration and the
   consistent mass matrix.
4. **Exact integration**: `Intersection`, on one rank.
5. **Monte Carlo integration**: `MonteCarlo` with no control variate, the
   default one (the interpolation), an operator (the Gauss projection) and
   `CrossFit`; a sampled mass matrix with 4 and with 1 sample per cell; and a
   `Quadrature` built from the same Monte Carlo rule.
6. **Exact moments**: `CreateConstrained` around the operators made above,
   the Gauss projection and every Monte Carlo variant, and the total alone
   around the interpolation.
7. **The lumped mass matrix**: with `Intersection`, alone and with exact 1st
   moments, on one rank.
8. **Another target order**: the projection onto order 0, one value per
   triangle, with `Intersection`, on one rank.
9. **Applying and measuring**: each row applies its transfer to the source,
   prints the L2 error against the closed form and the errors of the 0th and
   1st moments against the source, and the result's range (`MinMax`), and
   checks them.
   `L2NormDifference` chooses the Gauss rule of the L2 error: of degree
   2 p + 2 for a space of order p against the closed form.

## Running

Build PCMS with Omega_h. Run on one rank to include the Intersection rows.
CTest runs the C++ example on one and four ranks.

The comparison keeps all transfer operators alive so they can share setup.
On one rank, an assertion-enabled Omega_h build can hit its mesh tag limit
as the operators allocate scratch fields.

```console
ctest -R example_transfer_compare
python3 examples/transfer/compare/main.py
mpiexec -n 4 python3 examples/transfer/compare/main.py
```

## Results

Output on 1 rank:

```
ranks: 1

method                                      L2 error  0th mom.  1st mom.     min     max
source                                                                    0.0000  2.7183
interpolation                               1.27e-02  8.11e-03  4.94e-03  0.0000  2.7183
projection (Gauss)                          5.65e-03  6.54e-05  4.09e-05 -0.0046  2.7327
Intersection                                5.64e-03   < 1e-13   < 1e-13 -0.0048  2.7345
MonteCarlo, no control var.                 3.56e-01  6.22e-03  6.28e-03 -0.2062  4.9528
MonteCarlo                                  6.29e-03  1.08e-04  1.69e-04 -0.0057  2.7426
MonteCarlo, Gauss control var.              6.02e-03  3.59e-05  1.25e-04 -0.0075  2.7432
MonteCarlo, CrossFit                        2.24e-02  3.83e-04  1.16e-03 -0.3360  2.7318
MonteCarlo, sampled mass                    6.06e-03  2.19e-04  2.53e-04 -0.0047  2.7436
MonteCarlo 1/cell, sampled mass             1.00e-02  1.02e-03  5.27e-04 -0.0735  2.7499
Quadrature (MonteCarlo rule)                6.29e-03  1.08e-04  1.69e-04 -0.0057  2.7426
projection (Gauss) + moments                5.67e-03   < 1e-13   < 1e-13 -0.0047  2.7326
MonteCarlo, no control var. + moments       3.56e-01   < 1e-13   < 1e-13 -0.2145  4.9480
MonteCarlo + moments                        6.32e-03   < 1e-13   < 1e-13 -0.0063  2.7418
MonteCarlo, Gauss control var. + moments    6.03e-03   < 1e-13   < 1e-13 -0.0083  2.7425
MonteCarlo, CrossFit + moments              2.23e-02   < 1e-13   < 1e-13 -0.3309  2.7311
MonteCarlo, sampled mass + moments          6.11e-03   < 1e-13   < 1e-13 -0.0056  2.7425
MonteCarlo 1/cell, sampled mass + moments   9.80e-03   < 1e-13   < 1e-13 -0.0725  2.7504
interpolation + total                       8.55e-03   < 1e-13  8.91e-04  0.0081  2.7264
Intersection, lumped                        5.54e-02   < 1e-13  1.68e-03  0.0793  2.6052
Intersection, lumped + moments              5.49e-02   < 1e-13   < 1e-13  0.0742  2.6153
order 0, Intersection                       9.81e-02   < 1e-13  9.74e-05  0.1063  2.6046
```

`< 1e-13` is round-off. On 4 ranks, the output starts with

```
ranks: 4
left out: the Intersection rows, which need one rank
```

and the table has every row but the four `Intersection` rows, with the same
numbers.

## API used

| C++ | Python |
|---|---|
| `CreateInterpolator` | `pcms.create_interpolator` |
| `CreateProjection` with `ProjectionOptions` | `pcms.create_projection` |
| `Intersection`, `MonteCarlo`, `CreateMonteCarloQuadrature` | `pcms.Intersection`, `pcms.MonteCarlo`, `pcms.create_monte_carlo_quadrature` |
| `NoControlVariate`, `CrossFit`, a `TransferOperator` as control variate | `pcms.NoControlVariate`, `pcms.CrossFit`, a transfer as `control_variate` |
| `MassMatrix`, `MassMatrixType::Lumped` | `pcms.MassMatrix`, `pcms.MassMatrixType.Lumped` |
| `CreateConstrained` with `Moments` | `pcms.create_constrained` with `pcms.Moments` |
| `TransferOperator::GetProperties`, `TransferOperator::GetTargetSpace` | `pcms.TransferOperator.properties`, `pcms.TransferOperator.get_target_space` |
| `MinMax` | `pcms.min_max` |
| `L2NormDifference`, `CreateAnalyticFunction` | `pcms.l2_norm_difference`, `pcms.create_analytic_function` |
| `MomentResiduals` | `pcms.moment_residuals` |
