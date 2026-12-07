# compare

A smooth field, linear Lagrange on a 24 x 24 triangle mesh of the unit square,
transferred onto linear Lagrange on a non-nested 10 x 10 mesh in every way
PCMS offers, one row each. First interpolation and `CreateProjection` with
each integration: the default Gauss rule, the exact `Intersection` of the
meshes, `MonteCarlo` samples without a control variate, with the default one
(the interpolant), with an operator and with `CrossFit`, a sampled mass matrix
(with 4 samples per cell and with 1), and a `Quadrature` of one's own. Then
`CreateConstrained` around them: exact moments for the Gauss projection and
every Monte Carlo variant, the classic global fix-up (an exact total) for the
interpolation, and the lumped projection, whose properties already hold the
total and `bounded`, with and without the 1st moments. Each row prints the L2
error against the closed form and the errors of the 0th and 1st moments; the
program checks loose bounds on the L2 errors, the moments each constrained row
asks for to round-off, and that the lumped projection stays within the
source's bounds. A last projection onto order 0 gives the cell averages.

The rows show the trade-offs: interpolation is cheapest but does not keep the
moments; a projection keeps them only as well as it integrates, and
`CreateConstrained` makes them exact whatever the integration; Monte Carlo
without a control variate is noisy, and a control variate takes the noise down
to the residual; a sampled mass matrix fits the samples by least squares,
needs no control variate and is only slightly biased, but needs several
samples in each basis function's support; the lumped mass matrix keeps the
bounds and the total but smears the field, and exact 1st moments on top of it
give up the bounds.

APIs: `CreateInterpolator`, `CreateProjection` with `ProjectionOptions`
(`integration`: `Gauss`, `Intersection`, `MonteCarlo`, a `Quadrature` from
`CreateMonteCarloQuadrature`; `control_variate`: `NoControlVariate`, a
`std::shared_ptr<const TransferOperator<Real>>`, `CrossFit`; `mass`:
`MassMatrix` with `MassMatrixType::Lumped` or a sampled `integration`),
`CreateConstrained` with `Moments`, `TransferOperator::GetProperties`,
`L2NormDifference`, `MomentResiduals`, `MomentError`. Python:
`pcms.create_projection(source, target_space, integration=, control_variate=,
mass=pcms.MassMatrix(...))`, `pcms.create_constrained(transfer,
[pcms.Moments(degree)])`, `transfer.properties`, `pcms.MonteCarlo`,
`pcms.Intersection`, `pcms.CrossFit`, `pcms.NoControlVariate`,
`pcms.create_monte_carlo_quadrature`, `pcms.l2_norm_difference`,
`pcms.moment_residuals`, `pcms.moment_error`.

Run: `ctest -R example_transfer_compare` in the build, or
`python3 examples/transfer/compare/main.py`.
