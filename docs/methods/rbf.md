# Radial basis functions

PCMS can reconstruct a field from source coordinates and values alone. The
RBF method in the papers treats the source sites as a point cloud and fits a
local polynomial at each query point. The radial basis function supplies the
weights for the fit.

## Local polynomial fit

1. Find the source sites within a cutoff radius $r_c$ of the query. The
   neighborhood search can grow the radius to reach a minimum support count.
2. Give each site a weight $\phi(r)$ based on its distance $r$ from the query.
   Fit a polynomial to the source values by weighted least squares.
3. Evaluate the fitted polynomial at the query point.

With a Vandermonde matrix $A$ on the support sites, source values $b$, and
diagonal weight matrix $\Phi$, the fit finds coefficients $c$ that minimize

$$
\left\|\Phi(Ac-b)\right\|_2^2 + \lambda\left\|c\right\|_2^2.
$$

The polynomial degree sets the number of coefficients to fit. The support
sites must provide enough independent information to determine those
coefficients. The parameter $\lambda$ controls Tikhonov regularization.

## Kernels

The table gives the weights used by the
[current implementation](https://github.com/SCOREC/pcms/blob/develop/src/pcms/backends/point_cloud/mls_interpolation.cpp).
Here $r$ is the distance to a source site, $q=r/r_c$, and $a$ is
`MLSOptions::decay_factor`. The radial kernels return zero for $r>r_c$.
`NO_OP` gives every site selected by the neighborhood search a unit weight.

| `MLSOptions::basis` | Weight for $r\le r_c$ |
| --- | --- |
| Gaussian (`RBF_GAUSSIAN`) | $\exp[-(ar)^2]$ |
| $C^4$ (`RBF_C4`) | $(5q^5+30q^4+72q^3+82q^2+36q+6)(1-q)^6$ |
| Constant (`RBF_CONST`) | $1$ |
| Identity (`NO_OP`) | $1$ for every selected site |
| Multiquadric (`RBF_MULTIQUADRIC`) | $\sqrt{1+(aq)^2}$ |
| Inverse multiquadric (`RBF_INVMULTIQUADRIC`) | $1/\sqrt{1+(aq)^2}$ |
| Thin-plate spline (`RBF_THINPLATESPLINE`) | $(aq)^2\log(aq)$ for $aq>0$ |
| Cubic (`RBF_CUBIC`) | $(aq)^3$ |

```{figure} figures/rbf-kernels.png
:alt: Seven radial kernel profiles over normalized distances, including a flat constant profile, decaying Gaussian and C4 profiles, and increasing cubic and multiquadric profiles.

Figure 2 of the PCMS paper shows the published kernel profiles over $r/r_c$
with $a=2$ where applicable. The plotted Gaussian uses normalized distance.
```

## Using the reconstruction in PCMS

Use {cpp:func}`pcms::CreatePolynomialReconstructionSpace` on a point-cloud
geometry. {cpp:struct}`pcms::NeighbourhoodOptions` controls the support search.
{cpp:struct}`pcms::MLSOptions` controls the polynomial degree, kernel, and
regularization. The local fits determine point values independently, so the
target integral can change during transfer.
[Mesh intersection](mesh-intersection.md) and
[Stochastic Galerkin projection](stochastic-projection.md) assemble a
load by integrating against the target basis functions.

The fit is described in §3.2.1 of the
[PCMS paper](https://doi.org/10.1016/j.cpc.2026.110283). Section 5 of the
[black-box coupling paper](https://arxiv.org/abs/2603.00538) uses a linear fit
with the $C^4$ kernel.
