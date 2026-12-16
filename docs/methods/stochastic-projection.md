# Stochastic Galerkin projection

When the source provides point values and its discretization is unavailable,
the target basis still defines the [Galerkin mass matrix](galerkin-projection.md).
The challenge is computing the load, which involves the source field at
points inside each target element. The black-box coupling paper uses Monte
Carlo integration of the load with a control variate.

Interpolate the source field $f_s$ onto the target space to obtain a control
field $g$. On each target element $t$, integrate the control contribution
deterministically. Draw $N$ uniform samples $X_j$ in the element and use
pointwise evaluations to integrate the residual. For target basis function
$\psi_i$, the element load estimate is

$$
\widehat b_i^{\,t} =
  \int_t \alpha g(x)\,\psi_i(x)\,dx
  + \frac{|t|}{N}\sum_{j=1}^{N}
      \big(f_s(X_j)-\alpha g(X_j)\big)\,\psi_i(X_j).
$$

Assemble these element estimates and solve the target mass system. For a
fixed source and control field, the expected residual contribution is its
exact integral. Adding back the deterministic control contribution makes the
load estimate unbiased. A control field that tracks the source can reduce
sampling variance. An individual transfer can still have a mass error.

See §4 and the error analysis in the appendices of the
[black-box coupling paper](https://arxiv.org/abs/2603.00538).
