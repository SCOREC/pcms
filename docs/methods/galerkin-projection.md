# Galerkin projection

Galerkin projection finds the field in the target space that is closest to
the source in the $L^2$ norm over the integration domain $\Omega$. For scalar
fields, write the target field as $f_t=\sum_i c_i\psi_i$, where $\psi_i$ are
the target basis functions. Requiring the error to be orthogonal to each
target basis function gives the system $Mc=b$, with

$$
M_{ki}=\int_\Omega \psi_k\psi_i\,dV,
\qquad
b_k=\int_\Omega f_s\psi_k\,dV.
$$

The **mass matrix** $M$ depends on the target basis and the integration
domain. The **load vector** $b$ also depends on the source field. This is
where the geometry and evaluation capabilities of the source determine which
integration schemes are available.

- [Mesh intersection](mesh-intersection.md) partitions the integration into
  overlaps of source and target elements. On each overlap, both basis
  functions come from a single element of their respective mesh.
- [Stochastic Galerkin projection](stochastic-projection.md) samples source
  values within each target element. A control field on the target space
  supplies a deterministic contribution, and sampling estimates the
  residual contribution.

## When the integral is preserved

If the target space contains the constant function $1$, orthogonality of
$f_t-f_s$ to $1$ gives
$\int_\Omega f_t\,dV=\int_\Omega f_s\,dV$ for the exact projection. In a
computed transfer, the equality depends on the load quadrature and the
accuracy of the solve. A Monte Carlo load can give a mass error on an
individual transfer.

The equality is over the same $\Omega$ on both sides. If the source and target
meshes represent different physical domains, the integral over their overlap
and each integral over an entire mesh cover different regions. For a
projection over the full target domain, a source value outside the source
domain depends on the chosen extension or out-of-bounds policy.

See §2 of the [black-box coupling paper](https://arxiv.org/html/2603.00538#S2)
for the derivation and the [mesh-to-mesh example](../examples/transfer/mesh-to-mesh/README.md)
for a transfer using {cpp:func}`pcms::CreateProjection`.
