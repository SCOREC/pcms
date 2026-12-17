# Tensor components, derivatives, and units

{cpp:struct}`pcms::ValueBasis` tells PCMS how a field's stored components
represent a value. It records the coordinate system, the scaling of the
components, and whether each tensor index is contravariant or covariant.
The same physical field can be represented in several value bases.

## Natural and physical components

Natural vector components multiply the coordinate basis vectors
$\partial\mathbf{x}/\partial q^i$. Natural covector components multiply the
dual basis, written $dq^i$. A tensor uses the corresponding basis for each
index. Physical components use the normalized vectors of those bases.

In cylindrical coordinates the natural angular vector is $R\mathbf e_\theta$,
and the natural angular covector $d\theta$ has magnitude $1/R$. For example,
the angular gradient has physical angular component $1/R$. Its natural
angular component is $1/R^2$ as a vector and $1$ as a covector. The
[vector fields example](../examples/transfer/vector-fields/README.md) compares
all four representations by transferring them to Cartesian coordinates.

## Derivatives

Partial derivatives differentiate the stored components along the coordinate
directions. Covariant derivatives also account for variation of the basis.
For example, the cylindrical vector field $v=\partial_\theta$ has constant
natural components $(0,1,0)$. Its radial component-wise derivatives are zero,
while $\nabla_{\partial_R}v=\mathbf e_\theta$ because
$\partial_\theta=R\mathbf e_\theta$.

Choose the operator when creating a point evaluator. A space reports support
through {cpp:func}`Supports <pcms::FunctionSpace::Supports>`.

| `DifferentialOperator` | Result |
| --- | --- |
| `PartialDerivative` | First coordinate partials of the stored components. |
| `SecondPartialDerivative` | Second coordinate partials of the stored components. |
| `CovariantDerivative` | A tensor with one covariant index appended. |
| `SecondCovariantDerivative` | A tensor with two covariant indices appended. |
| `Divergence` | The contraction of a covariant derivative. |
| `Curl` | The curl, with orientation-sensitive sign under a reflection. |

PCMS leaves units unset on derivative results. For example, the caller can
label a physical temperature gradient in metres as `K/m` when storing the
result in another field.

## Units

Declare the units of a field's physical components in its value basis with
{cpp:class}`pcms::Units`. With `PCMS_ENABLE_UNITS` enabled, PCMS converts
compatible units during transfer and reports a dimensional mismatch if the
declared units are incompatible. If either side leaves its units unset,
transfer proceeds without unit conversion. Builds with units disabled retain
the unit labels as text.

The [units test](https://github.com/SCOREC/pcms/blob/develop/test/python/test_units.py) interpolates a constant field
from gauss to tesla. With unit conversion enabled, the target value is
$2\times10^{-4}\,\mathrm{T}$.

```{literalinclude} ../../test/python/test_units.py
:language: python
:start-at: source = source_space.create_function(
:end-at: pcms.create_interpolator(source_space, target_space).apply(source, target)
:dedent: 4
```
