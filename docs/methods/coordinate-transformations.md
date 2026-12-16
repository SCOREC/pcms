# Coordinate transformations

PCMS uses coordinate maps to evaluate a field in one coordinate system at
points specified in another. To transfer a cylindrical field to a Cartesian
grid, construct a mapped source with
{cpp:func}`pcms::CreateMappedSpace` and a Cartesian-to-cylindrical map. The
map takes each Cartesian query $(x,y,z)$ to $(R,\theta,Z)$ in the source
system. The source geometry locates that point and the evaluator computes
the source value there.

For a scalar, the value at a physical point is the same in either coordinate
system. For a vector or tensor, the evaluator also expresses the result in
the requested [value basis](tensor-components.md). This step uses the
Jacobian of the map to relate the source and query bases.

## Metric and volume

The metric $g$ gives the dot products of the coordinate basis vectors. In
cylindrical coordinates $(R,\theta,Z)$, $g=\operatorname{diag}(1,R^2,1)$.
A small angular step $\Delta\theta$ has length $R\Delta\theta$. This scale
sets how angular components are expressed and enters the volume element.

```{figure} figures/cylindrical-metric.svg
:alt: Two circular arcs share the same angular span. The arc at the larger radius is longer.

Both arcs span the same angle $\Delta\theta$. Their lengths are $R_1\Delta\theta$
and $R_2\Delta\theta$.
```

A quadrature built in cylindrical coordinates weights the coordinate volume
$dR\,d\theta\,dZ$ by $R$ to integrate in physical space. The factor is
$\sqrt{\det g}$ for a full coordinate chart. It matters for integrating
scalar fields as well as for {cpp:class}`pcms::L2Integral` and
[Galerkin projection](galerkin-projection.md). Vector inner products in a
natural basis also use the metric to pair the components.

For an embedded geometry, the metric on its parameter domain can be obtained
from the embedding Jacobian $J$ and the ambient metric $g$ as $J^TgJ$. For
example, this gives the area factor for a surface parameterized by two
coordinates. See {cpp:func}`pcms::CreateEmbeddedGeometry` for the embedding
interface.

Section 3.4 of the [PCMS paper](https://doi.org/10.1016/j.cpc.2026.110283)
introduces the coordinate systems used in coupling. The
[coordinate systems example](../examples/fields/coordinate-systems/README.md)
shows the mapped scalar transfer in C++ and Python.
