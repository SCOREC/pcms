# Point localization

Given a point in physical coordinates, point localization finds the mesh
element that contains it and its parametric coordinates within that element.
An evaluator can then use those coordinates to compute the basis weights for
the field on that element.

PCMS uses a uniform grid to accelerate point location on unstructured meshes.
The grid covers the mesh, and each grid cell holds a list of candidate mesh
elements. A query first identifies its grid cell. The search tests the
candidate elements for containment and obtains the element coordinates. For a
triangle, these are barycentric coordinates.

```{figure} figures/point-localization.svg
:alt: A point in a highlighted search-grid cell also lies inside a highlighted triangle that spans several grid cells.

The blue grid cell gives the candidates to test for the red point. The
highlighted triangle contains the point.
```

At a shared edge or vertex, several elements can contain the same point in
their closure. The classification described in the paper uses the
lowest-dimensional mesh entity containing the point. A point on a vertex, for
example, is classified on the vertex.

In the API, {cpp:func}`Geometry::Bind <pcms::Geometry::Bind>` stores the result
in {cpp:class}`pcms::BoundPoints`. Evaluators can reuse that result when field
values change at fixed query coordinates. See the
[backend guide](../adding-a-backend.md) for the geometry and evaluator interfaces.

The search and classification are described in §3.3 of the
[PCMS paper](https://doi.org/10.1016/j.cpc.2026.110283).
