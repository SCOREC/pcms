# Mesh intersection

[Galerkin projection](galerkin-projection.md) integrates the source field
times each target basis function to form the load. When both meshes are
available, split each target element into its intersections with source
elements. Within each intersection the same source and target elements
provide the two factors in the integrand.

## Adjacency walk

The search described in the paper starts by locating a target element’s
centroid on the source mesh. The source element found by localization seeds a
breadth-first walk through the source-mesh adjacency graph. Test each visited
source element for overlap with the target. Add the neighbors of intersecting
elements to the search front and continue until the front is empty.

```{figure} figures/adjacency-walk.png
:alt: Ten panels show a breadth-first search expanding across a source mesh around one outlined target triangle.

Figure 2 of the black-box coupling paper. The red outline is the target
element and the red dot is its centroid. The walk starts at the gray source
element. Dark blue marks intersecting elements, and light blue marks tested
elements that did not intersect the target.
```

## Clip and integrate

For each intersecting pair, R3D clips the elements to obtain their overlap as
a convex polytope. Decompose the overlap into simplices and apply numerical
quadrature to accumulate that pair’s contribution to the load. The method
integrates each local overlap as it is generated.

```{figure} figures/intersection-integration.png
:alt: A source and target triangle overlap, the overlap polygon is clipped, and the polygon is split into triangles from an anchor vertex.

Figure 3 of the black-box coupling paper. From left to right, the two
elements, the clipped intersection, and the simplices used for integration.
```

See §3.3 of the [black-box coupling paper](https://arxiv.org/abs/2603.00538)
for the search and integration procedure.
