#!/usr/bin/env python3
"""hello-field: the smallest end-to-end program with PCMS.

PCMS describes a field in three layers:

  - a geometry: entities (cells, vertices, points) with coordinates in a
    coordinate system, and a search that locates points among them;
  - a function space on the geometry: which functions it holds and where
    their degrees of freedom (DOFs) live, the DOF holders;
  - a Function: one member of the space, with values at its DOF holders.

This program builds a linear Lagrange space on a uniform grid of the unit
square, sets a function from a closed form, evaluates it at a few points and
checks the values against the closed form. main.cpp next to this file is the
same program in C++.
"""
import sys

import numpy as np
import pcms

# Linear interpolation on cells of width h = 1/16 is accurate to
# h^2 (|u_xx| + |u_yy|) / 8 < 1e-2 for the function below.
TOLERANCE = 1e-2
NUM_POINTS = 5


def main():
    # ## The geometry
    #
    # Every geometry has a coordinate system, which says what its coordinates
    # mean. A uniform grid is given by its lower-left corner, its edge lengths
    # and its number of cells along each axis.
    cartesian = pcms.csys.create_cartesian(2)
    grid = pcms.UniformGrid2D()
    grid.edge_length = [1.0, 1.0]
    grid.bot_left = [0.0, 0.0]
    grid.divisions = [16, 16]
    geometry = pcms.uniform_grid.create_geometry(grid, cartesian)

    # ## The space and a function in it
    #
    # Linear (order 1) Lagrange functions with one component: the DOF holders
    # are the grid's vertices.
    space = pcms.create_lagrange_space(geometry, 1, 1)
    u = space.create_function("u")

    # ## A closed form
    #
    # A closed form is a callable of an (n, dim) array of points, in the
    # coordinate system of the function it is transferred to, returning their
    # n values. interpolate sets u's values at its DOF holders to the closed
    # form's.
    def exact(x):
        return np.sin(np.pi * x[:, 0]) * np.cos(np.pi * x[:, 1])

    pcms.interpolate(exact, u)

    # ## Evaluate at points
    #
    # Points are passed as a CoordinateView: an (n, dim) array tagged with its
    # coordinate system. evaluate locates them on u's geometry and returns u's
    # values there as a ValueView, with the basis they are in.
    s = (np.arange(NUM_POINTS) + 0.5) / NUM_POINTS
    points = np.stack([s, 1.0 - s * s], axis=1)
    values = pcms.evaluate(u, pcms.CoordinateView(cartesian, points))
    u_at_points = values.get_values()[:, 0]

    # The closed form evaluates directly on the same array.
    reference = exact(points)
    print("       x       y        u    exact")
    for p, v, e in zip(points, u_at_points, reference):
        print("  %6.3f  %6.3f  %7.4f  %7.4f" % (p[0], p[1], v, e))
    max_error = np.max(np.abs(u_at_points - reference))

    # ## The error over the whole square
    #
    # l2_norm_difference integrates |u - exact|^2 with the quadrature of u's
    # space.
    l2_error = pcms.l2_norm_difference(u, exact)
    print("max error at the points %.2e, L2 error %.2e" % (max_error, l2_error))
    if max_error < TOLERANCE and l2_error < TOLERANCE:
        return 0
    print("FAILED: error above tolerance", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
