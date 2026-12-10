#!/usr/bin/env python3
"""hello-field: the smallest end-to-end program with PCMS.

README.md explains the program and its output; main.cpp next to this file is
the same program in C++.
"""
import sys

import numpy as np
import pcms

NUM_POINTS = 5

# Linear interpolation on cells of width h = 1/16 is accurate to
# h^2 (|u_xx| + |u_yy|) / 8 < 1e-2 for the function below.
TOLERANCE = 1e-2


def check(passed, what):
    """Prints FAILED: <what> to stderr unless passed; returns passed."""
    if not passed:
        print(f"FAILED: {what}", file=sys.stderr)
    return passed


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
    at = pcms.CoordinateView(cartesian, points)
    values = pcms.evaluate(u, at).get_values()[:, 0]

    # The closed form is a Function too, of an analytic space: it evaluates at
    # the same points the same way, which gives the reference values.
    reference = pcms.evaluate(pcms.create_analytic_function(exact, cartesian),
                              at).get_values()[:, 0]

    print(f"{'x':>7} {'y':>7} {'u':>8} {'exact':>8}")
    for p, v, e in zip(points, values, reference):
        print(f"{p[0]:7.3f} {p[1]:7.3f} {v:8.4f} {e:8.4f}")
    max_error = np.max(np.abs(values - reference))

    # ## The error over the whole square
    #
    # l2_norm_difference integrates |u - exact|^2 with the quadrature of u's
    # space.
    l2_error = pcms.l2_norm_difference(u, exact)
    print(f"\nmax error at the points: {max_error:.2e}")
    print(f"L2 error: {l2_error:.2e}")
    # Every check runs: `check(...) and ok`, not `ok and check(...)`.
    ok = check(max_error < TOLERANCE, "the max error at the points")
    ok = check(l2_error < TOLERANCE, "the L2 error") and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
