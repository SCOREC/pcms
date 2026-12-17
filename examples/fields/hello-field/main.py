#!/usr/bin/env python3
import sys

import numpy as np
import pcms

NUM_POINTS = 5
TOLERANCE = 1e-2


def check(passed, what):
    if not passed:
        print(f"FAILED: {what}", file=sys.stderr)
    return passed


def exact(x):
    return np.sin(np.pi * x[:, 0]) * np.cos(np.pi * x[:, 1])


def create_field(cartesian):
    grid = pcms.UniformGrid2D()
    grid.edge_length = [1.0, 1.0]
    grid.bot_left = [0.0, 0.0]
    grid.divisions = [16, 16]
    geometry = pcms.uniform_grid.create_geometry(grid, cartesian)

    space = pcms.create_lagrange_space(geometry, 1, 1)
    u = space.create_function("u")

    pcms.interpolate(exact, u)
    return grid, u


def query_points():

    s = (np.arange(NUM_POINTS) + 0.5) / NUM_POINTS
    return np.stack([s, 1.0 - s * s], axis=1)


def main():
    cartesian = pcms.csys.create_cartesian(2)
    _, u = create_field(cartesian)
    points = query_points()
    at = pcms.CoordinateView(cartesian, points)
    values = pcms.evaluate(u, at).get_values()[:, 0]

    reference = pcms.evaluate(pcms.create_analytic_function(exact, cartesian),
                              at).get_values()[:, 0]

    print(f"{'x':>7} {'y':>7} {'u':>8} {'exact':>8}")
    for p, v, e in zip(points, values, reference):
        print(f"{p[0]:7.3f} {p[1]:7.3f} {v:8.4f} {e:8.4f}")
    max_error = np.max(np.abs(values - reference))

    l2_error = pcms.l2_norm_difference(u, exact)
    print(f"\nmax error at the points: {max_error:.2e}")
    print(f"L2 error: {l2_error:.2e}")
    ok = check(max_error < TOLERANCE, "the max error at the points")
    ok = check(l2_error < TOLERANCE, "the L2 error") and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
