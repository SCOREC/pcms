#!/usr/bin/env python3
"""coordinate-systems: one function, two coordinate systems.

Every geometry has a coordinate system, and the points of a transfer are in
the coordinate system of the target. A field stored in cylindrical
coordinates (R, theta, Z) reaches a target in Cartesian coordinates (x, y, z)
through a mapped space: the source space seen from Cartesian points, which a
coordinate map carries to (R, theta, Z) first.

The function is a rotating temperature,

  T = R^2 cos(2 (theta - t)) + Z = (x^2 - y^2) cos 2t + 2 x y sin 2t + z,

written once in each system. The program shows that the two closed forms are
the same function, then in a time loop sets T on a cylindrical grid and
transfers it to a Cartesian grid, checking the result against the Cartesian
closed form. main.cpp next to this file is the same program in C++.
"""
import sys

import numpy as np
import pcms

NUM_STEPS = 4
TIME_STEP = 0.25

# The two closed forms of T agree to round-off.
SAME_FUNCTION_TOLERANCE = 1e-12
# The transfer error is that of linear interpolation on the cylindrical grid,
# below 1e-2.
TRANSFER_TOLERANCE = 1e-2

# ## The closed forms
#
# A closed form that changes in time reads the time when it is called: the
# callables close over `state`, and the next evaluation sees a new time.
state = {"t": 0.0}


def temperature_r_theta_z(x):
    return x[:, 0] ** 2 * np.cos(2 * (x[:, 1] - state["t"])) + x[:, 2]


def temperature_xyz(x):
    t = state["t"]
    return ((x[:, 0] ** 2 - x[:, 1] ** 2) * np.cos(2 * t)
            + 2 * x[:, 0] * x[:, 1] * np.sin(2 * t) + x[:, 2])


def uniform_grid(bot_left, edge_length, divisions):
    grid = pcms.UniformGrid3D()
    grid.bot_left = bot_left
    grid.edge_length = edge_length
    grid.divisions = divisions
    return grid


def main():
    # ## Two grids in two coordinate systems
    #
    # The source grid's coordinates are (R, theta, Z), with R in [0.25, 2] and
    # theta in [-0.5, 2]; the target is the Cartesian box [0.5, 1.5] x [0, 1]
    # x [0, 1], which lies inside it.
    cylindrical = pcms.csys.create_cylindrical_r_theta_z()
    cartesian = pcms.csys.create_cartesian(3)
    source_space = pcms.create_lagrange_space(
        pcms.uniform_grid.create_geometry(
            uniform_grid([0.25, -0.5, 0.0], [1.75, 2.5, 1.0], [14, 20, 2]),
            cylindrical), 1, 1)
    target_space = pcms.create_lagrange_space(
        pcms.uniform_grid.create_geometry(
            uniform_grid([0.5, 0.0, 0.0], [1.0, 1.0, 1.0], [10, 10, 2]),
            cartesian), 1, 1)

    # ## Spaces seen from Cartesian points
    #
    # create_cartesian_to_cylindrical maps (x, y, z) to (R, theta, Z).
    # create_mapped_space(space, map) is `space` seen from the map's source
    # system: its geometry locates Cartesian points by their images in
    # cylindrical coordinates. A mapped space is the source of a transfer to
    # any Cartesian target.
    to_cylindrical = pcms.create_cartesian_to_cylindrical()

    # ## The same function in both systems
    #
    # An analytic space holds the functions of closed forms in one coordinate
    # system. The cylindrical closed form, interpolated through its mapped
    # space, and the Cartesian closed form, interpolated directly, give the
    # same values at the target's DOF holders.
    in_cylindrical = pcms.create_analytic_space(cylindrical)
    in_cartesian = pcms.create_analytic_space(cartesian)
    t_rtz = in_cylindrical.create_function("T", temperature_r_theta_z)
    t_xyz = in_cartesian.create_function("T", temperature_xyz)

    from_rtz = target_space.create_function("T from (R, theta, Z)")
    from_xyz = target_space.create_function("T from (x, y, z)")
    pcms.create_interpolator(
        pcms.create_mapped_space(in_cylindrical, to_cylindrical),
        target_space).apply(t_rtz, from_rtz)
    pcms.interpolate(t_xyz, from_xyz)
    difference = pcms.l2_norm_difference(from_rtz, from_xyz)
    print("the two closed forms differ by %.2e" % difference)

    # ## A transfer in a time loop
    #
    # Operators are created once and applied every step: setting the source
    # from the closed form and the transfer from the cylindrical grid to the
    # Cartesian one. Creating them locates the points, which is the expensive
    # part; applying them only evaluates. (C++ also creates the error
    # integral once, with L2Integral, which the Python module does not bind
    # yet.)
    source = source_space.create_function("T")
    target = target_space.create_function("T")
    set_source = pcms.create_interpolator(in_cylindrical, source_space)
    transfer = pcms.create_interpolator(
        pcms.create_mapped_space(source_space, to_cylindrical), target_space)

    max_error = 0.0
    print("     t   L2 error")
    for step in range(NUM_STEPS):
        state["t"] = step * TIME_STEP
        set_source.apply(t_rtz, source)
        transfer.apply(source, target)
        error = pcms.l2_norm_difference(target, t_xyz)
        print("  %.2f   %.2e" % (state["t"], error))
        max_error = max(max_error, error)

    if (difference < SAME_FUNCTION_TOLERANCE
            and max_error < TRANSFER_TOLERANCE):
        return 0
    print("FAILED: error above tolerance", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
