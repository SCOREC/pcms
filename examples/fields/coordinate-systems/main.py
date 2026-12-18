#!/usr/bin/env python3
import sys

import numpy as np
import pcms

NUM_STEPS = 4
TIME_STEP = 0.25

SAME_FUNCTION_TOLERANCE = 1e-12
ROUND_OFF = 1e-13
TRANSFER_TOLERANCE = 1e-2

def check(passed, what):
    if not passed:
        print(f"FAILED: {what}", file=sys.stderr)
    return passed


def fmt(value):
    return "< 1e-13" if value < ROUND_OFF else f"{value:.2e}"


def temperature_r_theta_z(x, t):
    return x[:, 0] ** 2 * np.cos(2 * (x[:, 1] - t)) + x[:, 2]


def temperature_xyz(x, t):
    return ((x[:, 0] ** 2 - x[:, 1] ** 2) * np.cos(2 * t)
            + 2 * x[:, 0] * x[:, 1] * np.sin(2 * t) + x[:, 2])


def uniform_grid(bot_left, edge_length, divisions):
    grid = pcms.UniformGrid3D()
    grid.bot_left = bot_left
    grid.edge_length = edge_length
    grid.divisions = divisions
    return grid


def create_spaces(cylindrical, cartesian):
    source_space = pcms.create_lagrange_space(
        pcms.uniform_grid.create_geometry(
            uniform_grid([0.25, -0.5, 0.0], [1.75, 2.5, 1.0], [14, 20, 2]),
            cylindrical), 1, 1)
    target_space = pcms.create_lagrange_space(
        pcms.uniform_grid.create_geometry(
            uniform_grid([0.5, 0.0, 0.0], [1.0, 1.0, 1.0], [10, 10, 2]),
            cartesian), 1, 1)
    return source_space, target_space


def main():
    cylindrical = pcms.csys.create_cylindrical_r_theta_z()
    cartesian = pcms.csys.create_cartesian(3)
    source_space, target_space = create_spaces(cylindrical, cartesian)

    # The interpolator queries the source at Cartesian target points.
    to_cylindrical = pcms.create_cartesian_to_cylindrical()

    in_cylindrical = pcms.create_analytic_space(cylindrical)
    in_cartesian = pcms.create_analytic_space(cartesian)
    t_rtz = in_cylindrical.create_function(
        "T", lambda x: temperature_r_theta_z(x, 0.0))
    t_xyz = in_cartesian.create_function(
        "T", lambda x: temperature_xyz(x, 0.0))

    from_rtz = target_space.create_function("T from (R, theta, Z)")
    from_xyz = target_space.create_function("T from (x, y, z)")
    pcms.create_interpolator(
        pcms.create_mapped_space(in_cylindrical, to_cylindrical),
        target_space).apply(t_rtz, from_rtz)
    pcms.interpolate(t_xyz, from_xyz)
    difference = pcms.l2_norm_difference(from_rtz, from_xyz)
    print(f"difference of the two closed forms: {fmt(difference)}")
    ok = check(difference < SAME_FUNCTION_TOLERANCE,
               "the difference of the two closed forms")

    source = source_space.create_function("T")
    target = target_space.create_function("T")
    set_source = pcms.create_interpolator(in_cylindrical, source_space)
    transfer = pcms.create_interpolator(
        pcms.create_mapped_space(source_space, to_cylindrical), target_space)
    error_of = pcms.L2Integral(target_space, in_cartesian)

    print(f"\n{'t':>5} {'L2 error':>9}")
    for step in range(NUM_STEPS):
        t = step * TIME_STEP
        set_source.apply(in_cylindrical.create_function(
            "T", lambda x: temperature_r_theta_z(x, t)), source)
        transfer.apply(source, target)
        error = error_of.norm_difference(
            target, in_cartesian.create_function(
                "T", lambda x: temperature_xyz(x, t)))
        print(f"{t:5.2f} {error:9.2e}")
        ok = check(error < TRANSFER_TOLERANCE,
                   f"t = {t:f}: the L2 error") and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
