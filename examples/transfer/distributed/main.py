#!/usr/bin/env python3
"""distributed: transfers between two meshes partitioned over several MPI
ranks.

The source and the target are triangle meshes of the unit square at different
resolutions, each partitioned over all ranks, and differently: the target is
turned half a turn, so that the part of the square a rank holds of the target
lies mostly in source cells other ranks own. The transfer code is the same as
for serial meshes: PCMS sees that the meshes are partitioned, and finds and
asks the rank that owns each point itself. Every call below is collective over
the ranks.

The program interpolates a field that changes in time, with the operators
built once, and projects a field P1 does not reproduce with exact moments. The
results are the same, to round-off, on any number of ranks: run it on 1 and on
4 and compare. main.cpp next to this file is the same program in C++.

    mpiexec -n 4 python3 main.py
"""
import sys

import numpy as np
import pcms
import PyOmega_h as omega_h

# cells per side of the source and the target meshes
SOURCE_DIVISIONS = 40
TARGET_DIVISIONS_X = 27
TARGET_DIVISIONS_Y = 33

# the time loop of the interpolation
NUM_STEPS = 10
TIME_STEP = 0.1

# Interpolation reproduces a linear field, and the projection the moments, to
# round-off; below this a value prints as such.
ROUND_OFF = 1e-13
MOMENT_TOLERANCE = 1e-12
# a loose bound on the L2 error of the projection of the wave
PROJECTION_TOLERANCE = 5e-3

# ## The closed forms
#
# A field linear in space, which P1 interpolation reproduces exactly, reading
# the time when it is called; and a wave P1 does not reproduce.
state = {"t": 0.0}


def linear(x):
    return 1.0 + 2.0 * x[:, 0] + 3.0 * x[:, 1] + state["t"]


def wave(x):
    return np.sin(6.0 * x[:, 0]) * np.cos(4.0 * x[:, 1]) + x[:, 0] * x[:, 1]


def fmt(value):
    return "< 1e-13" if value < ROUND_OFF else "%.2e" % value


def main():
    library = omega_h.OmegaHLibrary()
    world = library.world()
    root = world.rank() == 0

    # ## Two meshes, partitioned differently
    #
    # build_box on the world communicator partitions a mesh over all ranks
    # (Omega_h's recursive inertial bisection). The meshes may come from
    # anywhere, partitioned any way; PCMS needs them on the same ranks. The
    # target is turned half a turn, (x, y) to (1 - x, 1 - y): the square
    # stays, its partition turns.
    source_mesh = omega_h.build_box(
        world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0,
        SOURCE_DIVISIONS, SOURCE_DIVISIONS, 0, False)
    target_mesh = omega_h.build_box(
        world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0,
        TARGET_DIVISIONS_X, TARGET_DIVISIONS_Y, 0, False)
    target_mesh.set_coords(1.0 - np.asarray(target_mesh.coords()))

    # ## The spaces, as in serial code
    #
    # Omega_h's own linear Lagrange spaces: a projection needs the transpose
    # of the target's evaluation, which they have.
    cartesian = pcms.csys.create_cartesian(2)
    native = pcms.LagrangeBackend.OmegaH
    source_space = pcms.create_lagrange_space(
        pcms.omega_h.create_geometry(source_mesh, cartesian), 1, 1,
        backend=native)
    target_space = pcms.create_lagrange_space(
        pcms.omega_h.create_geometry(target_mesh, cartesian), 1, 1,
        backend=native)
    source = source_space.create_function("u")
    target = target_space.create_function("u")

    if root:
        print("on %d rank(s)" % world.size())

    # ## Interpolation in a time loop
    #
    # Creating the interpolator finds, once, the source cell and the owning
    # rank of each target DOF holder, and plans the exchange of their values;
    # each step only evaluates and exchanges along that plan. The operator
    # that sets the source from the closed form and the integral of the error
    # are made once too.
    closed_forms = pcms.create_analytic_space(cartesian)
    linear_function = closed_forms.create_function("linear", linear)
    set_source = pcms.create_interpolator(closed_forms, source_space)
    interpolator = pcms.create_interpolator(source_space, target_space)
    error_of = pcms.L2Integral(target_space, closed_forms)

    interpolation_error = 0.0
    for step in range(NUM_STEPS):
        state["t"] = step * TIME_STEP
        set_source.apply(linear_function, source)
        interpolator.apply(source, target)
        interpolation_error = max(
            interpolation_error,
            error_of.norm_difference(target, linear_function))
    if root:
        print("interpolation, %d steps: L2 error %s"
              % (NUM_STEPS, fmt(interpolation_error)))

    # ## Projection with exact moments
    #
    # The same calls as in serial: a projection, constrained to the source's
    # moments, the integrals of u, x u and y u, which then hold to round-off.
    # moment_error compares them, each by the quadrature of its own mesh.
    pcms.interpolate(wave, source)
    projection = pcms.create_constrained(
        pcms.create_projection(source_space, target_space), [pcms.Moments()])
    projection.apply(source, target)
    projection_error = pcms.l2_norm_difference(target, wave)
    moment_error = pcms.moment_error(source, target)
    integral = pcms.L2Integral(target_space).apply(target)
    if root:
        print("projection: L2 error %.6e, moment error %s"
              % (projection_error, fmt(moment_error)))
        print("integral of the projection: %.12f" % integral)

    ok = True
    if not interpolation_error < ROUND_OFF:
        print("FAILED: the interpolation is not exact", file=sys.stderr)
        ok = False
    if not (projection_error < PROJECTION_TOLERANCE
            and moment_error < MOMENT_TOLERANCE):
        print("FAILED: the projection's error or moments", file=sys.stderr)
        ok = False
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
