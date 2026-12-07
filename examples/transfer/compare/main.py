#!/usr/bin/env python3
"""compare: every way PCMS transfers a field onto another mesh, side by side.

A smooth field, linear Lagrange on a fine triangle mesh of the unit square, is
transferred onto linear Lagrange on a coarser mesh whose vertices do not line
up with the fine one. Interpolation reads the source at the target's vertices.
A projection is the best approximation in the L2 norm: it solves M x = b, b_i
the integral of the source times the target's basis function i, and the
options choose how those integrals are taken:

  - integration: Gauss on the target's cells (the default), the exact
    Intersection of the two meshes, MonteCarlo samples, or any Quadrature;
  - control_variate: a cheap transfer g subtracted from the source before a
    sampled integration and added back after, so that the samples see only
    the small residual;
  - mass: the mass matrix M, consistent or lumped, and its integration.

Any transfer, interpolation or projection, can then be wrapped by
create_constrained, which makes its result hold the source's moments, the
integrals of the source times 1, x and y, exactly: the L2-orthogonal
projection of the result onto the fields with those moments.

Each row prints the L2 error against the closed form and the errors of the 0th
and 1st moments. main.cpp next to this file is the same program in C++.
"""
import sys

import numpy as np
import pcms
import PyOmega_h as omega_h

# cells per side of the source and the target meshes
SOURCE_DIVISIONS = 24
TARGET_DIVISIONS = 10

# the Monte Carlo rules: samples per target cell, and their seed
SAMPLES = 4
SEED = 2026

# A preserved moment is exact to round-off; below this it prints as such.
ROUND_OFF = 1e-13
MOMENT_TOLERANCE = 1e-12


def exact(x):
    return np.exp(x[:, 0]) * np.sin(np.pi * x[:, 1])


def moment_errors(source, target):
    """The moment errors of `target` against `source`: the 0th, and the
    largest of the 1st."""
    # moment_residuals integrates u (1, x, y) over each function's own
    # quadrature, the source's on the source mesh and the target's on the
    # target mesh, and returns the differences [monomial][component].
    residuals = np.abs(
        pcms.moment_residuals(source, target).residuals.get_values()[:, 0])
    return residuals[0], residuals[1:].max()


def fmt(value):
    return "< 1e-13" if value < ROUND_OFF else "%.2e" % value


def main():
    # ## The meshes, the spaces and the source
    #
    # Both spaces are Omega_h's own linear Lagrange spaces: a projection
    # integrates against the target's basis functions, which needs the
    # transpose of the target's evaluation, and Intersection needs Omega_h
    # meshes on both sides.
    cartesian = pcms.csys.create_cartesian(2)
    library = omega_h.OmegaHLibrary()
    source_mesh = omega_h.build_box(
        library.world(), omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0,
        SOURCE_DIVISIONS, SOURCE_DIVISIONS, 0, False)
    target_mesh = omega_h.build_box(
        library.world(), omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0,
        TARGET_DIVISIONS, TARGET_DIVISIONS, 0, False)
    source_geometry = pcms.omega_h.create_geometry(source_mesh, cartesian)
    target_geometry = pcms.omega_h.create_geometry(target_mesh, cartesian)
    native = pcms.LagrangeBackend.OmegaH
    source_space = pcms.create_lagrange_space(source_geometry, 1, 1,
                                              backend=native)
    target_space = pcms.create_lagrange_space(target_geometry, 1, 1,
                                              backend=native)

    source = source_space.create_function("u")
    pcms.interpolate(exact, source)

    # ## The table
    #
    # Each row applies a transfer operator, made once, to the source and
    # measures the result. `l2_bound` is a loose bound on the row's L2 error;
    # `exact_degree` is the highest moment degree the row must hold to
    # round-off (-1: none).
    failures = []
    print("%-42s %9s %9s %9s  %s"
          % ("method", "L2 error", "0th mom.", "1st mom.", "notes"))

    def row(method, transfer, l2_bound, exact_degree, notes):
        target = target_space.create_function("u")
        transfer.apply(source, target)
        l2 = pcms.l2_norm_difference(target, exact)
        zeroth, first = moment_errors(source, target)
        print("%-42s %9s %9s %9s  %s"
              % (method, fmt(l2), fmt(zeroth), fmt(first), notes))
        if not l2 < l2_bound:
            failures.append("%s: L2 error %.2e above %.0e"
                            % (method, l2, l2_bound))
        if ((exact_degree >= 0 and not zeroth < MOMENT_TOLERANCE)
                or (exact_degree >= 1 and not first < MOMENT_TOLERANCE)):
            failures.append("%s: moments not exact" % method)
        return target

    # ## Interpolation, the baseline
    #
    # The source's values at the target's vertices: the cheapest transfer,
    # and the moments are only as good as the target mesh resolves the field.
    interpolation = pcms.create_interpolator(source_space, target_space)
    row("interpolation", interpolation, 2e-2, -1,
        "values at the target's vertices")

    # ## Projection with the default options
    #
    # Gauss quadrature on the target's cells and the consistent mass matrix.
    # The Gauss rule does not see the kinks of the source inside the target's
    # cells, so the moments are off by that much. The operator is kept: it is
    # the control variate of a row below.
    gauss = pcms.create_projection(source_space, target_space)
    row("projection (Gauss)", gauss, 2e-2, -1,
        "Gauss misses the source's kinks")

    # ## Exact integration
    #
    # Intersection integrates over the pieces the two meshes cut each other
    # into, on which the source is a polynomial: the integrals are exact, and
    # so are the moments, to the tolerance of the mass solve.
    row("Intersection",
        pcms.create_projection(source_space, target_space,
                               integration=pcms.Intersection()),
        2e-2, -1, "exact integrals over the cut cells")

    # ## Monte Carlo integration
    #
    # MonteCarlo(n, seed) takes n uniform random points in each target cell;
    # a cell's points depend only on the seed and its global id, so on a
    # partitioned mesh the result is the same on any number of ranks.
    # Without a control variate the projection sees the sampling noise of
    # the whole field.
    monte_carlo = pcms.MonteCarlo(SAMPLES, seed=SEED)
    no_control = pcms.create_projection(
        source_space, target_space, integration=monte_carlo,
        control_variate=pcms.NoControlVariate())
    row("MonteCarlo, no control var.", no_control, 1.0, -1,
        "sampling noise of the whole field")

    # A sampled integration has a control variate by default: the
    # interpolation onto the target, whose projection is exact, so that the
    # samples integrate only the residual source - interpolant.
    sampled = pcms.create_projection(source_space, target_space,
                                     integration=monte_carlo)
    row("MonteCarlo", sampled, 2e-2, -1,
        "default control variate: interpolant")

    # Any transfer operator from the source onto the target space can be the
    # control variate, here the Gauss projection made above.
    gauss_control = pcms.create_projection(
        source_space, target_space, integration=monte_carlo,
        control_variate=gauss)
    row("MonteCarlo, Gauss control var.", gauss_control, 2e-2, -1,
        "control variate: an operator")

    # CrossFit fits the control variate to the samples themselves: those of
    # each fold see a fit of the others, which keeps the integral unbiased
    # with no transfer but the samples.
    cross_fit = pcms.create_projection(
        source_space, target_space, integration=monte_carlo,
        control_variate=pcms.CrossFit())
    row("MonteCarlo, CrossFit", cross_fit, 2e-1, -1,
        "control variate fitted to the samples")

    # The mass matrix may be sampled too: with the right-hand side's
    # MonteCarlo rule it is integrated on the same points, which makes the
    # projection a least-squares fit to the samples. The fit reproduces the
    # target's functions exactly, so a control variate changes nothing, and
    # its bias, from inverting a sampled matrix, is small. It needs enough
    # samples in each basis function's support: with one per cell the fit is
    # poorly determined and some seeds give large errors.
    sampled_mass = pcms.create_projection(
        source_space, target_space, integration=monte_carlo,
        mass=pcms.MassMatrix(integration=monte_carlo))
    row("MonteCarlo, sampled mass", sampled_mass, 2e-2, -1,
        "least squares on the samples")
    one_sample = pcms.MonteCarlo(1, seed=SEED)
    sparse_mass = pcms.create_projection(
        source_space, target_space, integration=one_sample,
        mass=pcms.MassMatrix(integration=one_sample))
    row("MonteCarlo 1/cell, sampled mass", sparse_mass, 1.0, -1,
        "too few samples per basis function")

    # integration also takes a Quadrature: points bound on the target's
    # geometry with their weights, e.g. a quasi-random rule or particles. Its
    # degree says whether it is sampled (-1), and the defaults follow: this
    # Monte Carlo rule gives the MonteCarlo row exactly.
    row("Quadrature (MonteCarlo rule)",
        pcms.create_projection(
            source_space, target_space,
            integration=pcms.create_monte_carlo_quadrature(
                target_geometry, SAMPLES, seed=SEED)),
        2e-2, -1, "same as the MonteCarlo row")

    # ## Exact moments: create_constrained
    #
    # create_constrained wraps any transfer: its result, with the component
    # along the moments replaced by that of the source, the smallest change in
    # L2. The moments then hold to round-off whatever the integration, and the
    # error of a Monte Carlo projection lies only in the rest: each Monte
    # Carlo row above, constrained, keeps its L2 error.
    moments = [pcms.Moments()]
    row("Gauss + moments", pcms.create_constrained(gauss, moments), 2e-2, 1,
        "create_constrained(projection)")
    for method, transfer, l2_bound in (
            ("MonteCarlo, no control var. + moments", no_control, 1.0),
            ("MonteCarlo + moments", sampled, 2e-2),
            ("MonteCarlo, Gauss control var. + moments", gauss_control, 2e-2),
            ("MonteCarlo, CrossFit + moments", cross_fit, 2e-1),
            ("MonteCarlo, sampled mass + moments", sampled_mass, 2e-2),
            ("MonteCarlo 1/cell, sampled mass + moments", sparse_mass, 1.0)):
        row(method, pcms.create_constrained(transfer, moments), l2_bound, 1,
            "")

    # On an interpolation, the total alone (Moments(0)) is the classic global
    # fix-up: one constant shift.
    row("interpolation + total",
        pcms.create_constrained(interpolation, [pcms.Moments(0)]), 2e-2, 0,
        "global fix-up: a constant shift")

    # ## The lumped mass matrix and bounds
    #
    # The lumped mass matrix is the diagonal of its row sums: each value is a
    # weighted mean of the source over its basis function's support, so the
    # result stays within the source's bounds and, with exact integrals, keeps
    # the total; it smears the field. The operator says so: its properties
    # hold Moments(0) and `bounded`, so constraining it to the total is a
    # no-op. Asking for the 1st moments too moves the result along x and y,
    # which can leave the bounds: bounds and exact 1st moments are a
    # trade-off.
    lumped_operator = pcms.create_projection(
        source_space, target_space, integration=pcms.Intersection(),
        mass=pcms.MassMatrix(pcms.MassMatrixType.Lumped))
    lumped_total = pcms.create_constrained(lumped_operator, [pcms.Moments(0)])
    lumped = row("Intersection, lumped", lumped_total, 1e-1, 0,
                 "the total stage is skipped")
    row("Intersection, lumped + moments",
        pcms.create_constrained(lumped_operator, moments), 1e-1, 1,
        "exact 1st moments, bounds not guaranteed")
    if not lumped_total.properties.bounded:
        failures.append("the lumped projection is not bounded")

    def bounds(u):
        values = u.get_dof_holder_data().get_values()[:, 0]
        return values.min(), values.max()

    source_low, source_high = bounds(source)
    lumped_low, lumped_high = bounds(lumped)
    print("\nsource in [%.4f, %.4f], lumped target in [%.4f, %.4f]"
          % (source_low, source_high, lumped_low, lumped_high))
    if lumped_low < source_low or lumped_high > source_high:
        failures.append("the lumped projection leaves the bounds")

    # ## Another target order
    #
    # The target may be of another order: onto order 0, one value per
    # triangle, the projection gives the cell averages, and preserves the 0th
    # moment, the only one order 0 reproduces.
    cells = pcms.create_lagrange_space(target_geometry, 0, 1, backend=native)
    averages = cells.create_function("u")
    pcms.create_projection(source_space, cells,
                           integration=pcms.Intersection()).apply(
                               source, averages)
    average_l2 = pcms.l2_norm_difference(averages, exact)
    average_moment = pcms.moment_error(source, averages)
    print("order 0 target (Intersection): L2 error %s, 0th mom. %s"
          % (fmt(average_l2), fmt(average_moment)))
    if not (average_l2 < 2e-1 and average_moment < MOMENT_TOLERANCE):
        failures.append("the order 0 projection")

    for failure in failures:
        print("FAILED: " + failure, file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
