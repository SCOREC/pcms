#!/usr/bin/env python3
"""compare: every way PCMS transfers a field onto another mesh, side by side.

README.md explains the transfers and how to read the output; main.cpp next to
this file is the same program in C++.
"""
import sys
from dataclasses import dataclass

import numpy as np
import pcms
import PyOmega_h as omega_h

# cells per side of the source and the target meshes
SOURCE_DIVISIONS = 24
TARGET_DIVISIONS = 10

# the Monte Carlo rules: samples per target cell, and their seed
SAMPLES = 4
SEED = 2026

# A moment held exactly is held to round-off; below this it prints as such.
ROUND_OFF = 1e-13
MOMENT_TOLERANCE = 1e-12


@dataclass
class Row:
    """A row of the table: a transfer and what to check of its result."""
    method: str
    transfer: pcms.TransferOperator
    # a loose bound on the L2 error
    l2_bound: float
    # the highest degree of the moments held to round-off, -1: none
    exact_degree: int
    # whether the transfer reports `bounded`: its result stays within the
    # source's range
    bounded: bool = False


def check(passed, what):
    """Prints FAILED: <what> to stderr unless passed; returns passed."""
    if not passed:
        print(f"FAILED: {what}", file=sys.stderr)
    return passed


def exact(x):
    return np.exp(x[:, 0]) * np.sin(np.pi * x[:, 1])


def moment_errors(source, target):
    """The moment errors of target against source: the 0th, and the largest
    of the 1st."""
    # moment_residuals integrates u (1, x, y) over each function's own
    # quadrature, the source's on the source mesh and the target's on the
    # target mesh, and returns the differences [monomial][component].
    residuals = np.abs(pcms.moment_residuals(
        source, target, pcms.Moments(1)).residuals.get_values()[:, 0])
    return residuals[0], residuals[1:].max()


def fmt(value):
    return "< 1e-13" if value < ROUND_OFF else f"{value:.2e}"


def main():
    # ## The meshes, the spaces and the source
    #
    # build_box partitions each mesh over all ranks, the two differently;
    # every call below is collective over the ranks, and rank 0 prints the
    # results and checks them. Both spaces are Omega_h's own linear Lagrange
    # spaces: Intersection needs Omega_h meshes on both sides, and on one
    # rank: on several ranks its rows are left out.
    library = omega_h.OmegaHLibrary()
    world = library.world()
    root = world.rank() == 0
    intersection = world.size() == 1
    cartesian = pcms.csys.create_cartesian(2)
    source_mesh = omega_h.build_box(
        world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0,
        SOURCE_DIVISIONS, SOURCE_DIVISIONS, 0, False)
    target_mesh = omega_h.build_box(
        world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0,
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
    exact_function = pcms.create_analytic_function(exact, cartesian)

    # ## Interpolation
    #
    # Each transfer is made once and kept in rows, with what to check of its
    # result. Making an operator does the work
    # that depends only on the spaces: it locates the points where it
    # evaluates the source on the source's geometry (the target's DOF holders
    # for an interpolation, the integration points for a projection), and a
    # projection sets up its mass matrix and its solver. Applying it, below,
    # only evaluates the source and solves.
    rows = []
    interpolation = pcms.create_interpolator(source_space, target_space)
    rows.append(Row("interpolation", interpolation, 2e-2, -1, True))

    # ## Projection with the default options
    #
    # Gauss quadrature on the target's cells and the consistent mass matrix.
    # The operator is kept: it is the control variate of a row below.
    gauss = pcms.create_projection(source_space, target_space)
    rows.append(Row("projection (Gauss)", gauss, 2e-2, -1))

    # ## Exact integration
    if intersection:
        rows.append(Row("Intersection",
                        pcms.create_projection(
                            source_space, target_space,
                            integration=pcms.Intersection()),
                        2e-2, -1))

    # ## Monte Carlo integration
    #
    # MonteCarlo(n, seed) takes n uniform random points in each target cell.
    monte_carlo = pcms.MonteCarlo(SAMPLES, seed=SEED)
    rows.append(Row("MonteCarlo, no control var.",
                 pcms.create_projection(
                     source_space, target_space, integration=monte_carlo,
                     control_variate=pcms.NoControlVariate()),
                 1.0, -1))

    # The default control variate: the interpolation onto the target.
    rows.append(Row("MonteCarlo",
                 pcms.create_projection(source_space, target_space,
                                        integration=monte_carlo),
                 2e-2, -1))

    # Any transfer operator onto the target space, here the Gauss projection.
    rows.append(Row("MonteCarlo, Gauss control var.",
                 pcms.create_projection(
                     source_space, target_space, integration=monte_carlo,
                     control_variate=gauss),
                 2e-2, -1))

    # A control variate fitted to the samples themselves.
    rows.append(Row("MonteCarlo, CrossFit",
                 pcms.create_projection(
                     source_space, target_space, integration=monte_carlo,
                     control_variate=pcms.CrossFit()),
                 2e-1, -1))

    # The mass matrix integrated on the right-hand side's samples, with 4 and
    # with 1 sample per cell.
    rows.append(Row("MonteCarlo, sampled mass",
                 pcms.create_projection(
                     source_space, target_space, integration=monte_carlo,
                     mass=pcms.MassMatrix(integration=monte_carlo)),
                 2e-2, -1))
    one_sample = pcms.MonteCarlo(1, seed=SEED)
    rows.append(Row("MonteCarlo 1/cell, sampled mass",
                 pcms.create_projection(
                     source_space, target_space, integration=one_sample,
                     mass=pcms.MassMatrix(integration=one_sample)),
                 1.0, -1))

    # A Quadrature of one's own: points bound on the target's geometry with
    # their weights. This one is the MonteCarlo rule's.
    rows.append(Row("Quadrature (MonteCarlo rule)",
                 pcms.create_projection(
                     source_space, target_space,
                     integration=pcms.create_monte_carlo_quadrature(
                         target_geometry, SAMPLES, seed=SEED)),
                 2e-2, -1))

    # ## Exact moments
    #
    # create_constrained wraps any transfer; Moments() asks for the moments of
    # the degree the target reproduces, here 0 and 1. It wraps the operators
    # made above, so their setup is shared: the Gauss projection and every
    # Monte Carlo row, with the same L2 bound.
    moments = [pcms.Moments()]
    rows += [Row(f"{row.method} + moments",
                 pcms.create_constrained(row.transfer, moments), row.l2_bound, 1)
             for row in list(rows)
             if row.transfer is gauss or row.method.startswith("MonteCarlo")]

    # The total alone, Moments(0), on an interpolation.
    rows.append(Row("interpolation + total",
                 pcms.create_constrained(interpolation, [pcms.Moments(0)]),
                 2e-2, 0))

    # ## The lumped mass matrix
    #
    # The lumped projection's properties already hold the total and
    # `bounded`, so constraining it to the total skips that stage.
    if intersection:
        lumped = pcms.create_projection(
            source_space, target_space, integration=pcms.Intersection(),
            mass=pcms.MassMatrix(pcms.MassMatrixType.Lumped))
        rows.append(Row("Intersection, lumped",
                        pcms.create_constrained(lumped, [pcms.Moments(0)]),
                        1e-1, 0, True))
        rows.append(Row("Intersection, lumped + moments",
                        pcms.create_constrained(lumped, moments), 1e-1, 1))

    # ## Another target order
    #
    # Onto order 0, one value per triangle: the cell averages.
    if intersection:
        cells = pcms.create_lagrange_space(target_geometry, 0, 1,
                                           backend=native)
        rows.append(Row("order 0, Intersection",
                        pcms.create_projection(
                            source_space, cells,
                            integration=pcms.Intersection()),
                        2e-1, 0))

    # ## Applying and measuring
    #
    # Each row applies its transfer to the source, prints the L2 error of the
    # result against the closed form, its moment errors and its range, and
    # checks them: the L2 error against a loose bound, the moments of degree
    # up to exact_degree (-1: none) to round-off, and, for a transfer that
    # reports `bounded`, the range within the source's. Every row measures its
    # L2 error with the same Gauss rule on the target mesh: each space has a
    # quadrature of its own, but the order 0 one is the centroid rule, where
    # cell averages are second-order accurate. min_max gives the smallest and
    # the largest coefficient over all ranks.
    quadrature = pcms.create_gauss_quadrature(target_geometry, 2)
    source_low, source_high = pcms.min_max(source)
    if root:
        print(f"ranks: {world.size()}")
        if not intersection:
            print("left out: the Intersection rows, which need one rank")
        print(f"\n{'method':<42} {'L2 error':>9} {'0th mom.':>9} "
              f"{'1st mom.':>9} {'min':>7} {'max':>7}")
        print(f"{'source':<42} {'':>9} {'':>9} {'':>9} "
              f"{source_low:7.4f} {source_high:7.4f}")
    # Every check runs: `check(...) and ok`, not `ok and check(...)`.
    ok = True
    for row in rows:
        method = row.method
        target = row.transfer.get_target_space().create_function("u")
        row.transfer.apply(source, target)
        error_of = pcms.L2Integral(row.transfer.get_target_space(),
                                   exact_function.get_space(), quadrature)
        l2 = error_of.norm_difference(target, exact_function)
        zeroth, first = moment_errors(source, target)
        low, high = pcms.min_max(target)
        if root:
            print(f"{method:<42} {fmt(l2):>9} {fmt(zeroth):>9} "
                  f"{fmt(first):>9} {low:7.4f} {high:7.4f}")
            ok = check(l2 < row.l2_bound, f"{method}: the L2 error") and ok
            if row.exact_degree >= 0:
                ok = check(zeroth < MOMENT_TOLERANCE,
                           f"{method}: the 0th moment") and ok
            if row.exact_degree >= 1:
                ok = check(first < MOMENT_TOLERANCE,
                           f"{method}: the 1st moments") and ok
            ok = check(row.transfer.properties.bounded == row.bounded,
                       f"{method}: the bounded property") and ok
            if row.bounded:
                ok = check(low >= source_low and high <= source_high,
                           f"{method}: the bounds") and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
