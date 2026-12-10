#!/usr/bin/env python3
"""vector-fields: vectors and covectors across Cartesian and cylindrical
coordinates.

README.md explains the program and its output; main.cpp next to this file is
the same program in C++.
"""
import sys

import numpy as np
import pcms

# Each cylindrical form, converted at the Cartesian DOF holders, gives the
# same values as the Cartesian closed form to round-off; below ROUND_OFF a
# value prints as such.
SAME_FIELD_TOLERANCE = 1e-12
ROUND_OFF = 1e-13
# Back on the cylindrical grid, the error is that of linear interpolation of
# (-y, x, 0) / R^2 on the Cartesian grid, a few 1e-3.
TRANSFER_TOLERANCE = 1e-2


def check(passed, what):
    """Prints FAILED: <what> to stderr unless passed; returns passed."""
    if not passed:
        print(f"FAILED: {what}", file=sys.stderr)
    return passed


def fmt(value):
    return "< 1e-13" if value < ROUND_OFF else f"{value:.2e}"


def uniform_grid(bot_left, edge_length, divisions):
    grid = pcms.UniformGrid3D()
    grid.bot_left = bot_left
    grid.edge_length = edge_length
    grid.divisions = divisions
    return grid


def to_cartesian(fn, basis, target_space, target_basis):
    """Transfers the function of fn, which returns components in basis of
    cylindrical coordinates, to a new function of the Cartesian target_space
    in target_basis."""
    # A space of closed forms in (R, theta, Z) whose values are in basis,
    # seen from Cartesian points: the map carries the points to
    # (R, theta, Z) and the values back to the target's basis.
    space = pcms.create_analytic_space(
        pcms.csys.create_cylindrical_r_theta_z(), basis, 3)
    b = target_space.create_function("B", target_basis)
    pcms.create_interpolator(
        pcms.create_mapped_space(space,
                                 pcms.create_cartesian_to_cylindrical()),
        target_space).apply(space.create_function("grad theta", fn), b)
    return b


def main():
    # ## The four cylindrical forms and the Cartesian one
    #
    # A vector closed form returns every component: an (n, 3) array.
    def components(c0, c1, c2):
        return np.stack(np.broadcast_arrays(c0, c1, c2), axis=1).astype(float)

    def physical(x):
        return components(0.0, 1.0 / x[:, 0], 0.0)

    def natural_vector(x):
        return components(0.0, 1.0 / x[:, 0] ** 2, 0.0)

    def natural_covector(x):
        return components(0.0, np.ones(len(x)), 0.0)

    def cartesian_form(x):
        r2 = x[:, 0] ** 2 + x[:, 1] ** 2
        return components(-x[:, 1] / r2, x[:, 0] / r2, 0.0)

    # ## The Cartesian grid
    #
    # A box away from the axis R = 0, with three components per DOF holder.
    # Cartesian coordinates are orthonormal: natural and physical components
    # are the same, so the Cartesian bases need only the variance.
    cartesian = pcms.csys.create_cartesian(3)
    cartesian_space = pcms.create_lagrange_space(
        pcms.uniform_grid.create_geometry(
            uniform_grid([0.5, 0.0, 0.0], [1.0, 1.0, 1.0], [10, 10, 2]),
            cartesian), 1, 3)
    cartesian_vector = pcms.ValueBasis(variance=pcms.values.Vector)
    cartesian_covector = pcms.ValueBasis(variance=pcms.values.Covector)

    # ## Cylindrical to Cartesian
    #
    # Each form is converted at the Cartesian DOF holders; the reference is
    # the Cartesian closed form interpolated there.
    vector_reference = cartesian_space.create_function("B", cartesian_vector)
    covector_reference = cartesian_space.create_function("B",
                                                         cartesian_covector)
    pcms.interpolate(cartesian_form, vector_reference)
    pcms.interpolate(cartesian_form, covector_reference)

    basis = pcms.ValueBasis
    from_physical_vector = to_cartesian(
        physical, basis.physical_vector(), cartesian_space, cartesian_vector)
    from_natural_vector = to_cartesian(
        natural_vector, basis.natural_vector(), cartesian_space,
        cartesian_vector)
    from_physical_covector = to_cartesian(
        physical, basis.physical_covector(), cartesian_space,
        cartesian_covector)
    from_natural_covector = to_cartesian(
        natural_covector, basis.natural_covector(), cartesian_space,
        cartesian_covector)
    differences = [
        pcms.l2_norm_difference(from_physical_vector, vector_reference),
        pcms.l2_norm_difference(from_natural_vector, vector_reference),
        pcms.l2_norm_difference(from_physical_covector, covector_reference),
        pcms.l2_norm_difference(from_natural_covector, covector_reference)]
    names = ["physical vector", "natural vector", "physical covector",
             "natural covector"]
    print(f"{'cylindrical form':<21} {'difference':>10}")
    # Every check runs: `check(...) and ok`, not `ok and check(...)`.
    ok = True
    for name, difference in zip(names, differences):
        print(f"{name:<21} {fmt(difference):>10}")
        ok = check(difference < SAME_FIELD_TOLERANCE,
                   f"{name}: the difference") and ok

    # ## Cartesian to cylindrical
    #
    # The reverse direction maps cylindrical points to Cartesian ones: the
    # Cartesian space seen from (R, theta, Z). The target functions choose
    # the form they receive; the closed form in the error is in their basis.
    cylindrical = pcms.csys.create_cylindrical_r_theta_z()
    cylindrical_space = pcms.create_lagrange_space(
        pcms.uniform_grid.create_geometry(
            uniform_grid([0.6, 0.1, 0.0], [0.8, 0.4, 1.0], [8, 4, 2]),
            cylindrical), 1, 3)
    from_cartesian = pcms.create_interpolator(
        pcms.create_mapped_space(cartesian_space,
                                 pcms.create_cylindrical_to_cartesian()),
        cylindrical_space)
    physical_back = cylindrical_space.create_function(
        "B", basis.physical_vector())
    natural_back = cylindrical_space.create_function(
        "B", basis.natural_covector())
    from_cartesian.apply(vector_reference, physical_back)
    from_cartesian.apply(covector_reference, natural_back)
    physical_error = pcms.l2_norm_difference(physical_back, physical)
    natural_error = pcms.l2_norm_difference(natural_back, natural_covector)
    print(f"\n{'back in (R, theta, Z)':<21} {'L2 error':>10}")
    print(f"{'physical vector':<21} {physical_error:10.2e}")
    print(f"{'natural covector':<21} {natural_error:10.2e}")
    ok = check(physical_error < TRANSFER_TOLERANCE,
               "physical vector back: the L2 error") and ok
    ok = check(natural_error < TRANSFER_TOLERANCE,
               "natural covector back: the L2 error") and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
