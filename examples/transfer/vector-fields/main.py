#!/usr/bin/env python3
"""vector-fields: vectors and covectors across Cartesian and cylindrical
coordinates.

The components of a vector depend on the basis they are written in, and PCMS
keeps that basis with the values: a ValueBasis names the coordinate system,
the variance (a vector, or a covector such as a gradient) and the scaling of
the basis vectors:

  - natural: the coordinate basis, d x / d q^i for a vector and grad q^i for
    a covector, whose lengths vary (|d x / d theta| = R);
  - physical: the same directions scaled to unit length (e_R, e_theta, e_Z).

The field here is the gradient of the toroidal angle, grad theta = e_theta /
R, the shape of a vacuum toroidal magnetic field. In (R, theta, Z) it is

  physical vector (0, 1/R, 0)     natural vector   (0, 1/R^2, 0)
  physical covector (0, 1/R, 0)   natural covector (0, 1, 0)

and in Cartesian coordinates (-y, x, 0) / R^2 as a vector or a covector. The
program transfers each cylindrical form to a Cartesian grid, where all four
agree, then transfers the Cartesian grid fields back to a cylindrical grid in
two of the forms. main.cpp next to this file is the same program in C++.
"""
import sys

import numpy as np
import pcms

# Each cylindrical form, converted at the Cartesian DOF holders, gives the
# same values as the Cartesian closed form to round-off.
SAME_FIELD_TOLERANCE = 1e-12
# Back on the cylindrical grid, the error is that of linear interpolation of
# (-y, x, 0) / R^2 on the Cartesian grid, a few 1e-3.
TRANSFER_TOLERANCE = 1e-2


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


def uniform_grid(bot_left, edge_length, divisions):
    grid = pcms.UniformGrid3D()
    grid.bot_left = bot_left
    grid.edge_length = edge_length
    grid.divisions = divisions
    return grid


def to_cartesian(fn, basis, target_space, variance):
    """Transfer the function of `fn`, which returns components in `basis` of
    cylindrical coordinates, to a new function of the Cartesian
    `target_space` of `variance`."""
    # A space of closed forms in (R, theta, Z) whose values are in `basis`,
    # seen from Cartesian points: the map carries the points to
    # (R, theta, Z) and the values back to the target's basis.
    space = pcms.create_analytic_space(
        pcms.csys.create_cylindrical_r_theta_z(), basis, 3)
    b = target_space.create_function("B", variance)
    pcms.create_interpolator(
        pcms.create_mapped_space(space,
                                 pcms.create_cartesian_to_cylindrical()),
        target_space).apply(space.create_function("grad theta", fn), b)
    return b


def main():
    # ## The Cartesian grid
    #
    # A box away from the axis R = 0, with three components per DOF holder.
    # Cartesian coordinates are orthonormal: natural and physical components
    # are the same, so the Cartesian functions need only the variance.
    cartesian = pcms.csys.create_cartesian(3)
    cartesian_space = pcms.create_lagrange_space(
        pcms.uniform_grid.create_geometry(
            uniform_grid([0.5, 0.0, 0.0], [1.0, 1.0, 1.0], [10, 10, 2]),
            cartesian), 1, 3)

    # ## Cylindrical to Cartesian
    #
    # Each form is converted at the Cartesian DOF holders; the reference is
    # the Cartesian closed form interpolated there.
    vector_reference = cartesian_space.create_function("B", pcms.values.Vector)
    covector_reference = cartesian_space.create_function("B",
                                                         pcms.values.Covector)
    pcms.interpolate(cartesian_form, vector_reference)
    pcms.interpolate(cartesian_form, covector_reference)

    basis = pcms.ValueBasis
    vector, covector = pcms.values.Vector, pcms.values.Covector
    forms = [
        ("physical vector", physical, basis.physical_vector(), vector,
         vector_reference),
        ("natural vector", natural_vector, basis.natural_vector(), vector,
         vector_reference),
        ("physical covector", physical, basis.physical_covector(), covector,
         covector_reference),
        ("natural covector", natural_covector, basis.natural_covector(),
         covector, covector_reference),
    ]
    ok = True
    print("cylindrical form     difference from (-y, x, 0) / R^2")
    for name, fn, form_basis, variance, reference in forms:
        b = to_cartesian(fn, form_basis, cartesian_space, variance)
        difference = pcms.l2_norm_difference(b, reference)
        print("  %-17s  %.2e" % (name, difference))
        ok = ok and difference < SAME_FIELD_TOLERANCE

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
        "B", vector, scaling=pcms.ComponentScaling.Physical)
    natural_back = cylindrical_space.create_function(
        "B", covector, scaling=pcms.ComponentScaling.Natural)
    from_cartesian.apply(vector_reference, physical_back)
    from_cartesian.apply(covector_reference, natural_back)
    physical_error = pcms.l2_norm_difference(physical_back, physical)
    natural_error = pcms.l2_norm_difference(natural_back, natural_covector)
    print("back in (R, theta, Z)  L2 error")
    print("  physical vector    %.2e" % physical_error)
    print("  natural covector   %.2e" % natural_error)
    if (ok and physical_error < TRANSFER_TOLERANCE
            and natural_error < TRANSFER_TOLERANCE):
        return 0
    print("FAILED: error above tolerance", file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
