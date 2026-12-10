#!/usr/bin/env python3
"""mesh-fields: Lagrange functions of order 0, 1 and 2 on an unstructured
mesh, and how fast their interpolation error falls with the mesh size.

README.md explains the program and its output; main.cpp next to this file is
the same program in C++.
"""
import sys

import numpy as np
import pcms
import PyOmega_h as omega_h

# cells per side of the meshes of the unit square
DIVISIONS = [4, 8, 16, 32]

# A rate measured between the two finest meshes may fall short of p + 1 by a
# little.
RATE_TOLERANCE = 0.2


def check(passed, what):
    """Prints FAILED: <what> to stderr unless passed; returns passed."""
    if not passed:
        print(f"FAILED: {what}", file=sys.stderr)
    return passed


def exact(x):
    return np.sin(2 * np.pi * x[:, 0]) * np.sin(np.pi * x[:, 1])


def main():
    # A space of each order, with the backend that provides it: Omega_h's own
    # Lagrange spaces have orders 0 and 1, the MeshFields ones orders 1 and 2.
    orders = [(0, pcms.LagrangeBackend.OmegaH), (1, pcms.LagrangeBackend.OmegaH)]
    if pcms.features["omega_h_meshfields"]:
        orders.append((2, pcms.LagrangeBackend.MeshFields))

    # build_box partitions each mesh over all ranks; every call below is
    # collective over the ranks, and rank 0 prints the results and checks
    # them.
    library = omega_h.OmegaHLibrary()
    world = library.world()
    root = world.rank() == 0

    # ## The closed form, as a function
    #
    # create_analytic_function makes a Function of the closed form, in a
    # space of its own; its space is the source the error integrals below
    # evaluate.
    cartesian = pcms.csys.create_cartesian(2)
    exact_function = pcms.create_analytic_function(exact, cartesian)

    # errors[o][k]: the L2 error of order orders[o] on mesh k
    errors = [[] for _ in orders]
    for n in DIVISIONS:
        # ## The mesh and its geometry
        #
        # build_box meshes the unit square with 2 n^2 triangles. The geometry
        # refers to the mesh, which must outlive it.
        mesh = omega_h.build_box(world, omega_h.Family.SIMPLEX, 1.0, 1.0,
                                 0.0, n, n, 0, False)
        geometry = pcms.omega_h.create_geometry(mesh, cartesian)

        # ## A quadrature for the error
        #
        # Each Lagrange space has its own quadrature, but the order 0 one is
        # the centroid rule, where the interpolant is exact. The error is
        # measured with the order 2 Gauss rule of the mesh for every order.
        quadrature = pcms.create_gauss_quadrature(geometry, 2)

        for o, (order, backend) in enumerate(orders):
            # ## One space per order, on the same geometry
            space = pcms.create_lagrange_space(geometry, order, 1,
                                               backend=backend)
            u = space.create_function("u")
            pcms.interpolate(exact, u)

            # L2Integral pairs functions of space with those of another
            # source, here the analytic space, on the given quadrature.
            error_of = pcms.L2Integral(space, exact_function.get_space(),
                                       quadrature)
            errors[o].append(error_of.norm_difference(u, exact_function))

    # ## The convergence table
    #
    # The rate between meshes k - 1 and k is log2(e[k - 1] / e[k]), as each
    # mesh halves the size of the previous one. The check is on the rate
    # between the two finest meshes.
    # Every check runs: `check(...) and ok`, not `ok and check(...)`.
    ok = True
    if not root:
        return 0
    print(f"ranks: {world.size()}\n")
    print(f"{'order':>5} {'n':>5} {'L2 error':>9} {'rate':>5}")
    for (order, _), e in zip(orders, errors):
        print(f"{order:5d} {DIVISIONS[0]:5d} {e[0]:9.2e}")
        rate = 0.0
        for k in range(1, len(DIVISIONS)):
            rate = np.log2(e[k - 1] / e[k])
            print(f"{order:5d} {DIVISIONS[k]:5d} {e[k]:9.2e} {rate:5.2f}")
        ok = check(rate > order + 1 - RATE_TOLERANCE,
                   f"order {order}: the convergence rate") and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
