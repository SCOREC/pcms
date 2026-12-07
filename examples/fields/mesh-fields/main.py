#!/usr/bin/env python3
"""mesh-fields: Lagrange functions of order 0, 1 and 2 on an unstructured
mesh, and how fast their interpolation error falls with the mesh size.

The geometry here is an Omega_h mesh of triangles. On one geometry, spaces of
different orders put their DOF holders on different entities: order 0 on the
cells (one value per triangle), order 1 on the vertices, order 2 on the
vertices and the edges. Interpolating a smooth function on a mesh of size h
has an L2 error of order h^(p + 1) for order p; the program measures it on
four meshes and checks those rates. main.cpp next to this file is the same
program in C++.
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

# The error is sampled at the centers of a SAMPLES x SAMPLES lattice of the
# unit square.
SAMPLES = 256


def exact(x):
    return np.sin(2 * np.pi * x[:, 0]) * np.sin(np.pi * x[:, 1])


def main():
    # A space of each order, with the backend that provides it: Omega_h's own
    # Lagrange spaces have orders 0 and 1, the MeshFields ones orders 1 and 2.
    orders = [(0, pcms.LagrangeBackend.OmegaH), (1, pcms.LagrangeBackend.OmegaH)]
    if pcms.features["omega_h_meshfields"]:
        orders.append((2, pcms.LagrangeBackend.MeshFields))

    cartesian = pcms.csys.create_cartesian(2)
    library = omega_h.OmegaHLibrary()

    # ## Sample points for the error
    #
    # The L2 error is the root mean square of u - exact over the square,
    # sampled on a fine lattice. (C++ integrates it with L2Integral on a
    # Gauss rule of the mesh, which the Python module does not bind yet.)
    s = (np.arange(SAMPLES) + 0.5) / SAMPLES
    samples = np.stack([g.ravel() for g in np.meshgrid(s, s)], axis=1)
    at_samples = pcms.CoordinateView(cartesian, samples)
    reference = exact(samples)

    # errors[o][k]: the L2 error of order orders[o] on mesh k
    errors = [[] for _ in orders]
    for n in DIVISIONS:
        # ## The mesh and its geometry
        #
        # build_box meshes the unit square with 2 n^2 triangles.
        mesh = omega_h.build_box(library.world(), omega_h.Family.SIMPLEX,
                                 1.0, 1.0, 0.0, n, n, 0, False)
        geometry = pcms.omega_h.create_geometry(mesh, cartesian)

        for o, (order, backend) in enumerate(orders):
            # ## One space per order, on the same geometry
            space = pcms.create_lagrange_space(geometry, order, 1,
                                               backend=backend)
            u = space.create_function("u")
            pcms.interpolate(exact, u)
            u_at_samples = pcms.evaluate(u, at_samples).get_values()[:, 0]
            errors[o].append(
                np.sqrt(np.mean((u_at_samples - reference) ** 2)))

    # ## The convergence table
    #
    # The rate between meshes k - 1 and k is log2(e[k - 1] / e[k]), as each
    # mesh halves the size of the previous one.
    ok = True
    for (order, _), e in zip(orders, errors):
        print("order %d\n     n   L2 error   rate" % order)
        print("  %4d   %.2e" % (DIVISIONS[0], e[0]))
        rates = np.log2(np.array(e[:-1]) / np.array(e[1:]))
        for n, error, rate in zip(DIVISIONS[1:], e[1:], rates):
            print("  %4d   %.2e   %.2f" % (n, error, rate))
        if rates[-1] < order + 1 - RATE_TOLERANCE:
            print("FAILED: order %d converges at rate %.2f, not %d"
                  % (order, rates[-1], order + 1), file=sys.stderr)
            ok = False
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
