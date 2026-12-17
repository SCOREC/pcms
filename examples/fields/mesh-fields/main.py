#!/usr/bin/env python3
import sys

import numpy as np
import pcms
import PyOmega_h as omega_h

DIVISIONS = [4, 8, 16, 32]

RATE_TOLERANCE = 0.2


def check(passed, what):
    if not passed:
        print(f"FAILED: {what}", file=sys.stderr)
    return passed


def exact(x):
    return np.sin(2 * np.pi * x[:, 0]) * np.sin(np.pi * x[:, 1])


def interpolation_errors(world):
    orders = [(0, pcms.LagrangeBackend.OmegaH), (1, pcms.LagrangeBackend.OmegaH)]
    if pcms.features["omega_h_meshfields"]:
        orders.append((2, pcms.LagrangeBackend.MeshFields))

    cartesian = pcms.csys.create_cartesian(2)
    exact_function = pcms.create_analytic_function(exact, cartesian)

    errors = [[] for _ in orders]
    for n in DIVISIONS:
        mesh = omega_h.build_box(world, omega_h.Family.SIMPLEX, 1.0, 1.0,
                                 0.0, n, n, 0, False)
        geometry = pcms.omega_h.create_geometry(mesh, cartesian)

        for o, (order, backend) in enumerate(orders):
            space = pcms.create_lagrange_space(geometry, order, 1,
                                               backend=backend)
            u = space.create_function("u")
            pcms.interpolate(exact, u)

            errors[o].append(pcms.l2_norm_difference(u, exact_function))

    return orders, errors


def main():
    library = omega_h.OmegaHLibrary()
    world = library.world()
    orders, errors = interpolation_errors(world)

    if world.rank() != 0:
        return 0
    ok = True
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
