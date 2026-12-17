#!/usr/bin/env python3
import sys

import pcms
import PyOmega_h as omega_h


def transfer_fields(library):
    world = library.world()
    cartesian = pcms.csys.create_cartesian(2)
    source_mesh = omega_h.build_box(
        world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0, 8, 8, 0, False)
    target_mesh = omega_h.build_box(
        world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0, 5, 5, 0, False)

    source_geometry = pcms.omega_h.create_geometry(source_mesh, cartesian)
    target_geometry = pcms.omega_h.create_geometry(target_mesh, cartesian)
    # Use the Omega_h evaluator for the transpose required by projection.
    backend = pcms.LagrangeBackend.OmegaH
    source_space = pcms.create_lagrange_space(
        source_geometry, 1, 1, backend=backend)
    target_space = pcms.create_lagrange_space(
        target_geometry, 1, 1, backend=backend)
    source = source_space.create_function("u")
    target = target_space.create_function("u")

    pcms.interpolate(lambda x: x[:, 0] ** 2 + x[:, 1] ** 2, source)
    pcms.project(source, target)
    return source_mesh, target_mesh, source, target


def main():
    library = omega_h.OmegaHLibrary()
    source_mesh, target_mesh, source, target = transfer_fields(library)
    error = pcms.l2_norm_difference(target, source)
    if library.world().rank() == 0:
        print(f"L2 transfer error = {error:.3e}")
    return 0 if error < 0.02 else 1


if __name__ == "__main__":
    sys.exit(main())
