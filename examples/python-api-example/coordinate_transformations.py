#!/usr/bin/env python3
"""Coordinate transformations in the PCMS Python API.

  (a) evaluate a cylindrical vector field at Cartesian points, in Cartesian
      components, through a mapped space
  (b) transfer where the source points are cylindrical but both fields store
      Cartesian components: only the points are mapped
  (c) transfer where the source points and components are both cylindrical
      and the target's are Cartesian: points are mapped, values rotated

Each case prints the maximum error against the exact answer. This is the
Python version of examples/coordinate-transformation-example.
"""
import sys

import numpy as np
import pcms
import PyOmega_h as omega_h


def fill_field(field, f):
    """Set a 3-component field from f(p) at its DOF holders, where p are the
    holder coordinates (num_dof_holders × 3) in the field's space."""
    p = field.get_layout().get_dof_holder_coordinates().get_values()
    field.set_dof_holder_data(
        pcms.ValueView(field.get_data().get_value_basis(), f(p)))


def max_error_from_xyz(b):
    """Max over the field's DOF holders of |b - (x, y, z)|."""
    x = b.get_layout().get_dof_holder_coordinates().get_values()
    return np.max(np.abs(b.get_dof_holder_data().get_values() - x))


def build_spaces(world):
    """Source: a box whose coordinates are (r, theta, z) with r in [0, 2] and
    theta in [0, 1.6]. Target: the Cartesian unit cube, which lies inside
    it."""
    src_mesh = omega_h.build_box(world, omega_h.Family.SIMPLEX, 2.0, 1.6, 1.1,
                                 8, 8, 6, False)
    src = pcms.create_lagrange_space(
        pcms.omega_h.create_geometry(
            src_mesh, pcms.csys.create_cylindrical_r_theta_z()),
        1, 3, backend=pcms.LagrangeBackend.OmegaH)
    tgt_mesh = omega_h.build_box(world, omega_h.Family.SIMPLEX, 1.0, 1.0, 1.0,
                                 4, 4, 4, False)
    tgt = pcms.create_lagrange_space(
        pcms.omega_h.create_geometry(tgt_mesh, pcms.csys.create_cartesian(3)),
        1, 3, backend=pcms.LagrangeBackend.OmegaH)
    return src, tgt


def case_a():
    print("(a) coordinate transformation")
    xyz = pcms.CoordinateView(pcms.csys.create_cartesian(3),
                              [[1.0, 0.0, 0.5], [0.0, 2.0, -1.0],
                               [1.0, 1.0, 0.0]])
    to_cylindrical = pcms.create_cartesian_to_cylindrical()
    rtz = to_cylindrical.bind(xyz).mapped_points().get_values()
    # e_theta on a cylindrical grid around the points
    grid = pcms.UniformGrid3D()
    grid.bot_left = [0.0, -np.pi, -2.0]
    grid.edge_length = [3.0, 2 * np.pi, 4.0]
    grid.divisions = [1, 1, 1]
    space = pcms.create_lagrange_space(
        pcms.uniform_grid.create_geometry(
            grid, pcms.csys.create_cylindrical_r_theta_z()), 1, 3)
    e_theta = space.create_function("e_theta", pcms.values.Vector,
                                    scaling=pcms.ComponentScaling.Physical)
    fill_field(e_theta, lambda p: np.tile([0.0, 1.0, 0.0], (len(p), 1)))

    # Values run opposite to points: the space seen from Cartesian points
    # (mapped to cylindrical ones) writes Cartesian components.
    mapped = pcms.create_mapped_space(space, to_cylindrical)
    evaluator = mapped.create_point_evaluator(mapped.get_geometry().bind(xyz))
    v = np.zeros((3, 3))
    cartesian = pcms.ValueBasis(pcms.csys.create_cartesian(3),
                                pcms.ComponentScaling.Physical,
                                pcms.values.Vector)
    evaluator.evaluate(e_theta, pcms.ValueView(cartesian, v))
    theta = rtz[:, 1]
    err = max(np.max(np.abs(v[:, 0] + np.sin(theta))),
              np.max(np.abs(v[:, 1] - np.cos(theta))))
    for p, e in zip(rtz, v):
        print("    (r,th,z)=(%.3f, %.3f, %.3f)  e_theta=(%.3f, %.3f, %.3f)"
              % (*p, *e))
    print("    output basis '%s', max |e_theta - (-sin, cos, 0)| = %.2e"
          % (cartesian.system.kind(), err))
    return err


def case_b(world):
    print("(b) cylindrical points, Cartesian components on both sides")
    src, tgt = build_spaces(world)

    # The space's points are (r, theta, z), but the field's
    # components are Cartesian. B = (x, y, z) = (r cos theta, r sin theta, z).
    b_src = src.create_function("b", pcms.values.Vector,
                                system=pcms.csys.create_cartesian(3))
    fill_field(b_src, lambda p: np.stack(
        [p[:, 0] * np.cos(p[:, 1]), p[:, 0] * np.sin(p[:, 1]), p[:, 2]],
        axis=1))
    b_tgt = tgt.create_function("b", pcms.values.Vector)

    # The values are already in the target's basis, so the map passes them
    # through and only the points are mapped.
    mapped = pcms.create_mapped_space(src, pcms.create_cartesian_to_cylindrical())
    pcms.create_interpolator(mapped, tgt).apply(b_src, b_tgt)
    # B's Cartesian components are not linear in (r, theta, z), so
    # the P1 source field only approximates them.
    err = max_error_from_xyz(b_tgt)
    print("    via Interpolator:  max |B - (x,y,z)| = %.2e" % err)
    return err


def case_c(world):
    print("(c) cylindrical points and components -> Cartesian")
    src, tgt = build_spaces(world)

    # B = r e_r + z e_z in physical cylindrical components, which is (x, y, z)
    # in Cartesian ones. Its cylindrical components are linear in
    # (r, theta, z), so the transfer is exact.
    b_src = src.create_function("b", pcms.values.Vector,
                                scaling=pcms.ComponentScaling.Physical)
    fill_field(b_src, lambda p: np.stack(
        [p[:, 0], np.zeros(len(p)), p[:, 2]], axis=1))
    b_tgt = tgt.create_function("b", pcms.values.Vector)

    # The map of the mapped space ends in the source's system: it carries
    # the target's Cartesian points to (r, theta, z), and the source's
    # cylindrical components back to Cartesian.
    mapped = pcms.create_mapped_space(src, pcms.create_cartesian_to_cylindrical())
    pcms.create_interpolator(mapped, tgt).apply(b_src, b_tgt)
    err = max_error_from_xyz(b_tgt)
    print("    max |B - (x,y,z)| = %.2e" % err)
    return err


def main():
    lib = omega_h.OmegaHLibrary()
    world = lib.world()
    errors = [case_a(), case_b(world), case_c(world)]
    # (b) is a P1 approximation of a nonlinear field; (a) and (c) are exact.
    ok = errors[0] < 1e-12 and errors[1] < 2e-2 and errors[2] < 1e-12
    print("SUCCESS" if ok else "FAILED: error above tolerance")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
