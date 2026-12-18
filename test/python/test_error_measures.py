"""
L2Integral and moment_error: integrals, measures and error measures.
"""

import math

import numpy as np
import pytest
import pcms
try:
    import PyOmega_h as omega_h
except ImportError:  # pcms built without Omega_h
    omega_h = None


def _grid_geometry(system=None, bot_left=(0.0, 0.0), edge_length=(1.0, 1.0),
                   divisions=(4, 4)):
    grid = pcms.UniformGrid2D() if len(divisions) == 2 else pcms.UniformGrid3D()
    grid.bot_left = list(bot_left)
    grid.edge_length = list(edge_length)
    grid.divisions = list(divisions)
    return pcms.uniform_grid.create_geometry(grid, system)


def _function(space, f):
    u = space.create_function()
    x = u.get_layout().get_dof_holder_coordinates().get_values()
    u.set_dof_holder_data(np.ascontiguousarray(f(x)).reshape(len(x), -1))
    return u


def _p1(geometry, num_components=1):
    return pcms.create_lagrange_space(geometry, 1, num_components)


@pytest.mark.skipif(not hasattr(pcms, "create_intersection_quadrature"),
                    reason="needs OMEGA_H")
@pytest.mark.parametrize("choice", ["automatic", "interpolator", "cross_fit"])
def test_control_variate_scale(world, choice):
    def mesh(n):
        return omega_h.build_box(
            world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0, n, n, 0, False)

    def space(mesh):
        return pcms.create_lagrange_space(
            pcms.omega_h.create_geometry(mesh), 1, 1,
            backend=pcms.LagrangeBackend.OmegaH)

    source_mesh, target_mesh = mesh(5), mesh(3)
    source_space, target_space = space(source_mesh), space(target_mesh)
    source = _function(source_space, lambda x: 1 + x[:, 0] ** 2 + x[:, 1] ** 2)
    if choice == "interpolator":
        method = pcms.create_interpolator(source_space, target_space)
    elif choice == "cross_fit":
        method = pcms.CrossFit(folds=4, seed=7)
    else:
        method = None

    def project(control):
        target = target_space.create_function()
        pcms.create_projection(
            source_space, target_space,
            integration=pcms.MonteCarlo(20, seed=42),
            control_variate=control,
        ).apply(source, target)
        return np.array(target.get_dof_holder_data().get_values())

    plain = project(pcms.NoControlVariate())
    full = project(method)
    assert np.linalg.norm(full - plain) > 1e-4
    for scale in (0.0, 0.75, 1.0, 1.25):
        scaled = project(pcms.ControlVariateOptions(method=method, scale=scale))
        np.testing.assert_allclose(scaled, plain + scale * (full - plain),
                                   rtol=0, atol=1e-10)


def test_control_variate_scale_must_be_finite():
    space = _p1(_grid_geometry())
    with pytest.raises(RuntimeError, match="scale must be finite"):
        pcms.create_projection(
            space, space,
            control_variate=pcms.ControlVariateOptions(scale=math.inf))


def test_l2_integral():
    space = _p1(_grid_geometry())
    u = _function(space, lambda x: 1.0 + x[:, 0])
    v = _function(space, lambda x: 1.0 + x[:, 0] + x[:, 1])
    integral = pcms.L2Integral(space)
    assert integral.apply(u) == pytest.approx(1.5, rel=1e-13)
    assert integral.inner(u, u) == pytest.approx(7.0 / 3.0, rel=1e-13)
    assert integral.norm(u) == pytest.approx(math.sqrt(7.0 / 3.0), rel=1e-13)
    # |u - v|^2 = y^2
    assert integral.norm_difference(u, v) == pytest.approx(math.sqrt(1.0 / 3.0),
                                                    rel=1e-13)
    assert integral.measure() == pytest.approx(1.0, rel=1e-13)
    assert integral.rms(u, u) == 0.0
    assert integral.rms(u, v) == pytest.approx(math.sqrt(1.0 / 3.0),
                                               rel=1e-13)
    quadrature = pcms.create_gauss_quadrature(space.get_geometry(), 2)
    other = pcms.L2Integral(space, space, quadrature)
    assert other.inner(u, v) == pytest.approx(integral.inner(u, v), rel=1e-13)


def test_measure_is_physical():
    # R in [1, 2], theta in [0, pi/2], Z in [0, 1]: int R = 3 pi / 4
    geometry = _grid_geometry(pcms.csys.create_cylindrical_r_theta_z(),
                              (1.0, 0.0, 0.0), (1.0, math.pi / 2, 1.0),
                              (3, 4, 2))
    assert pcms.L2Integral(_p1(geometry)).measure() == pytest.approx(
        3 * math.pi / 4, rel=1e-13)


def test_rms_of_a_constant_difference():
    space = _p1(_grid_geometry(edge_length=(2.0, 3.0)))
    u = _function(space, lambda x: x[:, 0] * x[:, 1])
    v = _function(space, lambda x: x[:, 0] * x[:, 1] - 0.25)
    assert pcms.L2Integral(space).rms(u, v) == pytest.approx(0.25, rel=1e-13)


def test_moment_error():
    space = _p1(_grid_geometry())
    other = _p1(_grid_geometry(divisions=(3, 5)))
    c = 0.5
    u = _function(space, lambda x: 1.0 + x[:, 0] - x[:, 1])
    shifted = _function(other, lambda x: c + 1.0 + x[:, 0] - x[:, 1])
    assert pcms.moment_error(u, u) == 0.0
    # the moments of c against 1, x and y on the unit square (integrals 1,
    # 1/2 and 1/2)
    assert pcms.moment_error(u, shifted, pcms.Moments(0)) == pytest.approx(
        c, rel=1e-13)
    # Q1 reproduces degree 1, the default
    assert pcms.moment_error(u, shifted) == pytest.approx(c * math.sqrt(1.5),
                                                          rel=1e-13)
    residuals = pcms.moment_residuals(u, shifted)
    assert residuals.residuals.get_values()[:, 0] == pytest.approx(
        [-c, -c / 2, -c / 2], abs=1e-13)
    assert residuals.exponents.tolist() == [[0, 0], [1, 0], [0, 1]]
    # x^2 and y^2 (integrals 1/3) are interpolated on the target grid; x y
    # (1/4) is reproduced by Q1
    exact = pcms.moment_error(u, shifted, pcms.Moments(2),
                              pcms.MomentMonomials.Exact)
    assert exact == pytest.approx(c * math.sqrt(1.5 + 2 / 9 + 1 / 16),
                                  rel=1e-13)
    assert pcms.moment_error(u, shifted, pcms.Moments(2)) > exact
    with pytest.raises(RuntimeError):
        pcms.moment_error(u, shifted, pcms.Moments(-2))


def test_moment_error_of_vector_fields():
    space = _p1(_grid_geometry(), 2)
    c = 0.5
    w = _function(space, lambda x: x)
    shifted = _function(space, lambda x: x + [c, -c])
    assert pcms.moment_error(w, shifted) == pytest.approx(c * math.sqrt(3.0),
                                                          rel=1e-13)
    scalar = _function(_p1(_grid_geometry()), lambda x: x[:, 0])
    with pytest.raises(RuntimeError):
        pcms.moment_error(scalar, w)


def test_moment_error_needs_one_coordinate_system():
    cartesian = _function(_p1(_grid_geometry()), lambda x: x[:, 0])
    rz = _function(
        _p1(_grid_geometry(pcms.csys.create_cylindrical_rz(), (1.0, 0.0))),
        lambda x: x[:, 0])
    with pytest.raises(RuntimeError):
        pcms.moment_error(cartesian, rz)


@pytest.mark.skipif(not hasattr(pcms, "create_intersection_quadrature"),
                    reason="needs OMEGA_H")
def test_conservative_projection_preserves_moments(world):
    def mesh(n):
        return omega_h.build_box(
            world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0, n, n, 0, False)

    def space(m):
        return pcms.create_lagrange_space(
            pcms.omega_h.create_geometry(m), 1, 1,
            backend=pcms.LagrangeBackend.OmegaH)

    source_mesh, target_mesh = mesh(3), mesh(5)
    source_space, target_space = space(source_mesh), space(target_mesh)
    source = _function(source_space,
                       lambda x: 1.0 + x[:, 0] ** 2 - 2 * x[:, 0] * x[:, 1])
    target = target_space.create_function()
    pcms.create_projection(source_space, target_space,
                           integration=pcms.Intersection()).apply(source, target)
    assert pcms.moment_error(source, target) < 1e-12
    assert pcms.moment_error(source, target, pcms.Moments(2),
                             pcms.MomentMonomials.Exact) > 1e-6
    integral = pcms.L2Integral(target_space, source_space)
    assert integral.rms(target, source) < 1e-1


@pytest.mark.skipif(not hasattr(pcms, "create_intersection_quadrature"),
                    reason="needs OMEGA_H")
def test_constrained_monte_carlo_projection_preserves_moments(world):
    def space(n):
        m = omega_h.build_box(
            world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0, n, n, 0, False)
        return m, pcms.create_lagrange_space(
            pcms.omega_h.create_geometry(m), 1, 1,
            backend=pcms.LagrangeBackend.OmegaH)

    (source_mesh, source_space), (target_mesh, target_space) = space(5), space(3)
    source = _function(source_space, lambda x: np.exp(x[:, 0]) * x[:, 1])

    def project(constraints=(), **options):
        target = target_space.create_function()
        op = pcms.create_projection(source_space, target_space,
                                    integration=pcms.MonteCarlo(4, seed=3),
                                    **options)
        if constraints:
            op = pcms.create_constrained(op, list(constraints))
        op.apply(source, target)
        return target

    assert pcms.moment_error(source, project([pcms.Moments()])) < 1e-12
    assert pcms.moment_error(source, project()) > 1e-8
    quadratic = project([pcms.Moments(2)])
    assert pcms.moment_error(source, quadratic, pcms.Moments(2)) < 1e-12
    sampled = project(
        [pcms.Moments()],
        mass=pcms.MassMatrix(integration=pcms.MonteCarlo(4, 3)))
    assert pcms.moment_error(source, sampled) < 1e-12
    one = _function(target_space, lambda x: np.ones(len(x)))
    preserved = project([pcms.PreservedFunctions([one])])
    total = pcms.L2Integral(source_space).inner(source, _function(
        source_space, lambda x: np.ones(len(x))))
    assert pcms.L2Integral(target_space).inner(preserved, one) == \
        pytest.approx(total, rel=1e-12)


@pytest.mark.skipif(not hasattr(pcms, "create_intersection_quadrature"),
                    reason="needs OMEGA_H")
def test_cross_fit_projection_is_exact_for_constants(world):
    mesh = omega_h.build_box(
        world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0, 3, 3, 0, False)
    space = pcms.create_lagrange_space(
        pcms.omega_h.create_geometry(mesh), 1, 1,
        backend=pcms.LagrangeBackend.OmegaH)
    source = _function(space, lambda x: np.full(len(x), 2.5))
    target = space.create_function()
    pcms.create_projection(space, space, integration=pcms.MonteCarlo(8),
                           control_variate=pcms.CrossFit(folds=4, seed=2)
                           ).apply(source, target)
    values = np.asarray(target.get_dof_holder_data().get_values())
    assert np.allclose(values, 2.5, atol=1e-10)


@pytest.mark.skipif(not hasattr(pcms, "create_intersection_quadrature"),
                    reason="needs OMEGA_H")
def test_constrained_transfer_properties(world):
    def space(n):
        m = omega_h.build_box(
            world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0, n, n, 0, False)
        return m, pcms.create_lagrange_space(
            pcms.omega_h.create_geometry(m), 1, 1,
            backend=pcms.LagrangeBackend.OmegaH)

    (source_mesh, source_space), (target_mesh, target_space) = space(5), space(3)
    source = _function(source_space, lambda x: np.exp(x[:, 0]) * x[:, 1])
    interpolator = pcms.create_interpolator(source_space, target_space)
    assert interpolator.properties.bounded
    assert interpolator.properties.preserves == []
    # the total of an interpolation, exact
    total = pcms.create_constrained(interpolator, [pcms.Moments(0)])
    assert not total.properties.bounded
    [held] = total.properties.preserves
    assert isinstance(held, pcms.Moments) and held.degree == 0
    target = total.get_target_space().create_function()
    assert (target.get_dof_holder_data().get_values().shape
            == target_space.create_function().get_dof_holder_data()
            .get_values().shape)
    total.apply(source, target)
    assert pcms.moment_error(source, target, pcms.Moments(0)) < 1e-12
    # a lumped projection with an exact right-hand side holds it already
    lumped = pcms.create_projection(
        source_space, target_space, integration=pcms.Intersection(),
        mass=pcms.MassMatrix(pcms.MassMatrixType.Lumped))
    assert lumped.properties.bounded
    skipped = pcms.create_constrained(lumped, [pcms.Moments(0)])
    assert skipped.properties.bounded
