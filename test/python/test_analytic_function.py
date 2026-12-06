"""
Tests for create_analytic_function.
"""

import numpy as np
import pytest
import pcms


def _grid_space(num_components=1):
    grid = pcms.UniformGrid2D()
    grid.bot_left = [-1.0, 0.5]
    grid.edge_length = [2.0, 1.0]
    grid.divisions = [4, 3]
    return pcms.create_lagrange_space(
        pcms.uniform_grid.create_geometry(grid), 1, num_components)


def _interpolate(f, space):
    g = space.create_function("g")
    pcms.create_interpolator(f.get_space(), space).apply(f, g)
    return g


def _holders(g):
    return np.asarray(
        g.get_layout().get_dof_holder_coordinates().get_values())


def test_scalar_interpolation():
    space = _grid_space()
    f = pcms.create_analytic_function(
        lambda x: np.sin(x[:, 0]) * np.cos(x[:, 1]),
        space.get_coordinate_system())
    assert f.get_layout().get_num_dof_holder() == 0
    g = _interpolate(f, space)
    x = _holders(g)
    np.testing.assert_allclose(
        g.get_dof_holder_data().get_values()[:, 0],
        np.sin(x[:, 0]) * np.cos(x[:, 1]), atol=1e-14)


def test_multi_component_interpolation():
    space = _grid_space(2)
    f = pcms.create_analytic_function(
        lambda x: np.stack([x[:, 0], 2 * x[:, 1]], axis=1),
        space.get_coordinate_system(), num_components=2)
    g = _interpolate(f, space)
    x = _holders(g)
    np.testing.assert_allclose(g.get_dof_holder_data().get_values(),
                               np.stack([x[:, 0], 2 * x[:, 1]], axis=1),
                               atol=1e-14)


def test_receives_float64_points():
    space = _grid_space()
    seen = []

    def fn(x):
        seen.append((x.dtype, x.shape))
        return np.zeros(x.shape[0])

    _interpolate(pcms.create_analytic_function(
        fn, space.get_coordinate_system()), space)
    assert seen == [(np.float64, (space.get_layout().get_num_dof_holder(), 2))]


def test_state_updates_reach_one_interpolator():
    space = _grid_space()
    state = {"t": 0.0}
    f = pcms.create_analytic_function(lambda x: x[:, 0] + state["t"],
                                      space.get_coordinate_system())
    g = space.create_function("g")
    interpolator = pcms.create_interpolator(f.get_space(), space)
    x = _holders(g)
    for t in (0.0, 1.5, -2.0):
        state["t"] = t
        interpolator.apply(f, g)
        np.testing.assert_allclose(g.get_dof_holder_data().get_values()[:, 0],
                                   x[:, 0] + t, atol=1e-14)


def test_basis_conversion():
    system = pcms.csys.create_cylindrical_r_theta_z()
    grid = pcms.UniformGrid3D()
    grid.bot_left = [1.0, 0.0, 0.0]
    grid.edge_length = [1.0, 1.0, 1.0]
    grid.divisions = [2, 2, 2]
    space = pcms.create_lagrange_space(
        pcms.uniform_grid.create_geometry(grid, system), 1, 3)
    # natural components (1, 1, 1) are the physical (1, R, 1)
    f = pcms.create_analytic_function(
        lambda x: np.ones((x.shape[0], 3)), system,
        pcms.ValueBasis.natural_vector(system), 3)
    g = space.create_function("g", pcms.values.Vector, system,
                              pcms.ComponentScaling.Physical)
    pcms.create_interpolator(f.get_space(), space).apply(f, g)
    x = _holders(g)
    expected = np.ones((x.shape[0], 3))
    expected[:, 1] = x[:, 0]
    np.testing.assert_allclose(g.get_dof_holder_data().get_values(),
                               expected, atol=1e-12)


@pytest.mark.parametrize("result, error, match", [
    (lambda x: np.zeros(x.shape[0] + 1), ValueError, "returned shape"),
    (lambda x: np.zeros((x.shape[0], 2)), ValueError, "returned shape"),
    (lambda x: np.array(["a"] * x.shape[0]), TypeError, "numeric"),
])
def test_rejects_bad_results(result, error, match):
    space = _grid_space()
    f = pcms.create_analytic_function(result, space.get_coordinate_system())
    with pytest.raises(error, match=match):
        _interpolate(f, space)


def test_rejects_unsupported_operator():
    space = _grid_space()
    f = pcms.create_analytic_function(lambda x: x[:, 0],
                                      space.get_coordinate_system())
    with pytest.raises(Exception, match="not supported"):
        pcms.create_interpolator(pcms.gradient(f.get_space()), space)
