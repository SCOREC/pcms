"""
Field-centric tests for Omega_h-backed function spaces.
"""

import numpy as np
import pytest
import pcms
try:
    import PyOmega_h as omega_h
except ImportError:  # pcms built without Omega_h
    omega_h = None

class TestOmegaHField:
    """Tests for Omega_h-backed Field operations."""

    @staticmethod
    def _build_mesh(world, dim, nx=10):
        """Build a box mesh of the requested dimension."""
        ny = nx if dim > 1 else 0
        nz = nx if dim > 2 else 0
        return omega_h.build_box(
            world, omega_h.Family.SIMPLEX, 1.0, 1.0, 1.0, nx, ny, nz, False,
        )

    @pytest.mark.parametrize("dim, order, num_components", [
        (2, 1, 1), (2, 2, 1),
    ])
    def test_field_methods(self, world, dim, order, num_components):
        """Create an Omega_h-backed Field and exercise the public Field API."""
        mesh = self._build_mesh(world, dim)
        factory = pcms.create_lagrange_space(
            pcms.omega_h.create_geometry(mesh), order, num_components)
        field = factory.create_function()

        assert field.get_layout().get_num_components() == num_components
        assert field.get_layout().get_num_dof_holder() > 0

        coords = field.get_layout().get_dof_holder_coordinates().get_values()
        assert coords.shape[0] == field.get_layout().get_num_dof_holder()
        assert coords.shape[1] == dim

        ndata = field.get_layout().get_num_dof_holder() * num_components
        test_data = np.arange(ndata, dtype=np.float64).reshape(
            -1, num_components)
        expected_data = test_data.copy()
        field.set_dof_holder_data(test_data)
        test_data.fill(-999.0)
        np.testing.assert_allclose(field.get_dof_holder_data().get_values(),
                                   expected_data)

    @pytest.mark.parametrize("order, num_components", [(1, 1), (2, 1), (1, 2)])
    def test_min_max(self, world, order, num_components):
        """min, max and min_max are those of the owned coefficients, all
        components together."""
        mesh = self._build_mesh(world, 2)
        field = pcms.create_lagrange_space(
            pcms.omega_h.create_geometry(mesh), order,
            num_components).create_function()
        shape = field.get_dof_holder_data().get_values().shape
        values = np.sin(np.arange(shape[0] * shape[1], dtype=np.float64)
                        ).reshape(shape)
        field.set_dof_holder_data(values)
        assert pcms.min(field) == values.min()
        assert pcms.max(field) == values.max()
        assert pcms.min_max(field) == (values.min(), values.max())

    @pytest.mark.parametrize("dim, order, num_components", [
        (2, 1, 1), (2, 2, 1),
    ])
    def test_field_transfer(self, world, dim, order, num_components):
        """Transfer data between identical Omega_h-backed function spaces."""
        if num_components != 1:
            pytest.skip("Multi-component transfer not yet supported")

        mesh = self._build_mesh(world, dim)
        geometry = pcms.omega_h.create_geometry(mesh)
        source_space = pcms.create_lagrange_space(
            geometry, order, num_components)
        target_space = pcms.create_lagrange_space(
            geometry, order, num_components)
        source = source_space.create_function()
        target = target_space.create_function()

        coords = source.get_layout().get_dof_holder_coordinates().get_values()
        num_local = source.get_layout().get_num_dof_holder()
        source_data = np.zeros((num_local, 1), dtype=np.float64)
        for i in range(num_local):
            source_data[i, 0] = np.sum(coords[i, :dim])
        source.set_dof_holder_data(source_data)

        interp = pcms.create_interpolator(source_space, target_space)
        interp.apply(source, target)
        np.testing.assert_allclose(
            target.get_dof_holder_data().get_values(), source_data, atol=1e-14
        )

    @pytest.mark.parametrize("dim, order, num_components", [
        (2, 1, 1), (2, 2, 1),
    ])
    def test_field_evaluation(self, world, dim, order, num_components):
        """Evaluate an Omega_h-backed field at explicit query points."""
        mesh = self._build_mesh(world, dim)
        factory = pcms.create_lagrange_space(
            pcms.omega_h.create_geometry(mesh), order, num_components)
        field = factory.create_function()

        mesh_coords = mesh.coords()
        num_verts = mesh.nverts()
        num_local = field.get_layout().get_num_dof_holder()
        ndata = num_local * num_components

        def test_func(x, y, z, component):
            return np.sin(5.0 * x * y) + float(component)

        test_data = np.zeros(ndata, dtype=np.float64)
        for i in range(min(num_verts, num_local)):
            x = mesh_coords[i * dim + 0] if dim >= 1 else 0.0
            y = mesh_coords[i * dim + 1] if dim >= 2 else 0.0
            z = mesh_coords[i * dim + 2] if dim >= 3 else 0.0
            for c in range(num_components):
                idx = i * num_components + c
                test_data[idx] = test_func(x, y, z, c)

        if order == 2 and num_local > num_verts:
            for i in range(num_verts, num_local):
                for c in range(num_components):
                    idx = i * num_components + c
                    test_data[idx] = float(c) + 0.5

        field.set_dof_holder_data(test_data.reshape(num_local, num_components))

        if dim == 2:
            eval_coords = np.array([
                [0.5, 0.5],
                [0.25, 0.25],
                [0.75, 0.75],
                [0.1, 0.9],
                [0.9, 0.1],
            ], dtype=np.float64)
        else:
            eval_coords = np.array([
                [0.5, 0.5, 0.5],
                [0.25, 0.25, 0.25],
                [0.75, 0.75, 0.75],
                [0.1, 0.9, 0.1],
                [0.9, 0.1, 0.9],
            ], dtype=np.float64)

        evaluator = factory.create_point_evaluator(
            factory.get_geometry().bind(pcms.CoordinateView(eval_coords)))
        eval_values = np.zeros((eval_coords.shape[0], num_components),
                               dtype=np.float64)
        evaluator.evaluate(field, eval_values)

        for i in range(eval_coords.shape[0]):
            for c in range(num_components):
                val = eval_values[i, c]
                assert not np.isnan(val)
                assert not np.isinf(val)

    @pytest.mark.parametrize("shape", [(4, 1), (6, 1), (5, 2)])
    def test_evaluate_rejects_wrong_output_shape(self, world, shape):
        """A wrongly shaped output buffer raises instead of aborting."""
        mesh = self._build_mesh(world, 2)
        factory = pcms.create_lagrange_space(
            pcms.omega_h.create_geometry(mesh), 1, 1)
        field = factory.create_function()
        eval_coords = np.full((5, 2), 0.5)
        evaluator = factory.create_point_evaluator(
            factory.get_geometry().bind(pcms.CoordinateView(eval_coords)))
        with pytest.raises(ValueError, match="must be \\[5\\]\\[1\\]"):
            evaluator.evaluate(field, np.zeros(shape))
