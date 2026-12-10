"""
Field-centric tests for uniform-grid-backed function spaces.
"""

import numpy as np
import pytest
import pcms
try:
    import PyOmega_h as omega_h
except ImportError:  # pcms built without Omega_h
    omega_h = None


def _coordinates(field):
    return field.get_layout().get_dof_holder_coordinates().get_values()


def _num_dof_holders(field):
    return field.get_layout().get_num_dof_holder()


class TestUniformGridField:
    """Tests for UniformGrid-backed Field operations (no Omega_h needed)."""

    def test_field_creation(self):
        """Create a 2D field from a uniform-grid function space."""
        grid = pcms.UniformGrid2D()
        grid.bot_left = [0.0, 0.0]
        grid.edge_length = [10.0, 10.0]
        grid.divisions = [4, 4]

        factory = pcms.create_lagrange_space(
            pcms.uniform_grid.create_geometry(grid), 1, 1)
        field = factory.create_function()
        expected = (grid.divisions[0] + 1) * (grid.divisions[1] + 1)
        assert field.get_layout().get_num_components() == 1
        assert _num_dof_holders(field) == expected

    def test_data_operations(self):
        """Set and get flat DOF data through Field."""
        grid = pcms.UniformGrid2D()
        grid.bot_left = [0.0, 0.0]
        grid.edge_length = [10.0, 10.0]
        grid.divisions = [2, 2]

        factory = pcms.create_lagrange_space(
            pcms.uniform_grid.create_geometry(grid), 1, 1)
        field = factory.create_function()
        data = np.arange(_num_dof_holders(field),
                         dtype=np.float64).reshape(-1, 1)
        expected_data = data.copy()
        field.set_dof_holder_data(data)
        data.fill(-999.0)
        np.testing.assert_allclose(field.get_dof_holder_data().get_values(),
                                   expected_data)

    def test_coordinates_2d(self):
        """Expose 2D DOF-holder coordinates through Field."""
        grid = pcms.UniformGrid2D()
        grid.bot_left = [0.0, 0.0]
        grid.edge_length = [10.0, 10.0]
        grid.divisions = [2, 3]

        factory = pcms.create_lagrange_space(
            pcms.uniform_grid.create_geometry(grid), 1, 1)
        field = factory.create_function()
        coords = _coordinates(field)
        expected = (grid.divisions[0] + 1) * (grid.divisions[1] + 1)

        assert isinstance(coords, np.ndarray)
        assert coords.shape == (expected, 2)
        np.testing.assert_allclose(coords[0], [0.0, 0.0])
        np.testing.assert_allclose(coords[-1], [10.0, 10.0])

    def test_closest_cell(self):
        """UniformGrid helpers remain available for grid setup."""
        grid = pcms.UniformGrid2D()
        grid.bot_left = [0.0, 0.0]
        grid.edge_length = [10.0, 10.0]
        grid.divisions = [4, 4]

        cell_id = grid.closest_cell_id(np.array([5.0, 5.0]))
        cell_id_outside = grid.closest_cell_id(np.array([-1.0, -1.0]))
        assert isinstance(cell_id, (int, np.integer))
        assert isinstance(cell_id_outside, (int, np.integer))

    def test_coordinates_3d(self):
        """Expose 3D DOF-holder coordinates and data through Field."""
        grid = pcms.UniformGrid3D()
        grid.bot_left = [0.0, 0.0, 0.0]
        grid.edge_length = [10.0, 10.0, 10.0]
        grid.divisions = [2, 2, 2]

        factory = pcms.create_lagrange_space(
            pcms.uniform_grid.create_geometry(grid), 1, 1)
        field = factory.create_function()
        coords = _coordinates(field)
        expected = (
            (grid.divisions[0] + 1)
            * (grid.divisions[1] + 1)
            * (grid.divisions[2] + 1)
        )
        assert coords.shape == (expected, 3)

        data = np.arange(expected, dtype=np.float64).reshape(-1, 1)
        expected_data = data.copy()
        field.set_dof_holder_data(data)
        data.fill(-999.0)
        np.testing.assert_allclose(field.get_dof_holder_data().get_values(),
                                   expected_data)

    def test_field_evaluation(self):
        """Evaluate a uniform-grid field at explicit query points."""
        grid = pcms.UniformGrid2D()
        grid.bot_left = [0.0, 0.0]
        grid.edge_length = [1.0, 1.0]
        grid.divisions = [10, 10]

        factory = pcms.create_lagrange_space(
            pcms.uniform_grid.create_geometry(grid), 1, 1)
        field = factory.create_function()
        coords = _coordinates(field)
        num_dofs = _num_dof_holders(field)
        data = np.zeros(num_dofs, dtype=np.float64)
        for i in range(num_dofs):
            data[i] = coords[i, 0] + 2.0 * coords[i, 1]
        field.set_dof_holder_data(data)

        query_pts = np.array(
            [[0.1, 0.2], [0.5, 0.5], [0.9, 0.8]], dtype=np.float64
        )
        evaluator = factory.create_point_evaluator(
            factory.get_geometry().bind(pcms.CoordinateView(query_pts)))
        results = np.zeros((len(query_pts), 1), dtype=np.float64)
        evaluator.evaluate(field, results)

        for i, pt in enumerate(query_pts):
            expected = pt[0] + 2.0 * pt[1]
            assert np.abs(results[i, 0] - expected) < 1e-6


class TestUniformGrid1D:
    """1D uniform grids: profiles and time series (no Omega_h needed)."""

    @staticmethod
    def _grid():
        grid = pcms.UniformGrid1D()
        grid.bot_left = [-1.0]
        grid.edge_length = [4.0]
        grid.divisions = [8]
        return grid

    def test_grid(self):
        grid = self._grid()
        assert grid.get_num_cells() == 8
        assert grid.closest_cell_id(np.array([2.9])) == 7

    def test_lagrange_and_spline_evaluation(self):
        geometry = pcms.uniform_grid.create_geometry(self._grid())
        pts = np.array([[-1.0], [0.3], [1.7], [3.0]])
        for space, func, dfunc, order in (
                (pcms.create_lagrange_space(geometry, 1, 1),
                 lambda x: 3.0 * x - 1.0, None, 1),
                (pcms.create_spline_space(geometry),
                 lambda x: x**3 - 2.0 * x**2 + x + 3.0,
                 lambda x: 3.0 * x**2 - 4.0 * x + 1.0, 3)):
            field = space.create_function()
            coords = _coordinates(field)
            assert coords.shape == (9, 1)
            field.set_dof_holder_data(func(coords))
            bound = geometry.bind(pcms.CoordinateView(pts))
            ops = [(pcms.DifferentialOperator.Value, func)]
            if dfunc is not None:
                ops.append((pcms.DifferentialOperator.CovariantDerivative, dfunc))
                ops.append((pcms.DifferentialOperator.PartialDerivative, dfunc))
            for op, expected in ops:
                evaluator = space.create_point_evaluator(bound, op)
                results = np.zeros((len(pts), 1))
                basis = evaluator.output_basis(
                    field.get_data().get_value_basis())
                evaluator.evaluate(field, pcms.ValueView(basis, results))
                np.testing.assert_allclose(results[:, 0], expected(pts[:, 0]),
                                           atol=1e-10)


class TestUniformGridOmegaHWorkflow:
    """Tests combining UniformGrid with Omega_h meshes (needs world)."""

    def test_uniform_grid_to_omega_h_workflow(self, world):
        """
        Test complete UniformGrid workflow with Omega_h mesh and field
        interpolation (Omega_h → UniformGrid).
        """
        # Create a simple 2D box mesh: 1.0 x 1.0 domain with 4x4 elements.
        mesh = omega_h.build_box(
            world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0, 4, 4, 0, False,
        )

        grid = pcms.omega_h.create_uniform_grid_from_mesh(mesh, [4, 4])
        mask_field = pcms.omega_h.create_uniform_grid_binary_field(mesh, [4, 4])
        mask_data = mask_field.get_dof_holder_data().get_values()

        # Build a mesh-backed source field: f(x,y) = x + 2y.
        omega_h_factory = pcms.create_lagrange_space(
            pcms.omega_h.create_geometry(mesh), 1, 1)
        omega_h_field = omega_h_factory.create_function()
        coords = _coordinates(omega_h_field)
        omega_h_data = np.zeros(_num_dof_holders(omega_h_field),
                                dtype=np.float64)
        for i in range(_num_dof_holders(omega_h_field)):
            omega_h_data[i] = coords[i, 0] + 2.0 * coords[i, 1]
        omega_h_field.set_dof_holder_data(omega_h_data)

        ug_factory = pcms.create_lagrange_space(
            pcms.uniform_grid.create_geometry(grid), 1, 1)
        ug_field = ug_factory.create_function()

        # Transfer from unstructured mesh to uniform grid.
        interp = pcms.create_interpolator(omega_h_factory, ug_factory)
        interp.apply(omega_h_field, ug_field)

        ug_field_data = ug_field.get_dof_holder_data().get_values()
        ug_coords = _coordinates(ug_field)

        assert mask_data.shape == (25, 1)
        assert ug_field_data.shape == (25, 1)

        for vertex_id in range(len(ug_field_data)):
            x, y = ug_coords[vertex_id, 0], ug_coords[vertex_id, 1]
            expected = x + 2.0 * y
            actual = ug_field_data[vertex_id, 0]
            assert abs(actual - expected) < 1e-10

    def test_omega_h_to_omega_h_transfer(self, world):
        """Transfer a field from one Omega_h mesh to another Omega_h mesh."""
        src_mesh = omega_h.build_box(
            world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0, 4, 4, 0, False,
        )
        tgt_mesh = omega_h.build_box(
            world, omega_h.Family.SIMPLEX, 1.0, 1.0, 0.0, 8, 8, 0, False,
        )

        src_factory = pcms.create_lagrange_space(
            pcms.omega_h.create_geometry(src_mesh), 1, 1)
        tgt_factory = pcms.create_lagrange_space(
            pcms.omega_h.create_geometry(tgt_mesh), 1, 1)
        src_field = src_factory.create_function()
        tgt_field = tgt_factory.create_function()

        src_coords = _coordinates(src_field)
        src_data = np.zeros(_num_dof_holders(src_field))
        for i in range(len(src_data)):
            src_data[i] = src_coords[i, 0] + 2.0 * src_coords[i, 1]
        src_field.set_dof_holder_data(src_data)

        interp = pcms.create_interpolator(src_factory, tgt_factory)
        interp.apply(src_field, tgt_field)

        tgt_coords = _coordinates(tgt_field)
        tgt_data = tgt_field.get_dof_holder_data().get_values()
        for i in range(_num_dof_holders(tgt_field)):
            expected = tgt_coords[i, 0] + 2.0 * tgt_coords[i, 1]
            assert abs(expected - tgt_data[i, 0]) < 1e-10

