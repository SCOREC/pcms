"""
Units in the value basis.
"""

import numpy as np
import pytest
import pcms


def _space(cells):
    grid = pcms.UniformGrid1D()
    grid.bot_left = [0.0]
    grid.edge_length = [1.0]
    grid.divisions = [cells]
    return pcms.create_lagrange_space(
        pcms.uniform_grid.create_geometry(grid), 1, 1)


def test_units_parse_and_print():
    units = pcms.Units.parse(" eV ")
    assert pcms.Units.parse(str(units)) == units
    assert "pcms.Units" in repr(units)
    with pytest.raises(RuntimeError):
        pcms.Units.parse("")
    assert pcms.Units.parse("m2 s-1", pcms.UnitSyntax.CF) is not None


def test_value_basis_holds_units():
    basis = pcms.ValueBasis(units=pcms.Units.parse("T"))
    assert str(basis.units) == str(pcms.Units.parse("T"))
    assert pcms.ValueBasis().units is None
    assert basis == pcms.ValueBasis()
    basis.units = None
    assert basis.units is None


def test_create_function_takes_units():
    space = _space(4)
    field = space.create_function("n", units=pcms.Units.parse("m^-3"))
    assert field.get_data().get_value_basis().units == pcms.Units.parse(
        "m^-3")
    assert space.create_function("p").get_data().get_value_basis(
    ).units is None


def test_interpolation_converts_units():
    source_space = _space(4)
    target_space = _space(8)
    source = source_space.create_function(
        "b", units=pcms.Units.parse("gauss"))
    source.set_dof_holder_data(np.full((5, 1), 2.0))
    target = target_space.create_function("c", units=pcms.Units.parse("T"))
    pcms.create_interpolator(source_space, target_space).apply(source, target)
    expected = 2e-4 if pcms.features["units"] else 2.0
    np.testing.assert_allclose(target.get_dof_holder_data().get_values(),
                               expected)


@pytest.mark.skipif(not pcms.features["units"],
                    reason="pcms was built without UNITS")
def test_units_of_different_dimensions_throw():
    source_space = _space(4)
    source = source_space.create_function("b", units=pcms.Units.parse("T"))
    target = source_space.create_function("c", units=pcms.Units.parse("m"))
    with pytest.raises(RuntimeError, match="different dimensions"):
        pcms.create_interpolator(source_space,
                                 source_space).apply(source, target)
