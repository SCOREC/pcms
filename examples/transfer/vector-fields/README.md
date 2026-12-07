# vector-fields

The gradient of the toroidal angle, written in four cylindrical forms
(physical and natural components of a vector and of a covector), is
transferred to a Cartesian grid, where all four give the Cartesian field
(-y, x, 0) / R^2 to round-off. The Cartesian fields are then transferred back
to a cylindrical grid as a physical vector and as a natural covector, and
checked against the closed forms in those bases.

APIs: `ValueBasis` (`PhysicalVector`, `NaturalVector`, `PhysicalCovector`,
`NaturalCovector`, `values::Vector`, `values::Covector`), `AnalyticValue`
(vector closed forms `fn(x, v)`), `CreateAnalyticSpace` with a basis,
`CreateMappedSpace`, `CreateCartesianToCylindrical`,
`CreateCylindricalToCartesian`, `CreateInterpolator`, `L2NormDifference`.
Python: `pcms.ValueBasis.physical_vector` and the other shorthands,
`pcms.values`, `pcms.ComponentScaling`, `create_function(name, variance,
scaling=)`, `pcms.create_analytic_space`, `pcms.create_mapped_space`,
`pcms.create_cylindrical_to_cartesian`.

Run: `ctest -R example_vector_fields` in the build, or
`python3 examples/transfer/vector-fields/main.py`.
