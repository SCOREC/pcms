# coordinate-systems

A rotating temperature written in cylindrical (R, theta, Z) and in Cartesian
coordinates. The program first shows that the two closed forms are the same
function: the cylindrical one, seen from Cartesian points through a mapped
space, gives the Cartesian one's values. Then, in a time loop, it sets the
temperature on a cylindrical grid and transfers it to a Cartesian grid, with
the operators built once and the time changed in the closed form, and checks
the error against the Cartesian closed form.

APIs: `csys::CreateCylindricalRThetaZ`, `CreateCartesianToCylindrical`,
`CreateMappedSpace`, `CreateAnalyticSpace`, `AnalyticSpace::CreateFunction`,
`AnalyticFunctor`, `CreateInterpolator`, `TransferOperator::Apply`,
`Interpolate`, `L2Integral`, `L2NormDifference`. Python:
`pcms.csys.create_cylindrical_r_theta_z`,
`pcms.create_cartesian_to_cylindrical`, `pcms.create_mapped_space`,
`pcms.create_analytic_space`, `create_function(name, fn)`,
`pcms.create_interpolator`, `pcms.interpolate`, `pcms.l2_norm_difference`.

Run: `ctest -R example_coordinate_systems` in the build, or
`python3 examples/fields/coordinate-systems/main.py`.
