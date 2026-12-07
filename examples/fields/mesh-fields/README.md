# mesh-fields

Lagrange spaces of order 0, 1 and 2 on Omega_h triangle meshes of the unit
square with 4, 8, 16 and 32 cells per side. A smooth closed form is
interpolated into each and the L2 error is printed per mesh with its
convergence rate; the program checks the rates 1, 2 and 3. Order 2 needs PCMS
with MeshFields (`PCMS_ENABLE_OMEGA_H_MESHFIELDS`) and is left out otherwise.

C++ integrates the error with `L2Integral` on the mesh's order-2 Gauss rule.
Python samples it on a fine lattice, as `L2Integral` is not in the Python
module yet.

APIs: `Omega_h::build_box`, `omega_h::CreateGeometry`, `CreateLagrangeSpace`
with `LagrangeOptions::backend`, `CreateAnalyticFunction`, `Interpolate`,
`CreateGaussQuadrature`, `L2Integral::NormDifference`. Python:
`PyOmega_h.build_box`, `pcms.omega_h.create_geometry`,
`pcms.create_lagrange_space(..., backend=)`, `pcms.features`,
`pcms.interpolate`, `pcms.evaluate`.

Run: `ctest -R example_mesh_fields` in the build, or
`python3 examples/fields/mesh-fields/main.py`.
