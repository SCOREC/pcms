#ifndef PCMS_FIELD_FUNCTION_SPACES_HPP
#define PCMS_FIELD_FUNCTION_SPACES_HPP

// Factories for the function spaces PCMS provides. Each takes the Geometry the
// space is defined on (uniform_grid::CreateGeometry,
// point_cloud::CreateGeometry, omega_h::CreateGeometry) and returns the
// FunctionSpace.

#include "pcms/configuration.hpp"
#include "pcms/field/field_layout.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/field/mls_options.hpp"
#include "pcms/utility/coordinate_system.hpp"

#include <memory>
#include <string>

namespace pcms
{

class CoordinateMap; // pcms/field/coordinate_map.hpp

enum class LagrangeBackend
{
  MeshFields,
  OmegaH
};

#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
inline constexpr LagrangeBackend DefaultLagrangeBackend =
  LagrangeBackend::MeshFields;
#else
inline constexpr LagrangeBackend DefaultLagrangeBackend =
  LagrangeBackend::OmegaH;
#endif

struct LagrangeOptions
{
  LagrangeBackend backend = DefaultLagrangeBackend;
  /// name of the space's layout; "" is the default
  std::string layout_name;
  /// uniform grids: the two end nodes along a periodic axis that the grid
  /// spans are one node; false keeps both (the cover)
  bool identify_seams = true;
};

/// A Lagrange space of order `order` with `num_components` components on
/// `geometry`: an Omega_h geometry (backend OmegaH: orders 0 and 1; MeshFields:
/// orders 1 and 2) or a uniform-grid geometry (orders 0 and 1, backend
/// ignored). Spaces on one geometry accept each other's BoundPoints.
/// @throws pcms_error for another geometry kind, a null geometry, or an order
///         the backend does not support
[[nodiscard]] std::shared_ptr<const FunctionSpace> CreateLagrangeSpace(
  std::shared_ptr<const Geometry> geometry, int order, int num_components,
  LagrangeOptions options = {});

/// @brief A cubic (1D) or bicubic (2D) spline space on a uniform-grid
///        geometry; each component is splined on its own, over the cover of
///        a periodic axis (as LagrangeOptions::identify_seams false).
/// @throws pcms_error if `geometry` is null or not a 1D or 2D uniform-grid
///         geometry
[[nodiscard]] std::shared_ptr<const FunctionSpace> CreateSplineSpace(
  std::shared_ptr<const Geometry> geometry, int num_components = 1);

#ifdef PCMS_ENABLE_POLYNOMIAL_RECONSTRUCTION
/// An MLS reconstruction space on a point-cloud geometry (its sites are the
/// DOF holders); `options` are the reconstruction parameters, the support
/// search is the geometry's. Spaces on one geometry accept each other's bound
/// sources.
/// @throws pcms_error if `geometry` is null or not a point-cloud geometry
[[nodiscard]] std::shared_ptr<const FunctionSpace>
CreatePolynomialReconstructionSpace(std::shared_ptr<const Geometry> geometry,
                                    MLSOptions options = {});
#endif

/// @brief `space` seen from the source system of `to_source`: its geometry
///        binds points in that system at their images on the geometry of
///        `space`, and its evaluators re-express the values of `space`
///        through the map.
///
/// The source of a transfer across coordinate systems, e.g. a field on a
/// cylindrical space to a Cartesian target:
/// `CreateInterpolator<Real>(CreateMappedSpace(cyl,
/// CreateCartesianToCylindrical()), cart)`. It serves every target in that
/// system; mapped spaces nest. It creates no fields. Vectors do not pass a map
/// whose Jacobian is not square. Fields of `space` at points in the source
/// system: `QueryPoints q(CreateMappedSpace(space, map)->GetGeometry());
/// q.Locate(points); q.Evaluate(f)`.
/// @throws pcms_error if an argument is null or the target system of
///         `to_source` is not the coordinate system of `space`
[[nodiscard]] std::shared_ptr<const FunctionSpace> CreateMappedSpace(
  std::shared_ptr<const FunctionSpace> space,
  std::shared_ptr<const CoordinateMap> to_source);

/// Layout without degrees of freedom, for evaluation-only spaces that
/// implement FunctionSpace outside PCMS (e.g. fields of an external code).
std::shared_ptr<const FieldLayout> CreateEmptyLayout(
  std::shared_ptr<const CoordinateSystem> coordinate_system,
  int num_components = 1);

} // namespace pcms

#endif // PCMS_FIELD_FUNCTION_SPACES_HPP
