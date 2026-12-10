#ifndef PCMS_FIELD_EMBEDDING_HPP
#define PCMS_FIELD_EMBEDDING_HPP

#include "pcms/field/coordinate_map.hpp"
#include "pcms/field/detail/embedding.hpp"
#include "pcms/field/field.hpp"
#include "pcms/field/function_space.hpp"
#include "pcms/geometry/geometry.hpp"
#include <array>
#include <memory>
#include <mutex>

namespace pcms
{

/// @brief Options of CreateEmbeddedGeometry.
struct EmbeddingOptions
{
  /// the search: `divisions` search bins per axis (0 derives it from the
  /// cell count), `tolerance` the relative slack of the point-in-cell test
  SearchOptions search;
  /// the metric of the parameter system, if given rather than induced by the
  /// position: a rank-2 Function on the parameter geometry in the parameter
  /// system, g_ij (both indices covariant) or g^ij (both contravariant)
  std::shared_ptr<const Function<Real>> metric;
  /// the physical volume per unit parameter volume, if given: a scalar
  /// Function on the parameter geometry; null: that of the metric
  std::shared_ptr<const Function<Real>> volume;
};

/// @brief A geometry whose cells are those of a parameter geometry and whose
///        coordinate system is that of a position Function over it.
class EmbeddedGeometry final : public Geometry
{
public:
  ~EmbeddedGeometry() noexcept override;

  /// @return the coordinate system of the position's values
  [[nodiscard]] const std::shared_ptr<const CoordinateSystem>&
  GetCoordinateSystem() const noexcept override
  {
    return link_->GetTargetCoordinateSystem();
  }

  /// @return the position as a coordinate map (CreateCoordinateMap)
  [[nodiscard]] std::shared_ptr<const CoordinateMap> GetParameterMap()
    const noexcept override
  {
    return link_;
  }

  /// @return the geometry of the cells and of the position
  [[nodiscard]] const std::shared_ptr<const Geometry>& GetParameterGeometry()
    const noexcept
  {
    return parameter_;
  }

  /// @return the position
  [[nodiscard]] const std::shared_ptr<const Function<Real>>& GetPosition()
    const noexcept
  {
    return position_;
  }

  /// @return the given metric, or null when it is induced by the position
  [[nodiscard]] const std::shared_ptr<const Function<Real>>& GetMetric()
    const noexcept
  {
    return metric_;
  }

  /// @return the given volume factor, or null when it is that of the metric
  [[nodiscard]] const std::shared_ptr<const Function<Real>>& GetVolume()
    const noexcept
  {
    return volume_;
  }

protected:
  [[nodiscard]] std::shared_ptr<BoundPoints> BindImpl(
    const BindRequest& request) const override;

  [[nodiscard]] std::unique_ptr<BoundCoordinateSystem> ParameterMetric(
    const BoundPoints& bound) const override;

  /// @return `rule` on the parameter geometry, mapped (MapQuadrature)
  [[nodiscard]] Quadrature CreateQuadrature(
    const detail::QuadratureRule& rule) const override;

  [[nodiscard]] detail::DescriptionKind DescribedKind() const override;

  void Describe(detail::DescriptionWriter& writer) const override;

private:
  friend std::shared_ptr<const EmbeddedGeometry> CreateEmbeddedGeometry(
    std::shared_ptr<const Geometry> parameter_geometry,
    std::shared_ptr<const Function<Real>> position, EmbeddingOptions options);

  EmbeddedGeometry(std::shared_ptr<const Geometry> parameter,
                   std::shared_ptr<const Function<Real>> position,
                   std::shared_ptr<const CoordinateMap> link,
                   EmbeddingOptions options, std::array<Real, 3> domain_start);

  // the search of physical points, built on first use
  [[nodiscard]] const detail::EmbeddedSearch& Search() const;

  std::shared_ptr<const Geometry> parameter_;
  std::shared_ptr<const Function<Real>> position_;
  std::shared_ptr<const CoordinateMap> link_;
  std::shared_ptr<const Function<Real>> metric_;
  std::shared_ptr<const Function<Real>> volume_;
  SearchOptions search_options_;
  // along each periodic axis of the coordinate system; computed at creation
  std::array<Real, 3> domain_start_{};
  // The search is built once, lazily; the geometry is const and shared, hence
  // the once_flag. These are the mutable members and they are a cache.
  mutable std::once_flag search_once_;
  mutable std::unique_ptr<const detail::EmbeddedSearch> search_;
};

/// @brief An embedded geometry over a 2D or 3D uniform-grid parameter
///        geometry.
///
/// Bind of physical points inverts the position: the images of the cells are
/// binned by their bounding boxes, split into the domain along the periodic
/// axes of the coordinate system, and Gauss-Newton (Newton for a square
/// Jacobian) finds the parameter coordinates in the candidate cells of a
/// point's bin. Bind takes parameter points too and locates them directly. The
/// metric at the points is the given one or the one the position induces, J^T G
/// J (G the coordinate system's metric at the image); the volume factor is the
/// given one or that of the metric. NEAREST_BOUNDARY is not supported.
/// @param parameter_geometry a 2D or 3D uniform-grid geometry whose
///        coordinate system has no metric or is Cartesian
/// @param position a Function on `parameter_geometry` with a
///        ValueBasis::Coordinates basis, whose space evaluates
///        CovariantDerivative
/// @throws pcms_error if the geometry or the position is not as above, the
///         position's coordinate system is the parameter system, has fewer
///         dimensions than it, more than 3, or no metric while none is given,
///         or the metric or volume factor is not a Function as documented in
///         EmbeddingOptions
[[nodiscard]] std::shared_ptr<const EmbeddedGeometry> CreateEmbeddedGeometry(
  std::shared_ptr<const Geometry> parameter_geometry,
  std::shared_ptr<const Function<Real>> position,
  EmbeddingOptions options = {});

/// @brief `space`, on the parameter geometry, as a space on the embedded
///        geometry: same layout and values, evaluated at its points.
///
/// Only Value is supported. GetQuadrature is `space`'s, mapped
/// (MapQuadrature).
/// @throws pcms_error if `embedded` is not an embedded geometry of `space`'s
///         geometry
[[nodiscard]] std::shared_ptr<const FunctionSpace> CreateEmbeddedSpace(
  std::shared_ptr<const EmbeddedGeometry> embedded,
  std::shared_ptr<const FunctionSpace> space);

} // namespace pcms

#endif // PCMS_FIELD_EMBEDDING_HPP
