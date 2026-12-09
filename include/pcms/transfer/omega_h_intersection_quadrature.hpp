#ifndef PCMS_TRANSFER_OMEGA_H_INTERSECTION_QUADRATURE_HPP
#define PCMS_TRANSFER_OMEGA_H_INTERSECTION_QUADRATURE_HPP

#include "pcms/geometry/geometry.hpp"
#include "pcms/geometry/quadrature.hpp"
#include <memory>

namespace pcms::omega_h
{

/// @brief Quadrature of the intersection of two simplex meshes: the reference
///        rule of `order` on the sub-simplices of each owned target element
///        clipped against the source elements.
///
/// For a partitioned source mesh that is not the target mesh, each rank
/// gathers a copy of the source elements its owned target elements overlap
/// from the ranks that own them, and intersects with the copy; the copy does
/// not outlive the call.
/// @param source an Omega_h geometry (omega_h::CreateGeometry)
/// @param target an Omega_h geometry
/// @param order the degree of the rule
/// @return points bound on the target geometry, with `other` naming the
///         source element of each point; for a partitioned source that is
///         not the target, `other` is empty
/// @throws pcms_error if a geometry is not an Omega_h geometry, the meshes'
///         dimensions differ, the source is partitioned and the target is
///         a different mesh not on the same ranks, a partitioned source
///         lacks the "global" ids of an entity dimension, or there is no
///         rule of the order
[[nodiscard]] Quadrature CreateIntersectionQuadrature(
  std::shared_ptr<const Geometry> source,
  std::shared_ptr<const Geometry> target, int order);

} // namespace pcms::omega_h

#endif // PCMS_TRANSFER_OMEGA_H_INTERSECTION_QUADRATURE_HPP
