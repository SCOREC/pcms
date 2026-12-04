#include "pcms/field/function_spaces.hpp"
#include "pcms/configuration.hpp"
#include "pcms/field/distributed_evaluator.hpp"
#include "pcms/geometry/distributed_geometry.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/common.hpp"
#ifdef PCMS_ENABLE_OMEGA_H
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
#include "pcms/backends/omega_h_meshfields/layout.hpp"
#include "pcms/backends/omega_h_meshfields/evaluator.hpp"
#include "pcms/backends/omega_h_meshfields/field_data.hpp"
#endif
#include "pcms/backends/omega_h/omega_h_geometry.hpp"
#include "pcms/backends/omega_h/lagrange_layout.hpp"
#include "pcms/backends/omega_h/lagrange_evaluator.hpp"
#include "pcms/backends/omega_h/field_data.hpp"
#endif
#include "pcms/backends/uniform_grid/uniform_grid_geometry.hpp"
#include "pcms/backends/uniform_grid/layout.hpp"
#include "pcms/backends/uniform_grid/evaluator.hpp"
#include "pcms/field/detail/simple_field_data.hpp"
#include "pcms/utility/uniform_grid.hpp"

#include <array>
#include <stdexcept>
#include <string>

namespace pcms
{
#ifdef PCMS_ENABLE_OMEGA_H
using omega_h::OmegaHFieldData;
using omega_h::OmegaHGeometry;
using omega_h::OmegaHLagrangeEvaluatorFactory;
using omega_h::OmegaHLagrangeLayout;
#endif
using uniform_grid::UniformGridEvaluatorFactory;
using uniform_grid::UniformGridFieldLayout;
using uniform_grid::UniformGridGeometry;
} // namespace pcms

namespace pcms
{

namespace
{

#ifdef PCMS_ENABLE_OMEGA_H
// The space of `layout` evaluated by `evaluator`, over the whole decomposition
// when `distributed` is given (`evaluator` is then on its local geometry).
std::shared_ptr<const FunctionSpace> MakeSpace(
  std::shared_ptr<const FieldLayout> layout,
  std::function<FieldDataVariant(Type, ValueBasis)> create_field_data,
  std::shared_ptr<const PointEvaluatorFactory> evaluator,
  const std::shared_ptr<const DistributedGeometry>& distributed)
{
  if (distributed != nullptr) {
    evaluator = CreateDistributedEvaluator(distributed, std::move(evaluator));
  }
  auto geometry = evaluator->GetGeometry();
  return std::make_shared<FunctionSpace>(
    std::move(layout), std::move(create_field_data), std::move(evaluator),
    std::move(geometry));
}

/// Checks that `backend` supports Lagrange order `order` (and an owned mask
/// if `owned_mask`) before anything is built.
/// @return the backend to use: MeshFields falls back to OmegaH for order 0
LagrangeBackend CheckOrderAndBackend(int order, LagrangeBackend backend,
                                     bool owned_mask)
{
  // https://github.com/SCOREC/meshFields/issues/88
  if (backend == LagrangeBackend::MeshFields && order == 0 && !owned_mask) {
    // MeshFields does not support order-0 fields; fall back to OmegaH.
    backend = LagrangeBackend::OmegaH;
  }
  if (backend == LagrangeBackend::MeshFields) {
    if (owned_mask) {
      throw pcms_error("CreateLagrangeSpace: the geometry's owned mask is "
                       "only supported by the OmegaH backend");
    }
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
    if (order != 1 && order != 2) {
      throw pcms_error("CreateLagrangeSpace: the MeshFields backend only "
                       "supports Lagrange orders 1 and 2");
    }
#else
    throw pcms_error("CreateLagrangeSpace: MeshFields backend requested but "
                     "PCMS_ENABLE_OMEGA_H_MESHFIELDS is not set");
#endif
    return backend;
  }
  if (order > 1) {
    throw pcms_error("CreateLagrangeSpace: the OmegaH backend only supports "
                     "Lagrange orders 0 and 1");
  }
  return backend;
}

/// A Lagrange space on the mesh of an Omega_h geometry; dispatches to
/// MeshFields or the native Omega_h backend.
std::shared_ptr<const FunctionSpace> CreateOmegaHLagrangeSpace(
  std::shared_ptr<const OmegaHGeometry> geometry, int order, int num_components,
  const LagrangeOptions& options,
  const std::shared_ptr<const DistributedGeometry>& distributed)
{
  const auto backend =
    CheckOrderAndBackend(order, options.backend,
                         /*owned_mask=*/geometry->GetOwnedMask().size() > 0);
  if (backend == LagrangeBackend::MeshFields) {
#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
    const std::array<int, 4> nodes_per_dim = order == 1
                                               ? std::array<int, 4>{1, 0, 0, 0}
                                               : std::array<int, 4>{1, 1, 0, 0};
    auto mesh_layout =
      std::make_shared<omega_h_meshfields::MeshFieldsAdapterLayout>(
        geometry, nodes_per_dim, num_components, options.layout_name);
    auto eval_factory =
      std::make_shared<omega_h_meshfields::MeshFieldsEvaluatorFactory<Real>>(
        geometry, mesh_layout);
    return MakeSpace(
      mesh_layout,
      [mesh_layout](Type t, ValueBasis basis) -> FieldDataVariant {
        if (t == Type::Float) {
          if constexpr (std::is_same_v<MeshField::Real4, float> ||
                        std::is_same_v<MeshField::Real8, float>) {
            return std::make_unique<
              omega_h_meshfields::MeshFieldsFieldData<float>>(mesh_layout,
                                                              std::move(basis));
          }
          throw pcms_error("CreateLagrangeSpace: MeshFields backend does not "
                           "support float in this build");
        }
        if (t == Type::Real) {
          return std::make_unique<
            omega_h_meshfields::MeshFieldsFieldData<double>>(mesh_layout,
                                                             std::move(basis));
        }
        throw pcms_error("CreateLagrangeSpace: MeshFields backend only "
                         "supports the MeshFields scalar types enabled in "
                         "this build");
      },
      eval_factory, distributed);
#endif
  }
  auto layout = std::make_shared<OmegaHLagrangeLayout>(
    geometry, order, num_components, options.layout_name);
  auto eval_factory = std::make_shared<OmegaHLagrangeEvaluatorFactory<Real>>(
    std::move(geometry), layout);
  return MakeSpace(
    layout,
    [layout](Type t, ValueBasis basis) -> FieldDataVariant {
      return detail::apply_to_type(t, [&](auto tag) -> FieldDataVariant {
        using T = typename decltype(tag)::type;
        if constexpr (std::is_same_v<T, int8_t>) {
          throw pcms_error("CreateLagrangeSpace: int8_t is not supported");
        } else {
          return std::make_unique<OmegaHFieldData<T>>(layout, basis);
        }
      });
    },
    eval_factory, distributed);
}

#endif // PCMS_ENABLE_OMEGA_H

/// A Lagrange space of order 0 or 1 on the grid of a uniform-grid geometry.
template <unsigned Dim>
std::shared_ptr<const FunctionSpace> CreateUniformGridLagrangeSpace(
  std::shared_ptr<const UniformGridGeometry<Dim>> geometry, int order,
  int num_components, const LagrangeOptions& options)
{
  if (order != 0 && order != 1) {
    throw pcms_error("CreateLagrangeSpace: uniform-grid geometries only "
                     "support Lagrange orders 0 and 1");
  }
  auto ug_layout = std::make_shared<UniformGridFieldLayout<Dim>>(
    geometry, num_components, order, options.layout_name);
  auto eval_factory = std::make_shared<UniformGridEvaluatorFactory<Dim>>(
    std::move(geometry), ug_layout);
  return std::make_shared<FunctionSpace>(
    ug_layout,
    [ug_layout](Type t, ValueBasis basis) -> FieldDataVariant {
      return detail::apply_to_type(t, [&](auto tag) -> FieldDataVariant {
        using T = typename decltype(tag)::type;
        if constexpr (std::is_same_v<T, int8_t>) {
          throw pcms_error("CreateLagrangeSpace: int8_t is not supported");
        } else {
          return std::make_unique<pcms::detail::SimpleFieldData<T>>(ug_layout,
                                                                    basis);
        }
      });
    },
    eval_factory, eval_factory->GetGeometry());
}

} // namespace

std::shared_ptr<const FunctionSpace> CreateLagrangeSpace(
  std::shared_ptr<const Geometry> geometry, int order, int num_components,
  LagrangeOptions options)
{
  if (geometry == nullptr) {
    throw pcms_error("CreateLagrangeSpace: the geometry must not be null");
  }
#ifdef PCMS_ENABLE_OMEGA_H
  auto distributed =
    std::dynamic_pointer_cast<const DistributedGeometry>(geometry);
  if (auto omega_h = std::dynamic_pointer_cast<const OmegaHGeometry>(
        detail::UnwrapIfDistributed(geometry))) {
    return CreateOmegaHLagrangeSpace(std::move(omega_h), order, num_components,
                                     options, distributed);
  }
#endif
  if (auto grid =
        std::dynamic_pointer_cast<const UniformGridGeometry<2>>(geometry)) {
    return CreateUniformGridLagrangeSpace<2>(std::move(grid), order,
                                             num_components, options);
  }
  if (auto grid =
        std::dynamic_pointer_cast<const UniformGridGeometry<3>>(geometry)) {
    return CreateUniformGridLagrangeSpace<3>(std::move(grid), order,
                                             num_components, options);
  }
  throw pcms_error("CreateLagrangeSpace: only Omega_h and uniform-grid "
                   "geometries are supported");
}

} // namespace pcms
