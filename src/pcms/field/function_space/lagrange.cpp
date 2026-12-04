#include <algorithm>
#include "pcms/field/function_spaces.hpp"
#include "pcms/configuration.hpp"
#include "pcms/field/described_space.hpp"
#include "pcms/field/detail/description.hpp"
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
using uniform_grid::UniformGridFieldLayout;
using uniform_grid::UniformGridGeometry;
using uniform_grid::VisitUniformGrid;
} // namespace pcms

namespace pcms
{

namespace
{

/// @brief The natural quadrature of a Lagrange space of order p: the
///        geometry's Gauss rule of degree max(1, 2p)
std::function<Quadrature(const std::shared_ptr<const Geometry>&)>
LagrangeQuadrature(int order)
{
  return [order](const std::shared_ptr<const Geometry>& geometry) {
    return CreateGaussQuadrature(geometry, std::max(1, 2 * order));
  };
}

#ifdef PCMS_ENABLE_OMEGA_H
/// Throws unless every alternative of `data` is a `Data<T>`.
template <template <typename> class Data>
void CheckFieldDataType(const FieldDataVariant& data, const char* message)
{
  std::visit(
    [&](const auto& fd) {
      using T = typename std::decay_t<decltype(fd)>::element_type::value_type;
      if (dynamic_cast<const Data<T>*>(fd.get()) == nullptr) {
        throw pcms_error(message);
      }
    },
    data);
}

#ifdef PCMS_ENABLE_OMEGA_H_MESHFIELDS
/// The MeshFields flavour of the space: its fields are MeshFieldsFieldData.
class MeshFieldsLagrangeFunctionSpace final : public FunctionSpace
{
public:
  MeshFieldsLagrangeFunctionSpace(
    std::shared_ptr<const omega_h_meshfields::MeshFieldsAdapterLayout> layout,
    std::shared_ptr<const PointEvaluatorFactory> evaluator,
    std::shared_ptr<const Geometry> geometry, int order)
    : FunctionSpace(layout, std::move(evaluator), std::move(geometry),
                    LagrangeQuadrature(order)),
      layout_(std::move(layout))
  {
  }

protected:
  FieldDataVariant CreateFieldData(Type t, ValueBasis basis) const override
  {
    if (t == Type::Float) {
      if constexpr (std::is_same_v<MeshField::Real4, float> ||
                    std::is_same_v<MeshField::Real8, float>) {
        return std::make_unique<omega_h_meshfields::MeshFieldsFieldData<float>>(
          layout_, std::move(basis));
      }
      throw pcms_error("CreateLagrangeSpace: MeshFields backend does not "
                       "support float in this build");
    }
    if (t == Type::Real) {
      return std::make_unique<omega_h_meshfields::MeshFieldsFieldData<double>>(
        layout_, std::move(basis));
    }
    throw pcms_error("CreateLagrangeSpace: MeshFields backend only "
                     "supports the MeshFields scalar types enabled in "
                     "this build");
  }

  void ValidateFieldData(const FieldDataVariant& data) const override
  {
    CheckFieldDataType<omega_h_meshfields::MeshFieldsFieldData>(
      data, "FunctionSpace::CreateField: MeshFields layout requires "
            "MeshFieldsFieldData");
    FunctionSpace::ValidateFieldData(data);
  }

private:
  std::shared_ptr<const omega_h_meshfields::MeshFieldsAdapterLayout> layout_;
};
#endif

/// The native flavour of the space: its fields are OmegaHFieldData.
class NativeOmegaHLagrangeFunctionSpace final : public FunctionSpace
{
public:
  NativeOmegaHLagrangeFunctionSpace(
    std::shared_ptr<const OmegaHLagrangeLayout> layout,
    std::shared_ptr<const PointEvaluatorFactory> evaluator,
    std::shared_ptr<const Geometry> geometry, int order)
    : FunctionSpace(layout, std::move(evaluator), std::move(geometry),
                    LagrangeQuadrature(order)),
      layout_(std::move(layout))
  {
  }

protected:
  FieldDataVariant CreateFieldData(Type t, ValueBasis basis) const override
  {
    return detail::apply_to_type(t, [&](auto tag) -> FieldDataVariant {
      using T = typename decltype(tag)::type;
      if constexpr (std::is_same_v<T, int8_t>) {
        throw pcms_error("CreateLagrangeSpace: int8_t is not supported");
      } else {
        return std::make_unique<OmegaHFieldData<T>>(layout_, basis);
      }
    });
  }

  void ValidateFieldData(const FieldDataVariant& data) const override
  {
    CheckFieldDataType<OmegaHFieldData>(
      data, "FunctionSpace::CreateField: OmegaH layout requires "
            "OmegaHFieldData");
    FunctionSpace::ValidateFieldData(data);
  }

private:
  std::shared_ptr<const OmegaHLagrangeLayout> layout_;
};

// `evaluator`, made to evaluate over the whole decomposition when
// `distributed` is given (`evaluator` is then on its local geometry).
std::shared_ptr<const PointEvaluatorFactory> DistributeIfNeeded(
  std::shared_ptr<const PointEvaluatorFactory> evaluator,
  const std::shared_ptr<const DistributedGeometry>& distributed)
{
  if (distributed != nullptr) {
    return CreateDistributedEvaluator(distributed, std::move(evaluator));
  }
  return evaluator;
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
    auto evaluator = DistributeIfNeeded(eval_factory, distributed);
    return std::make_shared<MeshFieldsLagrangeFunctionSpace>(
      mesh_layout, evaluator, evaluator->GetGeometry(), order);
#endif
  }
  auto layout = std::make_shared<OmegaHLagrangeLayout>(
    geometry, order, num_components, options.layout_name);
  auto eval_factory = std::make_shared<OmegaHLagrangeEvaluatorFactory>(
    std::move(geometry), layout);
  auto evaluator = DistributeIfNeeded(eval_factory, distributed);
  return std::make_shared<NativeOmegaHLagrangeFunctionSpace>(
    layout, evaluator, evaluator->GetGeometry(), order);
}

#endif // PCMS_ENABLE_OMEGA_H

struct LagrangeArguments
{
  std::shared_ptr<const Geometry> geometry;
  int order = 1;
  int num_components = 1;
  bool identify_seams = true;
  std::string layout_name;
};

template <typename V>
void Fields(V& v, LagrangeArguments& a)
{
  v("geometry", a.geometry);
  v("order", a.order);
  v("components", a.num_components);
  v("identify_seams", a.identify_seams);
  v("layout_name", a.layout_name);
}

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
    geometry, num_components, order, options.layout_name,
    options.identify_seams);
  auto eval_factory = uniform_grid::CreateLagrangeEvaluatorFactory<Dim>(
    std::move(geometry), ug_layout);
  return std::make_shared<detail::DescribedSpace<LagrangeArguments>>(
    detail::DescriptionKind{"lagrange", 1},
    LagrangeArguments{eval_factory->GetGeometry(), order, num_components,
                      options.identify_seams, options.layout_name},
    ug_layout, eval_factory, eval_factory->GetGeometry(),
    LagrangeQuadrature(order));
}

std::shared_ptr<const FunctionSpace> CreateLagrangeKind(
  detail::DescriptionReader& reader)
{
  LagrangeArguments a;
  Fields(reader, a);
  return CreateLagrangeSpace(std::move(a.geometry), a.order, a.num_components,
                             {.layout_name = std::move(a.layout_name),
                              .identify_seams = a.identify_seams});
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
  if (auto space = VisitUniformGrid(geometry, [&](auto grid) {
        return CreateUniformGridLagrangeSpace(std::move(grid), order,
                                              num_components, options);
      })) {
    return space;
  }
  throw pcms_error("CreateLagrangeSpace: only Omega_h and uniform-grid "
                   "geometries are supported");
}

} // namespace pcms

void pcms::detail::RegisterLagrangeKinds()
{
  RegisterKind<FunctionSpace>({"lagrange", 1}, CreateLagrangeKind);
}
