#include "pcms/bout/grid.hpp"
#include "pcms/bout/detail/refine.hpp"
#include <pcms/backends/uniform_grid/geometry.hpp>
#include <pcms/field/embedding.hpp>
#include <pcms/field/function_spaces.hpp>
#include <pcms/field/value_view.hpp>
#include <pcms/transfer/interpolator.hpp>
#include <pcms/utility/assert.hpp>
#include <pcms/utility/coordinate_systems/cylindrical.hpp>
#include <pcms/utility/coordinate_systems/parameter.hpp>
#include <Kokkos_Core.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <numbers>
#include <set>

namespace pcms::bout
{
namespace
{

using HostView = Rank2View<const Real, HostMemorySpace>;

// the coordinates of the DOF holders of `layout`, on the host
std::vector<std::array<Real, 3>> Holders(const FieldLayout& layout)
{
  const auto coords = layout.GetDOFHolderCoordinates().GetValues();
  Kokkos::View<Real* [3], DeviceMemorySpace> staged("holders",
                                                    coords.extent(0));
  ConvertMismatchLayoutView2D(staged, coords);
  const auto host =
    Kokkos::create_mirror_view_and_copy(HostMemorySpace(), staged);
  std::vector<std::array<Real, 3>> holders(host.extent(0));
  for (std::size_t i = 0; i < holders.size(); ++i) {
    holders[i] = {host(i, 0), host(i, 1), host(i, 2)};
  }
  return holders;
}

std::array<int, 3> Index(const std::array<Real, 3>& holder)
{
  return {static_cast<int>(std::lround(holder[0])),
          static_cast<int>(std::lround(holder[1])),
          static_cast<int>(std::lround(holder[2]))};
}

void Write(Function<Real>& function, const std::vector<Real>& values)
{
  const auto components =
    static_cast<LO>(function.GetLayout().GetNumComponents());
  function.SetDOFHolderDataHost(ValueView<const Real, HostMemorySpace>(
    function.GetData().GetValueBasis(),
    HostView(values.data(), static_cast<LO>(values.size()) / components,
             components)));
}

// f(x, y, z, out) at the integer index coordinates of each DOF holder
template <typename F>
void Fill(Function<Real>& function, const F& f)
{
  const auto holders = Holders(function.GetLayout());
  const auto components =
    static_cast<std::size_t>(function.GetLayout().GetNumComponents());
  std::vector<Real> values(holders.size() * components);
  for (std::size_t i = 0; i < holders.size(); ++i) {
    const auto [x, y, z] = Index(holders[i]);
    f(x, y, z, &values[i * components]);
  }
  Write(function, values);
}

} // namespace

BoutSpace MakeSpace(const GridArrays& grid, const std::string& layout_name)
{
  const int nxi = grid.nx - 2 * grid.mxg;
  const auto ny = static_cast<Real>(grid.ny);
  const auto nz = static_cast<Real>(grid.nz);
  const auto geometry = uniform_grid::CreateGeometry(
    UniformGrid<3>{.edge_length = {nxi - 1.0, ny, nz},
                   .bot_left = {static_cast<Real>(grid.mxg), 0.0, 0.0},
                   .divisions = {nxi - 1, grid.ny, grid.nz}},
    csys::CreateParameterSystem("bout_index", 3, {{1, ny}, {2, nz}}));
  const auto cover = [&](const std::string& name, int components,
                         ValueBasis basis) {
    return std::make_shared<Function<Real>>(
      CreateLagrangeSpace(geometry, 1, components, {.identify_seams = false})
        ->CreateFunction<Real>(name, std::move(basis)));
  };
  const auto at = [&](const HostView& a, int x, int y) {
    return a(x, y % grid.ny);
  };

  auto position = cover("position", 3,
                        ValueBasis::Coordinates(csys::CreateCylindricalRThetaZ(
                          2 * std::numbers::pi_v<Real> / grid.zperiod)));
  Fill(*position, [&](int x, int y, int z, Real* out) {
    out[0] = at(grid.rxy, x, y);
    out[1] = z * grid.dz;
    out[2] = at(grid.zxy, x, y);
  });
  auto metric =
    cover("metric", 9,
          {.scaling = ComponentScaling::Natural, .variance = values::Tensor});
  Fill(*metric, [&](int x, int y, int, Real* out) {
    const Real r = at(grid.rxy, x, y);
    const Real gxx = r * at(grid.bpxy, x, y) / at(grid.dx, x, y);
    const Real gyy = 1 / (at(grid.hthe, x, y) * at(grid.dy, x, y));
    const Real gzz = 1 / (r * grid.dz);
    std::fill_n(out, 9, 0.0);
    out[0] = gxx * gxx;
    out[4] = gyy * gyy;
    out[8] = gzz * gzz;
  });
  auto volume = cover("volume", 1, {});
  Fill(*volume, [&](int x, int y, int, Real* out) {
    out[0] = at(grid.hthe, x, y) / at(grid.bpxy, x, y) * at(grid.dx, x, y) *
             at(grid.dy, x, y) * grid.dz;
  });

  const auto p1 =
    CreateLagrangeSpace(geometry, 1, 1, {.layout_name = layout_name});
  BoutSpace bout{.space = CreateEmbeddedSpace(
                   CreateEmbeddedGeometry(geometry, std::move(position),
                                          {.metric = std::move(metric),
                                           .volume = std::move(volume)}),
                   p1)};
  for (const auto& holder : Holders(*p1->GetLayout())) {
    const auto [x, y, z] = Index(holder);
    bout.offsets.push_back((x * grid.ny + y) * grid.nz + z);
  }
  return bout;
}

void CopyIn(std::span<const Real> field3d, const BoutSpace& bout,
            Function<Real>& out)
{
  std::vector<Real> values(bout.offsets.size());
  std::ranges::transform(bout.offsets, values.begin(),
                         [&](LO offset) { return field3d[offset]; });
  Write(out, values);
}

void CopyOut(const Function<Real>& in, const BoutSpace& bout,
             std::span<Real> field3d)
{
  const auto values = in.GetDOFHolderDataHost().GetValues();
  for (std::size_t i = 0; i < bout.offsets.size(); ++i) {
    field3d[bout.offsets[i]] = values(i, 0);
  }
}

GridFile ReadGridArrays(const std::string& path, int nz, int zperiod)
{
  std::ifstream in(path);
  if (!in) {
    throw pcms_error("ReadGridArrays: cannot read " + path);
  }
  std::map<std::string, std::vector<Real>> variables;
  std::string name;
  while (in >> name) {
    if (name.starts_with('#')) {
      std::getline(in, name);
      continue;
    }
    int rank = 0;
    in >> rank;
    std::size_t size = 1;
    for (int r = 0; r < rank; ++r) {
      std::size_t extent = 0;
      in >> extent;
      size *= extent;
    }
    auto& values = variables[name];
    values.resize(size);
    for (auto& v : values) {
      in >> v;
    }
  }
  const auto take = [&](const std::string& variable) {
    const auto it = variables.find(variable);
    if (it == variables.end() || it->second.empty()) {
      throw pcms_error("ReadGridArrays: no " + variable + " in " + path);
    }
    return std::move(it->second);
  };

  GridFile file;
  auto& grid = file.grid;
  grid.nx = static_cast<int>(take("nx")[0]);
  grid.ny = static_cast<int>(take("ny")[0]);
  grid.nz = nz;
  grid.zperiod = zperiod;
  grid.dz = 2 * std::numbers::pi_v<Real> / (zperiod * nz);
  for (const char* variable : {"Rxy", "Zxy", "hthe", "Bpxy", "dx", "dy"}) {
    file.storage.push_back(take(variable));
    if (file.storage.back().size() !=
        static_cast<std::size_t>(grid.nx) * grid.ny) {
      throw pcms_error("ReadGridArrays: " + std::string(variable) +
                       " is not [nx][ny] in " + path);
    }
  }
  const auto view = [&](std::size_t k) {
    return HostView(file.storage[k].data(), grid.nx, grid.ny);
  };
  grid.rxy = view(0);
  grid.zxy = view(1);
  grid.hthe = view(2);
  grid.bpxy = view(3);
  grid.dx = view(4);
  grid.dy = view(5);
  return file;
}

std::shared_ptr<const FunctionSpace> detail::Refine(
  const std::shared_ptr<const FunctionSpace>& space, int factor)
{
  const auto embedded =
    std::dynamic_pointer_cast<const EmbeddedGeometry>(space->GetGeometry());
  if (embedded == nullptr) {
    throw pcms_error("Refine: the geometry of the space is not embedded");
  }
  const auto& system = embedded->GetParameterGeometry()->GetCoordinateSystem();
  const auto holders = Holders(*space->GetLayout());
  UniformGrid<3> grid{};
  for (int d = 0; d < 3; ++d) {
    std::set<Real> nodes;
    for (const auto& holder : holders) {
      nodes.insert(holder[d]);
    }
    const auto axes = system->PeriodicAxes();
    const auto periodic = std::ranges::find(axes, d, &PeriodicAxis::axis);
    const bool seam = periodic != axes.end();
    grid.bot_left[d] = *nodes.begin();
    grid.edge_length[d] =
      seam ? periodic->length : *nodes.rbegin() - *nodes.begin();
    grid.divisions[d] =
      factor * (static_cast<LO>(nodes.size()) - (seam ? 0 : 1));
  }
  const auto fine = uniform_grid::CreateGeometry(grid, system);
  const auto onto_fine =
    [&](const std::shared_ptr<const Function<Real>>& coarse)
    -> std::shared_ptr<const Function<Real>> {
    if (coarse == nullptr) {
      return nullptr;
    }
    const auto cover =
      CreateLagrangeSpace(fine, 1, coarse->GetLayout().GetNumComponents(),
                          {.identify_seams = false});
    auto function =
      std::make_shared<Function<Real>>(cover->CreateFunction<Real>(
        coarse->GetName(), coarse->GetData().GetValueBasis()));
    CreateInterpolator<Real>(coarse->GetSpacePtr(), cover)
      ->Apply(*coarse, *function);
    return function;
  };
  return CreateEmbeddedSpace(
    CreateEmbeddedGeometry(fine, onto_fine(embedded->GetPosition()),
                           {.metric = onto_fine(embedded->GetMetric()),
                            .volume = onto_fine(embedded->GetVolume())}),
    CreateLagrangeSpace(fine, 1, space->GetLayout()->GetNumComponents()));
}

} // namespace pcms::bout
