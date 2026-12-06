#include "pcms/field/embedding.hpp"
#include "pcms/backends/uniform_grid/uniform_grid_geometry.hpp"
#include "pcms/field/described_space.hpp"
#include "pcms/field/detail/description.hpp"
#include "pcms/field/detail/value_transform.hpp"
#include "pcms/localization/candidate_map.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/coordinate_system.hpp"
#include "pcms/utility/detail/memory_spaces.hpp"
#include "pcms/utility/detail/small_matrix.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <mutex>
#include <optional>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace pcms
{

namespace
{

template <typename T>
using DeviceView = Kokkos::View<T, DeviceMemorySpace>;

// The covariant metric g_ab from the values of a given metric,
// [point][a * dim + b] (g^ab, inverted, if `contravariant`), and its volume
// factor sqrt(det g).
template <int Dim>
void GivenMetric(DeviceView<const Real**> values, bool contravariant,
                 DeviceView<Real***> metric, DeviceView<Real*> volume)
{
  detail::ForEach(
    "embedding_given_metric", static_cast<LO>(metric.extent(0)),
    KOKKOS_LAMBDA(const LO p) {
      detail::SquareMatrix<Dim> g;
      for (int a = 0; a < Dim; ++a) {
        for (int b = 0; b < Dim; ++b) {
          g[b][a] = values(p, a * Dim + b);
        }
      }
      if (contravariant) {
        g = detail::Invert<Dim>(g);
      }
      for (int a = 0; a < Dim; ++a) {
        for (int b = 0; b < Dim; ++b) {
          metric(p, a, b) = g[b][a];
        }
      }
      volume(p) = Kokkos::sqrt(detail::Determinant<Dim>(g));
    });
}

// The volume factor of the induced metric g: |det J| times the target's volume
// factor v for a square J, else sqrt(det g) v / sqrt(det G), the ratio
// v / sqrt(det G) taken as 1 where det G = 0.
template <int Dp, int Dt>
void InducedVolume(detail::JacobianView jacobian,
                   DeviceView<const Real***> metric,
                   BoundCoordinateSystem::MetricView g_target,
                   BoundCoordinateSystem::FactorView volume_target,
                   DeviceView<Real*> volume)
{
  const auto n = static_cast<LO>(volume.extent(0));
  if constexpr (Dp == Dt) {
    detail::ForEach(
      "embedding_jacobian_volume", n, KOKKOS_LAMBDA(const LO p) {
        detail::SquareMatrix<Dp> j;
        for (int a = 0; a < Dp; ++a) {
          for (int b = 0; b < Dp; ++b) {
            j[b][a] = jacobian(p, a, b);
          }
        }
        volume(p) = Kokkos::fabs(detail::Determinant<Dp>(j)) * volume_target(p);
      });
  } else {
    detail::ForEach(
      "embedding_induced_volume", n, KOKKOS_LAMBDA(const LO p) {
        detail::SquareMatrix<Dp> g;
        detail::SquareMatrix<Dt> g_t;
        for (int a = 0; a < Dp; ++a) {
          for (int b = 0; b < Dp; ++b) {
            g[b][a] = metric(p, a, b);
          }
        }
        for (int j = 0; j < Dt; ++j) {
          for (int k = 0; k < Dt; ++k) {
            g_t[k][j] = g_target(p, j, k);
          }
        }
        const Real det_t = detail::Determinant<Dt>(g_t);
        volume(p) =
          Kokkos::sqrt(detail::Determinant<Dp>(g)) *
          (det_t > 0 ? volume_target(p) / Kokkos::sqrt(det_t) : Real{1});
      });
  }
}

// The image and Jacobian of the parameter points `xi` under `link`.
std::unique_ptr<BoundCoordinateMap> Image(
  const CoordinateMap& link, Rank2View<const Real, DeviceMemorySpace> xi)
{
  return link.Bind(
    CoordinateView<DeviceMemorySpace>(link.GetSourceCoordinateSystem(), xi));
}

// Newton iterations of one candidate cell, the residual that counts as
// converged (relative to the extent of the image), the fraction of a cell
// extent the image bounding boxes are padded by (the image of a cell bulges
// beyond its sampled points), and the sample lattice per cell axis.
constexpr int MaxNewtonIterations = 30;
constexpr Real ResidualTol = 1e-10;
constexpr Real BoxPadding = 0.1;
constexpr int SamplesPerAxis = 4;

// Starts candidate round `round` at the points that are not found and have
// more ranked candidates: they become active at the center of the candidate
// cell.
// @return the number of active points
template <unsigned Dim>
LO StartRound(int round, UniformGrid<Dim> grid,
              detail::CandidateBins candidates, DeviceView<const LO*> ranked,
              DeviceView<const LO*> cells, DeviceView<const bool*> found,
              DeviceView<bool*> active, DeviceView<bool*> converged,
              DeviceView<LO*> cell, DeviceView<Real**> xi)
{
  LO started = 0;
  Kokkos::parallel_reduce(
    "embedded_start_round",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(
      0, static_cast<LO>(found.extent(0))),
    KOKKOS_LAMBDA(const LO p, LO& count) {
      const LO begin = candidates.row_map(p);
      active(p) = !found(p) && ranked(p) > round;
      converged(p) = false;
      if (active(p)) {
        cell(p) = cells(candidates.entries(begin + round));
        const auto box = grid.GetCellBBOX(cell(p));
        for (unsigned d = 0; d < Dim; ++d) {
          xi(p, d) = box.center[d];
        }
        ++count;
      }
    },
    started);
  return started;
}

// The active points that have not converged, in `stepping`.
// @return their number
LO Stepping(DeviceView<const bool*> active, DeviceView<const bool*> converged,
            DeviceView<LO*> stepping)
{
  LO count = 0;
  Kokkos::parallel_scan(
    "embedded_stepping",
    Kokkos::RangePolicy<DeviceMemorySpace::execution_space>(
      0, static_cast<LO>(active.extent(0))),
    KOKKOS_LAMBDA(const LO p, LO& offset, const bool last) {
      if (active(p) && !converged(p)) {
        if (last) {
          stepping(offset) = p;
        }
        ++offset;
      }
    },
    count);
  return count;
}

// One Gauss-Newton step of the points `at`, whose images are `mapped` with
// Jacobian `jacobian`: the residual r = target - x(xi), modulo the `period` of
// each axis that has one, is reduced by the step solving
// (J^T J) delta = J^T r, which is Newton's for a square J. The step is
// regularized where J is singular (a pole of the map): J^T J + eps I.
template <unsigned Dim>
void NewtonStep(UniformGrid<Dim> grid, Kokkos::Array<Real, 3> period,
                Real residual_tolerance, bool update,
                DeviceView<const Real**> target, DeviceView<const LO*> at,
                DeviceView<const Real**> mapped,
                View<3, const Real, DeviceMemorySpace> jacobian,
                DeviceView<bool*> converged, DeviceView<const LO*> cell,
                DeviceView<Real**> xi)
{
  const int dt = static_cast<int>(target.extent(1));
  detail::ForEach(
    "embedded_newton_step", static_cast<LO>(at.extent(0)),
    KOKKOS_LAMBDA(const LO i) {
      const LO p = at(i);
      Real r[3] = {};
      Real norm2 = 0;
      for (int j = 0; j < dt; ++j) {
        r[j] = target(p, j) - mapped(i, j);
        if (period[j] > 0) {
          r[j] -= period[j] * Kokkos::round(r[j] / period[j]);
        }
        norm2 += r[j] * r[j];
      }
      // a point within the tolerance still takes this step, which puts it
      // within roundoff of the solution (Newton converges quadratically):
      // otherwise a point on the face of a cell can be rejected by its cell
      const bool close = Kokkos::sqrt(norm2) <= residual_tolerance;
      if (!update) {
        converged(p) = close;
        return;
      }
      constexpr int D = Dim;
      detail::SquareMatrix<D> m = {};
      Kokkos::Array<Real, D> b = {};
      Real trace = 0;
      for (int a = 0; a < D; ++a) {
        for (int c = 0; c < D; ++c) {
          for (int j = 0; j < dt; ++j) {
            m[c][a] += jacobian(i, j, a) * jacobian(i, j, c);
          }
        }
        for (int j = 0; j < dt; ++j) {
          b[a] += jacobian(i, j, a) * r[j];
        }
        trace += m[a][a];
      }
      const Real scale = trace / D;
      Real reference = 1;
      for (int a = 0; a < D; ++a) {
        reference *= scale;
      }
      auto regular = m;
      if (detail::Determinant<D>(m) <= 1e-12 * reference) {
        for (int a = 0; a < D; ++a) {
          regular[a][a] += 1e-6 * scale + 1e-300;
        }
      }
      b = detail::Solve<D>(regular, b);
      const auto box = grid.GetCellBBOX(cell(p));
      for (unsigned d = 0; d < Dim; ++d) {
        // within a cell of the candidate and the closed grid: the position is
        // extrapolated outside the grid
        const Real lo =
          Kokkos::fmax(box.center[d] - 2 * box.half_width[d], grid.bot_left[d]);
        const Real hi = Kokkos::fmin(box.center[d] + 2 * box.half_width[d],
                                     grid.bot_left[d] + grid.edge_length[d]);
        xi(p, d) = Kokkos::clamp(xi(p, d) + b[d], lo, hi);
      }
      converged(p) = close;
    });
}

// A converged point whose parameter coordinates are in its candidate cell,
// up to the slack, is found there, clamped into the cell.
template <unsigned Dim>
void AcceptRound(UniformGrid<Dim> grid, Real slack,
                 DeviceView<const bool*> active,
                 DeviceView<const bool*> converged, DeviceView<const LO*> cell,
                 DeviceView<Real**> xi, DeviceView<bool*> found)
{
  detail::ForEach(
    "embedded_accept_round", static_cast<LO>(active.extent(0)),
    KOKKOS_LAMBDA(const LO p) {
      if (!active(p) || !converged(p)) {
        return;
      }
      const auto box = grid.GetCellBBOX(cell(p));
      bool inside = true;
      for (unsigned d = 0; d < Dim; ++d) {
        inside = inside && Kokkos::fabs(xi(p, d) - box.center[d]) <=
                             box.half_width[d] * (1 + slack);
      }
      if (inside) {
        for (unsigned d = 0; d < Dim; ++d) {
          xi(p, d) = Kokkos::clamp(xi(p, d), box.center[d] - box.half_width[d],
                                   box.center[d] + box.half_width[d]);
        }
      }
      found(p) = inside;
    });
}

using Box = std::array<Real, 3>;

// The position at the parameter points `xi`, without its Jacobian.
DeviceView<Real**> Positions(const Function<Real>& position,
                             Rank2View<const Real, DeviceMemorySpace> xi)
{
  const FunctionSpace& space = position.GetSpace();
  const auto bound = space.GetGeometry()->Bind(
    CoordinateView<DeviceMemorySpace>(space.GetCoordinateSystem(), xi));
  DeviceView<Real**> mapped(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "embedded_positions"),
    xi.extent(0), position.GetLayout().GetNumComponents());
  space.CreatePointEvaluator<Real>(bound)->Evaluate(
    position, ValueView<Real, DeviceMemorySpace>(
                position.GetData().GetValueBasis(), MakeRank2View(mapped)));
  return mapped;
}

// The bounding boxes [lo, hi] of the images of the cells under the position:
// of a lattice of sample points of each cell, evaluated in batches of at most
// detail::EmbeddingSampleBatch samples.
template <unsigned Dim>
void SampleCellImages(const Function<Real>& position,
                      const UniformGrid<Dim>& grid, std::vector<Box>& lo,
                      std::vector<Box>& hi)
{
  const auto dt = static_cast<int>(position.GetLayout().GetNumComponents());
  const LO num_cells = grid.GetNumCells();
  std::size_t per_cell = 1;
  for (unsigned d = 0; d < Dim; ++d) {
    per_cell *= SamplesPerAxis + 1;
  }
  const auto batch = static_cast<LO>(
    std::max<std::size_t>(1, detail::EmbeddingSampleBatch / per_cell));
  Box empty_lo;
  Box empty_hi;
  empty_lo.fill(std::numeric_limits<Real>::max());
  empty_hi.fill(std::numeric_limits<Real>::lowest());
  lo.assign(num_cells, empty_lo);
  hi.assign(num_cells, empty_hi);
  for (LO first = 0; first < num_cells; first += batch) {
    const LO count = std::min(batch, num_cells - first);
    DeviceView<Real**> device(
      Kokkos::view_alloc(Kokkos::WithoutInitializing, "embedded_samples"),
      count * per_cell, Dim);
    const auto samples = Kokkos::create_mirror_view(device);
    for (LO c = 0; c < count; ++c) {
      const auto box = grid.GetCellBBOX(first + c);
      for (std::size_t q = 0; q < per_cell; ++q) {
        std::size_t digits = q;
        for (unsigned d = 0; d < Dim; ++d) {
          const auto digit = static_cast<Real>(digits % (SamplesPerAxis + 1));
          digits /= SamplesPerAxis + 1;
          samples(c * per_cell + q, d) =
            box.center[d] +
            (2 * digit / SamplesPerAxis - 1) * box.half_width[d];
        }
      }
    }
    Kokkos::deep_copy(device, samples);
    const auto images = Kokkos::create_mirror_view_and_copy(
      HostMemorySpace(), Positions(position, MakeConstRank2View(device)));
    for (LO c = 0; c < count; ++c) {
      for (std::size_t q = 0; q < per_cell; ++q) {
        for (int j = 0; j < dt; ++j) {
          const Real x = images(c * per_cell + q, j);
          lo[first + c][j] = std::min(lo[first + c][j], x);
          hi[first + c][j] = std::max(hi[first + c][j], x);
        }
      }
    }
  }
}

} // namespace

// The search of an embedded geometry: the cell images, split into the
// domain [start, start + period] along the periodic axes, binned, and the cell
// of each binned box.
struct detail::EmbeddedSearch
{
  std::variant<CandidateMap<2>, CandidateMap<3>> map;
  Kokkos::View<const Real**, DeviceMemorySpace> lo; // [box][dimension]
  Kokkos::View<const Real**, DeviceMemorySpace> hi;
  Kokkos::View<const LO*, DeviceMemorySpace> cells;
  Kokkos::Array<Real, 3> period = {};
  Kokkos::Array<Real, 3> start = {};
  Real residual_tolerance = 0;
  Real tolerance = 0;
};

namespace
{

// The candidate map of the boxes [lo, hi], on `count` bins per axis over
// them, or over [start, start + period] along an axis with a period.
template <int N>
CandidateMap<N> CreateBoxMap(const std::vector<Box>& lo,
                             const std::vector<Box>& hi, LO count,
                             const detail::EmbeddedSearch& search)
{
  Kokkos::View<AABBox<N>*> boxes("embedded_boxes", lo.size());
  const auto host = Kokkos::create_mirror_view(boxes);
  Box grid_lo;
  Box grid_hi;
  grid_lo.fill(std::numeric_limits<Real>::max());
  grid_hi.fill(std::numeric_limits<Real>::lowest());
  for (std::size_t c = 0; c < lo.size(); ++c) {
    for (int j = 0; j < N; ++j) {
      host(c).center[j] = (lo[c][j] + hi[c][j]) / 2;
      host(c).half_width[j] = (hi[c][j] - lo[c][j]) / 2;
      grid_lo[j] = std::min(grid_lo[j], lo[c][j]);
      grid_hi[j] = std::max(grid_hi[j], hi[c][j]);
    }
  }
  Kokkos::deep_copy(boxes, host);
  UniformGrid<N> grid{};
  for (int j = 0; j < N; ++j) {
    const bool periodic = search.period[j] > 0;
    grid.bot_left[j] = periodic ? search.start[j] : grid_lo[j];
    grid.edge_length[j] =
      periodic ? search.period[j] : std::max(grid_hi[j] - grid_lo[j], 1e-300);
    grid.divisions[j] = count;
  }
  return CreateCandidateMap(Kokkos::View<const AABBox<N>*>(boxes), grid);
}

// The minimum of the images of the vertices of `grid` under the link along
// each periodic axis of its target system.
template <unsigned Dim>
std::array<Real, 3> ImageStart(const UniformGrid<Dim>& grid,
                               const CoordinateMap& link)
{
  std::array<Real, 3> start{};
  const auto& axes = link.GetTargetCoordinateSystem()->PeriodicAxes();
  if (axes.empty()) {
    return start;
  }
  LO n = 1;
  for (unsigned d = 0; d < Dim; ++d) {
    n *= grid.divisions[d] + 1;
  }
  DeviceView<Real**> device("embedded_vertices", n, Dim);
  const auto vertices = Kokkos::create_mirror_view(device);
  for (LO v = 0; v < n; ++v) {
    LO rest = v;
    for (unsigned d = 0; d < Dim; ++d) {
      const LO i = rest % (grid.divisions[d] + 1);
      rest /= grid.divisions[d] + 1;
      vertices(v, d) =
        grid.bot_left[d] + grid.edge_length[d] * i / grid.divisions[d];
    }
  }
  Kokkos::deep_copy(device, vertices);
  const auto images = Kokkos::create_mirror_view_and_copy(
    HostMemorySpace(),
    detail::Mapped(*Image(link, MakeConstRank2View(device))));
  for (const auto& id : axes) {
    start[id.axis] = std::numeric_limits<Real>::max();
    for (LO v = 0; v < n; ++v) {
      start[id.axis] = std::min(start[id.axis], images(v, id.axis));
    }
  }
  return start;
}

// The search over the cells of `grid`: the bounding boxes of their images
// under the link, padded, split into [start, start + period] along the
// periodic axes of the link's target system.
template <unsigned Dim>
std::unique_ptr<const detail::EmbeddedSearch> CreateSearch(
  const UniformGrid<Dim>& grid, const CoordinateMap& link,
  const Function<Real>& position, const SearchOptions& options,
  const std::array<Real, 3>& start)
{
  const auto& system = link.GetTargetCoordinateSystem();
  const int dt = system->Dimension();
  const LO num_cells = grid.GetNumCells();
  std::vector<Box> lo;
  std::vector<Box> hi;
  SampleCellImages<Dim>(position, grid, lo, hi);
  Box image_lo;
  Box image_hi;
  image_lo.fill(std::numeric_limits<Real>::max());
  image_hi.fill(std::numeric_limits<Real>::lowest());
  for (LO c = 0; c < num_cells; ++c) {
    for (int j = 0; j < dt; ++j) {
      image_lo[j] = std::min(image_lo[j], lo[c][j]);
      image_hi[j] = std::max(image_hi[j], hi[c][j]);
    }
  }
  Real extent2 = 0;
  for (int j = 0; j < dt; ++j) {
    extent2 += (image_hi[j] - image_lo[j]) * (image_hi[j] - image_lo[j]);
  }
  const Real extent = std::sqrt(extent2);
  auto search = std::make_unique<detail::EmbeddedSearch>();
  search->residual_tolerance = ResidualTol * extent;
  search->tolerance = options.tolerance;
  for (const auto& id : system->PeriodicAxes()) {
    search->period[id.axis] = id.length;
    search->start[id.axis] = start[id.axis];
  }
  // pad: the image of a cell bulges beyond its samples
  for (LO c = 0; c < num_cells; ++c) {
    for (int j = 0; j < dt; ++j) {
      const Real pad = BoxPadding * (hi[c][j] - lo[c][j]) + 1e-9 * extent;
      lo[c][j] -= pad;
      hi[c][j] += pad;
    }
  }
  // each box as its pieces in [start, start + period] along each periodic
  // axis: one, two across the end, or the whole period
  std::vector<Box> piece_lo;
  std::vector<Box> piece_hi;
  std::vector<LO> cells;
  for (LO c = 0; c < num_cells; ++c) {
    std::vector<std::pair<Box, Box>> pieces{{lo[c], hi[c]}};
    for (int j = 0; j < dt; ++j) {
      const Real length = search->period[j];
      if (length <= 0) {
        continue;
      }
      const Real start = search->start[j];
      std::vector<std::pair<Box, Box>> split;
      for (auto [a, b] : pieces) {
        if (b[j] - a[j] >= length) {
          a[j] = start;
          b[j] = start + length;
          split.emplace_back(a, b);
          continue;
        }
        const Real shift = std::floor((a[j] - start) / length) * length;
        a[j] -= shift;
        b[j] -= shift;
        if (b[j] <= start + length) {
          split.emplace_back(a, b);
          continue;
        }
        auto upper = b;
        upper[j] = start + length;
        split.emplace_back(a, upper);
        auto lower = a;
        lower[j] = start;
        b[j] -= length;
        split.emplace_back(lower, b);
      }
      pieces = std::move(split);
    }
    for (const auto& [a, b] : pieces) {
      piece_lo.push_back(a);
      piece_hi.push_back(b);
      cells.push_back(c);
    }
  }
  Kokkos::View<LO*, DeviceMemorySpace> device_cells("embedded_cells",
                                                    cells.size());
  Kokkos::deep_copy(device_cells, Kokkos::View<const LO*, HostMemorySpace>(
                                    cells.data(), cells.size()));
  search->cells = device_cells;
  Kokkos::View<Real**, DeviceMemorySpace> box_lo("embedded_box_lo",
                                                 piece_lo.size(), dt);
  Kokkos::View<Real**, DeviceMemorySpace> box_hi("embedded_box_hi",
                                                 piece_lo.size(), dt);
  const auto host_lo = Kokkos::create_mirror_view(box_lo);
  const auto host_hi = Kokkos::create_mirror_view(box_hi);
  for (std::size_t b = 0; b < piece_lo.size(); ++b) {
    for (int j = 0; j < dt; ++j) {
      host_lo(b, j) = piece_lo[b][j];
      host_hi(b, j) = piece_hi[b][j];
    }
  }
  Kokkos::deep_copy(box_lo, host_lo);
  Kokkos::deep_copy(box_hi, host_hi);
  search->lo = box_lo;
  search->hi = box_hi;
  const LO count =
    options.divisions > 0
      ? options.divisions
      : std::max(1, static_cast<int>(std::ceil(std::pow(num_cells, 1.0 / dt))));
  if (dt == 2) {
    search->map = CreateBoxMap<2>(piece_lo, piece_hi, count, *search);
  } else {
    search->map = CreateBoxMap<3>(piece_lo, piece_hi, count, *search);
  }
  return search;
}

// Keeps, at the front of the row of each point, its candidates whose box
// contains it, the nearest box center (in box half widths) first.
// @return the number of kept candidates of each point
DeviceView<LO*> RankCandidates(const detail::EmbeddedSearch& search,
                               DeviceView<const Real**> points,
                               const detail::CandidateBins& candidates)
{
  const auto n = static_cast<LO>(points.extent(0));
  const int dt = static_cast<int>(points.extent(1));
  const auto lo = search.lo;
  const auto hi = search.hi;
  const auto row_map = candidates.row_map;
  const auto entries = candidates.entries;
  DeviceView<LO*> ranked("embedded_ranked", n);
  detail::ForEach(
    "embedded_rank_candidates", n, KOKKOS_LAMBDA(const LO p) {
      const auto distance = [&](LO b) {
        Real d = 0;
        for (int j = 0; j < dt; ++j) {
          const Real half = (hi(b, j) - lo(b, j)) / 2;
          const Real r = (points(p, j) - lo(b, j) - half) / (half + 1e-300);
          d += r * r;
        }
        return d;
      };
      const LO begin = row_map(p);
      LO kept = begin;
      for (LO e = begin; e < row_map(p + 1); ++e) {
        const LO b = entries(e);
        bool inside = true;
        for (int j = 0; j < dt; ++j) {
          inside =
            inside && lo(b, j) <= points(p, j) && points(p, j) <= hi(b, j);
        }
        if (!inside) {
          continue;
        }
        const Real d = distance(b);
        LO k = kept++;
        for (; k > begin && distance(entries(k - 1)) > d; --k) {
          entries(k) = entries(k - 1);
        }
        entries(k) = b;
      }
      ranked(p) = kept - begin;
    });
  return ranked;
}

struct Located
{
  DeviceView<Real**> xi;     // [point][parameter dimension]
  DeviceView<bool*> found;   // [point]
  DeviceView<Real**> points; // the points, reduced into the domain
};

// The parameter coordinates of `points`, reduced into the domain: the
// candidate cells whose box contains the point are tried in turn, the nearest
// first, by Gauss-Newton from the cell center, iterating only the points not
// yet converged; points without a converged candidate stay at the grid's
// lower corner or their last iterate.
template <unsigned Dim>
Located Search(const detail::EmbeddedSearch& search,
               const UniformGrid<Dim>& grid, const CoordinateMap& link,
               Rank2View<const Real, DeviceMemorySpace> points)
{
  const auto n = points.extent(0);
  DeviceView<Real**> copy("embedded_points", n, points.extent(1));
  detail::ForEach(
    "embedded_copy", static_cast<LO>(n), KOKKOS_LAMBDA(const LO p) {
      for (std::size_t d = 0; d < copy.extent(1); ++d) {
        copy(p, d) = points(p, d);
      }
    });
  for (int axis = 0; axis < static_cast<int>(copy.extent(1)); ++axis) {
    if (search.period[axis] > 0) {
      detail::ReduceAxis(MakeRank2View(copy), axis, search.start[axis],
                         search.period[axis]);
    }
  }
  const auto candidates = std::visit(
    [&](const auto& map) { return map.GetCandidates(copy); }, search.map);
  const auto ranked = RankCandidates(search, copy, candidates);
  DeviceView<LO*> cell("embedded_cell", n);
  DeviceView<bool*> active("embedded_active", n);
  DeviceView<bool*> converged("embedded_converged", n);
  Located located{DeviceView<Real**>("embedded_xi", n, Dim),
                  DeviceView<bool*>("embedded_found", n), copy};
  const auto xi = located.xi;
  detail::ForEach(
    "embedded_start", static_cast<LO>(n), KOKKOS_LAMBDA(const LO p) {
      for (unsigned d = 0; d < Dim; ++d) {
        xi(p, d) = grid.bot_left[d];
      }
    });
  DeviceView<LO*> stepping("embedded_stepping", n);
  for (int round = 0;
       StartRound<Dim>(round, grid, candidates, ranked, search.cells,
                       located.found, active, converged, cell, xi) > 0;
       ++round) {
    for (int iteration = 0; iteration <= MaxNewtonIterations; ++iteration) {
      const LO m = Stepping(active, converged, stepping);
      if (m == 0) {
        break;
      }
      const auto at = Kokkos::subview(stepping, Kokkos::make_pair(LO{0}, m));
      DeviceView<Real**> xi_at(
        Kokkos::view_alloc(Kokkos::WithoutInitializing, "embedded_xi_at"), m,
        Dim);
      detail::ForEach(
        "embedded_gather", m, KOKKOS_LAMBDA(const LO i) {
          for (unsigned d = 0; d < Dim; ++d) {
            xi_at(i, d) = xi(at(i), d);
          }
        });
      const auto e = Image(link, MakeConstRank2View(xi_at));
      NewtonStep<Dim>(grid, search.period, search.residual_tolerance,
                      iteration < MaxNewtonIterations, copy, at,
                      detail::Mapped(*e), detail::Jacobian(*e), converged, cell,
                      xi);
    }
    AcceptRound<Dim>(grid, search.tolerance, active, converged, cell,
                     located.xi, located.found);
  }
  return located;
}

class EmbeddedEvaluatorFactory final : public PointEvaluatorFactory
{
public:
  EmbeddedEvaluatorFactory(std::shared_ptr<const EmbeddedGeometry> embedded,
                           std::shared_ptr<const FunctionSpace> space)
    : embedded_(std::move(embedded)), space_(std::move(space))
  {
  }

  [[nodiscard]] std::shared_ptr<const Geometry> GetGeometry()
    const noexcept override
  {
    return embedded_;
  }
  [[nodiscard]] bool Supports(DifferentialOperator op) const noexcept override
  {
    return op == DifferentialOperator::Value;
  }
  [[nodiscard]] bool HasNodalDOFs() const noexcept override
  {
    return space_->HasNodalDOFs();
  }
  [[nodiscard]] int ReproducedPolynomialDegree() const noexcept override
  {
    return space_->ReproducedPolynomialDegree();
  }

protected:
  // the space's evaluator at the parameters of the points
  PointEvaluatorVariant CreatePointEvaluatorImpl(
    Type value_type, std::shared_ptr<const BoundPoints> bound,
    DifferentialOperator /*op*/) const override
  {
    if (value_type != Type::Real) {
      throw pcms_error("CreatePointEvaluator: an embedded space evaluates "
                       "Real fields");
    }
    return space_->CreatePointEvaluator<Real>(std::move(bound));
  }

private:
  std::shared_ptr<const EmbeddedGeometry> embedded_;
  std::shared_ptr<const FunctionSpace> space_;
};

/// found(p) &= above(p)
void AndFound(Kokkos::View<bool*, DeviceMemorySpace> found,
              Kokkos::View<const bool*, DeviceMemorySpace> above)
{
  detail::ForEach(
    "embedded_found", static_cast<LO>(found.extent(0)),
    KOKKOS_LAMBDA(const LO p) { found(p) = found(p) && above(p); });
}

struct EmbeddedGeometryArguments
{
  std::shared_ptr<const Geometry> parameter;
  std::shared_ptr<const Function<Real>> position;
  std::shared_ptr<const Function<Real>> metric;
  std::shared_ptr<const Function<Real>> volume;
};

template <typename V>
void Fields(V& v, EmbeddedGeometryArguments& a)
{
  v("parameter", a.parameter);
  v("position", a.position);
  v("metric", a.metric);
  v("volume", a.volume);
}

struct EmbeddedSpaceArguments
{
  std::shared_ptr<const Geometry> geometry;
  std::shared_ptr<const FunctionSpace> space;
};

template <typename V>
void Fields(V& v, EmbeddedSpaceArguments& a)
{
  v("geometry", a.geometry);
  v("space", a.space);
}

std::shared_ptr<const Geometry> CreateEmbeddedGeometryKind(
  detail::DescriptionReader& reader)
{
  EmbeddedGeometryArguments a;
  Fields(reader, a);
  return CreateEmbeddedGeometry(
    std::move(a.parameter), std::move(a.position),
    {.metric = std::move(a.metric), .volume = std::move(a.volume)});
}

std::shared_ptr<const FunctionSpace> CreateEmbeddedSpaceKind(
  detail::DescriptionReader& reader)
{
  EmbeddedSpaceArguments a;
  Fields(reader, a);
  return CreateEmbeddedSpace(
    std::dynamic_pointer_cast<const EmbeddedGeometry>(a.geometry),
    std::move(a.space));
}

} // namespace

EmbeddedGeometry::EmbeddedGeometry(
  std::shared_ptr<const Geometry> parameter,
  std::shared_ptr<const Function<Real>> position,
  std::shared_ptr<const CoordinateMap> link, EmbeddingOptions options,
  std::array<Real, 3> domain_start)
  : parameter_(std::move(parameter)),
    position_(std::move(position)),
    link_(std::move(link)),
    metric_(std::move(options.metric)),
    volume_(std::move(options.volume)),
    search_options_(options.search),
    domain_start_(domain_start)
{
}

const detail::EmbeddedSearch& EmbeddedGeometry::Search() const
{
  std::call_once(search_once_, [this] {
    search_ = uniform_grid::VisitUniformGrid(
      parameter_,
      [&]<unsigned Dim>(
        const std::shared_ptr<const uniform_grid::UniformGridGeometry<Dim>>&
          grid) -> std::unique_ptr<const detail::EmbeddedSearch> {
        if constexpr (Dim == 1) {
          return nullptr;
        } else {
          return CreateSearch<Dim>(grid->GetGrid(), *link_, *position_,
                                   search_options_, domain_start_);
        }
      });
  });
  return *search_;
}

EmbeddedGeometry::~EmbeddedGeometry() noexcept = default;

std::shared_ptr<BoundPoints> EmbeddedGeometry::BindImpl(
  const BindRequest& request) const
{
  BindRequest inner{request.query_coords, request.policy, {},
                    request.levels,       request.found,  request.previous};
  Kokkos::View<const Real**, DeviceMemorySpace> points;
  Located located;
  if (!detail::SameCoordinateSystem(request.query_coords.GetCoordinateSystem(),
                                    link_->GetSourceCoordinateSystem())) {
    located = uniform_grid::VisitUniformGrid(
      parameter_,
      [&]<unsigned Dim>(
        const std::shared_ptr<const uniform_grid::UniformGridGeometry<Dim>>&
          grid) {
        if constexpr (Dim == 1) {
          return Located{};
        } else {
          return pcms::Search<Dim>(Search(), grid->GetGrid(), *link_,
                                   request.query_coords.GetValues());
        }
      });
    inner.query_coords = CoordinateView<DeviceMemorySpace>(
      parameter_->GetCoordinateSystem(), MakeConstRank2View(located.xi));
    points = located.points;
    if (request.found.extent(0) > 0) {
      AndFound(located.found, request.found);
    }
    inner.found = located.found;
  }
  const auto image = link_->Bind(inner.query_coords);
  const auto [jacobian, inverse] = detail::Jacobians(*image);
  inner.levels.push_back(
    {shared_from_this(), inverse, jacobian,
     points.extent(1) != 0 ? points : detail::Mapped(*image)});
  return Forward(*parameter_, std::move(inner));
}

// the given metric or the pullback J^T G J of the position's metric G, and
// the given volume factor or that of the metric
std::unique_ptr<BoundCoordinateSystem> EmbeddedGeometry::ParameterMetric(
  const BoundPoints& bound) const
{
  const auto& levels = detail::Levels(bound);
  const auto level = std::ranges::find_if(
    levels, [&](const auto& l) { return l.geometry.get() == this; });
  if (level == levels.end()) {
    return nullptr;
  }
  const auto at = bound.shared_from_this();
  const auto& j = level->jacobian_inverse;
  const detail::JacobianView jacobian(View<3, const Real, DeviceMemorySpace>(
    j.data(), j.extent(0), j.extent(1), j.extent(2)));
  const auto n = static_cast<std::size_t>(bound.NumPoints());
  const auto& parameter = parameter_;
  const int dp = parameter->GetCoordinateSystem()->Dimension();
  const int dt = GetCoordinateSystem()->Dimension();
  const auto& given_metric = metric_;
  const auto& given_volume = volume_;
  DeviceView<Real***> metric;
  DeviceView<Real*> volume("parameter_volume_factor", n);
  if (given_metric != nullptr) {
    metric = DeviceView<Real***>("parameter_metric", n, dp, dp);
    const ValueBasis& basis = given_metric->GetData().GetValueBasis();
    DeviceView<Real**> values("given_metric", n,
                              static_cast<std::size_t>(dp) * dp);
    given_metric->GetSpace().CreatePointEvaluator<Real>(at)->EvaluateInBasis(
      *given_metric,
      ValueView<Real, DeviceMemorySpace>(basis, MakeRank2View(values)));
    detail::VisitDimension(dp, [&](auto d) {
      GivenMetric<decltype(d)::value>(
        values, basis.variance[0] == Variance::Contravariant, metric, volume);
    });
  } else {
    const auto target =
      GetCoordinateSystem()->Bind(MakeConstRank2View(level->points));
    metric = detail::PullbackMetric(jacobian, target->Metric());
    if (given_volume == nullptr) {
      detail::VisitDimension(dp, [&](auto d) {
        detail::VisitDimension(dt, [&](auto t) {
          InducedVolume<decltype(d)::value, decltype(t)::value>(
            jacobian, metric, target->Metric(), target->VolumeFactor(), volume);
        });
      });
    }
    Kokkos::fence("embedding_induced_metric");
  }
  if (given_volume != nullptr) {
    given_volume->GetSpace().CreatePointEvaluator<Real>(at)->EvaluateInBasis(
      *given_volume,
      ValueView<Real, DeviceMemorySpace>(
        given_volume->GetData().GetValueBasis(),
        Rank2View<Real, DeviceMemorySpace>(volume.data(), n, 1)));
  }
  Kokkos::fence("embedding_metric");
  return std::make_unique<BoundCoordinateSystem>(static_cast<LO>(n), metric,
                                                 volume);
}

Quadrature EmbeddedGeometry::CreateQuadrature(
  const detail::QuadratureRule& rule) const
{
  return MapQuadrature(shared_from_this(),
                       detail::CreateQuadrature(*parameter_, rule));
}

detail::DescriptionKind EmbeddedGeometry::DescribedKind() const
{
  return {"embedded", 1};
}

void EmbeddedGeometry::Describe(detail::DescriptionWriter& writer) const
{
  EmbeddedGeometryArguments a{parameter_, position_, metric_, volume_};
  Fields(writer, a);
}

std::shared_ptr<const EmbeddedGeometry> CreateEmbeddedGeometry(
  std::shared_ptr<const Geometry> parameter_geometry,
  std::shared_ptr<const Function<Real>> position, EmbeddingOptions options)
{
  const std::string caller = "CreateEmbeddedGeometry";
  auto link = CreateCoordinateMap(position);
  if (parameter_geometry == nullptr ||
      position->GetSpace().GetGeometry() != parameter_geometry) {
    throw pcms_error(caller + ": the position must be a Function on the "
                              "parameter geometry");
  }
  const auto& parameter_system = parameter_geometry->GetCoordinateSystem();
  const auto& system = position->GetData().GetValueBasis().system;
  if (const auto& metric = options.metric) {
    const ValueBasis& basis = metric->GetData().GetValueBasis();
    if (metric->GetSpace().GetGeometry() != parameter_geometry ||
        basis.Rank() != 2 ||
        !detail::SameCoordinateSystem(basis.system, parameter_system) ||
        basis.variance[0] != basis.variance[1]) {
      throw pcms_error(caller + ": the metric must be a Function on the "
                                "parameter geometry of rank 2 in the parameter "
                                "system, with both indices covariant (g_ij) or "
                                "both contravariant (g^ij)");
    }
  }
  if (const auto& volume = options.volume) {
    const ValueBasis& basis = volume->GetData().GetValueBasis();
    if (volume->GetSpace().GetGeometry() != parameter_geometry ||
        basis.kind != ValueKind::Tensor || basis.Rank() != 0) {
      throw pcms_error(caller + ": the volume factor must be a scalar Function "
                                "on the parameter geometry");
    }
  }
  if (detail::SameCoordinateSystem(parameter_system, system)) {
    throw pcms_error(caller + ": the parameter geometry's coordinate system "
                              "must differ from the coordinate system of the "
                              "position (give the parameter geometry a "
                              "parameter system)");
  }
  if (system->Dimension() < parameter_system->Dimension() ||
      system->Dimension() > 3) {
    throw pcms_error(caller + ": the position's coordinate system must have "
                              "at least the parameter dimension and at most 3");
  }
  if (options.metric == nullptr && !system->HasMetric()) {
    throw pcms_error(caller + ": the position's coordinate system has no "
                              "metric; give one");
  }
  if (parameter_system->HasMetric() &&
      !detail::IsCartesian(*parameter_system)) {
    throw pcms_error(caller + ": the parameter geometry's coordinate system "
                              "must have no metric or the identity one "
                              "(Cartesian)");
  }
  auto start = uniform_grid::VisitUniformGrid(
    parameter_geometry,
    [&]<unsigned Dim>(
      const std::shared_ptr<const uniform_grid::UniformGridGeometry<Dim>>& grid)
      -> std::optional<std::array<Real, 3>> {
      if constexpr (Dim == 1) {
        return std::nullopt;
      } else {
        return ImageStart<Dim>(grid->GetGrid(), *link);
      }
    });
  if (!start) {
    throw pcms_error(caller + ": only 2D and 3D uniform-grid parameter "
                              "geometries are supported");
  }
  return std::shared_ptr<const EmbeddedGeometry>(
    new EmbeddedGeometry(std::move(parameter_geometry), std::move(position),
                         std::move(link), std::move(options), *start));
}

std::shared_ptr<const FunctionSpace> CreateEmbeddedSpace(
  std::shared_ptr<const EmbeddedGeometry> embedded,
  std::shared_ptr<const FunctionSpace> space)
{
  if (space == nullptr || embedded == nullptr ||
      embedded->GetParameterGeometry() != space->GetGeometry()) {
    throw pcms_error("CreateEmbeddedSpace: the geometry must be an embedded "
                     "geometry of the space's geometry");
  }
  auto layout = space->GetLayout();
  auto evaluator = std::make_shared<EmbeddedEvaluatorFactory>(embedded, space);
  return std::make_shared<detail::DescribedSpace<EmbeddedSpaceArguments>>(
    detail::DescriptionKind{"embedded", 1},
    EmbeddedSpaceArguments{embedded, space}, std::move(layout),
    std::move(evaluator), std::move(embedded),
    [space](const std::shared_ptr<const Geometry>& geometry) {
      return MapQuadrature(geometry, space->GetQuadrature());
    });
}

} // namespace pcms

void pcms::detail::RegisterEmbeddingKinds()
{
  RegisterKind<Geometry>({"embedded", 1}, CreateEmbeddedGeometryKind);
  RegisterKind<FunctionSpace>({"embedded", 1}, CreateEmbeddedSpaceKind);
}
