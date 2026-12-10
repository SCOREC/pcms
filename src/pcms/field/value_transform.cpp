#include "pcms/field/detail/value_transform.hpp"
#include "pcms/field/units.hpp"
#include "pcms/geometry/bound_points.hpp"
#include "pcms/geometry/geometry.hpp"
#include "pcms/utility/assert.hpp"
#include "pcms/utility/detail/memory_spaces.hpp"
#include "pcms/utility/detail/profile.hpp"
#include "pcms/utility/detail/small_matrix.hpp"
#include <cstdint>
#include <optional>
#include <vector>
#include <string>

namespace pcms::detail
{

namespace
{

std::string Kind(const CoordinateSystem& system)
{
  return "'" + std::string(system.Kind()) + "'";
}

// throws unless the metric of `system` is known at the points: its own, or
// for the query system the one the map pulls back from the located system
void RequireMetric(const char* what, const CoordinateSystem& system,
                   bool query_side, const CoordinateSystem& located,
                   const CoordinateSystem* query)
{
  if (query_side
        ? located.HasMetric()
        : system.HasMetric() || (query != nullptr && query->HasMetric())) {
    return;
  }
  throw pcms_error(std::string("ConvertValues: ") + what + " in " +
                   Kind(system) +
                   (query_side ? " convert by the metric the map pulls back "
                                 "from " +
                                   Kind(located) + ", which has none"
                               : " convert by its metric, which it does not "
                                 "have"));
}

} // namespace

ValueConversion PlanConversion(const ValueBasis& in, const ValueBasis& out,
                               const CoordinateSystem& located,
                               const CoordinateSystem* query)
{
  if (in.kind == ValueKind::Components || out.kind == ValueKind::Components) {
    if (in == out) {
      return ValueConversion{in, out};
    }
    throw pcms_error("ConvertValues: values of kind Components have no "
                     "transformation law and are never converted");
  }
  ValueConversion plan{in, out};
  if (in.units && out.units && !(*in.units == *out.units)) {
    if (!SameDimensions(*in.units, *out.units)) {
      throw pcms_error("ConvertValues: units [" + in.units->ToString() +
                       "] and [" + out.units->ToString() +
                       "] have different dimensions");
    }
    plan.unit_offset = ConvertUnits(0, *in.units, *out.units);
    plan.unit_scale = ConvertUnits(1, *in.units, *out.units) - plan.unit_offset;
  }
  // `in` and `out` compared without their units
  const auto same = [&] {
    ValueBasis a = in;
    a.units = out.units;
    return a == out;
  };
  if (in.Rank() != out.Rank()) {
    throw pcms_error("ConvertValues: values of rank " +
                     std::to_string(in.Rank()) +
                     " cannot be re-expressed as values of rank " +
                     std::to_string(out.Rank()));
  }
  if (in.parity != out.parity) {
    throw pcms_error("ConvertValues: values of different parity cannot be "
                     "re-expressed as each other");
  }
  if (in.Rank() == 0) {
    if (!same()) {
      throw pcms_error("ConvertValues: coordinates are points of one "
                       "coordinate system and are never converted");
    }
    return plan;
  }
  const bool in_located = *in.system == located;
  const bool in_query = !in_located && query != nullptr && *in.system == *query;
  if (!in_located && !in_query) {
    // values in another coordinate system pass through
    if (same()) {
      return plan;
    }
    throw pcms_error("ConvertValues: values in " + Kind(*in.system) +
                     " are in neither the located system " + Kind(located) +
                     (query != nullptr ? " nor the query system " + Kind(*query)
                                       : std::string()));
  }
  plan.pull_back = in_located && query != nullptr && *out.system == *query;
  const CoordinateSystem& out_system = plan.pull_back ? *query : *in.system;
  if (!plan.pull_back && *out.system != out_system) {
    throw pcms_error("ConvertValues: values in " + Kind(*in.system) +
                     " are not converted to " + Kind(*out.system) +
                     "; values pull back from the located system to the "
                     "query system only");
  }
  if (in.Rank() > 1) {
    if (!plan.pull_back && same()) {
      return plan;
    }
    throw pcms_error("ConvertValues: values of rank " +
                     std::to_string(in.Rank()) + " cannot be converted yet");
  }
  const bool vector = in.variance[0] == Variance::Contravariant;
  if (plan.pull_back && vector && located.Dimension() != query->Dimension()) {
    throw pcms_error("ConvertValues: vectors need the inverse of the "
                     "Jacobian here, which is not square (" +
                     std::to_string(located.Dimension()) + " x " +
                     std::to_string(query->Dimension()) + ")");
  }
  plan.flip = in.variance != out.variance && !out_system.IsOrthonormal();
  if (plan.pull_back || plan.flip || in.scaling != out.scaling) {
    plan.to_natural =
      in.scaling == ComponentScaling::Physical && !in.system->IsOrthonormal();
    plan.to_physical =
      out.scaling == ComponentScaling::Physical && !out_system.IsOrthonormal();
  }
  if (plan.to_natural) {
    RequireMetric("physical components", *in.system, in_query, located, query);
  }
  if (plan.flip || plan.to_physical) {
    RequireMetric(plan.flip ? "vectors and covectors" : "physical components",
                  out_system, plan.pull_back || in_query, located, query);
  }
  return plan;
}

std::vector<ValueConversion> PlanConversion(const BoundPoints& bound,
                                            const ValueBasis& in,
                                            const ValueBasis& out)
{
  if (in.Rank() > 0 && out.Rank() > 0 && *in.system != *out.system &&
      SameChart(*out.system, *in.system)) {
    // a system whose periods are multiples of those of `in`: a translation
    ValueBasis chart = out;
    chart.system = in.system;
    return PlanConversion(bound, in, chart);
  }
  const auto& levels = Levels(bound);
  const auto from = in.Rank() > 0 ? bound.Level(*in.system) : std::nullopt;
  if (!from || in.Rank() != out.Rank() || in.parity != out.parity) {
    return {PlanConversion(in, out, bound.System(levels.size()), nullptr)};
  }
  const auto to =
    out.Rank() > 0 ? bound.Level(*out.system, false) : std::nullopt;
  if (!to || *to > *from) {
    throw pcms_error("ConvertValues: values in " + Kind(*in.system) +
                     " are not re-expressed in " + Kind(*out.system) +
                     ", which is not the system of a level of the bind above "
                     "them");
  }
  if (*to == *from) {
    // a system without a metric takes the parameter metric of the level above
    const auto* above = *from > 0 && !bound.System(*from).HasMetric()
                          ? &bound.System(*from - 1)
                          : nullptr;
    return {PlanConversion(in, out, bound.System(*from), above)};
  }
  std::vector<ValueConversion> plans;
  ValueBasis step = in;
  for (auto level = *from; level-- > *to;) {
    ValueBasis next = in;
    next.system = levels[level].geometry->GetCoordinateSystem();
    if (level == *to) {
      next = out;
    }
    auto plan =
      PlanConversion(step, next, bound.System(level + 1), &bound.System(level));
    const bool vector =
      plan.pull_back && step.variance[0] == Variance::Contravariant;
    const auto& j =
      vector ? levels[level].jacobian_inverse : levels[level].jacobian;
    if (plan.pull_back && j.extent(1) == 0) {
      throw pcms_error(std::string("ConvertValues: ") +
                       (vector ? "vectors" : "covectors") + " in " +
                       Kind(*step.system) + " do not pull back to " +
                       Kind(*next.system) + " through this map");
    }
    plans.push_back(std::move(plan));
    step = next;
  }
  return plans;
}

namespace
{

// The largest coordinate system dimension a conversion handles.
constexpr int MaxDimension = 3;

using Components = Kokkos::Array<Real, MaxDimension>;

// Rows per tile of the conversion on a host backend; 0 (Kokkos's choice)
// elsewhere.
constexpr int64_t RowsPerTile =
  Kokkos::SpaceAccessibility<Kokkos::HostSpace,
                             DeviceMemorySpace::memory_space>::accessible
    ? 1024
    : 0;

// The steps of a ValueConversion and the variance of its input and output.
struct Steps
{
  bool to_natural;
  bool pull_back;
  bool flip;
  bool to_physical;
  bool vector_in;
  bool vector_out;
};

// A zero scale factor (a singular point of the coordinate system) counts as 1.
KOKKOS_INLINE_FUNCTION Real SafeFactor(Real h)
{
  return h > 0 ? h : Real(1);
}

// x_k multiplied (or divided) by sqrt(g_kk) for a vector, sqrt(g^kk) for a
// covector.
template <int Dim>
KOKKOS_INLINE_FUNCTION void Scale(const MetricFactors& metric, LO p,
                                  bool vector, bool multiply, Components& x)
{
  const auto& factors = vector ? metric.scale : metric.dual_scale;
  for (int k = 0; k < Dim; ++k) {
    x[k] = multiply ? x[k] * factors(p, k) : x[k] / factors(p, k);
  }
}

// x = g x (`lower`, a zero diagonal entry taken as 1) or g^-1 x.
template <int Dim>
KOKKOS_INLINE_FUNCTION void Flip(const MetricFactors& metric, LO p, bool lower,
                                 Components& x)
{
  Components y = {};
  for (int a = 0; a < Dim; ++a) {
    for (int b = 0; b < Dim; ++b) {
      const Real g = lower ? (a == b ? SafeFactor(metric.metric(p, a, b))
                                     : metric.metric(p, a, b))
                           : metric.inverse(p, a, b);
      y[a] += g * x[b];
    }
  }
  x = y;
}

// Covectors: x = J^T x (Din to Dout components), or J x if `transpose`.
// Vectors: x = J^-1 x, or J^-T x if `transpose` (Din == Dout).
template <int Din, int Dout>
KOKKOS_INLINE_FUNCTION void PullBack(const JacobianView& jacobian,
                                     const JacobianView& inverse, LO p,
                                     bool vector, bool transpose, Components& x)
{
  Components y = {};
  if (vector) {
    for (int r = 0; r < Din; ++r) {
      for (int c = 0; c < Din; ++c) {
        y[r] += (transpose ? inverse(p, c, r) : inverse(p, r, c)) * x[c];
      }
    }
  } else if (transpose) {
    for (int j = 0; j < Din; ++j) {
      for (int i = 0; i < Dout; ++i) {
        y[j] += jacobian(p, j, i) * x[i];
      }
    }
  } else {
    for (int i = 0; i < Dout; ++i) {
      for (int j = 0; j < Din; ++j) {
        y[i] += jacobian(p, j, i) * x[j];
      }
    }
  }
  x = y;
}

// The conversion of every block of the rows: Din components of a value in
// plan.in, Dout in plan.out. A free function: CUDA does not allow device
// lambdas in private members.
template <int Din, int Dout>
void Convert(Steps steps, JacobianView jacobian, JacobianView inverse,
             MetricFactors in_metric, MetricFactors out_metric,
             Kokkos::View<const LO*, DeviceMemorySpace> rows, bool all_rows,
             Rank2View<const Real, DeviceMemorySpace> from,
             Rank2View<Real, DeviceMemorySpace> to, bool transpose)
{
  const int num_from = transpose ? Dout : Din;
  const int num_to = transpose ? Din : Dout;
  const auto num_rows =
    static_cast<int64_t>(all_rows ? from.extent(0) : rows.extent(0));
  const auto blocks = static_cast<int64_t>(from.extent(1)) / num_from;
  using Policy =
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>;
  Kokkos::parallel_for(
    "pcms::ConvertValues",
    Policy(typename Policy::point_type{0, 0},
           typename Policy::point_type{num_rows, blocks},
           typename Policy::tile_type{RowsPerTile, 1}),
    KOKKOS_LAMBDA(const int64_t i, const int64_t b) {
      const LO p = all_rows ? static_cast<LO>(i) : rows(i);
      Components x = {};
      for (int c = 0; c < num_from; ++c) {
        x[c] = from(p, b * num_from + c);
      }
      if (!transpose) {
        if (steps.to_natural) {
          Scale<Din>(in_metric, p, steps.vector_in, false, x);
        }
        if (steps.pull_back) {
          PullBack<Din, Dout>(jacobian, inverse, p, steps.vector_in, false, x);
        }
        if (steps.flip) {
          Flip<Dout>(out_metric, p, steps.vector_in, x);
        }
        if (steps.to_physical) {
          Scale<Dout>(out_metric, p, steps.vector_out, true, x);
        }
      } else {
        if (steps.to_physical) {
          Scale<Dout>(out_metric, p, steps.vector_out, true, x);
        }
        if (steps.flip) {
          Flip<Dout>(out_metric, p, steps.vector_in, x);
        }
        if (steps.pull_back) {
          PullBack<Din, Dout>(jacobian, inverse, p, steps.vector_in, true, x);
        }
        if (steps.to_natural) {
          Scale<Din>(in_metric, p, steps.vector_in, false, x);
        }
      }
      for (int c = 0; c < num_to; ++c) {
        to(p, b * num_to + c) = x[c];
      }
    });
}

// The factors of a Dim-dimensional metric at every point.
template <int Dim>
void MetricFactorsOf(
  View<3, const Real, DeviceMemorySpace, Kokkos::layout_stride> metric,
  Kokkos::View<Real***, DeviceMemorySpace> inverse,
  Kokkos::View<Real**, DeviceMemorySpace> scale,
  Kokkos::View<Real**, DeviceMemorySpace> dual_scale)
{
  ForEach(
    "pcms::MetricFactors", static_cast<LO>(metric.extent(0)),
    KOKKOS_LAMBDA(const LO p) {
      SquareMatrix<Dim> g;
      for (int a = 0; a < Dim; ++a) {
        for (int b = 0; b < Dim; ++b) {
          g[b][a] = metric(p, a, b);
        }
      }
      for (int k = 0; k < Dim; ++k) {
        g[k][k] = SafeFactor(g[k][k]);
      }
      const auto g_inverse = Invert<Dim>(g);
      for (int a = 0; a < Dim; ++a) {
        scale(p, a) = Kokkos::sqrt(g[a][a]);
        dual_scale(p, a) = SafeFactor(Kokkos::sqrt(g_inverse[a][a]));
        for (int b = 0; b < Dim; ++b) {
          inverse(p, a, b) = g_inverse[b][a];
        }
      }
    });
}

template <int Dim>
void InvertEach(JacobianView m, Kokkos::View<Real***, DeviceMemorySpace> out)
{
  ForEach(
    "pcms::InvertMatrices", static_cast<LO>(m.extent(0)),
    KOKKOS_LAMBDA(const LO p) {
      SquareMatrix<Dim> a;
      for (int r = 0; r < Dim; ++r) {
        for (int c = 0; c < Dim; ++c) {
          a[c][r] = m(p, r, c);
        }
      }
      const auto inverse = Invert<Dim>(a);
      for (int r = 0; r < Dim; ++r) {
        for (int c = 0; c < Dim; ++c) {
          out(p, r, c) = inverse[c][r];
        }
      }
    });
}

// to = from scale + offset at the rows.
void CopyRows(Kokkos::View<const LO*, DeviceMemorySpace> rows, bool all_rows,
              Rank2View<const Real, DeviceMemorySpace> from,
              Rank2View<Real, DeviceMemorySpace> to, Real scale, Real offset)
{
  const auto num_rows =
    static_cast<int64_t>(all_rows ? from.extent(0) : rows.extent(0));
  Kokkos::parallel_for(
    "pcms::ConvertValues::Copy",
    Kokkos::MDRangePolicy<DeviceMemorySpace::execution_space, Kokkos::Rank<2>>(
      {0, 0}, {num_rows, static_cast<int64_t>(from.extent(1))}),
    KOKKOS_LAMBDA(const int64_t i, const int64_t c) {
      const LO p = all_rows ? static_cast<LO>(i) : rows(i);
      to(p, c) = from(p, c) * scale + offset;
    });
}

} // namespace

void ApplyConversion(
  const ValueConversion& plan, JacobianView jacobian,
  JacobianView jacobian_inverse, const MetricFactors& in_metric,
  const MetricFactors& out_metric,
  std::optional<Kokkos::View<const LO*, DeviceMemorySpace>> rows,
  Rank2View<const Real, DeviceMemorySpace> from,
  Rank2View<Real, DeviceMemorySpace> to, bool transpose)
{
  PCMS_FUNCTION_TIMER;
  const auto num_from = static_cast<std::size_t>(
    (transpose ? plan.out : plan.in).ComponentsPerValue());
  const auto num_to = static_cast<std::size_t>(
    (transpose ? plan.in : plan.out).ComponentsPerValue());
  if (from.extent(0) != to.extent(0)) {
    throw pcms_error("ConvertValues: the values must have one row per point");
  }
  if (from.extent(1) % num_from != 0 ||
      to.extent(1) != from.extent(1) / num_from * num_to) {
    throw pcms_error("ConvertValues: the input and output have numbers of "
                     "components that do not match");
  }
  if (transpose && plan.unit_offset != 0) {
    throw pcms_error("ConvertValues: units [" + plan.in.units->ToString() +
                     "] and [" + plan.out.units->ToString() +
                     "] differ by an offset, which has no transpose");
  }
  const bool all_rows = !rows.has_value();
  const auto indices =
    rows.value_or(Kokkos::View<const LO*, DeviceMemorySpace>{});
  const bool units = plan.unit_scale != 1 || plan.unit_offset != 0;
  if (!plan.to_natural && !plan.pull_back && !plan.flip && !plan.to_physical) {
    if (units || from.data_handle() != to.data_handle()) {
      CopyRows(indices, all_rows, from, to, plan.unit_scale, plan.unit_offset);
    }
    return;
  }
  const Steps steps{plan.to_natural,
                    plan.pull_back,
                    plan.flip,
                    plan.to_physical,
                    plan.in.variance[0] == Variance::Contravariant,
                    plan.out.variance[0] == Variance::Contravariant};
  VisitDimension(plan.in.system->Dimension(), [&](auto din) {
    VisitDimension(plan.out.system->Dimension(), [&](auto dout) {
      Convert<decltype(din)::value, decltype(dout)::value>(
        steps, jacobian, jacobian_inverse, in_metric, out_metric, indices,
        all_rows, from, to, transpose);
    });
  });
  if (units) {
    CopyRows(indices, all_rows, to, to, plan.unit_scale, plan.unit_offset);
  }
}

MetricFactors ComputeMetricFactors(
  View<3, const Real, DeviceMemorySpace, Kokkos::layout_stride> metric)
{
  const auto n = metric.extent(0);
  const auto dim = metric.extent(1);
  Kokkos::View<Real***, DeviceMemorySpace> inverse(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "metric_inverse"), n, dim,
    dim);
  Kokkos::View<Real**, DeviceMemorySpace> scale(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "metric_scale"), n, dim);
  Kokkos::View<Real**, DeviceMemorySpace> dual_scale(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "metric_dual_scale"), n,
    dim);
  VisitDimension(static_cast<int>(dim), [&](auto d) {
    MetricFactorsOf<decltype(d)::value>(metric, inverse, scale, dual_scale);
  });
  return MetricFactors{metric, inverse, scale, dual_scale};
}

Kokkos::View<Real***, DeviceMemorySpace> InvertMatrices(JacobianView m)
{
  const auto dim = m.extent(1);
  Kokkos::View<Real***, DeviceMemorySpace> out(
    Kokkos::view_alloc(Kokkos::WithoutInitializing, "inverse"), m.extent(0),
    dim, dim);
  VisitDimension(static_cast<int>(dim),
                 [&](auto d) { InvertEach<decltype(d)::value>(m, out); });
  return out;
}

Kokkos::View<Real***, DeviceMemorySpace> PullbackMetric(JacobianView jacobian,
                                                        MetricView metric)
{
  const auto n = jacobian.extent(0);
  const int dg = static_cast<int>(jacobian.extent(1));
  const int dim = static_cast<int>(jacobian.extent(2));
  Kokkos::View<Real***, DeviceMemorySpace> pulled("pulled_back_metric", n, dim,
                                                  dim);
  ForEach(
    "PullbackMetric", static_cast<LO>(n), KOKKOS_LAMBDA(const LO p) {
      for (int k = 0; k < dim; ++k) {
        for (int l = 0; l < dim; ++l) {
          for (int a = 0; a < dg; ++a) {
            for (int b = 0; b < dg; ++b) {
              pulled(p, k, l) +=
                jacobian(p, a, k) * metric(p, a, b) * jacobian(p, b, l);
            }
          }
        }
      }
    });
  Kokkos::fence("PullbackMetric");
  return pulled;
}

} // namespace pcms::detail
