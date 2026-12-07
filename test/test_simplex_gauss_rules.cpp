#include <catch2/catch_approx.hpp>
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <pcms/backends/omega_h/simplex_quadrature.hpp>
#include <cmath>
#include <cstddef>

namespace
{

double Factorial(int n)
{
  return n <= 1 ? 1.0 : n * Factorial(n - 1);
}

// Whether the rule integrates every monomial of total degree `degree` on the
// reference simplex exactly
template <int Dim, typename Bary, typename Weights>
bool IsExact(const Bary& bary, const Weights& weights, int degree)
{
  bool exact = true;
  for (int a = 0; a <= degree; ++a) {
    for (int b = 0; a + b <= degree; ++b) {
      const int c = degree - a - b;
      if (Dim == 2 && c != 0) {
        continue;
      }
      double sum = 0;
      for (std::size_t p = 0; p < weights.extent(0); ++p) {
        double value = std::pow(bary(p, 1), a) * std::pow(bary(p, 2), b);
        if constexpr (Dim == 3) {
          value *= std::pow(bary(p, 3), c);
        }
        sum += weights(p) * value;
      }
      const double expected =
        Factorial(a) * Factorial(b) * Factorial(c) / Factorial(degree + Dim);
      exact = exact && std::abs(sum - expected) <= 1e-13 * expected;
    }
  }
  return exact;
}

} // namespace

TEMPLATE_TEST_CASE_SIG("IntegrationData: the simplex rules have positive "
                       "weights, interior points and the degree they claim",
                       "[quadrature]", ((int Dim), Dim), 2, 3)
{
  for (int order = 1; order <= 6; ++order) {
    CAPTURE(order);
    const pcms::omega_h::detail::IntegrationData<Dim> rule(order);
    const auto bary = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{},
                                                          rule.bary_coords);
    const auto weights =
      Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace{}, rule.weights);
    double weight_sum = 0;
    for (int p = 0; p < rule.size(); ++p) {
      CAPTURE(p);
      CHECK(weights(p) > 0);
      weight_sum += weights(p);
      double bary_sum = 0;
      for (int k = 0; k <= Dim; ++k) {
        CHECK(bary(p, k) > 0);
        bary_sum += bary(p, k);
      }
      CHECK(bary_sum == Catch::Approx(1.0).epsilon(1e-15));
    }
    CHECK(weight_sum == Catch::Approx(1.0 / Factorial(Dim)).epsilon(1e-15));
    for (int degree = 0; degree <= order; ++degree) {
      CAPTURE(degree);
      CHECK(IsExact<Dim>(bary, weights, degree));
    }
    // a rule not also chosen for order + 1 is not exact at order + 1
    if (order == 6 ||
        pcms::omega_h::detail::IntegrationData<Dim>(order + 1).size() !=
          rule.size()) {
      CHECK_FALSE(IsExact<Dim>(bary, weights, order + 1));
    }
  }
  CHECK_THROWS_WITH(pcms::omega_h::detail::IntegrationData<Dim>(7),
                    Catch::Matchers::ContainsSubstring("orders 1 to 6"));
}
