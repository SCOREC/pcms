#ifndef PCMS_BOUT_EXAMPLES_PROXY_PRESSURE_HPP
#define PCMS_BOUT_EXAMPLES_PROXY_PRESSURE_HPP

#include <pcms/bout/grid.hpp>
#include <cmath>
#include <numbers>
#include <vector>

/// A pressure in Pa as a Field3D [nx][ny][nz], guard cells included: a
/// toroidal mode n = zperiod on a background, times a ballooning envelope
inline std::vector<pcms::Real> ProxyPressure(const pcms::bout::GridArrays& g)
{
  constexpr pcms::Real Pi = std::numbers::pi_v<pcms::Real>;
  std::vector<pcms::Real> p;
  for (int x = 0; x < g.nx; ++x) {
    const pcms::Real s =
      static_cast<pcms::Real>(x - g.mxg) / (g.nx - 2 * g.mxg - 1);
    for (int y = 0; y < g.ny; ++y) {
      const pcms::Real envelope = std::pow(std::sin(Pi * s), 2) *
                                  std::exp(std::cos(2 * Pi * y / g.ny) - 1);
      for (int z = 0; z < g.nz; ++z) {
        p.push_back(1e3 * envelope * (2 + std::cos(g.zperiod * z * g.dz)));
      }
    }
  }
  return p;
}

#endif // PCMS_BOUT_EXAMPLES_PROXY_PRESSURE_HPP
