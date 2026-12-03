// socrates_illuminate: illuminate (SOCRATES illumination of the atmosphere).
#include "physics/socrates/illumination/socrates_illuminate.hpp"

#include <stdexcept>
#include <vector>

#include "physics/socrates/illumination/solang_mod.hpp"
#include "physics/socrates/illumination/solpos_mod.hpp"

namespace lfric::physics::socrates {

void illuminate(const IlluminateArgs& a) {
  double eqt = 0.0, sindec = 0.0, scs = 0.0;
  // set_orbit
  const StrOrbit orbit = set_orbit(a.i_elements, a.i_spin, a.observer_lon, a.observer_lat);
  const double second = a.second_of_day;
  const double dt = a.length_of_timestep;

  if (a.l_stellar_position) {
    solpos(orbit, a.year, a.day_of_year, second, dt, sindec, eqt, scs, false, false);
    if (a.sin_stellar_declination) *a.sin_stellar_declination = sindec;
    if (a.stellar_eqn_of_time) *a.stellar_eqn_of_time = eqt;
  }

  if (a.l_stellar_angle) {
    if (a.sin_stellar_declination) sindec = *a.sin_stellar_declination;
    if (a.stellar_eqn_of_time) eqt = *a.stellar_eqn_of_time;
    // stellar_constant_scaling is never passed by the LFRic kernel, so scs stays as solpos set it
    // (uninitialised when l_stellar_position is absent; only used for stellar_irradiance).

    const int n = a.n_profile;
    std::vector<double> lat(a.latitude, a.latitude + n), lon(a.longitude, a.longitude + n);
    std::vector<double> cos_zen(n), lit_frac(n);

    solang(orbit, second, dt, sindec, eqt, lat.data(), lon.data(), n, lit_frac.data(), cos_zen.data());

    if (a.lit_fraction)
      for (int i = 0; i < n; ++i) a.lit_fraction[i] = lit_frac[i];
    if (a.cos_zenith_angle)
      for (int i = 0; i < n; ++i) a.cos_zenith_angle[i] = cos_zen[i];
    if (a.stellar_irradiance && a.has_stellar_constant)
      for (int i = 0; i < n; ++i) a.stellar_irradiance[i] = a.stellar_constant * scs * lit_frac[i];

    if (a.has_slope_flags && a.orographic_correction) {
      if (a.l_slope || a.l_shading)
        throw std::runtime_error("illuminate: slope/shading orographic correction not ported");
      for (int i = 0; i < n; ++i) a.orographic_correction[i] = 1.0;
    }
  }
}

}  // namespace lfric::physics::socrates
