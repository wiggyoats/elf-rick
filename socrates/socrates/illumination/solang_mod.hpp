#pragma once

#include "physics/socrates/illumination/def_orbit.hpp"

namespace lfric::physics::socrates {

// solang_mod: solang (earth_day and user spins, tidally locked included; the optional solar azimuth and the beginning/end cosines, which only
// the slope/shading correction uses, are not computed).
void solang(const StrOrbit& orbit, double t, double dt, double sindec, double eqt, const double* lat,
            const double* lon, int k, double* lit, double* cosz, double* sol_azimuth = nullptr,
            double* cosz_beg = nullptr, double* cosz_end = nullptr);

}  // namespace lfric::physics::socrates
