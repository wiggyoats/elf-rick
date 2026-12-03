#pragma once

#include "physics/socrates/illumination/def_orbit.hpp"

namespace lfric::physics::socrates {

// solpos_mod: solpos (no observer, 365/366-day calendar).
void solpos(const StrOrbit& orbit, int year, int day, double seconds, double timestep, double& sindec, double& eqt,
            double& scs, bool l_observer, bool l_calendar_360);

}  // namespace lfric::physics::socrates
