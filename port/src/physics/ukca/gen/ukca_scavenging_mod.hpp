// ukca_scavenging_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_plume_scav(int ntra, int npnts, double* trapkp1_p, double* xpkp1_p, double* prekp1_p, double* flxkp1_p);
void ukca_mode_scavcoeff();
void ukca_set_conv_indices();
void ukca_calc_aqueous_6a(int npnts, int ntra, int topmode, double* trapkp1_p, double* xpkp1_p, double* prekp1_p, double* flxkp1_p, double* aqueous_p);

}  // namespace lfric::physics::uk
