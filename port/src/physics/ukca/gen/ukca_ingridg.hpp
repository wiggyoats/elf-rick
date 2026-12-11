// ukca_ingridg (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_ingridg(int nbins, double mbsmall, double mblarge, double* mbmid_p, double* mblo_p, double* mbhi_p);

}  // namespace lfric::physics::uk
