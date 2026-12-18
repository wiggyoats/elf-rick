// ukca_emiss_mode_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_def_mode_emiss(std::string tracer_name, lg* lmode_emiss_p, int& icp, double* mode_frac_out_p, double* mode_diam_out_p, double* mode_stdev_out_p, lg* lwarn_mismatch_p);

}  // namespace lfric::physics::uk
