// ukca_light (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_light(double delta_lambda, double delta_phi, double* ppress_p, int niv, double hkmb, double hkmt, int klt, double adlat, double asfaera, int asurf, double ext_cg_flash, double ext_ic_flash, double* anox_p, double& total_flash_rate, double& cloud2ground_flash_rate, double& cloud2cloud_flash_rate, double& total_n);

}  // namespace lfric::physics::uk
