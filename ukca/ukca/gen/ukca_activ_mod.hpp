// ukca_activ_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void activmklin(int kbdim, int model_levels, int nbins, double* arrmin_p, double* arrmax_p, double* binwidth_p, double* linarr_p);
void activmkskew(int kbdim, int model_levels, int nbins, double* array_p, double* sigma_p, double* mean_p, double* alpha_p, double* pdfarr_p);
void activclosest(double* arrayin_p, int nbins, double the_value, double& closeval, int& closeind);

}  // namespace lfric::physics::uk
