// ukca_emiss_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_onl_emiss_init(int row_length, int rows, int model_levels);
void ukca_emiss_spatial_vars_init(int row_length, int rows, int model_levels);
void ukca_emiss_mode_map(int row_length, int rows, int model_levels, double* emmas_p, double* emnum_p, int emiss_levs, int icp, lg* lmode_emiss_p, int from_emiss);
void ukca_emiss_update_mode(int row_length, int rows, int model_levels, std::string tracer_name, lg three_dim, V3<double> emiss_values_v, double* emmas_p, double* emnum_p, lg* lmode_emiss_p, int& nlev, int& icp);

}  // namespace lfric::physics::uk
