// ukca_emiss_factors (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void base_emiss_factors(lg l_omit_std_name, std::string tracer_name, std::string units, std::string field_name, std::string standard_name, std::string long_name, double& base_scaling, lg& gridbox_emiss);
void vertical_emiss_factors(int row_length, int rows, int model_levels, int lowest_lev, int highest_lev, std::string vert_fact, std::string field_name, double* vert_scaling_3d_p);
void get_base_scaling(std::string tracer_name, std::string special_units, double& base_scaling);
void hourly_emiss_factors(std::string hourly_fact, std::string field_name, double* hourly_scaling_p);
void daily_emiss_factors(std::string daily_fact, std::string field_name, double* daily_scaling_p);

}  // namespace lfric::physics::uk
