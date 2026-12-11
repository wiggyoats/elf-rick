// ukca_emiss_api_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_get_emission_varlist(V1<std::string>& emiss_species, V1<int>& num_per_species, int& error_code, std::string* error_message_p, std::string* error_routine_p);
void ukca_register_emission(int num_tot, std::string varname, std::string tracer_name, std::string units, lg three_dim, int& emiss_id, lg* l_omit_std_name_p, std::string* std_name_p, std::string* long_name_p, std::string* vert_fact_p, int* lowest_lev_p, int* highest_lev_p, std::string* hourly_fact_p, std::string* daily_fact_p);
void get_registered_ems_info(int& n_2d_ems, int& n_3d_ems, lg& l_ndim_order);
void ukca_set_emission(int emiss_id, V3<double> emiss_value_v, A3<double>* vert_scaling_p);

}  // namespace lfric::physics::uk
