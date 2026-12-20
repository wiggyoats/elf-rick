// ukca_environment_req_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void init_environment_req(ukca_config_spec_type& ukca_config, glomap_config_spec_type& glomap_config, V1<std::string> speci_v, V1<std::string> advt_v, V1<std::string> lbc_spec_v, V1<std::string> cfc_lumped_v, V1<std::string> em_chem_spec_v, V1<std::string> ctype_v, int& error_code, std::string* error_message_p, std::string* error_routine_p);
void ukca_get_envgroup_varlists(int& error_code, V1<std::string>* varnames_scalar_real_ptr_p, V1<std::string>* varnames_flat_integer_ptr_p, V1<std::string>* varnames_flat_real_ptr_p, V1<std::string>* varnames_flat_logical_ptr_p, V1<std::string>* varnames_flatpft_real_ptr_p, V1<std::string>* varnames_fullht_real_ptr_p, V1<std::string>* varnames_fullht0_real_ptr_p, V1<std::string>* varnames_fullhtp1_real_ptr_p, V1<std::string>* varnames_bllev_real_ptr_p, V1<std::string>* varnames_entlev_real_ptr_p, V1<std::string>* varnames_land_real_ptr_p, V1<std::string>* varnames_landtile_real_ptr_p, V1<std::string>* varnames_landtile_logical_ptr_p, V1<std::string>* varnames_landpft_real_ptr_p, V1<std::string>* varnames_fullhtphot_real_ptr_p, std::string* error_message_p, std::string* error_routine_p);
void clear_environment_req();
void setup_envgroup_varlist(int group, A1<std::string>& varnames);
int environ_field_index(std::string varname);
lg environ_field_available(std::string varname);
void check_environment_availability(int& n_fld_present, int& n_fld_missing, V1<lg>* availability_ptr_p);

}  // namespace lfric::physics::uk
