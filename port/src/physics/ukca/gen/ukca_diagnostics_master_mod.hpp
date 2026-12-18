// ukca_diagnostics_master_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void create_master_diagnostics_list(int* error_code_ptr, std::string* error_message_p, std::string* error_routine_p);
void set_diagnostic_availabilities(int* error_code_ptr, ukca_config_spec_type& ukca_config, V1<std::string> advt_v, int& n, std::string* error_message_p, std::string* error_routine_p);
void create_diagnostic(std::string varname, int group, lg l_chem_timestep, int& n_diag);
int stash_item_code(std::string diagname);

}  // namespace lfric::physics::uk
