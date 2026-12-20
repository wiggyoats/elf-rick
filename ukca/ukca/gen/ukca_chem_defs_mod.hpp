// ukca_chem_defs_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_get_photol_reaction_data(V2<std::string>& data_ptr, V1<std::string>& varnames_ptr, V1<double>* jfacta_ptr_p);

}  // namespace lfric::physics::uk
