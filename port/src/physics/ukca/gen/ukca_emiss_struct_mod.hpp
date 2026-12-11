// ukca_emiss_struct_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_em_struct_init(V1<ukca_em_struct> emissions_v);
void ukca_copy_emiss_struct(ukca_em_struct& srce, ukca_em_struct& targ);

}  // namespace lfric::physics::uk
