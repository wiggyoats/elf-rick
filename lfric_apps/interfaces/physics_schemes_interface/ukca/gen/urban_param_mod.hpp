// urban_param_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void urban_param_alloc(int land_pts, lg l_urban2t, lg l_moruses, urban_param_data_type& urban_param_data);
void urban_param_assoc(urban_param_type& urban_param, urban_param_data_type& urban_param_data);
void urban_param_nullify(urban_param_type& urban_param);
void urban_param_dealloc(urban_param_data_type& urban_param_data);

}  // namespace lfric::physics::uk
