// asad_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void asad_mod_pre_setup_init();
void asad_mod_init(int n_points);
void asad_mod_init_spatial_vars(int n_points);
void asad_mod_dealloc_spatial_vars();

}  // namespace lfric::physics::uk
