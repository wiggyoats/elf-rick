// set_cloud_pointer (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void set_cloud_pointer(int& ierr, int n_condensed, int* type_condensed_p, int i_cloud_representation, lg l_drop, lg l_ice, int* i_phase_cmp_p, int* i_cloud_type_p, lg* l_cloud_cmp_p, int nd_cloud_component);

}  // namespace lfric::physics
