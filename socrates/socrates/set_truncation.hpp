// set_truncation (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void set_truncation(int& ierr, int i_truncation, int ls_global_trunc, int& ls_max_order, int* ls_local_trunc_p, int ms_min, int ms_max, int* ms_trunc_p, int* ia_sph_mm_p, int& n_order_phase, int nd_max_order);

}  // namespace lfric::physics
