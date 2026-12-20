// socrates_cloud_gen (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void cloud_gen(int nd_layer, int cloud_top, int n_layer, int nd_profile, int il1, int il2, int n_subcol, int n1, int n2, int ipph, int ioverlap, int* rand_seed_p, double* rlc_cf_p, double* rlc_cw_p, double* sigma_qcw_p, double* avg_cf_p, double* c_cloud_p, double* c_ratio_p, double* zf_p, double* xcw_p, int* n_subcol_cld_p, double* c_sub_p);

}  // namespace lfric::physics
