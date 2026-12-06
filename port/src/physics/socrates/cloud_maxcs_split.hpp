// cloud_maxcs_split (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

void cloud_maxcs_split(int& ierr, int n_profile, int n_layer, int n_cloud_top, double* w_cloud_p, double* frac_cloud_p, int n_cloud_type, int* n_column_cld_p, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, int nd_profile, int nd_layer, int id_ct, int nd_column, int nd_cloud_type);

}  // namespace lfric::physics
