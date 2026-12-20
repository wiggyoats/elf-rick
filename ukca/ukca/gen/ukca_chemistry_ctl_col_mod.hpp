// ukca_chemistry_ctl_col_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_chemistry_ctl_col(int row_length, int rows, int model_levels, int theta_field_size, int ntracers, int istore_h2so4, double* pres_p, double* temp_p, double* q_p, double* qcf_p, double* qcl_p, double* tracer_p, ntp_type* all_ntp_p, double* cloud_frac_p, double* photol_rates_p, double* shno3_3d_p, double* volume_p, lg* have_nat3d_p, int uph2so4inaer, double* delso2_wet_h2o2_p, double* delso2_wet_o3_p, double* delh2so4_chem_p, double* so4_sa_p, double* atm_ch4_mol_p, double* atm_co_mol_p, double* atm_n2o_mol_p, double* atm_cf2cl2_mol_p, double* atm_cfcl3_mol_p, double* atm_mebr_mol_p, double* atm_h2_mol_p, double* h_plus_3d_arr_p, double* zdryrt_p, double* zwetrt_p, int* nlev_with_ddep_p, A3<double>& co2_interactive);
void ukca_reallocate_asad_arrays(int n_pnts);

}  // namespace lfric::physics::uk
