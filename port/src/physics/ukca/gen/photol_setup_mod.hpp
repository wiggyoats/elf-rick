// photol_setup_mod (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void photol_setup(int i_photol_scheme, int& error_code, int* chem_timestep_p, int* fastjx_mode_p, int* fastjx_numwl_p, int* global_row_length_p, int* i_solcylc_type_p, int* ip_aerosol_param_moist_p, int* ip_accum_sulphate_p, int* ip_aitken_sulphate_p, int* model_levels_p, int* n_cca_lev_p, int* solcylc_start_year_p, int* i_error_method_p, int* n_phot_spc_p, int* njval_p, int* nw1_p, int* nw2_p, int* jtaumx_p, int* naa_p, int* n_solcyc_ts_p, A1<int>* jind_p, lg* l_cal360_p, lg* l_cloud_pc2_p, lg* l_3d_cca_p, lg* l_enable_diag_um_p, lg* l_environ_jo2_p, lg* l_environ_jo2b_p, lg* l_environ_ztop_p, lg* l_strat_chem_p, double* fastjx_prescutoff_p, double* timestep_p, double* atau_p, double* atau0_p, A1<double>* fl_p, A2<double>* q1d_p, A2<double>* qo2_p, A2<double>* qo3_p, A3<double>* qqq_p, A1<double>* qrayl_p, A2<double>* tqq_p, A1<double>* wl_p, A1<double>* jfacta_p, A1<double>* daa_p, A3<double>* paa_p, A2<double>* qaa_p, A1<double>* raa_p, A2<double>* saa_p, A2<double>* waa_p, A1<double>* solcyc_av_p, A1<double>* solcyc_quanta_p, A1<double>* solcyc_ts_p, A1<double>* solcyc_spec_p, A1<std::string>* jlabel_p, A1<std::string>* titlej_p, double* pi_p, double* o3_mmr_vmr_p, double* molemass_sulp_p, double* molemass_nh42so4_p, double* molemass_air_p, double* planet_radius_p, std::string* error_message_p, std::string* error_routine_p);

}  // namespace lfric::physics::uk
