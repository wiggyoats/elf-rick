// llcs (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void llcs_control(int row_length, int rows, double* t_s_arr_p, double* q_s_arr_p, double* qcl_s_arr_p, double* p_half_arr_p, double* p_full_arr_p, double* t_f_arr_p, double* q_f_arr_p, double* qcl_inc_arr_p, double* cfl_arr_p, double* rain_arr_p);
void convection_scheme(int nlevels, double* theta_start_p, double* q_start_p, double* qcl_start_p, double* p_half_p, double* p_full_p, double* theta_final_p, double* q_final_p, double* qcl_inc_p, double* cloud_frac_p, double& rain_sec);
void initialise(int nlevels, double* theta_start_p, double* q_start_p, int& final_level, double* theta_adjust_p, double* theta_noq_adjust_p, double* theta_adj_rlx_p, double* theta_noq_adj_rlx_p, double* theta_final_p, double* q_adjust_p, double* q_adj_rlx_p, double* q_conserve_p, double* q_dummy_p, double* q_final_p, double* qcl_inc_p, double* cloud_frac_p, double* xmin_p, double& rain_sec, lg& moist_has_happened, lg& convection_flag);
void diagnose(int nlevels, int current_level, double* theta_start_p, double* q_start_p, double* p_full_p, lg& convection_flag, int& convbase, int& cloudbase, int& final_level, lg& moist_trigger, double& rh_use);
void dry_convection(int nlevels, int convbase, double* theta_adjust_p, double* theta_noq_adjust_p, double* q_adjust_p, int& final_level);
void moist_convection(int nlevels, int convbase, int cloudbase, double rh_use, double* p_full_p, double* theta_adjust_p, double* theta_noq_adjust_p, double* q_adjust_p, lg& moist_has_happened, lg& moist_trigger, int& final_level);
void conserve_moisture(int nlevels, double* delta_p_p, double* q_start_p, double* q_adj_rlx_p, double* q_conserve_p);
void rain(int nlevels, double* theta_start_p, double* theta_noq_adj_rlx_p, double* q_conserve_p, double* qcl_start_p, double* xmin_p, double* p_full_p, double* delta_p_p, double* theta_adj_rlx_p, double& rain_sec, double* q_final_p, double* qcl_inc_p, double* cloud_frac_p);
void conserve_enthalpy(int nlevels, double* theta_start_p, double* theta_adj_rlx_p, double* theta_noq_adj_rlx_p, double* p_full_p, double* delta_p_p, double* theta_final_p);
double real_temp(double theta, double p);
double potential_temp(double t, double p);
void find_bounds(int nlevels, double* inc_p, int& n, lg& stopnow, int& bottom, int& top);

}  // namespace lfric::physics
