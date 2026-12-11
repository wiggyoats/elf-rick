// ukca_aero_ctl (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void ukca_aero_ctl(int i_month, int i_day_number, int i_hour, int i_minute, double dtc, int row_length, int rows, int model_levels, int n_chemistry_tracers, int n_mode_tracers, double* pres_p, double* temp_p, double* q_p, double* rh3d_p, double* rh3d_clr_p, double* p_bdrs_p, std::string* all_tracer_names_p, double* all_tracers_p, double* sea_ice_frac_p, double* z0m_p, double* u_s_p, double* drain_p, double* crain_p, double* dsnow_p, double* csnow_p, double* autoconv_p, double* accretion_p, double* rim_agg_p, double* rim_cry_p, double* land_fraction_p, int nbox, double* delso2_wet_h2o2_p, double* delso2_wet_o3_p, double* delso2_dry_oh_p, double* mode_diags_p, double* cloud_frac_p, double* cloud_liq_frac_p, double* cloud_liq_wat_p, double* z_half_alllevs_p, double* mass_p, double* zbl_p, int dryox_in_aer, int wetox_in_aer, ntp_type* all_ntp_p, int nseg, int* nbox_s_p, int* ncol_s_p, int* lbase_p, int stride_s);
void extract_seg(int lbase, int ncol, int nb, int stride, int nl, double* a_p, double* b_p);
void surface_to_seg(int lbase, int ncol, int nb, int stride, int nl, double* a_p, double* b_p);
void surface_to_seg_int(int lbase, int ncol, int nb, int stride, int nl, int* a_p, int* b_p);
void int_ins_seg(int lbase, int ncol, int nb, int stride, int nl, int* b_p, int* a_p);
void select_array_segment(int dim1_len, int dim2_start, int dim2_index, int& i_start, int& i_end, int* dim2_len_p, int* dim3_index_p);
void insert_seg(int lbase, int ncol, int nb, int stride, int nl, double* b_p, double* a_p);

}  // namespace lfric::physics::uk
