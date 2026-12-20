// calc_flux_ipa (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

void calc_flux_ipa(int& ierr, strctrl& control, strbound& bound, int n_profile, int n_layer, int n_cloud_top, lg l_scale_solar, double* adjust_solar_ke_p, int i_2stream, int i_solver, int i_scatter_method, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* flux_inc_down_p, double* flux_inc_direct_p, double* sec_0_p, double* d_planck_flux_surface_p, double* rho_alb_p, strsphgeo& sph, str_ss_prop& ss_prop, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, double* flux_direct_p, double* flux_total_p, lg l_clear, int& i_solver_clear, double* flux_direct_clear_p, double* flux_total_clear_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_profile_column, int nd_source_coeff);

}  // namespace lfric::physics
