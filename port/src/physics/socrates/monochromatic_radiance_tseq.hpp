// monochromatic_radiance_tseq (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

void monochromatic_radiance_tseq(int& ierr, strctrl& control, strcld& cld, strbound& bound, int n_profile, int n_layer, int i_2stream, int i_solver, int i_scatter_method, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* sec_0_p, double* flux_inc_direct_p, double* flux_inc_down_p, double* d_planck_flux_surface_p, double* rho_alb_p, strsphgeo& sph, str_ss_prop& ss_prop, int i_cloud, int n_cloud_top, int index_subcol, int n_region, int k_clr, int* i_region_cloud_p, double* frac_region_p, double* w_free_p, double* cloud_overlap_p, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, double* flux_direct_p, double* flux_total_p, lg l_actinic, double* actinic_flux_p, lg l_clear, int i_solver_clear, double* flux_direct_clear_p, double* flux_total_clear_p, double* actinic_flux_clear_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_cloud_type, int nd_region, int nd_overlap_coeff, int nd_source_coeff, int nd_max_order);

}  // namespace lfric::physics
