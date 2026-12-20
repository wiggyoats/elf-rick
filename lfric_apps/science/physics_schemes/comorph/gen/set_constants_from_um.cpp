// set_constants_from_um (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_constants_from_um.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/ukca_option_mod.hpp"
#include "science/physics_schemes/um/modules/model_domain_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_um_namelist_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"

namespace lfric::physics::cm {

// set_constants_from_um (set_constants_from_um.f90 lines 29-347)
void set_constants_from_um(int n_conv_levels, int ntra_fld, int i_tr_vars) {
  const auto& um_timestep = timestep_mod::timestep;
  using nlsizes_namelist_mod::row_length;
  using nlsizes_namelist_mod::rows;
  using nlsizes_namelist_mod::bl_levels;
  using cloud_inputs_mod::i_cld_vn;
  using pc2_constants_mod::i_cld_pc2;
  using ukca_option_mod::l_ukca;
  using ukca_option_mod::l_ukca_plume_scav;
  using model_domain_mod::model_type;
  using model_domain_mod::mt_single_column;
  using planet_constants_mod::g;
  using planet_constants_mod::r;
  using planet_constants_mod::rv;
  using planet_constants_mod::cp;
  using water_constants_mod::tm;
  using water_constants_mod::lc;
  using water_constants_mod::lf;
  const auto& um_rho_liq = water_constants_mod::rho_water;
  const auto& um_rho_ice = water_constants_mod::rho_ice;
  using gen_phys_inputs_mod::l_mr_physics;
  using mphys_inputs_mod::l_mcr_precfrac;
  using mphys_inputs_mod::l_subgrid_graupel_frac;
  const auto& par_radius_evol_method_um = comorph_um_namelist_mod::par_radius_evol_method;
  const auto& n_dndraft_types_um = comorph_um_namelist_mod::n_dndraft_types;
  const auto& l_core_ent_cmr_um = comorph_um_namelist_mod::l_core_ent_cmr;
  const auto& core_ent_fac_um = comorph_um_namelist_mod::core_ent_fac;
  const auto& par_gen_pert_fac_um = comorph_um_namelist_mod::par_gen_pert_fac;
  const auto& par_gen_rhpert_um = comorph_um_namelist_mod::par_gen_rhpert;
  const auto& cf_conv_fac_um = comorph_um_namelist_mod::cf_conv_fac;
  const auto& autoc_opt_um = comorph_um_namelist_mod::autoc_opt;
  const auto& coef_auto_um = comorph_um_namelist_mod::coef_auto;
  const auto& q_cl_auto_um = comorph_um_namelist_mod::q_cl_auto;
  const auto& drag_coef_par_um = comorph_um_namelist_mod::drag_coef_par;
  const auto& par_gen_mass_fac_um = comorph_um_namelist_mod::par_gen_mass_fac;
  const auto& wind_w_fac_um = comorph_um_namelist_mod::wind_w_fac;
  const auto& wind_w_buoy_fac_um = comorph_um_namelist_mod::wind_w_buoy_fac;
  const auto& par_gen_core_fac_um = comorph_um_namelist_mod::par_gen_core_fac;
  const auto& ent_coef_um = comorph_um_namelist_mod::ent_coef;
  const auto& overlap_power_um = comorph_um_namelist_mod::overlap_power;
  const auto& min_cmr_um = comorph_um_namelist_mod::min_cmr;
  const auto& max_cmr_um = comorph_um_namelist_mod::max_cmr;
  const auto& rho_rim_um = comorph_um_namelist_mod::rho_rim;
  const auto& hetnuc_temp_um = comorph_um_namelist_mod::hetnuc_temp;
  const auto& cf_area_coef_um = comorph_um_namelist_mod::cf_area_coef;
  const auto& drag_coef_cond_um = comorph_um_namelist_mod::drag_coef_cond;
  const auto& vent_factor_um = comorph_um_namelist_mod::vent_factor;
  const auto& col_eff_coef_um = comorph_um_namelist_mod::col_eff_coef;
  using comorph_um_namelist_mod::tdep_n_cl;
  using comorph_um_namelist_mod::tdep_n_cf;
  using comorph_um_namelist_mod::nconc_cl;
  using comorph_um_namelist_mod::nconc_cf;
  using comorph_um_namelist_mod::nconc_rain;
  using comorph_um_namelist_mod::nconc_snow;
  using comorph_um_namelist_mod::nconc_graup;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::k_top_init;
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::n_dndraft_types;
  using comorph_constants_mod::l_cv_cloudfrac;
  using comorph_constants_mod::l_tracer_scav;
  using comorph_constants_mod::l_calc_cape;
  using comorph_constants_mod::l_calc_mfw_cape;
  using comorph_constants_mod::l_calc_ccb_cct;
  using comorph_constants_mod::l_approx_dry_adiabat;
  using comorph_constants_mod::comorph_timestep;
  using comorph_constants_mod::gravity;
  using comorph_constants_mod::melt_temp;
  using comorph_constants_mod::r_dry;
  using comorph_constants_mod::r_vap;
  using comorph_constants_mod::cp_dry;
  using comorph_constants_mod::cp_vap;
  using comorph_constants_mod::cp_liq;
  using comorph_constants_mod::cp_ice;
  using comorph_constants_mod::l_con_ref;
  using comorph_constants_mod::l_fus_ref;
  using comorph_constants_mod::rho_liq;
  using comorph_constants_mod::rho_ice;
  using comorph_constants_mod::indi_thresh;
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::params_cl;
  using comorph_constants_mod::params_rain;
  using comorph_constants_mod::params_cf;
  using comorph_constants_mod::params_snow;
  using comorph_constants_mod::params_graup;
  using comorph_constants_mod::i_sg_homog;
  using comorph_constants_mod::i_sg_frac_liq;
  using comorph_constants_mod::i_sg_frac_ice;
  using comorph_constants_mod::i_sg_frac_prec;
  using comorph_constants_mod::tracer_positive;
  using comorph_constants_mod::par_gen_pert_fac;
  using comorph_constants_mod::par_gen_rhpert;
  using comorph_constants_mod::par_radius_evol_method;
  using comorph_constants_mod::l_core_ent_cmr;
  using comorph_constants_mod::core_ent_fac;
  using comorph_constants_mod::cf_conv_fac;
  using comorph_constants_mod::autoc_opt;
  using comorph_constants_mod::coef_auto;
  using comorph_constants_mod::q_cl_auto;
  using comorph_constants_mod::drag_coef_par;
  using comorph_constants_mod::rho_rim;
  using comorph_constants_mod::par_gen_mass_fac;
  using comorph_constants_mod::wind_w_fac;
  using comorph_constants_mod::wind_w_buoy_fac;
  using comorph_constants_mod::par_gen_core_fac;
  using comorph_constants_mod::ent_coef;
  using comorph_constants_mod::overlap_power;
  using comorph_constants_mod::min_cmr;
  using comorph_constants_mod::max_cmr;
  using comorph_constants_mod::hetnuc_temp;
  using comorph_constants_mod::drag_coef_cond;
  using comorph_constants_mod::vent_factor;
  using comorph_constants_mod::col_eff_coef;
  [[maybe_unused]] int i_field = uninit_value<int>();
  comorph_timestep = static_cast<float>(um_timestep);
  nx_full = row_length;
  ny_full = rows;
  k_bot_conv = 1;
  k_top_conv = n_conv_levels;
  k_top_init = (bl_levels - 1);
  n_tracers = ntra_fld;
  l_cv_cloudfrac = ((i_cld_vn == i_cld_pc2));
  l_approx_dry_adiabat = true;
  l_tracer_scav = (l_ukca && l_ukca_plume_scav);
  l_calc_mfw_cape = true;
  l_calc_cape = ((model_type == mt_single_column));
  l_calc_ccb_cct = ((model_type == mt_single_column));
  gravity = static_cast<float>(g);
  melt_temp = static_cast<float>(tm);
  r_dry = static_cast<float>(r);
  r_vap = static_cast<float>(rv);
  cp_dry = static_cast<float>(cp);
  l_con_ref = static_cast<float>(lc);
  l_fus_ref = static_cast<float>(lf);
  rho_liq = static_cast<float>(um_rho_liq);
  rho_ice = static_cast<float>(um_rho_ice);
  if (l_mr_physics) {
    cp_vap = zero;
    cp_liq = zero;
    cp_ice = zero;
  } else {
    cp_vap = static_cast<float>(cp);
    cp_liq = static_cast<float>(cp);
    cp_ice = static_cast<float>(cp);
  }
  params_cl.i_sg = i_sg_frac_liq;
  params_cf.i_sg = i_sg_frac_ice;
  params_snow.i_sg = i_sg_frac_ice;
  if (l_mcr_precfrac) {
    params_rain.i_sg = i_sg_frac_prec;
    if (l_subgrid_graupel_frac) {
      params_graup.i_sg = i_sg_frac_prec;
    } else {
      params_graup.i_sg = i_sg_homog;
    }
  } else {
    params_rain.i_sg = i_sg_homog;
    params_graup.i_sg = i_sg_homog;
  }
  tracer_positive = A1<lg>(1, n_tracers);
  { const int _e1 = n_tracers;
  for (i_field = 1; i_field <= _e1; ++i_field) {
    tracer_positive(i_field) = true;
  } }
  n_dndraft_types = n_dndraft_types_um;
  par_radius_evol_method = par_radius_evol_method_um;
  par_gen_pert_fac = static_cast<float>(par_gen_pert_fac_um);
  par_gen_rhpert = static_cast<float>(par_gen_rhpert_um);
  l_core_ent_cmr = l_core_ent_cmr_um;
  core_ent_fac = static_cast<float>(core_ent_fac_um);
  cf_conv_fac = static_cast<float>(cf_conv_fac_um);
  autoc_opt = autoc_opt_um;
  coef_auto = static_cast<float>(coef_auto_um);
  q_cl_auto = static_cast<float>(q_cl_auto_um);
  drag_coef_par = static_cast<float>(drag_coef_par_um);
  par_gen_mass_fac = static_cast<float>(par_gen_mass_fac_um);
  wind_w_fac = static_cast<float>(wind_w_fac_um);
  wind_w_buoy_fac = static_cast<float>(wind_w_buoy_fac_um);
  par_gen_core_fac = static_cast<float>(par_gen_core_fac_um);
  ent_coef = static_cast<float>(ent_coef_um);
  overlap_power = static_cast<float>(overlap_power_um);
  min_cmr = static_cast<float>(min_cmr_um);
  max_cmr = static_cast<float>(max_cmr_um);
  rho_rim = static_cast<float>(rho_rim_um);
  if ((std::abs(tdep_n_cl) > 0.0)) {
    params_cl.fac_tdep_n = (one / static_cast<float>(tdep_n_cl));
  } else {
    params_cl.fac_tdep_n = zero;
  }
  if ((std::abs(tdep_n_cf) > 0.0)) {
    params_cf.fac_tdep_n = (-(one / static_cast<float>(tdep_n_cf)));
  } else {
    params_cf.fac_tdep_n = zero;
  }
  hetnuc_temp = static_cast<float>(hetnuc_temp_um);
  params_cf.area_coef = static_cast<float>(cf_area_coef_um);
  params_snow.area_coef = static_cast<float>(cf_area_coef_um);
  drag_coef_cond = static_cast<float>(drag_coef_cond_um);
  vent_factor = static_cast<float>(vent_factor_um);
  col_eff_coef = static_cast<float>(col_eff_coef_um);
  params_cl.n = static_cast<float>(nconc_cl);
  params_cf.n = static_cast<float>(nconc_cf);
  params_rain.n = static_cast<float>(nconc_rain);
  params_snow.n = static_cast<float>(nconc_snow);
  params_graup.n = static_cast<float>(nconc_graup);
  indi_thresh = zero;
  return;
}

}  // namespace lfric::physics::cm
