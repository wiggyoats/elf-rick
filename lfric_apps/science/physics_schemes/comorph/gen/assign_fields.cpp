// assign_fields (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/assign_fields.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/um/modules/umprintmgr.hpp"
#include "science/physics_schemes/comorph/gen/raise_error.hpp"

namespace lfric::physics::cm {

// assign_fields (assign_fields.f90 lines 31-533)
void assign_fields(double* z_theta_p, double* z_rho_p, double* p_layer_centres_p, double* p_layer_boundaries_p, double* r_theta_levels_p, double* rho_dry_th_p, double* w_var_rh_p, double* ftl_p, double* fqw_p, double* fu_rh_p, double* fv_rh_p, double* turb_len_p, double* par_radius_amp_um_p, double* zh_homog_p, double* cca_p, double* ccw_p, double* frac_bulk_conv_p, double* u_th_n_p, double* v_th_n_p, double* w_p, double* temperature_n_p, double* m_v_p, double* m_cl_p, double* m_cf_p, double* m_cf2_p, double* m_r_p, double* m_gr_p, double* cf_liquid_n_p, double* cf_frozen_n_p, double* bulk_cf_n_p, double* u_th_np1_p, double* v_th_np1_p, double* w_work_p, double* theta_star_p, double* q_star_p, double* qcl_star_p, double* qcf_star_p, double* qcf2_star_p, double* qrain_star_p, double* qgraup_star_p, double* cf_liquid_star_p, double* cf_frozen_star_p, double* bulk_cf_star_p, double* precfrac_star_p, lg l_temporary_snow, lg l_temporary_rain, lg l_temporary_graup, A3<double>& q_snow_work, A3<double>& q_rain_work, A3<double>& q_graup_work, grid_type& grid, turb_type& turb, cloudfracs_type& cloudfracs, fields_type& fields_n, fields_type& fields_np1) {
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::tdims_s;
  using atm_fields_bounds_mod::tdims_l;
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::wdims;
  using atm_fields_bounds_mod::wdims_s;
  using nlsizes_namelist_mod::bl_levels;
  using mphys_inputs_mod::l_mcr_qcf2;
  using mphys_inputs_mod::l_mcr_qrain;
  using mphys_inputs_mod::l_mcr_qgraup;
  using comorph_constants_mod::l_cv_rain;
  using comorph_constants_mod::l_cv_cf;
  using comorph_constants_mod::l_cv_snow;
  using comorph_constants_mod::l_cv_graup;
  using comorph_constants_mod::l_cv_cloudfrac;
  using comorph_constants_mod::l_turb_par_gen;
  using comorph_constants_mod::i_convcloud;
  using comorph_constants_mod::i_convcloud_bulkonly;
  using comorph_constants_mod::i_convcloud_liqonly;
  using comorph_constants_mod::i_convcloud_mph;
  using umprintmgr::newline;
  V3<double> z_theta{z_theta_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> z_rho{z_rho_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, pdims.k_start, (pdims.k_end) - (pdims.k_start) + 1};
  V3<double> p_layer_centres{p_layer_centres_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, tdims.k_start, (tdims.k_end) - (tdims.k_start) + 1};
  V3<double> p_layer_boundaries{p_layer_boundaries_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, pdims.k_start, ((pdims.k_end + 1)) - (pdims.k_start) + 1};
  V3<double> r_theta_levels{r_theta_levels_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, 0, (tdims.k_end) - (0) + 1};
  V3<double> rho_dry_th{rho_dry_th_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, ((tdims.k_end - 1)) - (1) + 1};
  V3<double> w_var_rh{w_var_rh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels) - (1) + 1};
  V3<double> ftl{ftl_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels) - (1) + 1};
  V3<double> fqw{fqw_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels) - (1) + 1};
  V3<double> fu_rh{fu_rh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels) - (1) + 1};
  V3<double> fv_rh{fv_rh_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels) - (1) + 1};
  V3<double> turb_len{turb_len_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (bl_levels) - (1) + 1};
  V2<double> par_radius_amp_um{par_radius_amp_um_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> zh_homog{zh_homog_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V3<double> cca{cca_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> ccw{ccw_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> frac_bulk_conv{frac_bulk_conv_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> u_th_n{u_th_n_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, ((tdims.k_end - 1)) - (1) + 1};
  V3<double> v_th_n{v_th_n_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, ((tdims.k_end - 1)) - (1) + 1};
  V3<double> w{w_p, wdims_s.i_start, (wdims_s.i_end) - (wdims_s.i_start) + 1, wdims_s.j_start, (wdims_s.j_end) - (wdims_s.j_start) + 1, wdims_s.k_start, (wdims_s.k_end) - (wdims_s.k_start) + 1};
  V3<double> temperature_n{temperature_n_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> m_v{m_v_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, tdims_s.k_start, (tdims_s.k_end) - (tdims_s.k_start) + 1};
  V3<double> m_cl{m_cl_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, tdims_s.k_start, (tdims_s.k_end) - (tdims_s.k_start) + 1};
  V3<double> m_cf{m_cf_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, tdims_s.k_start, (tdims_s.k_end) - (tdims_s.k_start) + 1};
  V3<double> m_cf2{m_cf2_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, tdims_s.k_start, (tdims_s.k_end) - (tdims_s.k_start) + 1};
  V3<double> m_r{m_r_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, tdims_s.k_start, (tdims_s.k_end) - (tdims_s.k_start) + 1};
  V3<double> m_gr{m_gr_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, tdims_s.k_start, (tdims_s.k_end) - (tdims_s.k_start) + 1};
  V3<double> cf_liquid_n{cf_liquid_n_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, tdims_l.k_start, (tdims_l.k_end) - (tdims_l.k_start) + 1};
  V3<double> cf_frozen_n{cf_frozen_n_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, tdims_l.k_start, (tdims_l.k_end) - (tdims_l.k_start) + 1};
  V3<double> bulk_cf_n{bulk_cf_n_p, tdims_l.i_start, (tdims_l.i_end) - (tdims_l.i_start) + 1, tdims_l.j_start, (tdims_l.j_end) - (tdims_l.j_start) + 1, tdims_l.k_start, (tdims_l.k_end) - (tdims_l.k_start) + 1};
  V3<double> u_th_np1{u_th_np1_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, ((tdims.k_end - 1)) - (1) + 1};
  V3<double> v_th_np1{v_th_np1_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, ((tdims.k_end - 1)) - (1) + 1};
  V3<double> w_work{w_work_p, wdims.i_start, (wdims.i_end) - (wdims.i_start) + 1, wdims.j_start, (wdims.j_end) - (wdims.j_start) + 1, 1, (wdims.k_end) - (1) + 1};
  V3<double> theta_star{theta_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> q_star{q_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcl_star{qcl_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcf_star{qcf_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qcf2_star{qcf2_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qrain_star{qrain_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> qgraup_star{qgraup_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> cf_liquid_star{cf_liquid_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> cf_frozen_star{cf_frozen_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> bulk_cf_star{bulk_cf_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> precfrac_star{precfrac_star_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  const std::string routinename = "ASSIGN_FIELDS";
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] lg l_error = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  for (int _i1 = 1; _i1 <= 3; ++_i1)
    lb(_i1) = r_theta_levels.lb(_i1 - (1) + 1);
  grid.r_surf = V2<double>{&r_theta_levels(lb(1), lb(2), 0), lb(1), r_theta_levels.n1, lb(2), r_theta_levels.n2};  // hand
  grid.height_full = z_theta.view();
  grid.pressure_full = p_layer_centres.view();
  grid.height_half = z_rho.view();
  grid.pressure_half = p_layer_boundaries.view();
  grid.rho_dry = rho_dry_th.view();
  if (l_turb_par_gen) {
    turb.w_var = w_var_rh.view();
    turb.f_templ = ftl.view();
    turb.f_q_tot = fqw.view();
    turb.f_wind_u = fu_rh.view();
    turb.f_wind_v = fv_rh.view();
  }
  turb.lengthscale = turb_len.view();
  turb.par_radius_amp = V2<double>{&par_radius_amp_um(pdims.i_start, pdims.j_start), 1, (pdims.i_end) - (pdims.i_start) + 1, 1, (pdims.j_end) - (pdims.j_start) + 1};
  turb.z_bl_top = zh_homog.view();
  if ((!l_cv_cloudfrac)) {
    cloudfracs.frac_liq = cf_liquid_star.view();
    cloudfracs.frac_ice = cf_frozen_star.view();
    cloudfracs.frac_bulk = bulk_cf_star.view();
  }
  cloudfracs.frac_precip = precfrac_star.view();
  { const auto _c2 = i_convcloud;
  if (_c2 == i_convcloud_bulkonly) {
    cloudfracs.frac_bulk_conv = cca.view();
    cloudfracs.q_c_conv = ccw.view();
  }
  else if (_c2 == i_convcloud_liqonly) {
    cloudfracs.frac_bulk_conv = frac_bulk_conv.view();
    cloudfracs.frac_liq_conv = cca.view();
    cloudfracs.q_cl_conv = ccw.view();
  }
  else if (_c2 == i_convcloud_mph) {
    raise_fatal(std::string(routinename), std::string((std::string((std::string((std::string((std::string("Calling the CoMorph convection scheme with ") + std::string("separate convective liquid and ice cloud "))) + std::string(newline))) + std::string("fields, but the host-model currently only supports "))) + std::string("a single convective cloud fraction field."))));
  }
  }
  fields_n.wind_u = u_th_n.view();
  fields_n.wind_v = v_th_n.view();
  fields_n.wind_w = w.view();
  fields_np1.wind_u = u_th_np1.view();
  fields_np1.wind_v = v_th_np1.view();
  fields_np1.wind_w = w_work.view();
  fields_n.temperature = temperature_n.view();
  fields_np1.temperature = theta_star.view();
  fields_n.q_vap = m_v.view();
  fields_n.q_cl = m_cl.view();
  fields_np1.q_vap = q_star.view();
  fields_np1.q_cl = qcl_star.view();
  if (l_cv_cf) {
    if (l_mcr_qcf2) {
      fields_n.q_cf = m_cf2.view();
      fields_np1.q_cf = qcf2_star.view();
    } else {
      fields_n.q_cf = m_cf.view();
      fields_np1.q_cf = qcf_star.view();
    }
  }
  l_error = false;
  if (l_cv_snow) {
    throw std::runtime_error("assign_fields: lines 475-485 not ported (not run in the BOMEX reference)");
  }
  if (l_cv_rain) {
    if (l_temporary_rain) {
      fields_n.q_rain = q_rain_work.view();
      fields_np1.q_rain = q_rain_work.view();
    } else if (l_mcr_qrain) {
      fields_n.q_rain = m_r.view();
      fields_np1.q_rain = qrain_star.view();
    } else {
      l_error = true;
    }
  }
  if (l_cv_graup) {
    if (l_temporary_graup) {
      fields_n.q_graup = q_graup_work.view();
      fields_np1.q_graup = q_graup_work.view();
    } else if (l_mcr_qgraup) {
      fields_n.q_graup = m_gr.view();
      fields_np1.q_graup = qgraup_star.view();
    } else {
      l_error = true;
    }
  }
  if (l_error) {
    throw std::runtime_error("assign_fields: lines 515-517 not ported (not run in the BOMEX reference)");
  }
  if (l_cv_cloudfrac) {
    fields_n.cf_liq = cf_liquid_n.view();
    fields_n.cf_ice = cf_frozen_n.view();
    fields_n.cf_bulk = bulk_cf_n.view();
    fields_np1.cf_liq = cf_liquid_star.view();
    fields_np1.cf_ice = cf_frozen_star.view();
    fields_np1.cf_bulk = bulk_cf_star.view();
  }
  return;
}

}  // namespace lfric::physics::cm
