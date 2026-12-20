// fm_drag (HoC boundary layer and Smith cloud), ported from the preprocessed Fortran by hoc/f2c/f2c.py
#include "science/physics_schemes/hoc/gen/fm_drag.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/hoc/modules/c_surf.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"

namespace lfric::physics::hoc {

// fm_drag (fm_drag.f90 lines 49-460)
void fm_drag(int land_pts, int* land_index_p, int bl_levels, double* u_p_p, double* v_p_p, double* tl_p, double* qw_p, double* bt_gb_p, double* bq_gb_p, double* rho_wet_tq_p, double* z_uv_p, double* z_tq_p, double* z0m_p, double* zh_p, double* rib_surf_p, double* sil_orog_land_p, double* tau_fd_x_p, double* tau_fd_y_p) {
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::tdims;
  using bl_option_mod::on;
  using bl_option_mod::zero;
  using bl_option_mod::one;
  using bl_option_mod::one_half;
  using c_surf::ri_crit;
  const auto& pi = conversions_mod::pi_bl;
  using jules_surface_mod::fd_stability_dep;
  using jules_surface_mod::orog_drag_param;
  using jules_surface_mod::use_bulk_ri;
  using jules_surface_mod::fd_hill_option;
  using jules_surface_mod::steep_hill;
  using jules_surface_mod::low_hill;
  using jules_surface_mod::capped_lowhill;
  const auto& vkman = planet_constants_mod::vkman_bl;
  const auto& grcp = planet_constants_mod::grcp_bl;
  const auto& g = planet_constants_mod::g_bl;
  using stochastic_physics_run_mod::l_rp2;
  using stochastic_physics_run_mod::orog_drag_param_rp;
  using stochastic_physics_run_mod::rp_idx;
  using stochastic_physics_run_mod::i_rp_scheme;
  using stochastic_physics_run_mod::i_rp2b;
  V1<int> land_index{land_index_p, 1};
  V2<double> u_p{u_p_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, 1, (bl_levels)};
  V2<double> v_p{v_p_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, 1, (bl_levels)};
  V2<double> tl{tl_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  V2<double> qw{qw_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  V2<double> bt_gb{bt_gb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  V2<double> bq_gb{bq_gb_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  V2<double> rho_wet_tq{rho_wet_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  V2<double> z_uv{z_uv_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, 1, ((bl_levels + 1))};
  V2<double> z_tq{z_tq_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  V1<double> z0m{z0m_p, tdims.i_start};
  V1<double> zh{zh_p, tdims.i_start};
  V1<double> rib_surf{rib_surf_p, tdims.i_start};
  V1<double> sil_orog_land{sil_orog_land_p, 1};
  V2<double> tau_fd_x{tau_fd_x_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  V2<double> tau_fd_y{tau_fd_y_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, 1, (bl_levels)};
  const double alpha = 12.0;
  const double beta = one;
  const double fd_decay = 0.3333;
  const double max_ht_scale = 300.0;
  const double min_ht_scale = 100.0;
  const double pi_squared = (pi * pi);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "FM_DRAG";
  [[maybe_unused]] A1<double> h_m(1, land_pts);
  [[maybe_unused]] A1<double> u_hm(1, land_pts);
  [[maybe_unused]] A1<double> v_hm(1, land_pts);
  [[maybe_unused]] A1<double> tl_hm(1, land_pts);
  [[maybe_unused]] A1<double> qw_hm(1, land_pts);
  [[maybe_unused]] A1<double> rib(1, land_pts);
  [[maybe_unused]] A1<double> db_surf(1, land_pts);
  [[maybe_unused]] A1<double> fp_x(1, land_pts);
  [[maybe_unused]] A1<double> fp_y(1, land_pts);
  [[maybe_unused]] A1<int> k_for_buoy(1, land_pts);
  [[maybe_unused]] A1<int> land_index_i(1, land_pts);
  [[maybe_unused]] double zeta = uninit_value<double>();
  [[maybe_unused]] double height_fac = uninit_value<double>();
  [[maybe_unused]] double wta = uninit_value<double>();
  [[maybe_unused]] double wtb = uninit_value<double>();
  [[maybe_unused]] double tausx = uninit_value<double>();
  [[maybe_unused]] double tausy = uninit_value<double>();
  [[maybe_unused]] double fp_x_low = uninit_value<double>();
  [[maybe_unused]] double fp_y_low = uninit_value<double>();
  [[maybe_unused]] double fp_x_steep = uninit_value<double>();
  [[maybe_unused]] double fp_y_steep = uninit_value<double>();
  [[maybe_unused]] double rib_fn = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((l_rp2 && (i_rp_scheme == i_rp2b))) {
    orog_drag_param = orog_drag_param_rp(rp_idx);
  }
  { const int _e1 = bl_levels;
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = tdims.i_end;
    for (i = tdims.i_start; i <= _e2; ++i) {
      tau_fd_x(i, k) = zero;
      tau_fd_y(i, k) = zero;
    } }
  } }
  if ((land_pts > 0)) {
    { const int _e3 = land_pts;
    for (l = 1; l <= _e3; ++l) {
      i = land_index(l);
      land_index_i(l) = i;
      h_m(l) = fmin2(max_ht_scale, (fd_decay * zh(i)));
      h_m(l) = fmax2(min_ht_scale, h_m(l));
      k_for_buoy(l) = 0;
      u_hm(l) = zero;
      v_hm(l) = zero;
      tl_hm(l) = zero;
      qw_hm(l) = zero;
      rib(l) = zero;
    } }
    { const int _e4 = bl_levels;
    for (k = 2; k <= _e4; ++k) {
      { const int _e5 = land_pts;
      for (l = 1; l <= _e5; ++l) {
        i = land_index_i(l);
        if (((h_m(l) <= z_uv(i, k)) && (h_m(l) >= z_uv(i, (k - 1))))) {
          k_for_buoy(l) = (k - 1);
          wta = (((h_m(l) - z_uv(i, (k - 1)))) / ((z_uv(i, k) - z_uv(i, (k - 1)))));
          wtb = (((z_uv(i, k) - h_m(l))) / ((z_uv(i, k) - z_uv(i, (k - 1)))));
          u_hm(l) = ((wta * u_p(i, k)) + (wtb * u_p(i, (k - 1))));
          v_hm(l) = ((wta * v_p(i, k)) + (wtb * v_p(i, (k - 1))));
        }
      } }
    } }
    if ((fd_stability_dep == use_bulk_ri)) {
      { const int _e6 = bl_levels;
      for (k = 2; k <= _e6; ++k) {
        { const int _e7 = land_pts;
        for (l = 1; l <= _e7; ++l) {
          i = land_index_i(l);
          if (((h_m(l) <= z_tq(i, k)) && (h_m(l) >= z_tq(i, (k - 1))))) {
            wta = (((h_m(l) - z_tq(i, (k - 1)))) / ((z_tq(i, k) - z_tq(i, (k - 1)))));
            wtb = (((z_tq(i, k) - h_m(l))) / ((z_tq(i, k) - z_tq(i, (k - 1)))));
            tl_hm(l) = ((wta * tl(i, k)) + (wtb * tl(i, (k - 1))));
            qw_hm(l) = ((wta * qw(i, k)) + (wtb * qw(i, (k - 1))));
          }
        } }
      } }
      { const int _e8 = land_pts;
      for (l = 1; l <= _e8; ++l) {
        if ((k_for_buoy(l) > 1)) {
          k = k_for_buoy(l);
          i = land_index_i(l);
          db_surf(l) = (((rib_surf(i) * z_tq(i, 1)) * (((u_p(i, 1) * u_p(i, 1)) + (v_p(i, 1) * v_p(i, 1))))) / ((z_uv(i, 1) * z_uv(i, 1))));
          rib(l) = ((h_m(l) * (((g * (((bt_gb(i, k) * (((tl_hm(l) - tl(i, 1)) + (grcp * ((h_m(l) - z_tq(i, 1))))))) + (bq_gb(i, k) * ((qw_hm(l) - qw(i, 1))))))) + db_surf(l)))) / fmax2(1.0e-12, (((u_hm(l) * u_hm(l)) + (v_hm(l) * v_hm(l))))));
        }
      } }
    }
    { const int _e9 = land_pts;
    for (l = 1; l <= _e9; ++l) {
      i = land_index_i(l);
      if ((fd_stability_dep >= on)) {
        if ((fd_stability_dep == use_bulk_ri)) {
          rib_fn = (one - (rib(l) / ri_crit));
        } else {
          rib_fn = (one - (rib_surf(i) / ri_crit));
        }
        if ((rib_fn > one)) rib_fn = one;
        if ((rib_fn < zero)) rib_fn = zero;
      } else {
        rib_fn = one;
      }
      zeta = std::log((h_m(l) / z0m(i)));
      if ((fd_hill_option == low_hill)) {
        tausx = (((((vkman / zeta)) * ((vkman / zeta))) * u_hm(l)) * std::sqrt(((u_hm(l) * u_hm(l)) + (v_hm(l) * v_hm(l)))));
        tausy = (((((vkman / zeta)) * ((vkman / zeta))) * v_hm(l)) * std::sqrt(((u_hm(l) * u_hm(l)) + (v_hm(l) * v_hm(l)))));
        fp_x(l) = (((((((rho_wet_tq(i, 1) * alpha) * beta) * pi_squared) * sil_orog_land(l)) * sil_orog_land(l)) * rib_fn) * tausx);
        fp_y(l) = (((((((rho_wet_tq(i, 1) * alpha) * beta) * pi_squared) * sil_orog_land(l)) * sil_orog_land(l)) * rib_fn) * tausy);
      } else if ((fd_hill_option == steep_hill)) {
        tausx = (u_hm(l) * std::sqrt(((u_hm(l) * u_hm(l)) + (v_hm(l) * v_hm(l)))));
        tausy = (v_hm(l) * std::sqrt(((u_hm(l) * u_hm(l)) + (v_hm(l) * v_hm(l)))));
        fp_x(l) = (((((one_half * rho_wet_tq(i, 1)) * orog_drag_param) * sil_orog_land(l)) * rib_fn) * tausx);
        fp_y(l) = (((((one_half * rho_wet_tq(i, 1)) * orog_drag_param) * sil_orog_land(l)) * rib_fn) * tausy);
      } else if ((fd_hill_option == capped_lowhill)) {
        tausx = (u_hm(l) * std::sqrt(((u_hm(l) * u_hm(l)) + (v_hm(l) * v_hm(l)))));
        tausy = (v_hm(l) * std::sqrt(((u_hm(l) * u_hm(l)) + (v_hm(l) * v_hm(l)))));
        fp_x_steep = (((((one_half * rho_wet_tq(i, 1)) * orog_drag_param) * sil_orog_land(l)) * rib_fn) * tausx);
        fp_y_steep = (((((one_half * rho_wet_tq(i, 1)) * orog_drag_param) * sil_orog_land(l)) * rib_fn) * tausy);
        tausx = ((((vkman / zeta)) * ((vkman / zeta))) * tausx);
        tausy = ((((vkman / zeta)) * ((vkman / zeta))) * tausy);
        fp_x_low = (((((((rho_wet_tq(i, 1) * alpha) * beta) * pi_squared) * sil_orog_land(l)) * sil_orog_land(l)) * rib_fn) * tausx);
        fp_y_low = (((((((rho_wet_tq(i, 1) * alpha) * beta) * pi_squared) * sil_orog_land(l)) * sil_orog_land(l)) * rib_fn) * tausy);
        fp_x(l) = fmin2(fp_x_low, fp_x_steep);
        fp_y(l) = fmin2(fp_y_low, fp_y_steep);
      }
      tau_fd_x(i, 1) = fp_x(l);
      tau_fd_y(i, 1) = fp_y(l);
    } }
    { const int _e10 = bl_levels;
    for (k = 2; k <= _e10; ++k) {
      { const int _e11 = land_pts;
      for (l = 1; l <= _e11; ++l) {
        i = land_index_i(l);
        height_fac = std::exp(fmin2((z_tq(i, (k - 1)) / h_m(l)), 80.0));
        tau_fd_x(i, k) = (tau_fd_x(i, 1) / height_fac);
        tau_fd_y(i, k) = (tau_fd_y(i, 1) / height_fac);
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::hoc
