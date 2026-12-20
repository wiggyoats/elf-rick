// calc_turb_len (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_turb_len.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/cv_run_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_um_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"

namespace lfric::physics::cm {

// calc_turb_len (calc_turb_len.f90 lines 31-364)
void calc_turb_len(double* zh_eff_p, double* z_theta_p, double* z_rho_p, double* rho_wet_th_p, double* m_v_p, double* rhokm_p, double* bl_w_var_p, double* ls_rain_p, double* ls_snow_p, double* w_p, double* delta_x_p, double* delta_y_p, double* turb_len_p, double* par_radius_amp_um_p) {
  using atm_fields_bounds_mod::pdims;
  using atm_fields_bounds_mod::tdims;
  using atm_fields_bounds_mod::tdims_s;
  using atm_fields_bounds_mod::wdims_s;
  using nlsizes_namelist_mod::bl_levels;
  using cv_run_mod::w_cape_limit;
  using comorph_um_namelist_mod::par_radius_init_method;
  using comorph_um_namelist_mod::rain_dependence;
  using comorph_um_namelist_mod::qfacrain_dependence;
  using comorph_um_namelist_mod::w_dependence;
  using comorph_um_namelist_mod::linear_qfacrain_dep;
  using comorph_um_namelist_mod::par_radius_knob;
  using comorph_um_namelist_mod::par_radius_knob_max;
  using comorph_um_namelist_mod::par_radius_ppn_max;
  using comorph_um_namelist_mod::l_resdep_precipramp;
  using comorph_um_namelist_mod::dx_ref;
  using comorph_um_namelist_mod::turb_len_fac;
  using comorph_um_namelist_mod::min_radius_fac;
  using comorph_um_namelist_mod::ass_min_radius;
  using cv_param_mod::refqsat;
  V2<double> zh_eff{zh_eff_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V3<double> z_theta{z_theta_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V3<double> z_rho{z_rho_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, pdims.k_start, (pdims.k_end) - (pdims.k_start) + 1};
  V3<double> rho_wet_th{rho_wet_th_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, ((tdims.k_end - 1)) - (1) + 1};
  V3<double> m_v{m_v_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, tdims_s.k_start, (tdims_s.k_end) - (tdims_s.k_start) + 1};
  V3<double> rhokm{rhokm_p, tdims_s.i_start, (tdims_s.i_end) - (tdims_s.i_start) + 1, tdims_s.j_start, (tdims_s.j_end) - (tdims_s.j_start) + 1, 0, ((bl_levels - 1)) - (0) + 1};
  V3<double> bl_w_var{bl_w_var_p, tdims.i_start, (tdims.i_end) - (tdims.i_start) + 1, tdims.j_start, (tdims.j_end) - (tdims.j_start) + 1, 1, (tdims.k_end) - (1) + 1};
  V2<double> ls_rain{ls_rain_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> ls_snow{ls_snow_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V3<double> w{w_p, wdims_s.i_start, (wdims_s.i_end) - (wdims_s.i_start) + 1, wdims_s.j_start, (wdims_s.j_end) - (wdims_s.j_start) + 1, wdims_s.k_start, (wdims_s.k_end) - (wdims_s.k_start) + 1};
  V2<double> delta_x{delta_x_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V2<double> delta_y{delta_y_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  V3<double> turb_len{turb_len_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1, 1, (bl_levels) - (1) + 1};
  V2<double> par_radius_amp_um{par_radius_amp_um_p, pdims.i_start, (pdims.i_end) - (pdims.i_start) + 1, pdims.j_start, (pdims.j_end) - (pdims.j_start) + 1};
  [[maybe_unused]] double ppnrate = uninit_value<double>();
  [[maybe_unused]] A2<double> rainfac(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A2<double> qfac(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A2<double> mv_bl_mean(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A2<double> dxfac(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A2<int> ktop(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A2<double> w_fac(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] A2<double> w_max(pdims.i_start, pdims.i_end, pdims.j_start, pdims.j_end);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  { const int _e1 = (bl_levels - 1);
  for (k = 1; k <= _e1; ++k) {
    { const int _e2 = pdims.j_end;
    for (j = pdims.j_start; j <= _e2; ++j) {
      { const int _e3 = pdims.i_end;
      for (i = pdims.i_start; i <= _e3; ++i) {
        turb_len(i, j, k) = (((rhokm(i, j, k) / rho_wet_th(i, j, k))) / std::sqrt(bl_w_var(i, j, k)));
      } }
    } }
  } }
  { const int _e4 = pdims.j_end;
  for (j = pdims.j_start; j <= _e4; ++j) {
    { const int _e5 = pdims.i_end;
    for (i = pdims.i_start; i <= _e5; ++i) {
      turb_len(i, j, bl_levels) = 0.0;
    } }
  } }
  { const int _e6 = bl_levels;
  for (k = 1; k <= _e6; ++k) {
    { const int _e7 = pdims.j_end;
    for (j = pdims.j_start; j <= _e7; ++j) {
      { const int _e8 = pdims.i_end;
      for (i = pdims.i_start; i <= _e8; ++i) {
        turb_len(i, j, k) = fmax2((turb_len_fac * turb_len(i, j, k)), fmin2((min_radius_fac * z_theta(i, j, k)), ass_min_radius));
      } }
    } }
  } }
  if (((((par_radius_init_method == rain_dependence) || (par_radius_init_method == qfacrain_dependence)) || (par_radius_init_method == w_dependence)) || (par_radius_init_method == linear_qfacrain_dep))) {
    { const int _e9 = pdims.j_end;
    for (j = pdims.j_start; j <= _e9; ++j) {
      { const int _e10 = pdims.i_end;
      for (i = pdims.i_start; i <= _e10; ++i) {
        w_fac(i, j) = 1.0;
        qfac(i, j) = 1.0;
        rainfac(i, j) = 1.0;
        dxfac(i, j) = 1.0;
      } }
    } }
    if ((((par_radius_init_method == qfacrain_dependence) || (par_radius_init_method == w_dependence)) || (par_radius_init_method == linear_qfacrain_dep))) {
      { const int _e11 = pdims.j_end;
      for (j = pdims.j_start; j <= _e11; ++j) {
        { const int _e12 = pdims.i_end;
        for (i = pdims.i_start; i <= _e12; ++i) {
          mv_bl_mean(i, j) = (m_v(i, j, 1) * z_rho(i, j, 2));
          ktop(i, j) = 2;
        } }
        { const int _e13 = bl_levels;
        for (k = 2; k <= _e13; ++k) {
          { const int _e14 = pdims.i_end;
          for (i = pdims.i_start; i <= _e14; ++i) {
            if ((z_rho(i, j, (k + 1)) <= zh_eff(i, j))) {
              mv_bl_mean(i, j) = (mv_bl_mean(i, j) + (m_v(i, j, k) * ((z_rho(i, j, (k + 1)) - z_rho(i, j, k)))));
              ktop(i, j) = (k + 1);
            }
          } }
        } }
        { const int _e15 = pdims.i_end;
        for (i = pdims.i_start; i <= _e15; ++i) {
          mv_bl_mean(i, j) = (mv_bl_mean(i, j) / z_rho(i, j, ktop(i, j)));
        } }
      } }
      if ((par_radius_init_method == linear_qfacrain_dep)) {
        { const int _e16 = pdims.j_end;
        for (j = pdims.j_start; j <= _e16; ++j) {
          { const int _e17 = pdims.i_end;
          for (i = pdims.i_start; i <= _e17; ++i) {
            qfac(i, j) = (2.0 + (1.25 * fmax2((-1.0), (100.0 * (((0.5 * refqsat) - mv_bl_mean(i, j)))))));
          } }
        } }
      } else {
        { const int _e18 = pdims.j_end;
        for (j = pdims.j_start; j <= _e18; ++j) {
          { const int _e19 = pdims.i_end;
          for (i = pdims.i_start; i <= _e19; ++i) {
            qfac(i, j) = (refqsat / mv_bl_mean(i, j));
          } }
        } }
      }
    }
    if (l_resdep_precipramp) {
      { const int _e20 = pdims.j_end;
      for (j = pdims.j_start; j <= _e20; ++j) {
        { const int _e21 = pdims.i_end;
        for (i = pdims.i_start; i <= _e21; ++i) {
          dxfac(i, j) = (fmax2(delta_x(i, j), delta_y(i, j)) / dx_ref);
        } }
      } }
    }
    { const int _e22 = pdims.j_end;
    for (j = pdims.j_start; j <= _e22; ++j) {
      { const int _e23 = pdims.i_end;
      for (i = pdims.i_start; i <= _e23; ++i) {
        ppnrate = ((dxfac(i, j) * qfac(i, j)) * ((ls_rain(i, j) + ls_snow(i, j))));
        rainfac(i, j) = (1.0 + (((((par_radius_knob_max / par_radius_knob)) - 1.0)) * fmin2(1.0, (ppnrate / par_radius_ppn_max))));
      } }
    } }
    if ((par_radius_init_method == w_dependence)) {
      { const int _e24 = pdims.j_end;
      for (j = pdims.j_start; j <= _e24; ++j) {
        { const int _e25 = pdims.i_end;
        for (i = pdims.i_start; i <= _e25; ++i) {
          w_max(i, j) = 0.0;
        } }
        { const int _e26 = tdims.k_end;
        for (k = 1; k <= _e26; ++k) {
          { const int _e27 = pdims.i_end;
          for (i = pdims.i_start; i <= _e27; ++i) {
            if ((z_theta(i, j, k) < 8000.0)) w_max(i, j) = fmax2(w_max(i, j), w(i, j, k));
          } }
        } }
        { const int _e28 = pdims.i_end;
        for (i = pdims.i_start; i <= _e28; ++i) {
          w_fac(i, j) = (1.0 + (fmax2(0.0, (w_max(i, j) - w_cape_limit)) * 3.0));
        } }
      } }
    }
    { const int _e29 = pdims.j_end;
    for (j = pdims.j_start; j <= _e29; ++j) {
      { const int _e30 = pdims.i_end;
      for (i = pdims.i_start; i <= _e30; ++i) {
        par_radius_amp_um(i, j) = (par_radius_knob * fmax2(w_fac(i, j), rainfac(i, j)));
      } }
    } }
  } else {
    { const int _e31 = pdims.j_end;
    for (j = pdims.j_start; j <= _e31; ++j) {
      { const int _e32 = pdims.i_end;
      for (i = pdims.i_start; i <= _e32; ++i) {
        par_radius_amp_um(i, j) = 1.0;
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
