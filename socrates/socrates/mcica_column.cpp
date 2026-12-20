// mcica_column (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/mcica_column.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/set_n_source_coeff.hpp"
#include "physics/socrates/two_coeff.hpp"
#include "physics/socrates/two_coeff_fast_lw.hpp"
#include "physics/socrates/ir_source.hpp"
#include "physics/socrates/column_solver.hpp"
#include "physics/socrates/calc_actinic_flux_mod.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// mcica_column (mcica_column.f90 lines 32-636)
void mcica_column(int& ierr, strctrl& control, strcld& cld, strbound& bound, int n_profile, int n_layer, int i_2stream, int i_solver, int i_scatter_method, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* flux_inc_down_p, double* flux_inc_direct_p, double* sec_0_p, double* diffuse_albedo_p, double* direct_albedo_p, double* d_planck_flux_surface_p, strsphgeo& sph, str_ss_prop& ss_prop, int n_cloud_top, int index_subcol, double* flux_direct_p, double* flux_total_p, lg l_actinic, double* actinic_flux_p, lg l_clear, double* flux_direct_clear_p, double* flux_total_clear_p, double* actinic_flux_clear_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_source_coeff, int nd_cloud_type) {
  using rad_pcf::ip_direct_csr_scaling;
  using rad_pcf::ip_direct_noscaling;
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_no_scatter_abs;
  using rad_pcf::ip_no_scatter_ext;
  using rad_pcf::ip_scatter_approx;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_scatter_full;
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck_2(diff_planck_2_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> flux_inc_direct(flux_inc_direct_p, 1, nd_profile);
  Fa<double, 1> sec_0(sec_0_p, 1, nd_profile);
  Fa<double, 1> diffuse_albedo(diffuse_albedo_p, 1, nd_profile);
  Fa<double, 1> direct_albedo(direct_albedo_p, 1, nd_profile);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> actinic_flux(actinic_flux_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> flux_direct_clear(flux_direct_clear_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_total_clear(flux_total_clear_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> actinic_flux_clear(actinic_flux_clear_p, 1, nd_profile, 1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "MCICA_COLUMN";
  [[maybe_unused]] int n_source_coeff = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> trans; trans.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> reflect; reflect.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> trans_0; trans_0.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> trans_0_dir; trans_0_dir.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 3> source_coeff; source_coeff.allocate(1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  [[maybe_unused]] Fal<double, 2> s_down; s_down.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> s_up; s_up.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> trans_temp; trans_temp.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 2> reflect_temp; reflect_temp.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 2> trans_0_temp; trans_0_temp.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 2> trans_0_temp_dir; trans_0_temp_dir.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 3> source_coeff_temp; source_coeff_temp.allocate(1, nd_profile, 1, 1, 1, nd_source_coeff);
  [[maybe_unused]] Fal<int, 2> n_list; n_list.allocate(1, nd_layer, 1, nd_cloud_type);
  [[maybe_unused]] Fal<int, 3> l_list; l_list.allocate(1, nd_profile, 1, nd_layer, 1, nd_cloud_type);
  [[maybe_unused]] Fal<int, 2> n_list_sph; n_list_sph.allocate(1, nd_layer, 1, nd_cloud_type);
  [[maybe_unused]] Fal<int, 3> l_list_sph; l_list_sph.allocate(1, nd_profile, 1, nd_layer, 1, nd_cloud_type);
  [[maybe_unused]] Fal<double, 2> tau_gathered; tau_gathered.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 2> tau_gathered_dir; tau_gathered_dir.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 2> omega_gathered; omega_gathered.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 2> asymmetry_gathered; asymmetry_gathered.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<double, 1> sec_0_gathered; sec_0_gathered.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 2> path_div_gathered; path_div_gathered.allocate(1, nd_profile, 1, 1);
  [[maybe_unused]] Fal<lg, 2> l_mask; l_mask.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> tau_abs;
  [[maybe_unused]] int path_base = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  n_source_coeff = set_n_source_coeff(isolir, l_ir_source_quad);
  if ((((i_scatter_method == ip_scatter_full)) || ((i_scatter_method == ip_scatter_approx)))) {
    two_coeff(ierr, control, n_profile, 1, (n_cloud_top - 1), i_2stream, ss_prop.phase_fnc_clr.p, ss_prop.omega_clr.p, ss_prop.tau_clr_dir.p, ss_prop.tau_clr.p, isolir, sec_0.p, sph.common.path_div.p, trans.p, reflect.p, trans_0_dir.p, trans_0.p, source_coeff.p, nd_profile, 1, nd_layer_clr, 1, nd_layer, nd_source_coeff);
    two_coeff(ierr, control, n_profile, n_cloud_top, n_layer, i_2stream, ss_prop.phase_fnc.sec<3>(RG(ss_prop.phase_fnc.lbound(1), ss_prop.phase_fnc.ubound(1), 1), RG(ss_prop.phase_fnc.lbound(2), ss_prop.phase_fnc.ubound(2), 1), RG(ss_prop.phase_fnc.lbound(3), ss_prop.phase_fnc.ubound(3), 1), IX(0)).p, ss_prop.omega.sec<2>(RG(ss_prop.omega.lbound(1), ss_prop.omega.ubound(1), 1), RG(ss_prop.omega.lbound(2), ss_prop.omega.ubound(2), 1), IX(0)).p, ss_prop.tau_dir.sec<2>(RG(ss_prop.tau_dir.lbound(1), ss_prop.tau_dir.ubound(1), 1), RG(ss_prop.tau_dir.lbound(2), ss_prop.tau_dir.ubound(2), 1), IX(0)).p, ss_prop.tau.sec<2>(RG(ss_prop.tau.lbound(1), ss_prop.tau.ubound(1), 1), RG(ss_prop.tau.lbound(2), ss_prop.tau.ubound(2), 1), IX(0)).p, isolir, sec_0.p, sph.common.path_div.p, trans.p, reflect.p, trans_0_dir.p, trans_0.p, source_coeff.p, nd_profile, id_ct, nd_layer, 1, nd_layer, nd_source_coeff);
  } else if ((((i_scatter_method == ip_no_scatter_abs)) || ((i_scatter_method == ip_no_scatter_ext)))) {
    two_coeff_fast_lw(n_profile, 1, (n_cloud_top - 1), l_ir_source_quad, ss_prop.tau_clr.p, trans.p, source_coeff.p, nd_profile, nd_layer, 1, nd_layer_clr, nd_source_coeff);
    two_coeff_fast_lw(n_profile, n_cloud_top, n_layer, l_ir_source_quad, ss_prop.tau.sec<2>(RG(ss_prop.tau.lbound(1), ss_prop.tau.ubound(1), 1), RG(ss_prop.tau.lbound(2), ss_prop.tau.ubound(2), 1), IX(0)).p, trans.p, source_coeff.p, nd_profile, nd_layer, id_ct, nd_layer, nd_source_coeff);
    { const int _e1 = n_layer;
    for (i = 1; i <= _e1; ++i) {
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        reflect(l, i) = 0.0e+00;
      } }
    } }
  }
  if (l_actinic) {
    tau_abs.allocate(1, nd_profile, 1, nd_layer);
    { const int _e3 = (n_cloud_top - 1);
    for (i = 1; i <= _e3; ++i) {
      { const int _e4 = n_profile;
      for (l = 1; l <= _e4; ++l) {
        tau_abs(l, i) = (ss_prop.tau_clr(l, i) * ((1.0 - ss_prop.omega_clr(l, i))));
      } }
    } }
    { const int _e5 = n_layer;
    for (i = n_cloud_top; i <= _e5; ++i) {
      { const int _e6 = n_profile;
      for (l = 1; l <= _e6; ++l) {
        tau_abs(l, i) = (ss_prop.tau(l, i, 0) * ((1.0 - ss_prop.omega(l, i, 0))));
      } }
    } }
  }
  if (l_clear) {
    if ((isolir == ip_infra_red)) {
      ir_source(n_profile, 1, n_layer, source_coeff.p, diff_planck.p, l_ir_source_quad, diff_planck_2.p, s_down.p, s_up.p, nd_profile, nd_layer, nd_source_coeff);
    }
    column_solver(ierr, control, bound, sph.common, sph.clear, n_profile, n_layer, i_scatter_method, i_solver, trans.p, reflect.p, trans_0_dir.p, trans_0.p, source_coeff.p, isolir, flux_inc_direct.p, flux_inc_down.p, s_down.p, s_up.p, diffuse_albedo.p, direct_albedo.p, d_planck_flux_surface.p, l_scale_solar, adjust_solar_ke.p, flux_direct_clear.p, flux_total_clear.p, nd_profile, nd_layer, nd_source_coeff);
    if (l_actinic) {
      calc_actinic_flux(control, sph.clear, sph.common, n_profile, n_layer, tau_abs.p, flux_total_clear.p, flux_direct_clear.p, sec_0.p, l_scale_solar, adjust_solar_ke.p, actinic_flux_clear.p, nd_profile, nd_layer);
    }
  }
  {
    const auto _l14 = fview(l_mask);
    for (int _i8 = 1; _i8 <= _l14.ext[1]; ++_i8)
      for (int _i7 = 1; _i7 <= _l14.ext[0]; ++_i7)
        _l14.at(_i7, _i8) = false;
  }
  if ((isolir == ip_solar)) {
    { const int _e15 = cld.n_cloud_type;
    for (k = 1; k <= _e15; ++k) {
      { const int _e16 = n_layer;
      for (i = n_cloud_top; i <= _e16; ++i) {
        n_list(i, k) = 0;
        { const int _e17 = n_profile;
        for (l = 1; l <= _e17; ++l) {
          if (((cld.c_sub(l, i, index_subcol, k) * cld.frac_cloud(l, i, k)) > 0.0)) {
            n_list(i, k) = (n_list(i, k) + 1);
            l_list(n_list(i, k), i, k) = l;
            trans(l, i) = 0.0;
            reflect(l, i) = 0.0;
            trans_0(l, i) = 0.0;
            trans_0_dir(l, i) = 0.0;
            if (l_actinic) {
              l_mask(l, i) = true;
              tau_abs(l, i) = 0.0;
            }
            { const int _e18 = n_source_coeff;
            for (j = 1; j <= _e18; ++j) {
              source_coeff(l, i, j) = 0.0;
            } }
          }
        } }
      } }
    } }
  } else {
    { const int _e19 = cld.n_cloud_type;
    for (k = 1; k <= _e19; ++k) {
      { const int _e20 = n_layer;
      for (i = n_cloud_top; i <= _e20; ++i) {
        n_list(i, k) = 0;
        { const int _e21 = n_profile;
        for (l = 1; l <= _e21; ++l) {
          if (((cld.c_sub(l, i, index_subcol, k) * cld.frac_cloud(l, i, k)) > 0.0)) {
            n_list(i, k) = (n_list(i, k) + 1);
            l_list(n_list(i, k), i, k) = l;
            trans(l, i) = 0.0;
            reflect(l, i) = 0.0;
            if (l_actinic) {
              l_mask(l, i) = true;
              tau_abs(l, i) = 0.0;
            }
            { const int _e22 = n_source_coeff;
            for (j = 1; j <= _e22; ++j) {
              source_coeff(l, i, j) = 0.0;
            } }
          }
        } }
      } }
    } }
  }
  { const int _e23 = cld.n_cloud_type;
  for (k = 1; k <= _e23; ++k) {
    { const int _e24 = n_layer;
    for (i = n_cloud_top; i <= _e24; ++i) {
      if ((n_list(i, k) > 0)) {
        if ((((i_scatter_method == ip_scatter_full)) || ((i_scatter_method == ip_scatter_approx)))) {
          { const int _e25 = n_list(i, k);
          for (l = 1; l <= _e25; ++l) {
            ll = l_list(l, i, k);
            tau_gathered(l, 1) = ss_prop.tau(ll, i, k);
            omega_gathered(l, 1) = ss_prop.omega(ll, i, k);
            asymmetry_gathered(l, 1) = ss_prop.phase_fnc(ll, i, 1, k);
          } }
          if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
            { const int _e26 = n_list(i, k);
            for (l = 1; l <= _e26; ++l) {
              ll = l_list(l, i, k);
              tau_gathered_dir(l, 1) = ss_prop.tau_dir(ll, i, k);
            } }
          }
          if ((isolir == ip_solar)) {
            if (control.l_spherical_solar) {
              { const int _e27 = n_list(i, k);
              for (l = 1; l <= _e27; ++l) {
                ll = l_list(l, i, k);
                path_div_gathered(l, 1) = sph.common.path_div(ll, i);
              } }
            } else {
              { const int _e28 = n_list(i, k);
              for (l = 1; l <= _e28; ++l) {
                ll = l_list(l, i, k);
                sec_0_gathered(l) = sec_0(ll);
              } }
            }
          }
          two_coeff(ierr, control, n_list(i, k), i, i, i_2stream, asymmetry_gathered.p, omega_gathered.p, tau_gathered_dir.p, tau_gathered.p, isolir, sec_0_gathered.p, path_div_gathered.p, trans_temp.p, reflect_temp.p, trans_0_temp_dir.p, trans_0_temp.p, source_coeff_temp.p, nd_profile, i, i, i, i, nd_source_coeff);
          { const int _e29 = n_list(i, k);
          for (l = 1; l <= _e29; ++l) {
            ll = l_list(l, i, k);
            trans(ll, i) = (trans(ll, i) + (cld.frac_cloud(ll, i, k) * trans_temp(l, 1)));
            reflect(ll, i) = (reflect(ll, i) + (cld.frac_cloud(ll, i, k) * reflect_temp(l, 1)));
          } }
          { const int _e30 = n_source_coeff;
          for (j = 1; j <= _e30; ++j) {
            { const int _e31 = n_list(i, k);
            for (l = 1; l <= _e31; ++l) {
              ll = l_list(l, i, k);
              source_coeff(ll, i, j) = (source_coeff(ll, i, j) + (cld.frac_cloud(ll, i, k) * source_coeff_temp(l, 1, j)));
            } }
          } }
          if ((isolir == ip_solar)) {
            { const int _e32 = n_list(i, k);
            for (l = 1; l <= _e32; ++l) {
              ll = l_list(l, i, k);
              trans_0(ll, i) = (trans_0(ll, i) + (cld.frac_cloud(ll, i, k) * trans_0_temp(l, 1)));
            } }
            if (((control.i_direct_tau == ip_direct_noscaling) || (control.i_direct_tau == ip_direct_csr_scaling))) {
              { const int _e33 = n_list(i, k);
              for (l = 1; l <= _e33; ++l) {
                ll = l_list(l, i, k);
                trans_0_dir(ll, i) = (trans_0_dir(ll, i) + (cld.frac_cloud(ll, i, k) * trans_0_temp_dir(l, 1)));
              } }
            }
          }
          if (l_actinic) {
            { const int _e34 = n_list(i, k);
            for (l = 1; l <= _e34; ++l) {
              ll = l_list(l, i, k);
              tau_abs(ll, i) = (tau_abs(ll, i) + ((cld.frac_cloud(ll, i, k) * ((1.0 - trans_temp(l, 1)))) / ((tau_gathered(l, 1) * ((1.0 - omega_gathered(l, 1)))))));
            } }
          }
        } else if ((((i_scatter_method == ip_no_scatter_abs)) || ((i_scatter_method == ip_no_scatter_ext)))) {
          { const int _e35 = n_list(i, k);
          for (l = 1; l <= _e35; ++l) {
            tau_gathered(l, 1) = ss_prop.tau(l_list(l, i, k), i, k);
          } }
          two_coeff_fast_lw(n_list(i, k), 1, 1, l_ir_source_quad, tau_gathered.p, trans_temp.p, source_coeff_temp.p, nd_profile, 1, 1, 1, nd_source_coeff);
          { const int _e36 = n_list(i, k);
          for (l = 1; l <= _e36; ++l) {
            ll = l_list(l, i, k);
            trans(ll, i) = (trans(ll, i) + (cld.frac_cloud(ll, i, k) * trans_temp(l, 1)));
          } }
          { const int _e37 = n_source_coeff;
          for (j = 1; j <= _e37; ++j) {
            { const int _e38 = n_list(i, k);
            for (l = 1; l <= _e38; ++l) {
              ll = l_list(l, i, k);
              source_coeff(ll, i, j) = (source_coeff(ll, i, j) + (cld.frac_cloud(ll, i, k) * source_coeff_temp(l, 1, j)));
            } }
          } }
          if (l_actinic) {
            { const int _e39 = n_list(i, k);
            for (l = 1; l <= _e39; ++l) {
              ll = l_list(l, i, k);
              tau_abs(ll, i) = (tau_abs(ll, i) + ((cld.frac_cloud(ll, i, k) * ((1.0 - trans_temp(l, 1)))) / tau_gathered(l, 1)));
            } }
          }
        }
      }
    } }
  } }
  if (l_actinic) {
    {
      const auto _l50 = fview(tau_abs);
      const auto _v47 = fview(l_mask);
      const auto _v48 = fview(trans);
      const auto _v49 = fview(tau_abs);
      for (int _i41 = 1; _i41 <= _l50.ext[1]; ++_i41)
        for (int _i40 = 1; _i40 <= _l50.ext[0]; ++_i40)
          if ((_v47.at(_i40, _i41))) _l50.at(_i40, _i41) = (((1.0 - _v48.at(_i40, _i41))) / _v49.at(_i40, _i41));
    }
  }
  if (control.l_spherical_solar) {
    { const int _e51 = (n_layer + 1);
    for (ii = 0; ii <= _e51; ++ii) {
      { const int _e52 = cld.n_cloud_type;
      for (k = 1; k <= _e52; ++k) {
        { const int _e53 = n_layer;
        for (i = n_cloud_top; i <= _e53; ++i) {
          n_list_sph(i, k) = 0;
          { const int _e54 = n_list(i, k);
          for (l = 1; l <= _e54; ++l) {
            ll = l_list(l, i, k);
            if ((sph.common.path(ll, i, ii) > 0.0)) {
              n_list_sph(i, k) = (n_list_sph(i, k) + 1);
              l_list_sph(n_list_sph(i, k), i, k) = ll;
              sph.common.trans_0_cloud(ll, i, ii) = 0.0;
            }
          } }
        } }
      } }
      { const int _e55 = cld.n_cloud_type;
      for (k = 1; k <= _e55; ++k) {
        { const int _e56 = n_layer;
        for (i = n_cloud_top; i <= _e56; ++i) {
          { const int _e57 = n_list_sph(i, k);
          for (l = 1; l <= _e57; ++l) {
            ll = l_list_sph(l, i, k);
            sph.common.trans_0_cloud(ll, i, ii) = (sph.common.trans_0_cloud(ll, i, ii) + (cld.frac_cloud(ll, i, k) * std::exp((-(sph.common.path(ll, i, ii) * ss_prop.tau(ll, i, k))))));
          } }
        } }
      } }
      { const int _e58 = n_profile;
      for (l = 1; l <= _e58; ++l) {
        path_base = sph.common.path_base(l, ii);
        sph.allsky.trans_0(l, ii) = (sph.allsky.trans_0(l, ii) * [&]() { const auto _v66 = fview(sph.common.trans_0_cloud.sec<1>(IX(l), RG(n_cloud_top, path_base, 1), IX(ii))); double _acc = double(1); for (int _i59 = 1; _i59 <= _v66.ext[0]; ++_i59) { _acc = _acc * (_v66.at(_i59)); } return _acc; }());
      } }
    } }
  }
  if ((isolir == ip_infra_red)) {
    ir_source(n_profile, 1, n_layer, source_coeff.p, diff_planck.p, l_ir_source_quad, diff_planck_2.p, s_down.p, s_up.p, nd_profile, nd_layer, nd_source_coeff);
  }
  column_solver(ierr, control, bound, sph.common, sph.allsky, n_profile, n_layer, i_scatter_method, i_solver, trans.p, reflect.p, trans_0_dir.p, trans_0.p, source_coeff.p, isolir, flux_inc_direct.p, flux_inc_down.p, s_down.p, s_up.p, diffuse_albedo.p, direct_albedo.p, d_planck_flux_surface.p, l_scale_solar, adjust_solar_ke.p, flux_direct.p, flux_total.p, nd_profile, nd_layer, nd_source_coeff);
  if (l_actinic) {
    calc_actinic_flux(control, sph.allsky, sph.common, n_profile, n_layer, tau_abs.p, flux_total.p, flux_direct.p, sec_0.p, l_scale_solar, adjust_solar_ke.p, actinic_flux.p, nd_profile, nd_layer);
    tau_abs.deallocate();
  }
}

}  // namespace lfric::physics
