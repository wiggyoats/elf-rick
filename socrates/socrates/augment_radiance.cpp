// augment_radiance (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/augment_radiance.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/augment_channel_mod.hpp"
#include "physics/socrates/calc_photolysis_incr_mod.hpp"
#include "physics/socrates/finalise_photol_incr_mod.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_qy.hpp"
#include "physics/socrates/def_spectrum.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

// augment_radiance (augment_radiance.f90 lines 31-966)
void augment_radiance(strctrl& control, strspecdata& sp, stratm& atm, strbound& bound, strout& radout, int i_band, int iex, int* iex_minor_p, int n_profile, int n_layer, int n_viewing_level, int n_direction, lg l_clear, lg& l_initial, lg* l_initial_band_p, lg* l_initial_channel_p, double weight_incr, double weight_blue_incr, double weight_sub_band_incr, double* i_direct_p, double* flux_direct_incr_p, double* flux_total_incr_p, double* actinic_flux_incr_p, double* i_direct_incr_p, double* radiance_incr_p, double* photolysis_incr_p, double* flux_direct_incr_clear_p, double* flux_total_incr_clear_p, double* actinic_flux_incr_clear_p, double* k_abs_layer_p, strqy* photol_p, strsphgeo& sph, double* contrib_funci_incr_p, double* contrib_funcf_incr_p, int nd_profile, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_layer, int nd_viewing_level, int nd_direction, int nd_channel, int nd_abs, int nd_esft_term) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::ip_two_stream;
  using rad_pcf::ip_ir_gauss;
  using rad_pcf::ip_sph_mode_flux;
  using rad_pcf::ip_sph_mode_rad;
  Fa<int, 1> iex_minor(iex_minor_p, 1, nd_abs);
  Fa<lg, 1> l_initial_band(l_initial_band_p, 1, sp.dim.nd_band);
  Fa<lg, 1> l_initial_channel(l_initial_channel_p, 1, nd_channel);
  Fa<double, 2> i_direct(i_direct_p, 1, nd_radiance_profile, 0, nd_layer);
  Fa<double, 2> flux_direct_incr(flux_direct_incr_p, 1, nd_flux_profile, 0, nd_layer);
  Fa<double, 2> flux_total_incr(flux_total_incr_p, 1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> actinic_flux_incr(actinic_flux_incr_p, 1, nd_flux_profile, 1, nd_layer);
  Fa<double, 2> i_direct_incr(i_direct_incr_p, 1, nd_radiance_profile, 0, nd_layer);
  Fa<double, 3> radiance_incr(radiance_incr_p, 1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction);
  Fa<double, 2> photolysis_incr(photolysis_incr_p, 1, nd_j_profile, 1, nd_viewing_level);
  Fa<double, 2> flux_direct_incr_clear(flux_direct_incr_clear_p, 1, nd_flux_profile, 0, nd_layer);
  Fa<double, 2> flux_total_incr_clear(flux_total_incr_clear_p, 1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> actinic_flux_incr_clear(actinic_flux_incr_clear_p, 1, nd_flux_profile, 1, nd_layer);
  Fa<double, 4> k_abs_layer(k_abs_layer_p, 1, nd_profile, 1, nd_layer, 1, nd_esft_term, 1, nd_abs);
  Fa<strqy, 1> photol(photol_p, 1, sp.photol.n_pathway);
  Fa<double, 2> contrib_funci_incr(contrib_funci_incr_p, 1, nd_flux_profile, 1, nd_layer);
  Fa<double, 2> contrib_funcf_incr(contrib_funcf_incr_p, 1, nd_flux_profile, 1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "AUGMENT_RADIANCE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i_sub_k = uninit_value<int>();
  [[maybe_unused]] int i_sub = uninit_value<int>();
  [[maybe_unused]] int i_abs = uninit_value<int>();
  [[maybe_unused]] int i_k_sub = uninit_value<int>();
  [[maybe_unused]] int i_k = uninit_value<int>();
  [[maybe_unused]] int i_channel = uninit_value<int>();
  [[maybe_unused]] int i_path = uninit_value<int>();
  [[maybe_unused]] int i_gas = uninit_value<int>();
  [[maybe_unused]] double weight_channel_incr = uninit_value<double>();
  [[maybe_unused]] double weight_band_incr = uninit_value<double>();
  [[maybe_unused]] Fal<double, 3> photolysis_div_incr; photolysis_div_incr.allocate(1, nd_flux_profile, 1, nd_layer, 1, sp.dim.nd_pathway);
  [[maybe_unused]] Fal<double, 3> photolysis_rate_incr; photolysis_rate_incr.allocate(1, nd_flux_profile, 1, nd_layer, 1, sp.dim.nd_pathway);
  [[maybe_unused]] Fal<lg, 1> l_path; l_path.allocate(1, sp.dim.nd_pathway);
  [[maybe_unused]] lg l_weight_set = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_calc_sub_band = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (control.l_map_sub_bands) {
    if ((iex == 0)) {
      i_sub = sp.map.list_sub_band_k(1, 1, i_band);
      i_channel = control.map_channel(i_sub);
      weight_channel_incr = weight_sub_band_incr;
      {
        const auto _l8 = fview(photolysis_rate_incr);
        for (int _i3 = 1; _i3 <= _l8.ext[2]; ++_i3)
          for (int _i2 = 1; _i2 <= _l8.ext[1]; ++_i2)
            for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
              _l8.at(_i1, _i2, _i3) = 0.0;
      }
      {
        const auto _l16 = fview(photolysis_div_incr);
        for (int _i11 = 1; _i11 <= _l16.ext[2]; ++_i11)
          for (int _i10 = 1; _i10 <= _l16.ext[1]; ++_i10)
            for (int _i9 = 1; _i9 <= _l16.ext[0]; ++_i9)
              _l16.at(_i9, _i10, _i11) = 0.0;
      }
      augment_channel(control, sp, bound, radout, l_initial_channel.p, l_clear, i_channel, n_profile, n_layer, n_viewing_level, n_direction, weight_channel_incr, flux_direct_incr.p, flux_total_incr.p, actinic_flux_incr.p, photolysis_div_incr.p, photolysis_rate_incr.p, radiance_incr.p, photolysis_incr.p, flux_direct_incr_clear.p, flux_total_incr_clear.p, actinic_flux_incr_clear.p, sph, contrib_funci_incr.p, contrib_funcf_incr.p, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_layer, nd_viewing_level, nd_direction, nd_channel);
    } else {
      { const int _e17 = sp.map.n_sub_band_k(iex, i_band);
      for (i_sub_k = 1; i_sub_k <= _e17; ++i_sub_k) {
        i_sub = sp.map.list_sub_band_k(i_sub_k, iex, i_band);
        i_channel = control.map_channel(i_sub);
        weight_channel_incr = (weight_sub_band_incr * sp.map.weight_sub_band_k(i_sub_k, iex, i_band));
        l_calc_sub_band = true;
        { const int _e18 = sp.gas.n_band_absorb(i_band);
        for (i_abs = 2; i_abs <= _e18; ++i_abs) {
          if ((iex_minor(i_abs) > 0)) {
            i_gas = sp.gas.index_absorb(i_abs, i_band);
            l_weight_set = false;
            { const int _e19 = sp.map.n_k_sub_band(i_gas, i_sub);
            for (i_k_sub = 1; i_k_sub <= _e19; ++i_k_sub) {
              i_k = sp.map.list_k_sub_band(i_k_sub, i_gas, i_sub);
              if ((i_k == iex_minor(i_abs))) {
                weight_channel_incr = ((weight_channel_incr * sp.map.weight_k_sub_band(i_k_sub, i_gas, i_sub)) / sp.map.weight_k_major(i_k, i_abs, iex, i_band));
                l_weight_set = true;
              }
            } }
            l_calc_sub_band = (l_calc_sub_band && l_weight_set);
          }
        } }
        if (l_calc_sub_band) {
          {
            const auto _l27 = fview(photolysis_rate_incr);
            for (int _i22 = 1; _i22 <= _l27.ext[2]; ++_i22)
              for (int _i21 = 1; _i21 <= _l27.ext[1]; ++_i21)
                for (int _i20 = 1; _i20 <= _l27.ext[0]; ++_i20)
                  _l27.at(_i20, _i21, _i22) = 0.0;
          }
          {
            const auto _l35 = fview(photolysis_div_incr);
            for (int _i30 = 1; _i30 <= _l35.ext[2]; ++_i30)
              for (int _i29 = 1; _i29 <= _l35.ext[1]; ++_i29)
                for (int _i28 = 1; _i28 <= _l35.ext[0]; ++_i28)
                  _l35.at(_i28, _i29, _i30) = 0.0;
          }
          {
            const auto _l43 = fview(l_path);
            for (int _i36 = 1; _i36 <= _l43.ext[0]; ++_i36)
              _l43.at(_i36) = false;
          }
          calc_photolysis_incr(sp, photolysis_rate_incr.p, nd_profile, nd_flux_profile, nd_layer, nd_esft_term, nd_abs, weight_channel_incr, i_band, l_path.p, iex_minor.p, i_sub, n_layer, n_profile, k_abs_layer.p, photol.p);
          finalise_photol_incr(control, sp, atm, l_path.p, nd_flux_profile, nd_layer, n_profile, n_layer, photolysis_div_incr.p, photolysis_rate_incr.p, actinic_flux_incr.p);
          augment_channel(control, sp, bound, radout, l_initial_channel.p, l_clear, i_channel, n_profile, n_layer, n_viewing_level, n_direction, weight_channel_incr, flux_direct_incr.p, flux_total_incr.p, actinic_flux_incr.p, photolysis_div_incr.p, photolysis_rate_incr.p, radiance_incr.p, photolysis_incr.p, flux_direct_incr_clear.p, flux_total_incr_clear.p, actinic_flux_incr_clear.p, sph, contrib_funci_incr.p, contrib_funcf_incr.p, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_layer, nd_viewing_level, nd_direction, nd_channel);
        }
      } }
    }
  } else {
    {
      const auto _l51 = fview(photolysis_rate_incr);
      for (int _i46 = 1; _i46 <= _l51.ext[2]; ++_i46)
        for (int _i45 = 1; _i45 <= _l51.ext[1]; ++_i45)
          for (int _i44 = 1; _i44 <= _l51.ext[0]; ++_i44)
            _l51.at(_i44, _i45, _i46) = 0.0;
    }
    {
      const auto _l59 = fview(photolysis_div_incr);
      for (int _i54 = 1; _i54 <= _l59.ext[2]; ++_i54)
        for (int _i53 = 1; _i53 <= _l59.ext[1]; ++_i53)
          for (int _i52 = 1; _i52 <= _l59.ext[0]; ++_i52)
            _l59.at(_i52, _i53, _i54) = 0.0;
    }
    if ((iex > 0)) {
      {
        const auto _l67 = fview(l_path);
        for (int _i60 = 1; _i60 <= _l67.ext[0]; ++_i60)
          _l67.at(_i60) = false;
      }
      weight_band_incr = 0.0;
      { const int _e68 = sp.map.n_sub_band_k(iex, i_band);
      for (i_sub_k = 1; i_sub_k <= _e68; ++i_sub_k) {
        i_sub = sp.map.list_sub_band_k(i_sub_k, iex, i_band);
        weight_channel_incr = (weight_sub_band_incr * sp.map.weight_sub_band_k(i_sub_k, iex, i_band));
        l_calc_sub_band = true;
        { const int _e69 = sp.gas.n_band_absorb(i_band);
        for (i_abs = 2; i_abs <= _e69; ++i_abs) {
          if ((iex_minor(i_abs) > 0)) {
            i_gas = sp.gas.index_absorb(i_abs, i_band);
            l_weight_set = false;
            { const int _e70 = sp.map.n_k_sub_band(i_gas, i_sub);
            for (i_k_sub = 1; i_k_sub <= _e70; ++i_k_sub) {
              i_k = sp.map.list_k_sub_band(i_k_sub, i_gas, i_sub);
              if ((i_k == iex_minor(i_abs))) {
                weight_channel_incr = ((weight_channel_incr * sp.map.weight_k_sub_band(i_k_sub, i_gas, i_sub)) / sp.map.weight_k_major(i_k, i_abs, iex, i_band));
                l_weight_set = true;
              }
            } }
            l_calc_sub_band = (l_calc_sub_band && l_weight_set);
          }
        } }
        if (l_calc_sub_band) {
          calc_photolysis_incr(sp, photolysis_rate_incr.p, nd_profile, nd_flux_profile, nd_layer, nd_esft_term, nd_abs, weight_channel_incr, i_band, l_path.p, iex_minor.p, i_sub, n_layer, n_profile, k_abs_layer.p, photol.p);
          weight_band_incr = (weight_band_incr + weight_channel_incr);
        }
      } }
      finalise_photol_incr(control, sp, atm, l_path.p, nd_flux_profile, nd_layer, n_profile, n_layer, photolysis_div_incr.p, photolysis_rate_incr.p, actinic_flux_incr.p);
      if ((sp.map.n_sub_band_k(iex, i_band) > 1)) {
        weight_channel_incr = weight_band_incr;
      } else {
        weight_channel_incr = weight_incr;
      }
    } else {
      weight_channel_incr = weight_incr;
    }
    i_channel = control.map_channel(i_band);
    augment_channel(control, sp, bound, radout, l_initial_channel.p, l_clear, i_channel, n_profile, n_layer, n_viewing_level, n_direction, weight_channel_incr, flux_direct_incr.p, flux_total_incr.p, actinic_flux_incr.p, photolysis_div_incr.p, photolysis_rate_incr.p, radiance_incr.p, photolysis_incr.p, flux_direct_incr_clear.p, flux_total_incr_clear.p, actinic_flux_incr_clear.p, sph, contrib_funci_incr.p, contrib_funcf_incr.p, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_layer, nd_viewing_level, nd_direction, nd_channel);
  }
  if (l_initial) {
    if (((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_ir_gauss))) || ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_flux)))))) {
      if ((control.isolir == ip_solar)) {
        if (control.l_spherical_solar) {
          if (control.l_blue_flux_surf) {
            { const int _e71 = n_profile;
            for (l = 1; l <= _e71; ++l) {
              radout.flux_direct_blue_surf(l) = (weight_blue_incr * sph.allsky.flux_direct(l, (n_layer + 1)));
            } }
          }
        } else {
          if (control.l_blue_flux_surf) {
            { const int _e72 = n_profile;
            for (l = 1; l <= _e72; ++l) {
              radout.flux_direct_blue_surf(l) = (weight_blue_incr * flux_direct_incr(l, n_layer));
            } }
          }
        }
        if (control.l_blue_flux_surf) {
          { const int _e73 = n_profile;
          for (l = 1; l <= _e73; ++l) {
            radout.flux_up_blue_surf(l) = (weight_blue_incr * flux_total_incr(l, ((2 * n_layer) + 1)));
            radout.flux_down_blue_surf(l) = (weight_blue_incr * flux_total_incr(l, ((2 * n_layer) + 2)));
          } }
        }
      }
    } else if ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_rad)))) {
      if ((control.isolir == ip_solar)) {
        { const int _e74 = n_layer;
        for (i = 0; i <= _e74; ++i) {
          { const int _e75 = n_profile;
          for (l = 1; l <= _e75; ++l) {
            i_direct(l, i) = (weight_incr * i_direct_incr(l, i));
          } }
        } }
      }
    }
    l_initial = false;
  } else {
    if (((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_ir_gauss))) || ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_flux)))))) {
      if ((control.isolir == ip_solar)) {
        if (control.l_spherical_solar) {
          if (control.l_blue_flux_surf) {
            { const int _e76 = n_profile;
            for (l = 1; l <= _e76; ++l) {
              radout.flux_direct_blue_surf(l) = (radout.flux_direct_blue_surf(l) + (weight_blue_incr * sph.allsky.flux_direct(l, (n_layer + 1))));
            } }
          }
        } else {
          if (control.l_blue_flux_surf) {
            { const int _e77 = n_profile;
            for (l = 1; l <= _e77; ++l) {
              radout.flux_direct_blue_surf(l) = (radout.flux_direct_blue_surf(l) + (weight_blue_incr * flux_direct_incr(l, n_layer)));
            } }
          }
        }
        if (control.l_blue_flux_surf) {
          { const int _e78 = n_profile;
          for (l = 1; l <= _e78; ++l) {
            radout.flux_up_blue_surf(l) = (radout.flux_up_blue_surf(l) + (weight_blue_incr * flux_total_incr(l, ((2 * n_layer) + 1))));
            radout.flux_down_blue_surf(l) = (radout.flux_down_blue_surf(l) + (weight_blue_incr * flux_total_incr(l, ((2 * n_layer) + 2))));
          } }
        }
      }
    } else if ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_rad)))) {
      if ((control.isolir == ip_solar)) {
        { const int _e79 = n_layer;
        for (i = 0; i <= _e79; ++i) {
          { const int _e80 = n_profile;
          for (l = 1; l <= _e80; ++l) {
            i_direct(l, i) = (i_direct(l, i) + (weight_incr * i_direct_incr(l, i)));
          } }
        } }
      }
    }
  }
  if (l_initial_band(i_band)) {
    if (control.l_flux_direct_band) {
      { const int _e81 = n_layer;
      for (i = 0; i <= _e81; ++i) {
        { const int _e82 = n_profile;
        for (l = 1; l <= _e82; ++l) {
          radout.flux_direct_band(l, i, i_band) = (weight_incr * flux_direct_incr(l, i));
        } }
      } }
    }
    if ((control.l_flux_direct_div_band && control.l_spherical_solar)) {
      { const int _e83 = n_layer;
      for (i = 1; i <= _e83; ++i) {
        { const int _e84 = n_profile;
        for (l = 1; l <= _e84; ++l) {
          radout.flux_direct_div_band(l, i, i_band) = (weight_incr * sph.allsky.flux_direct_div(l, i));
        } }
      } }
    }
    if ((control.l_flux_direct_sph_band && control.l_spherical_solar)) {
      { const int _e85 = (n_layer + 1);
      for (i = 0; i <= _e85; ++i) {
        { const int _e86 = n_profile;
        for (l = 1; l <= _e86; ++l) {
          radout.flux_direct_sph_band(l, i, i_band) = (weight_incr * sph.allsky.flux_direct(l, i));
        } }
      } }
    }
    if (control.l_flux_down_band) {
      { const int _e87 = n_layer;
      for (i = 0; i <= _e87; ++i) {
        { const int _e88 = n_profile;
        for (l = 1; l <= _e88; ++l) {
          radout.flux_down_band(l, i, i_band) = (weight_incr * flux_total_incr(l, ((2 * i) + 2)));
        } }
      } }
    }
    if (control.l_flux_up_band) {
      { const int _e89 = n_layer;
      for (i = 0; i <= _e89; ++i) {
        { const int _e90 = n_profile;
        for (l = 1; l <= _e90; ++l) {
          radout.flux_up_band(l, i, i_band) = (weight_incr * flux_total_incr(l, ((2 * i) + 1)));
        } }
      } }
    }
    if ((control.l_flux_div_band && (!control.l_map_sub_bands))) {
      if (((control.isolir == ip_solar) && control.l_spherical_solar)) {
        { const int _e91 = n_layer;
        for (i = 1; i <= _e91; ++i) {
          { const int _e92 = n_profile;
          for (l = 1; l <= _e92; ++l) {
            radout.flux_div_band(l, i, i_band) = (weight_incr * (((((flux_total_incr(l, ((2 * i) + 1)) - flux_total_incr(l, ((2 * i) - 1))) + flux_total_incr(l, (2 * i))) - flux_total_incr(l, ((2 * i) + 2))) + sph.allsky.flux_direct_div(l, i))));
          } }
        } }
      } else {
        { const int _e93 = n_layer;
        for (i = 1; i <= _e93; ++i) {
          { const int _e94 = n_profile;
          for (l = 1; l <= _e94; ++l) {
            radout.flux_div_band(l, i, i_band) = (weight_incr * ((((flux_total_incr(l, ((2 * i) + 1)) - flux_total_incr(l, ((2 * i) - 1))) + flux_total_incr(l, (2 * i))) - flux_total_incr(l, ((2 * i) + 2)))));
          } }
        } }
      }
      if ((((control.isolir == ip_solar) && control.l_orog) && (!control.l_spherical_solar))) {
        { const int _e95 = n_profile;
        for (l = 1; l <= _e95; ++l) {
          radout.flux_div_band(l, n_layer, i_band) = (radout.flux_div_band(l, n_layer, i_band) + (((weight_incr * flux_direct_incr(l, n_layer)) * ((bound.orog_corr(l) - 1.0))) / bound.orog_corr(l)));
        } }
      }
      { const int _e96 = sp.photol.n_pathway;
      for (i_path = 1; i_path <= _e96; ++i_path) {
        { const int _e97 = n_layer;
        for (i = 1; i <= _e97; ++i) {
          { const int _e98 = n_profile;
          for (l = 1; l <= _e98; ++l) {
            radout.flux_div_band(l, i, i_band) = (radout.flux_div_band(l, i, i_band) - photolysis_div_incr(l, i, i_path));
          } }
        } }
      } }
    }
    if (control.l_actinic_flux_band) {
      { const int _e99 = n_layer;
      for (i = 1; i <= _e99; ++i) {
        { const int _e100 = n_profile;
        for (l = 1; l <= _e100; ++l) {
          radout.actinic_flux_band(l, i, i_band) = (weight_incr * actinic_flux_incr(l, i));
        } }
      } }
    }
    if (l_clear) {
      if ((control.l_flux_direct_clear_band || (((!control.l_spherical_solar) && (((control.l_cloud_extinction || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))))) {
        { const int _e101 = n_layer;
        for (i = 0; i <= _e101; ++i) {
          { const int _e102 = n_profile;
          for (l = 1; l <= _e102; ++l) {
            radout.flux_direct_clear_band(l, i, i_band) = (weight_incr * flux_direct_incr_clear(l, i));
          } }
        } }
      }
      if ((control.l_flux_direct_clear_div_band && control.l_spherical_solar)) {
        { const int _e103 = n_layer;
        for (i = 1; i <= _e103; ++i) {
          { const int _e104 = n_profile;
          for (l = 1; l <= _e104; ++l) {
            radout.flux_direct_clear_div_band(l, i, i_band) = (weight_incr * sph.clear.flux_direct_div(l, i));
          } }
        } }
      }
      if ((control.l_spherical_solar && ((((control.l_flux_direct_clear_sph_band || control.l_cloud_extinction) || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))) {
        { const int _e105 = (n_layer + 1);
        for (i = 0; i <= _e105; ++i) {
          { const int _e106 = n_profile;
          for (l = 1; l <= _e106; ++l) {
            radout.flux_direct_clear_sph_band(l, i, i_band) = (weight_incr * sph.clear.flux_direct(l, i));
          } }
        } }
      }
      if (control.l_flux_down_clear_band) {
        { const int _e107 = n_layer;
        for (i = 0; i <= _e107; ++i) {
          { const int _e108 = n_profile;
          for (l = 1; l <= _e108; ++l) {
            radout.flux_down_clear_band(l, i, i_band) = (weight_incr * flux_total_incr_clear(l, ((2 * i) + 2)));
          } }
        } }
      }
      if ((((control.l_flux_up_clear_band || control.l_cloud_absorptivity) || control.l_ls_cloud_absorptivity) || control.l_cnv_cloud_absorptivity)) {
        { const int _e109 = n_layer;
        for (i = 0; i <= _e109; ++i) {
          { const int _e110 = n_profile;
          for (l = 1; l <= _e110; ++l) {
            radout.flux_up_clear_band(l, i, i_band) = (weight_incr * flux_total_incr_clear(l, ((2 * i) + 1)));
          } }
        } }
      }
      if ((control.l_flux_div_clear_band && (!control.l_map_sub_bands))) {
        if (((control.isolir == ip_solar) && control.l_spherical_solar)) {
          { const int _e111 = n_layer;
          for (i = 1; i <= _e111; ++i) {
            { const int _e112 = n_profile;
            for (l = 1; l <= _e112; ++l) {
              radout.flux_div_clear_band(l, i, i_band) = (weight_incr * (((((flux_total_incr_clear(l, ((2 * i) + 1)) - flux_total_incr_clear(l, ((2 * i) - 1))) + flux_total_incr_clear(l, (2 * i))) - flux_total_incr_clear(l, ((2 * i) + 2))) + sph.clear.flux_direct_div(l, i))));
            } }
          } }
        } else {
          { const int _e113 = n_layer;
          for (i = 1; i <= _e113; ++i) {
            { const int _e114 = n_profile;
            for (l = 1; l <= _e114; ++l) {
              radout.flux_div_clear_band(l, i, i_band) = (weight_incr * ((((flux_total_incr_clear(l, ((2 * i) + 1)) - flux_total_incr_clear(l, ((2 * i) - 1))) + flux_total_incr_clear(l, (2 * i))) - flux_total_incr_clear(l, ((2 * i) + 2)))));
            } }
          } }
        }
        if ((((control.isolir == ip_solar) && control.l_orog) && (!control.l_spherical_solar))) {
          { const int _e115 = n_profile;
          for (l = 1; l <= _e115; ++l) {
            radout.flux_div_clear_band(l, n_layer, i_band) = (radout.flux_div_clear_band(l, n_layer, i_band) + (((weight_incr * flux_direct_incr_clear(l, n_layer)) * ((bound.orog_corr(l) - 1.0))) / bound.orog_corr(l)));
          } }
        }
        { const int _e116 = sp.photol.n_pathway;
        for (i_path = 1; i_path <= _e116; ++i_path) {
          { const int _e117 = n_layer;
          for (i = 1; i <= _e117; ++i) {
            { const int _e118 = n_profile;
            for (l = 1; l <= _e118; ++l) {
              radout.flux_div_clear_band(l, i, i_band) = (radout.flux_div_clear_band(l, i, i_band) - photolysis_div_incr(l, i, i_path));
            } }
          } }
        } }
      }
      if (control.l_actinic_flux_clear_band) {
        { const int _e119 = n_layer;
        for (i = 1; i <= _e119; ++i) {
          { const int _e120 = n_profile;
          for (l = 1; l <= _e120; ++l) {
            radout.actinic_flux_clear_band(l, i, i_band) = (weight_incr * actinic_flux_incr_clear(l, i));
          } }
        } }
      }
    } else {
      if ((control.l_flux_direct_clear_band || (((!control.l_spherical_solar) && (((control.l_cloud_extinction || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))))) {
        { const int _e121 = n_layer;
        for (i = 0; i <= _e121; ++i) {
          { const int _e122 = n_profile;
          for (l = 1; l <= _e122; ++l) {
            radout.flux_direct_clear_band(l, i, i_band) = 0.0;
          } }
        } }
      }
      if ((control.l_flux_direct_clear_div_band && control.l_spherical_solar)) {
        { const int _e123 = n_layer;
        for (i = 1; i <= _e123; ++i) {
          { const int _e124 = n_profile;
          for (l = 1; l <= _e124; ++l) {
            radout.flux_direct_clear_div_band(l, i, i_band) = 0.0;
          } }
        } }
      }
      if ((control.l_spherical_solar && ((((control.l_flux_direct_clear_sph_band || control.l_cloud_extinction) || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))) {
        { const int _e125 = (n_layer + 1);
        for (i = 0; i <= _e125; ++i) {
          { const int _e126 = n_profile;
          for (l = 1; l <= _e126; ++l) {
            radout.flux_direct_clear_sph_band(l, i, i_band) = 0.0;
          } }
        } }
      }
      if (control.l_flux_down_clear_band) {
        { const int _e127 = n_layer;
        for (i = 0; i <= _e127; ++i) {
          { const int _e128 = n_profile;
          for (l = 1; l <= _e128; ++l) {
            radout.flux_down_clear_band(l, i, i_band) = 0.0;
          } }
        } }
      }
      if ((((control.l_flux_up_clear_band || control.l_cloud_absorptivity) || control.l_ls_cloud_absorptivity) || control.l_cnv_cloud_absorptivity)) {
        { const int _e129 = n_layer;
        for (i = 0; i <= _e129; ++i) {
          { const int _e130 = n_profile;
          for (l = 1; l <= _e130; ++l) {
            radout.flux_up_clear_band(l, i, i_band) = 0.0;
          } }
        } }
      }
      if (control.l_flux_div_clear_band) {
        { const int _e131 = n_layer;
        for (i = 1; i <= _e131; ++i) {
          { const int _e132 = n_profile;
          for (l = 1; l <= _e132; ++l) {
            radout.flux_div_clear_band(l, i, i_band) = 0.0;
          } }
        } }
      }
      if (control.l_actinic_flux_clear_band) {
        { const int _e133 = n_layer;
        for (i = 1; i <= _e133; ++i) {
          { const int _e134 = n_profile;
          for (l = 1; l <= _e134; ++l) {
            radout.actinic_flux_clear_band(l, i, i_band) = 0.0;
          } }
        } }
      }
    }
    if (control.l_contrib_func_band) {
      { const int _e135 = n_layer;
      for (i = 1; i <= _e135; ++i) {
        { const int _e136 = n_profile;
        for (l = 1; l <= _e136; ++l) {
          radout.contrib_funci_band(l, i, i_band) = (weight_incr * contrib_funci_incr(l, i));
          radout.contrib_funcf_band(l, i, i_band) = (weight_incr * contrib_funcf_incr(l, i));
        } }
      } }
    }
    l_initial_band(i_band) = false;
  } else {
    if (control.l_flux_direct_band) {
      { const int _e137 = n_layer;
      for (i = 0; i <= _e137; ++i) {
        { const int _e138 = n_profile;
        for (l = 1; l <= _e138; ++l) {
          radout.flux_direct_band(l, i, i_band) = (radout.flux_direct_band(l, i, i_band) + (weight_incr * flux_direct_incr(l, i)));
        } }
      } }
    }
    if ((control.l_flux_direct_div_band && control.l_spherical_solar)) {
      { const int _e139 = n_layer;
      for (i = 1; i <= _e139; ++i) {
        { const int _e140 = n_profile;
        for (l = 1; l <= _e140; ++l) {
          radout.flux_direct_div_band(l, i, i_band) = (radout.flux_direct_div_band(l, i, i_band) + (weight_incr * sph.allsky.flux_direct_div(l, i)));
        } }
      } }
    }
    if ((control.l_flux_direct_sph_band && control.l_spherical_solar)) {
      { const int _e141 = (n_layer + 1);
      for (i = 0; i <= _e141; ++i) {
        { const int _e142 = n_profile;
        for (l = 1; l <= _e142; ++l) {
          radout.flux_direct_sph_band(l, i, i_band) = (radout.flux_direct_sph_band(l, i, i_band) + (weight_incr * sph.allsky.flux_direct(l, i)));
        } }
      } }
    }
    if (control.l_flux_down_band) {
      { const int _e143 = n_layer;
      for (i = 0; i <= _e143; ++i) {
        { const int _e144 = n_profile;
        for (l = 1; l <= _e144; ++l) {
          radout.flux_down_band(l, i, i_band) = (radout.flux_down_band(l, i, i_band) + (weight_incr * flux_total_incr(l, ((2 * i) + 2))));
        } }
      } }
    }
    if (control.l_flux_up_band) {
      { const int _e145 = n_layer;
      for (i = 0; i <= _e145; ++i) {
        { const int _e146 = n_profile;
        for (l = 1; l <= _e146; ++l) {
          radout.flux_up_band(l, i, i_band) = (radout.flux_up_band(l, i, i_band) + (weight_incr * flux_total_incr(l, ((2 * i) + 1))));
        } }
      } }
    }
    if ((control.l_flux_div_band && (!control.l_map_sub_bands))) {
      if (((control.isolir == ip_solar) && control.l_spherical_solar)) {
        { const int _e147 = n_layer;
        for (i = 1; i <= _e147; ++i) {
          { const int _e148 = n_profile;
          for (l = 1; l <= _e148; ++l) {
            radout.flux_div_band(l, i, i_band) = (radout.flux_div_band(l, i, i_band) + (weight_incr * (((((flux_total_incr(l, ((2 * i) + 1)) - flux_total_incr(l, ((2 * i) - 1))) + flux_total_incr(l, (2 * i))) - flux_total_incr(l, ((2 * i) + 2))) + sph.allsky.flux_direct_div(l, i)))));
          } }
        } }
      } else {
        { const int _e149 = n_layer;
        for (i = 1; i <= _e149; ++i) {
          { const int _e150 = n_profile;
          for (l = 1; l <= _e150; ++l) {
            radout.flux_div_band(l, i, i_band) = (radout.flux_div_band(l, i, i_band) + (weight_incr * ((((flux_total_incr(l, ((2 * i) + 1)) - flux_total_incr(l, ((2 * i) - 1))) + flux_total_incr(l, (2 * i))) - flux_total_incr(l, ((2 * i) + 2))))));
          } }
        } }
      }
      if ((((control.isolir == ip_solar) && control.l_orog) && (!control.l_spherical_solar))) {
        { const int _e151 = n_profile;
        for (l = 1; l <= _e151; ++l) {
          radout.flux_div_band(l, n_layer, i_band) = (radout.flux_div_band(l, n_layer, i_band) + (((weight_incr * flux_direct_incr(l, n_layer)) * ((bound.orog_corr(l) - 1.0))) / bound.orog_corr(l)));
        } }
      }
      { const int _e152 = sp.photol.n_pathway;
      for (i_path = 1; i_path <= _e152; ++i_path) {
        { const int _e153 = n_layer;
        for (i = 1; i <= _e153; ++i) {
          { const int _e154 = n_profile;
          for (l = 1; l <= _e154; ++l) {
            radout.flux_div_band(l, i, i_band) = (radout.flux_div_band(l, i, i_band) - photolysis_div_incr(l, i, i_path));
          } }
        } }
      } }
    }
    if (control.l_actinic_flux_band) {
      { const int _e155 = n_layer;
      for (i = 1; i <= _e155; ++i) {
        { const int _e156 = n_profile;
        for (l = 1; l <= _e156; ++l) {
          radout.actinic_flux_band(l, i, i_band) = (radout.actinic_flux_band(l, i, i_band) + (weight_incr * actinic_flux_incr(l, i)));
        } }
      } }
    }
    if (l_clear) {
      if ((control.l_flux_direct_clear_band || (((!control.l_spherical_solar) && (((control.l_cloud_extinction || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))))) {
        { const int _e157 = n_layer;
        for (i = 0; i <= _e157; ++i) {
          { const int _e158 = n_profile;
          for (l = 1; l <= _e158; ++l) {
            radout.flux_direct_clear_band(l, i, i_band) = (radout.flux_direct_clear_band(l, i, i_band) + (weight_incr * flux_direct_incr_clear(l, i)));
          } }
        } }
      }
      if ((control.l_flux_direct_clear_div_band && control.l_spherical_solar)) {
        { const int _e159 = n_layer;
        for (i = 1; i <= _e159; ++i) {
          { const int _e160 = n_profile;
          for (l = 1; l <= _e160; ++l) {
            radout.flux_direct_clear_div_band(l, i, i_band) = (radout.flux_direct_clear_div_band(l, i, i_band) + (weight_incr * sph.clear.flux_direct_div(l, i)));
          } }
        } }
      }
      if ((control.l_spherical_solar && ((((control.l_flux_direct_clear_sph_band || control.l_cloud_extinction) || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))) {
        { const int _e161 = (n_layer + 1);
        for (i = 0; i <= _e161; ++i) {
          { const int _e162 = n_profile;
          for (l = 1; l <= _e162; ++l) {
            radout.flux_direct_clear_sph_band(l, i, i_band) = (radout.flux_direct_clear_sph_band(l, i, i_band) + (weight_incr * sph.clear.flux_direct(l, i)));
          } }
        } }
      }
      if (control.l_flux_down_clear_band) {
        { const int _e163 = n_layer;
        for (i = 0; i <= _e163; ++i) {
          { const int _e164 = n_profile;
          for (l = 1; l <= _e164; ++l) {
            radout.flux_down_clear_band(l, i, i_band) = (radout.flux_down_clear_band(l, i, i_band) + (weight_incr * flux_total_incr_clear(l, ((2 * i) + 2))));
          } }
        } }
      }
      if ((((control.l_flux_up_clear_band || control.l_cloud_absorptivity) || control.l_ls_cloud_absorptivity) || control.l_cnv_cloud_absorptivity)) {
        { const int _e165 = n_layer;
        for (i = 0; i <= _e165; ++i) {
          { const int _e166 = n_profile;
          for (l = 1; l <= _e166; ++l) {
            radout.flux_up_clear_band(l, i, i_band) = (radout.flux_up_clear_band(l, i, i_band) + (weight_incr * flux_total_incr_clear(l, ((2 * i) + 1))));
          } }
        } }
      }
      if ((control.l_flux_div_clear_band && (!control.l_map_sub_bands))) {
        if (((control.isolir == ip_solar) && control.l_spherical_solar)) {
          { const int _e167 = n_layer;
          for (i = 1; i <= _e167; ++i) {
            { const int _e168 = n_profile;
            for (l = 1; l <= _e168; ++l) {
              radout.flux_div_clear_band(l, i, i_band) = (radout.flux_div_clear_band(l, i, i_band) + (weight_incr * (((((flux_total_incr_clear(l, ((2 * i) + 1)) - flux_total_incr_clear(l, ((2 * i) - 1))) + flux_total_incr_clear(l, (2 * i))) - flux_total_incr_clear(l, ((2 * i) + 2))) + sph.clear.flux_direct_div(l, i)))));
            } }
          } }
        } else {
          { const int _e169 = n_layer;
          for (i = 1; i <= _e169; ++i) {
            { const int _e170 = n_profile;
            for (l = 1; l <= _e170; ++l) {
              radout.flux_div_clear_band(l, i, i_band) = (radout.flux_div_clear_band(l, i, i_band) + (weight_incr * ((((flux_total_incr_clear(l, ((2 * i) + 1)) - flux_total_incr_clear(l, ((2 * i) - 1))) + flux_total_incr_clear(l, (2 * i))) - flux_total_incr_clear(l, ((2 * i) + 2))))));
            } }
          } }
        }
        if ((((control.isolir == ip_solar) && control.l_orog) && (!control.l_spherical_solar))) {
          { const int _e171 = n_profile;
          for (l = 1; l <= _e171; ++l) {
            radout.flux_div_clear_band(l, n_layer, i_band) = (radout.flux_div_clear_band(l, n_layer, i_band) + (((weight_incr * flux_direct_incr_clear(l, n_layer)) * ((bound.orog_corr(l) - 1.0))) / bound.orog_corr(l)));
          } }
        }
        { const int _e172 = sp.photol.n_pathway;
        for (i_path = 1; i_path <= _e172; ++i_path) {
          { const int _e173 = n_layer;
          for (i = 1; i <= _e173; ++i) {
            { const int _e174 = n_profile;
            for (l = 1; l <= _e174; ++l) {
              radout.flux_div_clear_band(l, i, i_band) = (radout.flux_div_clear_band(l, i, i_band) - photolysis_div_incr(l, i, i_path));
            } }
          } }
        } }
      }
      if (control.l_actinic_flux_clear_band) {
        { const int _e175 = n_layer;
        for (i = 1; i <= _e175; ++i) {
          { const int _e176 = n_profile;
          for (l = 1; l <= _e176; ++l) {
            radout.actinic_flux_clear_band(l, i, i_band) = (radout.actinic_flux_clear_band(l, i, i_band) + (weight_incr * actinic_flux_incr_clear(l, i)));
          } }
        } }
      }
    }
    if (control.l_contrib_func_band) {
      { const int _e177 = n_layer;
      for (i = 1; i <= _e177; ++i) {
        { const int _e178 = n_profile;
        for (l = 1; l <= _e178; ++l) {
          radout.contrib_funci_band(l, i, i_band) = (radout.contrib_funci_band(l, i, i_band) + (weight_incr * contrib_funci_incr(l, i)));
          radout.contrib_funcf_band(l, i, i_band) = (radout.contrib_funcf_band(l, i, i_band) + (weight_incr * contrib_funcf_incr(l, i)));
        } }
      } }
    }
  }
}

}  // namespace lfric::physics
