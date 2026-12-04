// augment_radiance (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/augment_radiance.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/calc_photolysis_incr_mod.hpp"
#include "physics/socrates/finalise_photol_incr_mod.hpp"
#include "physics/socrates/augment_channel_mod.hpp"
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
    throw std::runtime_error("augment_radiance: lines 219-290 not ported (not run in the reference cases)");
  } else {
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
    if ((iex > 0)) {
      {
        const auto _l24 = fview(l_path);
        for (int _i17 = 1; _i17 <= _l24.ext[0]; ++_i17)
          _l24.at(_i17) = false;
      }
      weight_band_incr = 0.0;
      { const int _e25 = sp.map.n_sub_band_k(iex, i_band);
      for (i_sub_k = 1; i_sub_k <= _e25; ++i_sub_k) {
        i_sub = sp.map.list_sub_band_k(i_sub_k, iex, i_band);
        weight_channel_incr = (weight_sub_band_incr * sp.map.weight_sub_band_k(i_sub_k, iex, i_band));
        l_calc_sub_band = true;
        { const int _e26 = sp.gas.n_band_absorb(i_band);
        for (i_abs = 2; i_abs <= _e26; ++i_abs) {
          if ((iex_minor(i_abs) > 0)) {
            throw std::runtime_error("augment_radiance: lines 305-316 not ported (not run in the reference cases)");
          }
        } }
        if (l_calc_sub_band) {
          calc_photolysis_incr(sp, photolysis_rate_incr.p, nd_profile, nd_flux_profile, nd_layer, nd_esft_term, nd_abs, weight_channel_incr, i_band, l_path.p, iex_minor.p, i_sub, n_layer, n_profile, k_abs_layer.p, photol.p);
          weight_band_incr = (weight_band_incr + weight_channel_incr);
        }
      } }
      finalise_photol_incr(control, sp, atm, l_path.p, nd_flux_profile, nd_layer, n_profile, n_layer, photolysis_div_incr.p, photolysis_rate_incr.p, actinic_flux_incr.p);
      if ((sp.map.n_sub_band_k(iex, i_band) > 1)) {
        throw std::runtime_error("augment_radiance: lines 336-336 not ported (not run in the reference cases)");
      } else {
        weight_channel_incr = weight_incr;
      }
    } else {
      throw std::runtime_error("augment_radiance: lines 341-341 not ported (not run in the reference cases)");
    }
    i_channel = control.map_channel(i_band);
    augment_channel(control, sp, bound, radout, l_initial_channel.p, l_clear, i_channel, n_profile, n_layer, n_viewing_level, n_direction, weight_channel_incr, flux_direct_incr.p, flux_total_incr.p, actinic_flux_incr.p, photolysis_div_incr.p, photolysis_rate_incr.p, radiance_incr.p, photolysis_incr.p, flux_direct_incr_clear.p, flux_total_incr_clear.p, actinic_flux_incr_clear.p, sph, contrib_funci_incr.p, contrib_funcf_incr.p, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_layer, nd_viewing_level, nd_direction, nd_channel);
  }
  if (l_initial) {
    if (((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_ir_gauss))) || ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_flux)))))) {
      if ((control.isolir == ip_solar)) {
        if (control.l_spherical_solar) {
          throw std::runtime_error("augment_radiance: lines 367-372 not ported (not run in the reference cases)");
        } else {
          if (control.l_blue_flux_surf) {
            { const int _e27 = n_profile;
            for (l = 1; l <= _e27; ++l) {
              radout.flux_direct_blue_surf(l) = (weight_blue_incr * flux_direct_incr(l, n_layer));
            } }
          }
        }
        if (control.l_blue_flux_surf) {
          { const int _e28 = n_profile;
          for (l = 1; l <= _e28; ++l) {
            radout.flux_up_blue_surf(l) = (weight_blue_incr * flux_total_incr(l, ((2 * n_layer) + 1)));
            radout.flux_down_blue_surf(l) = (weight_blue_incr * flux_total_incr(l, ((2 * n_layer) + 2)));
          } }
        }
      }
    } else if ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_rad)))) {
      throw std::runtime_error("augment_radiance: lines 394-400 not ported (not run in the reference cases)");
    }
    l_initial = false;
  } else {
    if (((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_ir_gauss))) || ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_flux)))))) {
      if ((control.isolir == ip_solar)) {
        if (control.l_spherical_solar) {
          throw std::runtime_error("augment_radiance: lines 412-418 not ported (not run in the reference cases)");
        } else {
          if (control.l_blue_flux_surf) {
            { const int _e29 = n_profile;
            for (l = 1; l <= _e29; ++l) {
              radout.flux_direct_blue_surf(l) = (radout.flux_direct_blue_surf(l) + (weight_blue_incr * flux_direct_incr(l, n_layer)));
            } }
          }
        }
        if (control.l_blue_flux_surf) {
          { const int _e30 = n_profile;
          for (l = 1; l <= _e30; ++l) {
            radout.flux_up_blue_surf(l) = (radout.flux_up_blue_surf(l) + (weight_blue_incr * flux_total_incr(l, ((2 * n_layer) + 1))));
            radout.flux_down_blue_surf(l) = (radout.flux_down_blue_surf(l) + (weight_blue_incr * flux_total_incr(l, ((2 * n_layer) + 2))));
          } }
        }
      }
    } else if ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_rad)))) {
      throw std::runtime_error("augment_radiance: lines 443-450 not ported (not run in the reference cases)");
    }
  }
  if (l_initial_band(i_band)) {
    if (control.l_flux_direct_band) {
      throw std::runtime_error("augment_radiance: lines 460-465 not ported (not run in the reference cases)");
    }
    if ((control.l_flux_direct_div_band && control.l_spherical_solar)) {
      throw std::runtime_error("augment_radiance: lines 469-474 not ported (not run in the reference cases)");
    }
    if ((control.l_flux_direct_sph_band && control.l_spherical_solar)) {
      throw std::runtime_error("augment_radiance: lines 478-483 not ported (not run in the reference cases)");
    }
    if (control.l_flux_down_band) {
      throw std::runtime_error("augment_radiance: lines 486-491 not ported (not run in the reference cases)");
    }
    if (control.l_flux_up_band) {
      throw std::runtime_error("augment_radiance: lines 494-499 not ported (not run in the reference cases)");
    }
    if ((control.l_flux_div_band && (!control.l_map_sub_bands))) {
      throw std::runtime_error("augment_radiance: lines 502-539 not ported (not run in the reference cases)");
    }
    if (control.l_actinic_flux_band) {
      throw std::runtime_error("augment_radiance: lines 542-547 not ported (not run in the reference cases)");
    }
    if (l_clear) {
      if ((control.l_flux_direct_clear_band || (((!control.l_spherical_solar) && (((control.l_cloud_extinction || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))))) {
        throw std::runtime_error("augment_radiance: lines 557-562 not ported (not run in the reference cases)");
      }
      if ((control.l_flux_direct_clear_div_band && control.l_spherical_solar)) {
        throw std::runtime_error("augment_radiance: lines 566-571 not ported (not run in the reference cases)");
      }
      if ((control.l_spherical_solar && ((((control.l_flux_direct_clear_sph_band || control.l_cloud_extinction) || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))) {
        throw std::runtime_error("augment_radiance: lines 578-583 not ported (not run in the reference cases)");
      }
      if (control.l_flux_down_clear_band) {
        throw std::runtime_error("augment_radiance: lines 586-591 not ported (not run in the reference cases)");
      }
      if ((((control.l_flux_up_clear_band || control.l_cloud_absorptivity) || control.l_ls_cloud_absorptivity) || control.l_cnv_cloud_absorptivity)) {
        throw std::runtime_error("augment_radiance: lines 597-602 not ported (not run in the reference cases)");
      }
      if ((control.l_flux_div_clear_band && (!control.l_map_sub_bands))) {
        throw std::runtime_error("augment_radiance: lines 605-646 not ported (not run in the reference cases)");
      }
      if (control.l_actinic_flux_clear_band) {
        throw std::runtime_error("augment_radiance: lines 649-654 not ported (not run in the reference cases)");
      }
    } else {
      if ((control.l_flux_direct_clear_band || (((!control.l_spherical_solar) && (((control.l_cloud_extinction || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))))) {
        throw std::runtime_error("augment_radiance: lines 664-668 not ported (not run in the reference cases)");
      }
      if ((control.l_flux_direct_clear_div_band && control.l_spherical_solar)) {
        throw std::runtime_error("augment_radiance: lines 672-676 not ported (not run in the reference cases)");
      }
      if ((control.l_spherical_solar && ((((control.l_flux_direct_clear_sph_band || control.l_cloud_extinction) || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))) {
        throw std::runtime_error("augment_radiance: lines 683-687 not ported (not run in the reference cases)");
      }
      if (control.l_flux_down_clear_band) {
        throw std::runtime_error("augment_radiance: lines 690-694 not ported (not run in the reference cases)");
      }
      if ((((control.l_flux_up_clear_band || control.l_cloud_absorptivity) || control.l_ls_cloud_absorptivity) || control.l_cnv_cloud_absorptivity)) {
        throw std::runtime_error("augment_radiance: lines 700-704 not ported (not run in the reference cases)");
      }
      if (control.l_flux_div_clear_band) {
        throw std::runtime_error("augment_radiance: lines 707-711 not ported (not run in the reference cases)");
      }
      if (control.l_actinic_flux_clear_band) {
        throw std::runtime_error("augment_radiance: lines 714-718 not ported (not run in the reference cases)");
      }
    }
    if (control.l_contrib_func_band) {
      throw std::runtime_error("augment_radiance: lines 724-731 not ported (not run in the reference cases)");
    }
    l_initial_band(i_band) = false;
  } else {
    if (control.l_flux_direct_band) {
      throw std::runtime_error("augment_radiance: lines 740-746 not ported (not run in the reference cases)");
    }
    if ((control.l_flux_direct_div_band && control.l_spherical_solar)) {
      throw std::runtime_error("augment_radiance: lines 750-756 not ported (not run in the reference cases)");
    }
    if ((control.l_flux_direct_sph_band && control.l_spherical_solar)) {
      throw std::runtime_error("augment_radiance: lines 760-766 not ported (not run in the reference cases)");
    }
    if (control.l_flux_down_band) {
      throw std::runtime_error("augment_radiance: lines 769-775 not ported (not run in the reference cases)");
    }
    if (control.l_flux_up_band) {
      throw std::runtime_error("augment_radiance: lines 778-784 not ported (not run in the reference cases)");
    }
    if ((control.l_flux_div_band && (!control.l_map_sub_bands))) {
      throw std::runtime_error("augment_radiance: lines 787-824 not ported (not run in the reference cases)");
    }
    if (control.l_actinic_flux_band) {
      throw std::runtime_error("augment_radiance: lines 827-833 not ported (not run in the reference cases)");
    }
    if (l_clear) {
      if ((control.l_flux_direct_clear_band || (((!control.l_spherical_solar) && (((control.l_cloud_extinction || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))))) {
        throw std::runtime_error("augment_radiance: lines 842-848 not ported (not run in the reference cases)");
      }
      if ((control.l_flux_direct_clear_div_band && control.l_spherical_solar)) {
        throw std::runtime_error("augment_radiance: lines 852-858 not ported (not run in the reference cases)");
      }
      if ((control.l_spherical_solar && ((((control.l_flux_direct_clear_sph_band || control.l_cloud_extinction) || control.l_ls_cloud_extinction) || control.l_cnv_cloud_extinction)))) {
        throw std::runtime_error("augment_radiance: lines 865-871 not ported (not run in the reference cases)");
      }
      if (control.l_flux_down_clear_band) {
        throw std::runtime_error("augment_radiance: lines 874-880 not ported (not run in the reference cases)");
      }
      if ((((control.l_flux_up_clear_band || control.l_cloud_absorptivity) || control.l_ls_cloud_absorptivity) || control.l_cnv_cloud_absorptivity)) {
        throw std::runtime_error("augment_radiance: lines 886-892 not ported (not run in the reference cases)");
      }
      if ((control.l_flux_div_clear_band && (!control.l_map_sub_bands))) {
        throw std::runtime_error("augment_radiance: lines 895-936 not ported (not run in the reference cases)");
      }
      if (control.l_actinic_flux_clear_band) {
        throw std::runtime_error("augment_radiance: lines 939-945 not ported (not run in the reference cases)");
      }
    }
    if (control.l_contrib_func_band) {
      throw std::runtime_error("augment_radiance: lines 950-959 not ported (not run in the reference cases)");
    }
  }
}

}  // namespace lfric::physics
