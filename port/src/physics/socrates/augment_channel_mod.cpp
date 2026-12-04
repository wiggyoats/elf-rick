// augment_channel_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/augment_channel_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_spectrum.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

// augment_channel (augment_channel_mod.f90 lines 36-692)
void augment_channel(strctrl& control, strspecdata& sp, strbound& bound, strout& radout, lg* l_initial_channel_p, lg l_clear, int i_channel, int n_profile, int n_layer, int n_viewing_level, int n_direction, double weight_channel_incr, double* flux_direct_incr_p, double* flux_total_incr_p, double* actinic_flux_incr_p, double* photolysis_div_incr_p, double* photolysis_rate_incr_p, double* radiance_incr_p, double* photolysis_incr_p, double* flux_direct_incr_clear_p, double* flux_total_incr_clear_p, double* actinic_flux_incr_clear_p, strsphgeo& sph, double* contrib_funci_incr_p, double* contrib_funcf_incr_p, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_layer, int nd_viewing_level, int nd_direction, int nd_channel) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::ip_two_stream;
  using rad_pcf::ip_ir_gauss;
  using rad_pcf::ip_sph_mode_flux;
  using rad_pcf::ip_sph_mode_rad;
  using rad_pcf::ip_sph_mode_j;
  Fa<lg, 1> l_initial_channel(l_initial_channel_p, 1, nd_channel);
  Fa<double, 2> flux_direct_incr(flux_direct_incr_p, 1, nd_flux_profile, 0, nd_layer);
  Fa<double, 2> flux_total_incr(flux_total_incr_p, 1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> actinic_flux_incr(actinic_flux_incr_p, 1, nd_flux_profile, 1, nd_layer);
  Fa<double, 3> photolysis_div_incr(photolysis_div_incr_p, 1, nd_flux_profile, 1, nd_layer, 1, sp.dim.nd_pathway);
  Fa<double, 3> photolysis_rate_incr(photolysis_rate_incr_p, 1, nd_flux_profile, 1, nd_layer, 1, sp.dim.nd_pathway);
  Fa<double, 3> radiance_incr(radiance_incr_p, 1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction);
  Fa<double, 2> photolysis_incr(photolysis_incr_p, 1, nd_j_profile, 1, nd_viewing_level);
  Fa<double, 2> flux_direct_incr_clear(flux_direct_incr_clear_p, 1, nd_flux_profile, 0, nd_layer);
  Fa<double, 2> flux_total_incr_clear(flux_total_incr_clear_p, 1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 2> actinic_flux_incr_clear(actinic_flux_incr_clear_p, 1, nd_flux_profile, 1, nd_layer);
  Fa<double, 2> contrib_funci_incr(contrib_funci_incr_p, 1, nd_flux_profile, 1, nd_layer);
  Fa<double, 2> contrib_funcf_incr(contrib_funcf_incr_p, 1, nd_flux_profile, 1, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "AUGMENT_CHANNEL";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i_path = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_initial_channel(i_channel)) {
    if (((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_ir_gauss))) || ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_flux)))))) {
      if (control.l_flux_div) {
        throw std::runtime_error("augment_channel: lines 178-215 not ported (not run in the reference cases)");
      }
      if ((control.isolir == ip_solar)) {
        if (control.l_spherical_solar) {
          throw std::runtime_error("augment_channel: lines 219-230 not ported (not run in the reference cases)");
        } else {
          { const int _e1 = n_layer;
          for (i = 0; i <= _e1; ++i) {
            { const int _e2 = n_profile;
            for (l = 1; l <= _e2; ++l) {
              radout.flux_direct(l, i, i_channel) = (weight_channel_incr * flux_direct_incr(l, i));
            } }
          } }
        }
      }
      { const int _e3 = n_layer;
      for (i = 0; i <= _e3; ++i) {
        { const int _e4 = n_profile;
        for (l = 1; l <= _e4; ++l) {
          radout.flux_up(l, i, i_channel) = (weight_channel_incr * flux_total_incr(l, ((2 * i) + 1)));
          radout.flux_down(l, i, i_channel) = (weight_channel_incr * flux_total_incr(l, ((2 * i) + 2)));
        } }
      } }
      if (control.l_actinic_flux) {
        throw std::runtime_error("augment_channel: lines 249-254 not ported (not run in the reference cases)");
      }
      if (control.l_photolysis_rate) {
        throw std::runtime_error("augment_channel: lines 257-264 not ported (not run in the reference cases)");
      }
      if (control.l_photolysis_div) {
        throw std::runtime_error("augment_channel: lines 267-274 not ported (not run in the reference cases)");
      }
      if (l_clear) {
        if (control.l_flux_div) {
          throw std::runtime_error("augment_channel: lines 279-320 not ported (not run in the reference cases)");
        }
        if ((control.isolir == ip_solar)) {
          if (control.l_spherical_solar) {
            throw std::runtime_error("augment_channel: lines 324-335 not ported (not run in the reference cases)");
          } else {
            { const int _e5 = n_layer;
            for (i = 0; i <= _e5; ++i) {
              { const int _e6 = n_profile;
              for (l = 1; l <= _e6; ++l) {
                radout.flux_direct_clear(l, i, i_channel) = (weight_channel_incr * flux_direct_incr_clear(l, i));
              } }
            } }
          }
        }
        { const int _e7 = n_layer;
        for (i = 0; i <= _e7; ++i) {
          { const int _e8 = n_profile;
          for (l = 1; l <= _e8; ++l) {
            radout.flux_up_clear(l, i, i_channel) = (weight_channel_incr * flux_total_incr_clear(l, ((2 * i) + 1)));
            radout.flux_down_clear(l, i, i_channel) = (weight_channel_incr * flux_total_incr_clear(l, ((2 * i) + 2)));
          } }
        } }
        if (control.l_actinic_flux_clear) {
          throw std::runtime_error("augment_channel: lines 354-359 not ported (not run in the reference cases)");
        }
      } else {
        if (control.l_flux_div) {
          throw std::runtime_error("augment_channel: lines 363-367 not ported (not run in the reference cases)");
        }
        if ((control.isolir == ip_solar)) {
          throw std::runtime_error("augment_channel: lines 370-387 not ported (not run in the reference cases)");
        }
        { const int _e9 = n_layer;
        for (i = 0; i <= _e9; ++i) {
          { const int _e10 = n_profile;
          for (l = 1; l <= _e10; ++l) {
            radout.flux_up_clear(l, i, i_channel) = 0.0;
            radout.flux_down_clear(l, i, i_channel) = 0.0;
          } }
        } }
        if (control.l_actinic_flux_clear) {
          throw std::runtime_error("augment_channel: lines 396-400 not ported (not run in the reference cases)");
        }
      }
      if (control.l_contrib_func) {
        throw std::runtime_error("augment_channel: lines 405-412 not ported (not run in the reference cases)");
      }
    } else if ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_rad)))) {
      throw std::runtime_error("augment_channel: lines 418-425 not ported (not run in the reference cases)");
    } else if ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_j)))) {
      throw std::runtime_error("augment_channel: lines 430-435 not ported (not run in the reference cases)");
    }
    l_initial_channel(i_channel) = false;
  } else {
    if (((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_ir_gauss))) || ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_flux)))))) {
      if (control.l_flux_div) {
        throw std::runtime_error("augment_channel: lines 449-486 not ported (not run in the reference cases)");
      }
      if ((control.isolir == ip_solar)) {
        if (control.l_spherical_solar) {
          throw std::runtime_error("augment_channel: lines 490-503 not ported (not run in the reference cases)");
        } else {
          { const int _e11 = n_layer;
          for (i = 0; i <= _e11; ++i) {
            { const int _e12 = n_profile;
            for (l = 1; l <= _e12; ++l) {
              radout.flux_direct(l, i, i_channel) = (radout.flux_direct(l, i, i_channel) + (weight_channel_incr * flux_direct_incr(l, i)));
            } }
          } }
        }
      }
      { const int _e13 = n_layer;
      for (i = 0; i <= _e13; ++i) {
        { const int _e14 = n_profile;
        for (l = 1; l <= _e14; ++l) {
          radout.flux_up(l, i, i_channel) = (radout.flux_up(l, i, i_channel) + (weight_channel_incr * flux_total_incr(l, ((2 * i) + 1))));
          radout.flux_down(l, i, i_channel) = (radout.flux_down(l, i, i_channel) + (weight_channel_incr * flux_total_incr(l, ((2 * i) + 2))));
        } }
      } }
      if (control.l_actinic_flux) {
        throw std::runtime_error("augment_channel: lines 525-531 not ported (not run in the reference cases)");
      }
      if (control.l_photolysis_rate) {
        throw std::runtime_error("augment_channel: lines 534-542 not ported (not run in the reference cases)");
      }
      if (control.l_photolysis_div) {
        throw std::runtime_error("augment_channel: lines 545-553 not ported (not run in the reference cases)");
      }
      if (l_clear) {
        if (control.l_flux_div) {
          throw std::runtime_error("augment_channel: lines 558-601 not ported (not run in the reference cases)");
        }
        if ((control.isolir == ip_solar)) {
          if (control.l_spherical_solar) {
            throw std::runtime_error("augment_channel: lines 605-618 not ported (not run in the reference cases)");
          } else {
            { const int _e15 = n_layer;
            for (i = 0; i <= _e15; ++i) {
              { const int _e16 = n_profile;
              for (l = 1; l <= _e16; ++l) {
                radout.flux_direct_clear(l, i, i_channel) = (radout.flux_direct_clear(l, i, i_channel) + (weight_channel_incr * flux_direct_incr_clear(l, i)));
              } }
            } }
          }
        }
        { const int _e17 = n_layer;
        for (i = 0; i <= _e17; ++i) {
          { const int _e18 = n_profile;
          for (l = 1; l <= _e18; ++l) {
            radout.flux_up_clear(l, i, i_channel) = (radout.flux_up_clear(l, i, i_channel) + (weight_channel_incr * flux_total_incr_clear(l, ((2 * i) + 1))));
            radout.flux_down_clear(l, i, i_channel) = (radout.flux_down_clear(l, i, i_channel) + (weight_channel_incr * flux_total_incr_clear(l, ((2 * i) + 2))));
          } }
        } }
        if (control.l_actinic_flux_clear) {
          throw std::runtime_error("augment_channel: lines 640-646 not ported (not run in the reference cases)");
        }
      }
      if (control.l_contrib_func) {
        throw std::runtime_error("augment_channel: lines 651-660 not ported (not run in the reference cases)");
      }
    } else if ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_rad)))) {
      throw std::runtime_error("augment_channel: lines 666-674 not ported (not run in the reference cases)");
    } else if ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_j)))) {
      throw std::runtime_error("augment_channel: lines 679-685 not ported (not run in the reference cases)");
    }
  }
}

}  // namespace lfric::physics
