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
        if (((control.isolir == ip_solar) && control.l_spherical_solar)) {
          { const int _e1 = n_layer;
          for (i = 1; i <= _e1; ++i) {
            { const int _e2 = n_profile;
            for (l = 1; l <= _e2; ++l) {
              radout.flux_div(l, i, i_channel) = (weight_channel_incr * (((((flux_total_incr(l, ((2 * i) + 1)) - flux_total_incr(l, ((2 * i) - 1))) + flux_total_incr(l, (2 * i))) - flux_total_incr(l, ((2 * i) + 2))) + sph.allsky.flux_direct_div(l, i))));
            } }
          } }
        } else {
          { const int _e3 = n_layer;
          for (i = 1; i <= _e3; ++i) {
            { const int _e4 = n_profile;
            for (l = 1; l <= _e4; ++l) {
              radout.flux_div(l, i, i_channel) = (weight_channel_incr * ((((flux_total_incr(l, ((2 * i) + 1)) - flux_total_incr(l, ((2 * i) - 1))) + flux_total_incr(l, (2 * i))) - flux_total_incr(l, ((2 * i) + 2)))));
            } }
          } }
        }
        if ((((control.isolir == ip_solar) && control.l_orog) && (!control.l_spherical_solar))) {
          { const int _e5 = n_profile;
          for (l = 1; l <= _e5; ++l) {
            radout.flux_div(l, n_layer, i_channel) = (radout.flux_div(l, n_layer, i_channel) + (((weight_channel_incr * flux_direct_incr(l, n_layer)) * ((bound.orog_corr(l) - 1.0))) / bound.orog_corr(l)));
          } }
        }
        { const int _e6 = sp.photol.n_pathway;
        for (i_path = 1; i_path <= _e6; ++i_path) {
          { const int _e7 = n_layer;
          for (i = 1; i <= _e7; ++i) {
            { const int _e8 = n_profile;
            for (l = 1; l <= _e8; ++l) {
              radout.flux_div(l, i, i_channel) = (radout.flux_div(l, i, i_channel) - photolysis_div_incr(l, i, i_path));
            } }
          } }
        } }
      }
      if ((control.isolir == ip_solar)) {
        if (control.l_spherical_solar) {
          { const int _e9 = (n_layer + 1);
          for (i = 0; i <= _e9; ++i) {
            { const int _e10 = n_profile;
            for (l = 1; l <= _e10; ++l) {
              radout.flux_direct_sph(l, i, i_channel) = (weight_channel_incr * sph.allsky.flux_direct(l, i));
            } }
          } }
          { const int _e11 = n_layer;
          for (i = 1; i <= _e11; ++i) {
            { const int _e12 = n_profile;
            for (l = 1; l <= _e12; ++l) {
              radout.flux_direct_div(l, i, i_channel) = (weight_channel_incr * sph.allsky.flux_direct_div(l, i));
            } }
          } }
        } else {
          { const int _e13 = n_layer;
          for (i = 0; i <= _e13; ++i) {
            { const int _e14 = n_profile;
            for (l = 1; l <= _e14; ++l) {
              radout.flux_direct(l, i, i_channel) = (weight_channel_incr * flux_direct_incr(l, i));
            } }
          } }
        }
      }
      { const int _e15 = n_layer;
      for (i = 0; i <= _e15; ++i) {
        { const int _e16 = n_profile;
        for (l = 1; l <= _e16; ++l) {
          radout.flux_up(l, i, i_channel) = (weight_channel_incr * flux_total_incr(l, ((2 * i) + 1)));
          radout.flux_down(l, i, i_channel) = (weight_channel_incr * flux_total_incr(l, ((2 * i) + 2)));
        } }
      } }
      if (control.l_actinic_flux) {
        { const int _e17 = n_layer;
        for (i = 1; i <= _e17; ++i) {
          { const int _e18 = n_profile;
          for (l = 1; l <= _e18; ++l) {
            radout.actinic_flux(l, i, i_channel) = (weight_channel_incr * actinic_flux_incr(l, i));
          } }
        } }
      }
      if (control.l_photolysis_rate) {
        { const int _e19 = sp.photol.n_pathway;
        for (i_path = 1; i_path <= _e19; ++i_path) {
          { const int _e20 = n_layer;
          for (i = 1; i <= _e20; ++i) {
            { const int _e21 = n_profile;
            for (l = 1; l <= _e21; ++l) {
              radout.photolysis_rate(l, i, i_path, i_channel) = photolysis_rate_incr(l, i, i_path);
            } }
          } }
        } }
      }
      if (control.l_photolysis_div) {
        { const int _e22 = sp.photol.n_pathway;
        for (i_path = 1; i_path <= _e22; ++i_path) {
          { const int _e23 = n_layer;
          for (i = 1; i <= _e23; ++i) {
            { const int _e24 = n_profile;
            for (l = 1; l <= _e24; ++l) {
              radout.photolysis_div(l, i, i_path, i_channel) = photolysis_div_incr(l, i, i_path);
            } }
          } }
        } }
      }
      if (l_clear) {
        if (control.l_flux_div) {
          if (((control.isolir == ip_solar) && control.l_spherical_solar)) {
            { const int _e25 = n_layer;
            for (i = 1; i <= _e25; ++i) {
              { const int _e26 = n_profile;
              for (l = 1; l <= _e26; ++l) {
                radout.flux_div_clear(l, i, i_channel) = (weight_channel_incr * (((((flux_total_incr_clear(l, ((2 * i) + 1)) - flux_total_incr_clear(l, ((2 * i) - 1))) + flux_total_incr_clear(l, (2 * i))) - flux_total_incr_clear(l, ((2 * i) + 2))) + sph.clear.flux_direct_div(l, i))));
              } }
            } }
          } else {
            { const int _e27 = n_layer;
            for (i = 1; i <= _e27; ++i) {
              { const int _e28 = n_profile;
              for (l = 1; l <= _e28; ++l) {
                radout.flux_div_clear(l, i, i_channel) = (weight_channel_incr * ((((flux_total_incr_clear(l, ((2 * i) + 1)) - flux_total_incr_clear(l, ((2 * i) - 1))) + flux_total_incr_clear(l, (2 * i))) - flux_total_incr_clear(l, ((2 * i) + 2)))));
              } }
            } }
          }
          if ((((control.isolir == ip_solar) && control.l_orog) && (!control.l_spherical_solar))) {
            { const int _e29 = n_profile;
            for (l = 1; l <= _e29; ++l) {
              radout.flux_div_clear(l, n_layer, i_channel) = (radout.flux_div_clear(l, n_layer, i_channel) + (((weight_channel_incr * flux_direct_incr_clear(l, n_layer)) * ((bound.orog_corr(l) - 1.0))) / bound.orog_corr(l)));
            } }
          }
          { const int _e30 = sp.photol.n_pathway;
          for (i_path = 1; i_path <= _e30; ++i_path) {
            { const int _e31 = n_layer;
            for (i = 1; i <= _e31; ++i) {
              { const int _e32 = n_profile;
              for (l = 1; l <= _e32; ++l) {
                radout.flux_div_clear(l, i, i_channel) = (radout.flux_div_clear(l, i, i_channel) - photolysis_div_incr(l, i, i_path));
              } }
            } }
          } }
        }
        if ((control.isolir == ip_solar)) {
          if (control.l_spherical_solar) {
            { const int _e33 = (n_layer + 1);
            for (i = 0; i <= _e33; ++i) {
              { const int _e34 = n_profile;
              for (l = 1; l <= _e34; ++l) {
                radout.flux_direct_clear_sph(l, i, i_channel) = (weight_channel_incr * sph.clear.flux_direct(l, i));
              } }
            } }
            { const int _e35 = n_layer;
            for (i = 1; i <= _e35; ++i) {
              { const int _e36 = n_profile;
              for (l = 1; l <= _e36; ++l) {
                radout.flux_direct_clear_div(l, i, i_channel) = (weight_channel_incr * sph.clear.flux_direct_div(l, i));
              } }
            } }
          } else {
            { const int _e37 = n_layer;
            for (i = 0; i <= _e37; ++i) {
              { const int _e38 = n_profile;
              for (l = 1; l <= _e38; ++l) {
                radout.flux_direct_clear(l, i, i_channel) = (weight_channel_incr * flux_direct_incr_clear(l, i));
              } }
            } }
          }
        }
        { const int _e39 = n_layer;
        for (i = 0; i <= _e39; ++i) {
          { const int _e40 = n_profile;
          for (l = 1; l <= _e40; ++l) {
            radout.flux_up_clear(l, i, i_channel) = (weight_channel_incr * flux_total_incr_clear(l, ((2 * i) + 1)));
            radout.flux_down_clear(l, i, i_channel) = (weight_channel_incr * flux_total_incr_clear(l, ((2 * i) + 2)));
          } }
        } }
        if (control.l_actinic_flux_clear) {
          { const int _e41 = n_layer;
          for (i = 1; i <= _e41; ++i) {
            { const int _e42 = n_profile;
            for (l = 1; l <= _e42; ++l) {
              radout.actinic_flux_clear(l, i, i_channel) = (weight_channel_incr * actinic_flux_incr_clear(l, i));
            } }
          } }
        }
      } else {
        if (control.l_flux_div) {
          { const int _e43 = n_layer;
          for (i = 1; i <= _e43; ++i) {
            { const int _e44 = n_profile;
            for (l = 1; l <= _e44; ++l) {
              radout.flux_div_clear(l, i, i_channel) = 0.0;
            } }
          } }
        }
        if ((control.isolir == ip_solar)) {
          if (control.l_spherical_solar) {
            { const int _e45 = (n_layer + 1);
            for (i = 0; i <= _e45; ++i) {
              { const int _e46 = n_profile;
              for (l = 1; l <= _e46; ++l) {
                radout.flux_direct_clear_sph(l, i, i_channel) = 0.0;
              } }
            } }
            { const int _e47 = n_layer;
            for (i = 1; i <= _e47; ++i) {
              { const int _e48 = n_profile;
              for (l = 1; l <= _e48; ++l) {
                radout.flux_direct_clear_div(l, i, i_channel) = 0.0;
              } }
            } }
          } else {
            { const int _e49 = n_layer;
            for (i = 0; i <= _e49; ++i) {
              { const int _e50 = n_profile;
              for (l = 1; l <= _e50; ++l) {
                radout.flux_direct_clear(l, i, i_channel) = 0.0;
              } }
            } }
          }
        }
        { const int _e51 = n_layer;
        for (i = 0; i <= _e51; ++i) {
          { const int _e52 = n_profile;
          for (l = 1; l <= _e52; ++l) {
            radout.flux_up_clear(l, i, i_channel) = 0.0;
            radout.flux_down_clear(l, i, i_channel) = 0.0;
          } }
        } }
        if (control.l_actinic_flux_clear) {
          { const int _e53 = n_layer;
          for (i = 1; i <= _e53; ++i) {
            { const int _e54 = n_profile;
            for (l = 1; l <= _e54; ++l) {
              radout.actinic_flux_clear(l, i, i_channel) = 0.0;
            } }
          } }
        }
      }
      if (control.l_contrib_func) {
        { const int _e55 = n_layer;
        for (i = 1; i <= _e55; ++i) {
          { const int _e56 = n_profile;
          for (l = 1; l <= _e56; ++l) {
            radout.contrib_funci(l, i, i_channel) = (weight_channel_incr * contrib_funci_incr(l, i));
            radout.contrib_funcf(l, i, i_channel) = (weight_channel_incr * contrib_funcf_incr(l, i));
          } }
        } }
      }
    } else if ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_rad)))) {
      { const int _e57 = n_direction;
      for (k = 1; k <= _e57; ++k) {
        { const int _e58 = n_viewing_level;
        for (i = 1; i <= _e58; ++i) {
          { const int _e59 = n_profile;
          for (l = 1; l <= _e59; ++l) {
            radout.radiance(l, i, k, i_channel) = (weight_channel_incr * radiance_incr(l, i, k));
          } }
        } }
      } }
    } else if ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_j)))) {
      { const int _e60 = n_viewing_level;
      for (i = 1; i <= _e60; ++i) {
        { const int _e61 = n_profile;
        for (l = 1; l <= _e61; ++l) {
          radout.photolysis(l, i, i_channel) = (weight_channel_incr * photolysis_incr(l, i));
        } }
      } }
    }
    l_initial_channel(i_channel) = false;
  } else {
    if (((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_ir_gauss))) || ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_flux)))))) {
      if (control.l_flux_div) {
        if (((control.isolir == ip_solar) && control.l_spherical_solar)) {
          { const int _e62 = n_layer;
          for (i = 1; i <= _e62; ++i) {
            { const int _e63 = n_profile;
            for (l = 1; l <= _e63; ++l) {
              radout.flux_div(l, i, i_channel) = (radout.flux_div(l, i, i_channel) + (weight_channel_incr * (((((flux_total_incr(l, ((2 * i) + 1)) - flux_total_incr(l, ((2 * i) - 1))) + flux_total_incr(l, (2 * i))) - flux_total_incr(l, ((2 * i) + 2))) + sph.allsky.flux_direct_div(l, i)))));
            } }
          } }
        } else {
          { const int _e64 = n_layer;
          for (i = 1; i <= _e64; ++i) {
            { const int _e65 = n_profile;
            for (l = 1; l <= _e65; ++l) {
              radout.flux_div(l, i, i_channel) = (radout.flux_div(l, i, i_channel) + (weight_channel_incr * ((((flux_total_incr(l, ((2 * i) + 1)) - flux_total_incr(l, ((2 * i) - 1))) + flux_total_incr(l, (2 * i))) - flux_total_incr(l, ((2 * i) + 2))))));
            } }
          } }
        }
        if ((((control.isolir == ip_solar) && control.l_orog) && (!control.l_spherical_solar))) {
          { const int _e66 = n_profile;
          for (l = 1; l <= _e66; ++l) {
            radout.flux_div(l, n_layer, i_channel) = (radout.flux_div(l, n_layer, i_channel) + (((weight_channel_incr * flux_direct_incr(l, n_layer)) * ((bound.orog_corr(l) - 1.0))) / bound.orog_corr(l)));
          } }
        }
        { const int _e67 = sp.photol.n_pathway;
        for (i_path = 1; i_path <= _e67; ++i_path) {
          { const int _e68 = n_layer;
          for (i = 1; i <= _e68; ++i) {
            { const int _e69 = n_profile;
            for (l = 1; l <= _e69; ++l) {
              radout.flux_div(l, i, i_channel) = (radout.flux_div(l, i, i_channel) - photolysis_div_incr(l, i, i_path));
            } }
          } }
        } }
      }
      if ((control.isolir == ip_solar)) {
        if (control.l_spherical_solar) {
          { const int _e70 = (n_layer + 1);
          for (i = 0; i <= _e70; ++i) {
            { const int _e71 = n_profile;
            for (l = 1; l <= _e71; ++l) {
              radout.flux_direct_sph(l, i, i_channel) = (radout.flux_direct_sph(l, i, i_channel) + (weight_channel_incr * sph.allsky.flux_direct(l, i)));
            } }
          } }
          { const int _e72 = n_layer;
          for (i = 1; i <= _e72; ++i) {
            { const int _e73 = n_profile;
            for (l = 1; l <= _e73; ++l) {
              radout.flux_direct_div(l, i, i_channel) = (radout.flux_direct_div(l, i, i_channel) + (weight_channel_incr * sph.allsky.flux_direct_div(l, i)));
            } }
          } }
        } else {
          { const int _e74 = n_layer;
          for (i = 0; i <= _e74; ++i) {
            { const int _e75 = n_profile;
            for (l = 1; l <= _e75; ++l) {
              radout.flux_direct(l, i, i_channel) = (radout.flux_direct(l, i, i_channel) + (weight_channel_incr * flux_direct_incr(l, i)));
            } }
          } }
        }
      }
      { const int _e76 = n_layer;
      for (i = 0; i <= _e76; ++i) {
        { const int _e77 = n_profile;
        for (l = 1; l <= _e77; ++l) {
          radout.flux_up(l, i, i_channel) = (radout.flux_up(l, i, i_channel) + (weight_channel_incr * flux_total_incr(l, ((2 * i) + 1))));
          radout.flux_down(l, i, i_channel) = (radout.flux_down(l, i, i_channel) + (weight_channel_incr * flux_total_incr(l, ((2 * i) + 2))));
        } }
      } }
      if (control.l_actinic_flux) {
        { const int _e78 = n_layer;
        for (i = 1; i <= _e78; ++i) {
          { const int _e79 = n_profile;
          for (l = 1; l <= _e79; ++l) {
            radout.actinic_flux(l, i, i_channel) = (radout.actinic_flux(l, i, i_channel) + (weight_channel_incr * actinic_flux_incr(l, i)));
          } }
        } }
      }
      if (control.l_photolysis_rate) {
        { const int _e80 = sp.photol.n_pathway;
        for (i_path = 1; i_path <= _e80; ++i_path) {
          { const int _e81 = n_layer;
          for (i = 1; i <= _e81; ++i) {
            { const int _e82 = n_profile;
            for (l = 1; l <= _e82; ++l) {
              radout.photolysis_rate(l, i, i_path, i_channel) = (radout.photolysis_rate(l, i, i_path, i_channel) + photolysis_rate_incr(l, i, i_path));
            } }
          } }
        } }
      }
      if (control.l_photolysis_div) {
        { const int _e83 = sp.photol.n_pathway;
        for (i_path = 1; i_path <= _e83; ++i_path) {
          { const int _e84 = n_layer;
          for (i = 1; i <= _e84; ++i) {
            { const int _e85 = n_profile;
            for (l = 1; l <= _e85; ++l) {
              radout.photolysis_div(l, i, i_path, i_channel) = (radout.photolysis_div(l, i, i_path, i_channel) + photolysis_div_incr(l, i, i_path));
            } }
          } }
        } }
      }
      if (l_clear) {
        if (control.l_flux_div) {
          if (((control.isolir == ip_solar) && control.l_spherical_solar)) {
            { const int _e86 = n_layer;
            for (i = 1; i <= _e86; ++i) {
              { const int _e87 = n_profile;
              for (l = 1; l <= _e87; ++l) {
                radout.flux_div_clear(l, i, i_channel) = (radout.flux_div_clear(l, i, i_channel) + (weight_channel_incr * (((((flux_total_incr_clear(l, ((2 * i) + 1)) - flux_total_incr_clear(l, ((2 * i) - 1))) + flux_total_incr_clear(l, (2 * i))) - flux_total_incr_clear(l, ((2 * i) + 2))) + sph.clear.flux_direct_div(l, i)))));
              } }
            } }
          } else {
            { const int _e88 = n_layer;
            for (i = 1; i <= _e88; ++i) {
              { const int _e89 = n_profile;
              for (l = 1; l <= _e89; ++l) {
                radout.flux_div_clear(l, i, i_channel) = (radout.flux_div_clear(l, i, i_channel) + (weight_channel_incr * ((((flux_total_incr_clear(l, ((2 * i) + 1)) - flux_total_incr_clear(l, ((2 * i) - 1))) + flux_total_incr_clear(l, (2 * i))) - flux_total_incr_clear(l, ((2 * i) + 2))))));
              } }
            } }
          }
          if ((((control.isolir == ip_solar) && control.l_orog) && (!control.l_spherical_solar))) {
            { const int _e90 = n_profile;
            for (l = 1; l <= _e90; ++l) {
              radout.flux_div_clear(l, n_layer, i_channel) = (radout.flux_div_clear(l, n_layer, i_channel) + (((weight_channel_incr * flux_direct_incr_clear(l, n_layer)) * ((bound.orog_corr(l) - 1.0))) / bound.orog_corr(l)));
            } }
          }
          { const int _e91 = sp.photol.n_pathway;
          for (i_path = 1; i_path <= _e91; ++i_path) {
            { const int _e92 = n_layer;
            for (i = 1; i <= _e92; ++i) {
              { const int _e93 = n_profile;
              for (l = 1; l <= _e93; ++l) {
                radout.flux_div_clear(l, i, i_channel) = (radout.flux_div_clear(l, i, i_channel) - photolysis_div_incr(l, i, i_path));
              } }
            } }
          } }
        }
        if ((control.isolir == ip_solar)) {
          if (control.l_spherical_solar) {
            { const int _e94 = (n_layer + 1);
            for (i = 0; i <= _e94; ++i) {
              { const int _e95 = n_profile;
              for (l = 1; l <= _e95; ++l) {
                radout.flux_direct_clear_sph(l, i, i_channel) = (radout.flux_direct_clear_sph(l, i, i_channel) + (weight_channel_incr * sph.clear.flux_direct(l, i)));
              } }
            } }
            { const int _e96 = n_layer;
            for (i = 1; i <= _e96; ++i) {
              { const int _e97 = n_profile;
              for (l = 1; l <= _e97; ++l) {
                radout.flux_direct_clear_div(l, i, i_channel) = (radout.flux_direct_clear_div(l, i, i_channel) + (weight_channel_incr * sph.clear.flux_direct_div(l, i)));
              } }
            } }
          } else {
            { const int _e98 = n_layer;
            for (i = 0; i <= _e98; ++i) {
              { const int _e99 = n_profile;
              for (l = 1; l <= _e99; ++l) {
                radout.flux_direct_clear(l, i, i_channel) = (radout.flux_direct_clear(l, i, i_channel) + (weight_channel_incr * flux_direct_incr_clear(l, i)));
              } }
            } }
          }
        }
        { const int _e100 = n_layer;
        for (i = 0; i <= _e100; ++i) {
          { const int _e101 = n_profile;
          for (l = 1; l <= _e101; ++l) {
            radout.flux_up_clear(l, i, i_channel) = (radout.flux_up_clear(l, i, i_channel) + (weight_channel_incr * flux_total_incr_clear(l, ((2 * i) + 1))));
            radout.flux_down_clear(l, i, i_channel) = (radout.flux_down_clear(l, i, i_channel) + (weight_channel_incr * flux_total_incr_clear(l, ((2 * i) + 2))));
          } }
        } }
        if (control.l_actinic_flux_clear) {
          { const int _e102 = n_layer;
          for (i = 1; i <= _e102; ++i) {
            { const int _e103 = n_profile;
            for (l = 1; l <= _e103; ++l) {
              radout.actinic_flux_clear(l, i, i_channel) = (radout.actinic_flux_clear(l, i, i_channel) + (weight_channel_incr * actinic_flux_incr_clear(l, i)));
            } }
          } }
        }
      }
      if (control.l_contrib_func) {
        { const int _e104 = n_layer;
        for (i = 1; i <= _e104; ++i) {
          { const int _e105 = n_profile;
          for (l = 1; l <= _e105; ++l) {
            radout.contrib_funci(l, i, i_channel) = (radout.contrib_funci(l, i, i_channel) + (weight_channel_incr * contrib_funci_incr(l, i)));
            radout.contrib_funcf(l, i, i_channel) = (radout.contrib_funcf(l, i, i_channel) + (weight_channel_incr * contrib_funcf_incr(l, i)));
          } }
        } }
      }
    } else if ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_rad)))) {
      { const int _e106 = n_direction;
      for (k = 1; k <= _e106; ++k) {
        { const int _e107 = n_viewing_level;
        for (i = 1; i <= _e107; ++i) {
          { const int _e108 = n_profile;
          for (l = 1; l <= _e108; ++l) {
            radout.radiance(l, i, k, i_channel) = (radout.radiance(l, i, k, i_channel) + (weight_channel_incr * radiance_incr(l, i, k)));
          } }
        } }
      } }
    } else if ((((control.i_angular_integration == ip_spherical_harmonic)) && ((control.i_sph_mode == ip_sph_mode_j)))) {
      { const int _e109 = n_viewing_level;
      for (i = 1; i <= _e109; ++i) {
        { const int _e110 = n_profile;
        for (l = 1; l <= _e110; ++l) {
          radout.photolysis(l, i, i_channel) = (radout.photolysis(l, i, i_channel) + (weight_channel_incr * photolysis_incr(l, i)));
        } }
      } }
    }
  }
}

}  // namespace lfric::physics
