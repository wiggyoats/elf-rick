// adjust_ir_radiance (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/adjust_ir_radiance.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_planck.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// adjust_ir_radiance (adjust_ir_radiance.f90 lines 25-250)
void adjust_ir_radiance(strctrl& control, strspecdata& spectrum, stratm& atm, strout& radout, strplanck& planck, int i_band, lg l_clear) {
  using rad_pcf::ip_ir_gauss;
  using rad_pcf::ip_sph_mode_flux;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::ip_two_stream;
  using rad_pcf::ip_sph_mode_rad;
  using rad_ccf::pi;
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "ADJUST_IR_RADIANCE";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int id = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int iex = uninit_value<int>();
  [[maybe_unused]] int i_sub_k = uninit_value<int>();
  [[maybe_unused]] int i_sub = uninit_value<int>();
  [[maybe_unused]] int i_channel = uninit_value<int>();
  [[maybe_unused]] int i_major = uninit_value<int>();
  [[maybe_unused]] double weight_channel_incr = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  auto adjust_ir_channel = [&]() -> void {
    if ((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_ir_gauss)))) {
      { const int _e1 = atm.n_layer;
      for (i = 0; i <= _e1; ++i) {
        { const int _e2 = atm.n_profile;
        for (l = 1; l <= _e2; ++l) {
          radout.flux_up(l, i, i_channel) = (radout.flux_up(l, i, i_channel) + (planck.flux(l, i) * weight_channel_incr));
          radout.flux_down(l, i, i_channel) = (radout.flux_down(l, i, i_channel) + (planck.flux(l, i) * weight_channel_incr));
        } }
      } }
      if (l_clear) {
        { const int _e3 = atm.n_layer;
        for (i = 0; i <= _e3; ++i) {
          { const int _e4 = atm.n_profile;
          for (l = 1; l <= _e4; ++l) {
            radout.flux_up_clear(l, i, i_channel) = (radout.flux_up_clear(l, i, i_channel) + (planck.flux(l, i) * weight_channel_incr));
            radout.flux_down_clear(l, i, i_channel) = (radout.flux_down_clear(l, i, i_channel) + (planck.flux(l, i) * weight_channel_incr));
          } }
        } }
      }
    } else if ((control.i_angular_integration == ip_spherical_harmonic)) {
      if ((control.i_sph_mode == ip_sph_mode_flux)) {
        { const int _e5 = atm.n_layer;
        for (i = 0; i <= _e5; ++i) {
          { const int _e6 = atm.n_profile;
          for (l = 1; l <= _e6; ++l) {
            radout.flux_up(l, i, i_channel) = (radout.flux_up(l, i, i_channel) + ((pi * planck.radiance(l, (i + 1))) * weight_channel_incr));
            radout.flux_down(l, i, i_channel) = (radout.flux_down(l, i, i_channel) + ((pi * planck.radiance(l, (i + 1))) * weight_channel_incr));
          } }
        } }
      } else if ((control.i_sph_mode == ip_sph_mode_rad)) {
        { const int _e7 = atm.n_direction;
        for (id = 1; id <= _e7; ++id) {
          { const int _e8 = atm.n_viewing_level;
          for (i = 1; i <= _e8; ++i) {
            { const int _e9 = atm.n_profile;
            for (l = 1; l <= _e9; ++l) {
              radout.radiance(l, i, id, i_channel) = (radout.radiance(l, i, id, i_channel) + (planck.radiance(l, i) * weight_channel_incr));
            } }
          } }
        } }
      }
    }
  };
  if (control.l_map_sub_bands) {
    if ((spectrum.gas.n_band_absorb(i_band) > 0)) {
      i_major = spectrum.gas.index_absorb(1, i_band);
      { const int _e10 = spectrum.gas.i_band_k(i_band, i_major);
      for (iex = 1; iex <= _e10; ++iex) {
        { const int _e11 = spectrum.map.n_sub_band_k(iex, i_band);
        for (i_sub_k = 1; i_sub_k <= _e11; ++i_sub_k) {
          i_sub = spectrum.map.list_sub_band_k(i_sub_k, iex, i_band);
          i_channel = control.map_channel(i_sub);
          weight_channel_incr = (control.weight_band(i_band) * spectrum.map.weight_sub_band_k(i_sub_k, iex, i_band));
          adjust_ir_channel();
        } }
      } }
    } else {
      i_sub = spectrum.map.list_sub_band_k(1, 1, i_band);
      i_channel = control.map_channel(i_sub);
      weight_channel_incr = control.weight_band(i_band);
      adjust_ir_channel();
    }
  } else {
    i_channel = control.map_channel(i_band);
    weight_channel_incr = control.weight_band(i_band);
    adjust_ir_channel();
  }
  if ((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_ir_gauss)))) {
    if (control.l_flux_up_band) {
      { const int _e12 = atm.n_layer;
      for (i = 0; i <= _e12; ++i) {
        { const int _e13 = atm.n_profile;
        for (l = 1; l <= _e13; ++l) {
          radout.flux_up_band(l, i, i_band) = (radout.flux_up_band(l, i, i_band) + (planck.flux(l, i) * control.weight_band(i_band)));
        } }
      } }
    }
    if (control.l_flux_down_band) {
      { const int _e14 = atm.n_layer;
      for (i = 0; i <= _e14; ++i) {
        { const int _e15 = atm.n_profile;
        for (l = 1; l <= _e15; ++l) {
          radout.flux_down_band(l, i, i_band) = (radout.flux_down_band(l, i, i_band) + (planck.flux(l, i) * control.weight_band(i_band)));
        } }
      } }
    }
    if (l_clear) {
      if (control.l_flux_up_clear_band) {
        { const int _e16 = atm.n_layer;
        for (i = 0; i <= _e16; ++i) {
          { const int _e17 = atm.n_profile;
          for (l = 1; l <= _e17; ++l) {
            radout.flux_up_clear_band(l, i, i_band) = (radout.flux_up_clear_band(l, i, i_band) + (planck.flux(l, i) * control.weight_band(i_band)));
          } }
        } }
      }
      if (control.l_flux_down_clear_band) {
        { const int _e18 = atm.n_layer;
        for (i = 0; i <= _e18; ++i) {
          { const int _e19 = atm.n_profile;
          for (l = 1; l <= _e19; ++l) {
            radout.flux_down_clear_band(l, i, i_band) = (radout.flux_down_clear_band(l, i, i_band) + (planck.flux(l, i) * control.weight_band(i_band)));
          } }
        } }
      }
    }
  } else if ((control.i_angular_integration == ip_spherical_harmonic)) {
    if ((control.i_sph_mode == ip_sph_mode_flux)) {
      if (control.l_flux_up_band) {
        { const int _e20 = atm.n_layer;
        for (i = 0; i <= _e20; ++i) {
          { const int _e21 = atm.n_profile;
          for (l = 1; l <= _e21; ++l) {
            radout.flux_up_band(l, i, i_band) = (radout.flux_up_band(l, i, i_band) + ((pi * planck.radiance(l, (i + 1))) * control.weight_band(i_band)));
          } }
        } }
      }
      if (control.l_flux_down_band) {
        { const int _e22 = atm.n_layer;
        for (i = 0; i <= _e22; ++i) {
          { const int _e23 = atm.n_profile;
          for (l = 1; l <= _e23; ++l) {
            radout.flux_down_band(l, i, i_band) = (radout.flux_down_band(l, i, i_band) + ((pi * planck.radiance(l, (i + 1))) * control.weight_band(i_band)));
          } }
        } }
      }
    }
  }
}

}  // namespace lfric::physics
