// adjust_ir_radiance (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/adjust_ir_radiance.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_planck.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// adjust_ir_radiance (adjust_ir_radiance.f90 lines 25-250)
void adjust_ir_radiance(strctrl& control, strspecdata& spectrum, stratm& atm, strout& radout, strplanck& planck, int i_band, lg l_clear) {
  using rad_pcf::ip_ir_gauss;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::ip_two_stream;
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
        throw std::runtime_error("adjust_ir_channel: lines 206-215 not ported (not run in the reference cases)");
      }
    } else if ((control.i_angular_integration == ip_spherical_harmonic)) {
      throw std::runtime_error("adjust_ir_channel: lines 223-244 not ported (not run in the reference cases)");
    }
  };
  if (control.l_map_sub_bands) {
    throw std::runtime_error("adjust_ir_radiance: lines 83-101 not ported (not run in the reference cases)");
  } else {
    i_channel = control.map_channel(i_band);
    weight_channel_incr = control.weight_band(i_band);
    adjust_ir_channel();
  }
  if ((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_ir_gauss)))) {
    if (control.l_flux_up_band) {
      throw std::runtime_error("adjust_ir_radiance: lines 114-120 not ported (not run in the reference cases)");
    }
    if (control.l_flux_down_band) {
      throw std::runtime_error("adjust_ir_radiance: lines 123-129 not ported (not run in the reference cases)");
    }
    if (l_clear) {
      throw std::runtime_error("adjust_ir_radiance: lines 132-149 not ported (not run in the reference cases)");
    }
  } else if ((control.i_angular_integration == ip_spherical_harmonic)) {
    throw std::runtime_error("adjust_ir_radiance: lines 157-176 not ported (not run in the reference cases)");
  }
}

}  // namespace lfric::physics
