// rebin_esft_terms (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/rebin_esft_terms.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// rebin_esft_terms (rebin_esft_terms.f90 lines 25-128)
void rebin_esft_terms(int i_band_esft_mix, int n_esft_red, int i_profile, int i_layer, double* w_esft_target_p, double* glim_target_p, double* k_esft_layer_mix_p, double* w_esft_mix_p, double* k_esft_layer_mix_red_p, double* glim_mix_red_p, int nd_profile, int nd_layer, int nd_esft_max) {
  Fa<double, 1> w_esft_target(w_esft_target_p, 1, nd_esft_max);
  Fa<double, 1> glim_target(glim_target_p, 1, (nd_esft_max + 1));
  Fa<double, 3> k_esft_layer_mix(k_esft_layer_mix_p, 1, nd_profile, 1, nd_layer, 1, (nd_esft_max * nd_esft_max));
  Fa<double, 1> w_esft_mix(w_esft_mix_p, 1, (nd_esft_max * nd_esft_max));
  Fa<double, 3> k_esft_layer_mix_red(k_esft_layer_mix_red_p, 1, nd_profile, 1, nd_layer, 1, nd_esft_max);
  Fa<double, 1> glim_mix_red(glim_mix_red_p, 1, (nd_esft_max + 1));
  [[maybe_unused]] double w_esft_mix_current = uninit_value<double>();
  [[maybe_unused]] double w_esft_part = uninit_value<double>();
  static double eps = 1.0e-08;
  [[maybe_unused]] int iex_mix = uninit_value<int>();
  [[maybe_unused]] int iex_mix_red = uninit_value<int>();
  {
    const auto _l8 = fview(glim_mix_red);
    for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
      _l8.at(_i1) = 0.0;
  }
  iex_mix_red = 1;
  iex_mix = 1;
  { while ((iex_mix <= i_band_esft_mix)) {
    w_esft_mix_current = w_esft_mix(iex_mix);
    { while (((glim_mix_red((iex_mix_red + 1)) + w_esft_mix_current) > (glim_target((iex_mix_red + 1)) * ((1.0 + eps))))) {
      w_esft_part = (glim_target((iex_mix_red + 1)) - glim_mix_red((iex_mix_red + 1)));
      glim_mix_red((iex_mix_red + 1)) = glim_target((iex_mix_red + 1));
      k_esft_layer_mix_red(i_profile, i_layer, iex_mix_red) = (k_esft_layer_mix_red(i_profile, i_layer, iex_mix_red) + (w_esft_part * k_esft_layer_mix(i_profile, i_layer, iex_mix)));
      w_esft_mix_current = (w_esft_mix_current - w_esft_part);
      iex_mix_red = (iex_mix_red + 1);
      glim_mix_red((iex_mix_red + 1)) = glim_mix_red(iex_mix_red);
    } }
    glim_mix_red((iex_mix_red + 1)) = (glim_mix_red((iex_mix_red + 1)) + w_esft_mix_current);
    k_esft_layer_mix_red(i_profile, i_layer, iex_mix_red) = (k_esft_layer_mix_red(i_profile, i_layer, iex_mix_red) + (w_esft_mix_current * k_esft_layer_mix(i_profile, i_layer, iex_mix)));
    iex_mix = (iex_mix + 1);
  } }
  {
    const auto _l18 = fview(k_esft_layer_mix_red.sec<1>(IX(i_profile), IX(i_layer), RG(1, n_esft_red, 1)));
    const auto _v16 = fview(k_esft_layer_mix_red.sec<1>(IX(i_profile), IX(i_layer), RG(1, n_esft_red, 1)));
    const auto _v17 = fview(w_esft_target.sec<1>(RG(1, n_esft_red, 1)));
    for (int _i9 = 1; _i9 <= _l18.ext[0]; ++_i9)
      _l18.at(_i9) = (_v16.at(_i9) / _v17.at(_i9));
  }
}

}  // namespace lfric::physics
