// calc_photolysis_incr_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/calc_photolysis_incr_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_qy.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// calc_photolysis_incr (calc_photolysis_incr_mod.f90 lines 30-186)
void calc_photolysis_incr(strspecdata& sp, double* photolysis_rate_incr_p, int nd_profile, int nd_flux_profile, int nd_layer, int nd_esft_term, int nd_abs, double weight_channel_incr, int i_band, lg* l_path_p, int* iex_minor_p, int i_sub, int n_layer, int n_profile, double* k_abs_layer_p, strqy* photol_p) {
  Fa<double, 3> photolysis_rate_incr(photolysis_rate_incr_p, 1, nd_flux_profile, 1, nd_layer, 1, sp.dim.nd_pathway);
  Fa<lg, 1> l_path(l_path_p, 1, sp.dim.nd_pathway);
  Fa<int, 1> iex_minor(iex_minor_p, 1, nd_abs);
  Fa<double, 4> k_abs_layer(k_abs_layer_p, 1, nd_profile, 1, nd_layer, 1, nd_esft_term, 1, nd_abs);
  Fa<strqy, 1> photol(photol_p, 1, sp.photol.n_pathway);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "CALC_PHOTOLYSIS_INCR";
  [[maybe_unused]] int i_wl = uninit_value<int>();
  [[maybe_unused]] int i_gas_last = uninit_value<int>();
  [[maybe_unused]] int i_path = uninit_value<int>();
  [[maybe_unused]] int i_gas = uninit_value<int>();
  [[maybe_unused]] int i_abs = uninit_value<int>();
  [[maybe_unused]] int i_k_sub = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i_k = uninit_value<int>();
  [[maybe_unused]] double sub_band_work = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> photol_work; photol_work.allocate(1, n_profile, 1, n_layer);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  i_gas_last = 0;
  sub_band_work = (weight_channel_incr * sp.var.wavelength_sub_band(0, i_sub));
  { const int _e1 = sp.photol.n_pathway;
  for (i_path = 1; i_path <= _e1; ++i_path) {
    i_wl = sp.photol.qy_sub(i_sub, i_path);
    i_gas = sp.photol.pathway_absorber(i_path);
    if (((i_wl > 0) && (sp.map.n_k_sub_band(i_gas, i_sub) > 0))) {
      l_path(i_path) = true;
      if ((i_gas != i_gas_last)) {
        { const int _e2 = sp.gas.n_band_absorb(i_band);
        for (i_abs = 1; i_abs <= _e2; ++i_abs) {
          if ((sp.gas.index_absorb(i_abs, i_band) == i_gas)) break;
        } }
        if ((iex_minor(i_abs) > 0)) {
          { const int _e3 = sp.map.n_k_sub_band(i_gas, i_sub);
          for (i_k_sub = 1; i_k_sub <= _e3; ++i_k_sub) {
            i_k = sp.map.list_k_sub_band(i_k_sub, i_gas, i_sub);
            if ((i_k == iex_minor(i_abs))) {
              { const int _e4 = n_layer;
              for (i = 1; i <= _e4; ++i) {
                { const int _e5 = n_profile;
                for (l = 1; l <= _e5; ++l) {
                  photol_work(l, i) = (k_abs_layer(l, i, i_k, i_abs) * sub_band_work);
                } }
              } }
              break;
            } else if ((i_k_sub == sp.map.n_k_sub_band(i_gas, i_sub))) {
              {
                const auto _l13 = fview(photol_work);
                for (int _i7 = 1; _i7 <= _l13.ext[1]; ++_i7)
                  for (int _i6 = 1; _i6 <= _l13.ext[0]; ++_i6)
                    _l13.at(_i6, _i7) = 0.0;
              }
            }
          } }
        } else if ((sp.map.n_k_sub_band(i_gas, i_sub) > 1)) {
          { const int _e14 = n_layer;
          for (i = 1; i <= _e14; ++i) {
            { const int _e15 = n_profile;
            for (l = 1; l <= _e15; ++l) {
              i_k = sp.map.list_k_sub_band(1, i_gas, i_sub);
              photol_work(l, i) = (sp.map.weight_k_sub_band(1, i_gas, i_sub) * k_abs_layer(l, i, i_k, i_abs));
              { const int _e16 = sp.map.n_k_sub_band(i_gas, i_sub);
              for (i_k_sub = 2; i_k_sub <= _e16; ++i_k_sub) {
                i_k = sp.map.list_k_sub_band(i_k_sub, i_gas, i_sub);
                photol_work(l, i) = (photol_work(l, i) + (sp.map.weight_k_sub_band(i_k_sub, i_gas, i_sub) * k_abs_layer(l, i, i_k, i_abs)));
              } }
              photol_work(l, i) = (photol_work(l, i) * sub_band_work);
            } }
          } }
        } else {
          i_k = sp.map.list_k_sub_band(1, i_gas, i_sub);
          { const int _e17 = n_layer;
          for (i = 1; i <= _e17; ++i) {
            { const int _e18 = n_profile;
            for (l = 1; l <= _e18; ++l) {
              photol_work(l, i) = (k_abs_layer(l, i, i_k, i_abs) * sub_band_work);
            } }
          } }
        }
      }
      if ((sp.photol.n_t_lookup_photol(i_path) > 1)) {
        { const int _e19 = n_layer;
        for (i = 1; i <= _e19; ++i) {
          { const int _e20 = n_profile;
          for (l = 1; l <= _e20; ++l) {
            photolysis_rate_incr(l, i, i_path) = (photolysis_rate_incr(l, i, i_path) + (photol_work(l, i) * photol(i_path).qy(l, i, i_wl)));
          } }
        } }
      } else {
        { const int _e21 = n_layer;
        for (i = 1; i <= _e21; ++i) {
          { const int _e22 = n_profile;
          for (l = 1; l <= _e22; ++l) {
            photolysis_rate_incr(l, i, i_path) = (photolysis_rate_incr(l, i, i_path) + (photol_work(l, i) * sp.photol.quantum_yield(1, i_wl, i_path)));
          } }
        } }
      }
      i_gas_last = i_gas;
    }
  } }
}

}  // namespace lfric::physics
