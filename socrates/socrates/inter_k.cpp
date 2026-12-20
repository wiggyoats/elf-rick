// inter_k (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/inter_k.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"

namespace lfric::physics {

// inter_k (inter_k.f90 lines 28-317)
void inter_k(int n_profile, int n_layer, int* n_band_absorb_p, int* mix_gas_band_p, int n_mix_gas, int* index_mix_gas_p, int i_band_esft, int i_band, int n_continuum, double* k_continuum_p, lg l_continuum, int* index_continuum_p, double* k_h2oc_p, double* fac00_p, double* fac01_p, double* fac10_p, double* fac11_p, double* fac00c_p, double* fac01c_p, double* fac10c_p, double* fac11c_p, double* facc00_p, double* facc01_p, int* jp_p, int* jph2oc_p, int* jt_p, int* jtt_p, int* jto2c_p, int* jtswo3_p, double* k_esft_p, double* k_mix_gas_p, double f_mix, double* gas_mix_ratio_p, double* gas_mix_amt_p, double* k_esft_layer_p, double* k_mix_gas_layer_p, double* k_contm_layer_p, int nd_profile, int nd_layer, int nd_band, int nd_species, int nd_continuum, int nd_esft_term, int nd_mix, int nd_tmp, int nd_pre, int nd_band_mix_gas) {
  using rad_pcf::ip_cont_h2o;
  using rad_pcf::ip_cont_o2n2_2;
  Fa<int, 1> n_band_absorb(n_band_absorb_p, 1, nd_band);
  Fa<int, 1> mix_gas_band(mix_gas_band_p, 1, nd_band);
  Fa<int, 2> index_mix_gas(index_mix_gas_p, 1, 2, 1, nd_band_mix_gas);
  Fa<double, 4> k_continuum(k_continuum_p, 1, nd_esft_term, 1, 5, 1, nd_band, 1, nd_continuum);
  Fa<int, 2> index_continuum(index_continuum_p, 1, nd_band, 1, nd_continuum);
  Fa<double, 3> k_h2oc(k_h2oc_p, 1, nd_pre, 1, nd_tmp, 1, nd_esft_term);
  Fa<double, 2> fac00(fac00_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac01(fac01_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac10(fac10_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac11(fac11_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac00c(fac00c_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac01c(fac01c_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac10c(fac10c_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac11c(fac11c_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> facc00(facc00_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> facc01(facc01_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jp(jp_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jph2oc(jph2oc_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jt(jt_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jtt(jtt_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jto2c(jto2c_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jtswo3(jtswo3_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 4> k_esft(k_esft_p, 1, nd_tmp, 1, nd_pre, 1, nd_esft_term, 1, nd_species);
  Fa<double, 5> k_mix_gas(k_mix_gas_p, 1, nd_pre, 1, nd_tmp, 1, nd_mix, 1, nd_esft_term, 1, nd_band_mix_gas);
  Fa<double, 3> gas_mix_ratio(gas_mix_ratio_p, 1, nd_profile, 1, nd_layer, 1, nd_species);
  Fa<double, 2> gas_mix_amt(gas_mix_amt_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 4> k_esft_layer(k_esft_layer_p, 1, nd_profile, 1, nd_layer, 1, nd_esft_term, 1, nd_species);
  Fa<double, 3> k_mix_gas_layer(k_mix_gas_layer_p, 1, nd_profile, 1, nd_esft_term, 1, nd_layer);
  Fa<double, 4> k_contm_layer(k_contm_layer_p, 1, nd_profile, 1, nd_esft_term, 1, nd_layer, 1, nd_continuum);
  constexpr double oneminus = 0.999999;
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "INTER_K";
  [[maybe_unused]] int jp1 = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> fac000; fac000.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> fac100; fac100.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> fac010; fac010.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> fac110; fac110.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> fac001; fac001.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> fac101; fac101.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> fac011; fac011.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> fac111; fac111.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] double fu = uninit_value<double>();
  [[maybe_unused]] double compfu = uninit_value<double>();
  [[maybe_unused]] double specparm = uninit_value<double>();
  [[maybe_unused]] double specmult = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ig = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<int, 2> ju; ju.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] int jtt1 = uninit_value<int>();
  [[maybe_unused]] int jto2c1 = uninit_value<int>();
  [[maybe_unused]] int jt1 = uninit_value<int>();
  [[maybe_unused]] int ju1 = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ib = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((l_continuum && ((n_continuum != 0)))) {
    { const int _e1 = n_continuum;
    for (ic = 1; ic <= _e1; ++ic) {
      if ((index_continuum(i_band, ic) == ip_cont_h2o)) {
        { const int _e2 = i_band_esft;
        for (k = 1; k <= _e2; ++k) {
          { const int _e3 = n_layer;
          for (i = 1; i <= _e3; ++i) {
            { const int _e4 = n_profile;
            for (l = 1; l <= _e4; ++l) {
              jp1 = (jph2oc(l, i) + 1);
              jt1 = (jtswo3(l, i) + 1);
              k_contm_layer(l, k, i, ic) = fmax2(0.0, ((((fac00c(l, i) * k_h2oc(jph2oc(l, i), jtswo3(l, i), k)) + (fac10c(l, i) * k_h2oc(jp1, jtswo3(l, i), k))) + (fac01c(l, i) * k_h2oc(jph2oc(l, i), jt1, k))) + (fac11c(l, i) * k_h2oc(jp1, jt1, k))));
            } }
          } }
        } }
      } else if ((index_continuum(i_band, ic) == ip_cont_o2n2_2)) {
        { const int _e5 = i_band_esft;
        for (k = 1; k <= _e5; ++k) {
          { const int _e6 = n_layer;
          for (i = 1; i <= _e6; ++i) {
            { const int _e7 = n_profile;
            for (l = 1; l <= _e7; ++l) {
              jto2c1 = (jto2c(l, i) + 1);
              k_contm_layer(l, k, i, ic) = fmax2(0.0, ((facc00(l, i) * k_continuum(k, jto2c(l, i), i_band, ic)) + (facc01(l, i) * k_continuum(k, jto2c1, i_band, ic))));
            } }
          } }
        } }
      } else {
        { const int _e8 = i_band_esft;
        for (k = 1; k <= _e8; ++k) {
          { const int _e9 = n_layer;
          for (i = 1; i <= _e9; ++i) {
            { const int _e10 = n_profile;
            for (l = 1; l <= _e10; ++l) {
              k_contm_layer(l, k, i, ic) = k_continuum(k, 1, i_band, ic);
            } }
          } }
        } }
      }
    } }
  }
  { const int _e11 = n_band_absorb(i_band);
  for (ig = 1; ig <= _e11; ++ig) {
    { const int _e12 = i_band_esft;
    for (k = 1; k <= _e12; ++k) {
      { const int _e13 = n_layer;
      for (i = 1; i <= _e13; ++i) {
        { const int _e14 = n_profile;
        for (l = 1; l <= _e14; ++l) {
          jp1 = (jp(l, i) + 1);
          jt1 = (jt(l, i) + 1);
          jtt1 = (jtt(l, i) + 1);
          k_esft_layer(l, i, k, ig) = fmax2(0.0, ((((fac00(l, i) * k_esft(jt(l, i), jp(l, i), k, ig)) + (fac10(l, i) * k_esft(jtt(l, i), jp1, k, ig))) + (fac01(l, i) * k_esft(jt1, jp(l, i), k, ig))) + (fac11(l, i) * k_esft(jtt1, jp1, k, ig))));
        } }
      } }
    } }
  } }
  if ((n_mix_gas != 0)) {
    ib = mix_gas_band(i_band);
    { const int _e15 = n_layer;
    for (i = 1; i <= _e15; ++i) {
      { const int _e16 = n_profile;
      for (l = 1; l <= _e16; ++l) {
        gas_mix_amt(l, i) = (gas_mix_ratio(l, i, index_mix_gas(1, ib)) + (f_mix * gas_mix_ratio(l, i, index_mix_gas(2, ib))));
        specparm = fmin2((gas_mix_ratio(l, i, index_mix_gas(1, ib)) / gas_mix_amt(l, i)), oneminus);
        specmult = (8.0 * specparm);
        ju(l, i) = (1 + static_cast<int>(specmult));
        fu = (1.0 - std::fmod(specmult, 1.0));
        compfu = (1.0 - fu);
        fac000(l, i) = (fac00(l, i) * fu);
        fac100(l, i) = (fac10(l, i) * fu);
        fac010(l, i) = (fac01(l, i) * fu);
        fac110(l, i) = (fac11(l, i) * fu);
        fac001(l, i) = (fac00(l, i) * compfu);
        fac101(l, i) = (fac10(l, i) * compfu);
        fac011(l, i) = (fac01(l, i) * compfu);
        fac111(l, i) = (fac11(l, i) * compfu);
      } }
    } }
    { const int _e17 = i_band_esft;
    for (k = 1; k <= _e17; ++k) {
      { const int _e18 = n_layer;
      for (i = 1; i <= _e18; ++i) {
        { const int _e19 = n_profile;
        for (l = 1; l <= _e19; ++l) {
          jp1 = (jp(l, i) + 1);
          jt1 = (jt(l, i) + 1);
          jtt1 = (jtt(l, i) + 1);
          ju1 = (ju(l, i) + 1);
          k_mix_gas_layer(l, k, i) = fmax2(0.0, ((((((((fac000(l, i) * k_mix_gas(jp(l, i), jt(l, i), ju(l, i), k, ib)) + (fac100(l, i) * k_mix_gas(jp1, jtt(l, i), ju(l, i), k, ib))) + (fac010(l, i) * k_mix_gas(jp(l, i), jt1, ju(l, i), k, ib))) + (fac110(l, i) * k_mix_gas(jp1, jtt1, ju(l, i), k, ib))) + (fac001(l, i) * k_mix_gas(jp(l, i), jt(l, i), ju1, k, ib))) + (fac101(l, i) * k_mix_gas(jp1, jtt(l, i), ju1, k, ib))) + (fac011(l, i) * k_mix_gas(jp(l, i), jt1, ju1, k, ib))) + (fac111(l, i) * k_mix_gas(jp1, jtt1, ju1, k, ib))));
        } }
      } }
    } }
  }
}

}  // namespace lfric::physics
