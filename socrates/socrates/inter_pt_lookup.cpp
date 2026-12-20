// inter_pt_lookup (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/inter_pt_lookup.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/modules/gas_list_pcf.hpp"

namespace lfric::physics {

// inter_pt_lookup (inter_pt_lookup.f90 lines 27-282)
void inter_pt_lookup(int nd_profile, int nd_layer, int nd_pre, int nd_tmp, int nd_gas_frac, int nd_species, int nd_species_sb, int n_profile, int n_layer, int n_gas_frac, int n_absorb, int* type_absorb_p, lg* l_self_broadening_p, int* index_sb_p, lg l_water, lg l_mixing_ratio, int i_pointer_water, double* p_p, double* t_p, double* gas_mix_ratio_p, double* p_lookup_p, double* t_lookup_p, double* gf_lookup_p, double* fac00_p, double* fac01_p, double* fac10_p, double* fac11_p, int* jp_p, int* jt_p, int* jtt_p, double* fgf_p, int* jgf_p, int* jgfp1_p) {
  using rad_ccf::mol_weight_air;
  using gas_list_pcf::molar_weight;
  using gas_list_pcf::ip_h2o;
  Fa<int, 1> type_absorb(type_absorb_p, 1, nd_species);
  Fa<lg, 1> l_self_broadening(l_self_broadening_p, 1, nd_species);
  Fa<int, 1> index_sb(index_sb_p, 1, nd_species);
  Fa<double, 2> p(p_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> t(t_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> gas_mix_ratio(gas_mix_ratio_p, 1, nd_profile, 1, nd_layer, 1, nd_species);
  Fa<double, 1> p_lookup(p_lookup_p, 1, nd_pre);
  Fa<double, 2> t_lookup(t_lookup_p, 1, nd_tmp, 1, nd_pre);
  Fa<double, 1> gf_lookup(gf_lookup_p, 1, nd_gas_frac);
  Fa<double, 2> fac00(fac00_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac01(fac01_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac10(fac10_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> fac11(fac11_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jp(jp_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jt(jt_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jtt(jtt_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> fgf(fgf_p, 1, nd_profile, 1, nd_layer, 1, nd_species_sb);
  Fa<int, 3> jgf(jgf_p, 1, nd_profile, 1, nd_layer, 1, nd_species_sb);
  Fa<int, 3> jgfp1(jgfp1_p, 1, nd_profile, 1, nd_layer, 1, nd_species_sb);
  constexpr double eps = std::numeric_limits<double>::epsilon();
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "INTER_PT_LOOKUP";
  [[maybe_unused]] double fp = uninit_value<double>();
  [[maybe_unused]] double ft = uninit_value<double>();
  [[maybe_unused]] double ftt = uninit_value<double>();
  [[maybe_unused]] double compfp = uninit_value<double>();
  [[maybe_unused]] double p_layer = uninit_value<double>();
  [[maybe_unused]] double t_layer = uninit_value<double>();
  [[maybe_unused]] double p_lookup_min = uninit_value<double>();
  [[maybe_unused]] double p_lookup_max = uninit_value<double>();
  [[maybe_unused]] double gf_lookup_min = uninit_value<double>();
  [[maybe_unused]] double gf_lookup_max = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> gf_layer; gf_layer.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] double gf_layer_loc = uninit_value<double>();
  [[maybe_unused]] double ratio_gas = uninit_value<double>();
  [[maybe_unused]] double ratio_water = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int j_sb = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  p_lookup_min = (p_lookup(1) + fmax2((std::abs(p_lookup(1)) * eps), eps));
  p_lookup_max = (p_lookup(nd_pre) - fmax2((std::abs(p_lookup(nd_pre)) * eps), eps));
  { const int _e1 = n_layer;
  for (i = 1; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      p_layer = fmin2(fmax2(std::log(p(l, i)), p_lookup_min), p_lookup_max);
      jp(l, i) = [&]() { const auto _v10 = fview(p_lookup); const auto _v11 = fview(p_lookup); int _acc = 0; double _best = 0; for (int _i3 = 1; _i3 <= _v10.ext[0]; ++_i3) { if (((p_layer - _v11.at(_i3)) >= 0.0)) { const double _x = (p_layer - _v10.at(_i3)); if (_acc == 0 || _x < _best) { _best = _x; _acc = _i3; } } } return _acc; }();
      fp = (((p_layer - p_lookup(jp(l, i)))) / ((p_lookup((jp(l, i) + 1)) - p_lookup(jp(l, i)))));
      t_layer = fmin2(fmax2(t(l, i), (t_lookup(1, jp(l, i)) * ((1.0 + eps)))), (t_lookup(nd_tmp, jp(l, i)) * ((1.0 - eps))));
      jt(l, i) = [&]() { const auto _v19 = fview(t_lookup.sec<1>(RG(t_lookup.lbound(1), t_lookup.ubound(1), 1), IX(jp(l, i)))); const auto _v20 = fview(t_lookup.sec<1>(RG(t_lookup.lbound(1), t_lookup.ubound(1), 1), IX(jp(l, i)))); int _acc = 0; double _best = 0; for (int _i12 = 1; _i12 <= _v19.ext[0]; ++_i12) { if (((t_layer - _v20.at(_i12)) >= 0.0)) { const double _x = (t_layer - _v19.at(_i12)); if (_acc == 0 || _x < _best) { _best = _x; _acc = _i12; } } } return _acc; }();
      ft = (((t_layer - t_lookup(jt(l, i), jp(l, i)))) / ((t_lookup((jt(l, i) + 1), jp(l, i)) - t_lookup(jt(l, i), jp(l, i)))));
      t_layer = fmin2(fmax2(t(l, i), (t_lookup(1, (jp(l, i) + 1)) * ((1.0 + eps)))), (t_lookup(nd_tmp, (jp(l, i) + 1)) * ((1.0 - eps))));
      jtt(l, i) = [&]() { const auto _v28 = fview(t_lookup.sec<1>(RG(t_lookup.lbound(1), t_lookup.ubound(1), 1), IX((jp(l, i) + 1)))); const auto _v29 = fview(t_lookup.sec<1>(RG(t_lookup.lbound(1), t_lookup.ubound(1), 1), IX((jp(l, i) + 1)))); int _acc = 0; double _best = 0; for (int _i21 = 1; _i21 <= _v28.ext[0]; ++_i21) { if (((t_layer - _v29.at(_i21)) >= 0.0)) { const double _x = (t_layer - _v28.at(_i21)); if (_acc == 0 || _x < _best) { _best = _x; _acc = _i21; } } } return _acc; }();
      ftt = (((t_layer - t_lookup(jtt(l, i), (jp(l, i) + 1)))) / ((t_lookup((jtt(l, i) + 1), (jp(l, i) + 1)) - t_lookup(jtt(l, i), (jp(l, i) + 1)))));
      compfp = (1.0 - fp);
      fac00(l, i) = (compfp * ((1.0 - ft)));
      fac10(l, i) = (fp * ((1.0 - ftt)));
      fac01(l, i) = (compfp * ft);
      fac11(l, i) = (fp * ftt);
    } }
  } }
  if ([&]() { const auto _v37 = fview(l_self_broadening.sec<1>(RG(1, n_absorb, 1))); bool _acc = false; for (int _i30 = 1; _i30 <= _v37.ext[0]; ++_i30) { if (_v37.at(_i30)) _acc = true; } return _acc; }()) {
    gf_lookup_min = (gf_lookup(1) + fmax2((gf_lookup(1) * eps), eps));
    gf_lookup_max = (gf_lookup(n_gas_frac) - fmax2((gf_lookup(n_gas_frac) * eps), eps));
    { const int _e38 = n_absorb;
    for (j = 1; j <= _e38; ++j) {
      if (l_self_broadening(j)) {
        j_sb = index_sb(j);
        ratio_gas = (mol_weight_air / ((molar_weight(type_absorb(j)) * 1.0e-03)));
        if (l_water) {
          ratio_water = (mol_weight_air / ((molar_weight(ip_h2o) * 1.0e-03)));
          if (l_mixing_ratio) {
            { const int _e39 = n_layer;
            for (i = 1; i <= _e39; ++i) {
              { const int _e40 = n_profile;
              for (l = 1; l <= _e40; ++l) {
                gf_layer(l, i) = ((gas_mix_ratio(l, i, j) * ratio_gas) / ((1.0 + (gas_mix_ratio(l, i, i_pointer_water) * ratio_water))));
              } }
            } }
          } else {
            { const int _e41 = n_layer;
            for (i = 1; i <= _e41; ++i) {
              { const int _e42 = n_profile;
              for (l = 1; l <= _e42; ++l) {
                gf_layer(l, i) = ((gas_mix_ratio(l, i, j) * ratio_gas) / ((1.0 + (gas_mix_ratio(l, i, i_pointer_water) * ((ratio_water - 1.0))))));
              } }
            } }
          }
        } else {
          { const int _e43 = n_layer;
          for (i = 1; i <= _e43; ++i) {
            { const int _e44 = n_profile;
            for (l = 1; l <= _e44; ++l) {
              gf_layer(l, i) = (gas_mix_ratio(l, i, j) * ratio_gas);
            } }
          } }
        }
        if ((n_gas_frac == 1)) {
          { const int _e45 = n_layer;
          for (i = 1; i <= _e45; ++i) {
            { const int _e46 = n_profile;
            for (l = 1; l <= _e46; ++l) {
              jgf(l, i, j_sb) = 1;
              jgfp1(l, i, j_sb) = 1;
              fgf(l, i, j_sb) = 1.0;
            } }
          } }
        } else {
          { const int _e47 = n_layer;
          for (i = 1; i <= _e47; ++i) {
            { const int _e48 = n_profile;
            for (l = 1; l <= _e48; ++l) {
              gf_layer_loc = fmin2(fmax2(gf_layer(l, i), gf_lookup_min), gf_lookup_max);
              jgf(l, i, j_sb) = [&]() { const auto _v56 = fview(gf_lookup.sec<1>(RG(1, n_gas_frac, 1))); const auto _v57 = fview(gf_lookup.sec<1>(RG(1, n_gas_frac, 1))); int _acc = 0; double _best = 0; for (int _i49 = 1; _i49 <= _v56.ext[0]; ++_i49) { if (((gf_layer_loc - _v57.at(_i49)) >= 0.0)) { const double _x = (gf_layer_loc - _v56.at(_i49)); if (_acc == 0 || _x < _best) { _best = _x; _acc = _i49; } } } return _acc; }();
              jgfp1(l, i, j_sb) = (jgf(l, i, j_sb) + 1);
              fgf(l, i, j_sb) = (1.0 - (((gf_layer_loc - gf_lookup(jgf(l, i, j_sb)))) / ((gf_lookup((jgf(l, i, j_sb) + 1)) - gf_lookup(jgf(l, i, j_sb))))));
            } }
          } }
        }
      }
    } }
  }
}

}  // namespace lfric::physics
