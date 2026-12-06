// map_sub_bands_mod (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/map_sub_bands_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// map_sub_bands (map_sub_bands_mod.f90 lines 27-284)
void map_sub_bands(strspecdata& sp) {
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int i_sub = uninit_value<int>();
  [[maybe_unused]] int i_k = uninit_value<int>();
  [[maybe_unused]] int i_band = uninit_value<int>();
  [[maybe_unused]] int i_gas = uninit_value<int>();
  [[maybe_unused]] int j_first = uninit_value<int>();
  [[maybe_unused]] int j_last = uninit_value<int>();
  [[maybe_unused]] int i_k_min = uninit_value<int>();
  [[maybe_unused]] int i_k_max = uninit_value<int>();
  [[maybe_unused]] int n_k = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> i_sub_band_gas; i_sub_band_gas.allocate(1, sp.dim.nd_band);
  [[maybe_unused]] double recip_total_energy = uninit_value<double>();
  {
    const auto _l8 = fview(sp.map.n_sub_band_k);
    for (int _i2 = 1; _i2 <= _l8.ext[1]; ++_i2)
      for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
        _l8.at(_i1, _i2) = 0;
  }
  {
    const auto _l16 = fview(sp.map.n_k_sub_band);
    for (int _i10 = 1; _i10 <= _l16.ext[1]; ++_i10)
      for (int _i9 = 1; _i9 <= _l16.ext[0]; ++_i9)
        _l16.at(_i9, _i10) = 0;
  }
  { const int _e17 = sp.var.n_sub_band;
  for (i_sub = 1; i_sub <= _e17; ++i_sub) {
    i_band = sp.var.index_sub_band(1, i_sub);
    i_k = sp.var.index_sub_band(2, i_sub);
    if ((i_k == 0)) {
      if ((sp.gas.n_band_absorb(i_band) > 0)) {
        {
          const auto _l25 = fview(sp.map.n_sub_band_k.sec<1>(RG(sp.map.n_sub_band_k.lbound(1), sp.map.n_sub_band_k.ubound(1), 1), IX(i_band)));
          for (int _i18 = 1; _i18 <= _l25.ext[0]; ++_i18)
            _l25.at(_i18) = 1;
        }
        i_gas = sp.gas.index_absorb(1, i_band);
        sp.map.n_k_sub_band(i_gas, i_sub) = sp.gas.i_band_k(i_band, i_gas);
      }
    } else {
      i_gas = sp.gas.index_absorb(1, i_band);
      sp.map.n_sub_band_k(i_k, i_band) = (sp.map.n_sub_band_k(i_k, i_band) + 1);
      sp.map.n_k_sub_band(i_gas, i_sub) = 1;
    }
    { const int _e26 = sp.gas.n_band_absorb(i_band);
    for (i = 2; i <= _e26; ++i) {
      i_gas = sp.gas.index_absorb(i, i_band);
      if ((sp.gas.sub_band_k(1, i_band, i_gas) == 0)) {
        sp.map.n_k_sub_band(i_gas, i_sub) = sp.gas.i_band_k(i_band, i_gas);
      } else {
        j_first = 0;
        { const int _e27 = sp.gas.n_sub_band_gas(i_band, i_gas);
        for (j = 1; j <= _e27; ++j) {
          if ((sp.gas.wavelength_sub_band(1, j, i_band, i_gas) >= sp.var.wavelength_sub_band(2, i_sub))) break;
          if ((sp.gas.wavelength_sub_band(2, j, i_band, i_gas) > sp.var.wavelength_sub_band(1, i_sub))) {
            if ((j_first == 0)) j_first = j;
            j_last = j;
          }
        } }
        sp.map.n_k_sub_band(i_gas, i_sub) = 0;
        if ((j_first > 0)) {
          i_k_min = [&]() { const auto _v35 = fview(sp.gas.sub_band_k.sec<1>(RG(j_first, j_last, 1), IX(i_band), IX(i_gas))); int _acc = std::numeric_limits<int>::max(); for (int _i28 = 1; _i28 <= _v35.ext[0]; ++_i28) { { const auto _x = _v35.at(_i28); if (_x < _acc) _acc = _x; } } return _acc; }();
          i_k_max = [&]() { const auto _v43 = fview(sp.gas.sub_band_k.sec<1>(RG(j_first, j_last, 1), IX(i_band), IX(i_gas))); int _acc = std::numeric_limits<int>::lowest(); for (int _i36 = 1; _i36 <= _v43.ext[0]; ++_i36) { { const auto _x = _v43.at(_i36); if (_x > _acc) _acc = _x; } } return _acc; }();
          { for (;;) {
            sp.map.n_k_sub_band(i_gas, i_sub) = (sp.map.n_k_sub_band(i_gas, i_sub) + 1);
            if ((i_k_min >= i_k_max)) break;
            i_k_min = [&]() { const auto _v51 = fview(sp.gas.sub_band_k.sec<1>(RG(j_first, j_last, 1), IX(i_band), IX(i_gas))); const auto _v52 = fview(sp.gas.sub_band_k.sec<1>(RG(j_first, j_last, 1), IX(i_band), IX(i_gas))); int _acc = std::numeric_limits<int>::max(); for (int _i44 = 1; _i44 <= _v51.ext[0]; ++_i44) { if ((_v52.at(_i44) > i_k_min)) { { const auto _x = _v51.at(_i44); if (_x < _acc) _acc = _x; } } } return _acc; }();
          } }
        }
      }
    } }
  } }
  sp.dim.nd_sub_band_k = [&]() { const auto _v60 = fview(sp.map.n_sub_band_k); int _acc = std::numeric_limits<int>::lowest(); for (int _i54 = 1; _i54 <= _v60.ext[1]; ++_i54) for (int _i53 = 1; _i53 <= _v60.ext[0]; ++_i53) { { const auto _x = _v60.at(_i53, _i54); if (_x > _acc) _acc = _x; } } return _acc; }();
  sp.dim.nd_k_sub_band = [&]() { const auto _v68 = fview(sp.map.n_k_sub_band); int _acc = std::numeric_limits<int>::lowest(); for (int _i62 = 1; _i62 <= _v68.ext[1]; ++_i62) for (int _i61 = 1; _i61 <= _v68.ext[0]; ++_i61) { { const auto _x = _v68.at(_i61, _i62); if (_x > _acc) _acc = _x; } } return _acc; }();
  sp.dim.nd_k_term_map = sp.dim.nd_k_term;
  if (sp.map.list_sub_band_k.allocated()) {
    sp.map.list_sub_band_k.deallocate();
  }
  sp.map.list_sub_band_k.allocate(1, sp.dim.nd_sub_band_k, 1, sp.dim.nd_k_term, 1, sp.dim.nd_band);
  if (sp.map.weight_sub_band_k.allocated()) {
    sp.map.weight_sub_band_k.deallocate();
  }
  sp.map.weight_sub_band_k.allocate(1, sp.dim.nd_sub_band_k, 1, sp.dim.nd_k_term, 1, sp.dim.nd_band);
  if (sp.map.list_k_sub_band.allocated()) {
    sp.map.list_k_sub_band.deallocate();
  }
  sp.map.list_k_sub_band.allocate(1, sp.dim.nd_k_sub_band, 1, sp.dim.nd_species, 1, sp.dim.nd_sub_band);
  if (sp.map.weight_k_sub_band.allocated()) {
    sp.map.weight_k_sub_band.deallocate();
  }
  sp.map.weight_k_sub_band.allocate(1, sp.dim.nd_k_sub_band, 1, sp.dim.nd_species, 1, sp.dim.nd_sub_band);
  if (sp.map.weight_k_major.allocated()) {
    sp.map.weight_k_major.deallocate();
  }
  sp.map.weight_k_major.allocate(1, sp.dim.nd_k_term_map, 1, sp.dim.nd_species, 1, sp.dim.nd_k_term_map, 1, sp.dim.nd_band);
  {
    const auto _l76 = fview(sp.map.n_sub_band_k);
    for (int _i70 = 1; _i70 <= _l76.ext[1]; ++_i70)
      for (int _i69 = 1; _i69 <= _l76.ext[0]; ++_i69)
        _l76.at(_i69, _i70) = 0;
  }
  {
    const auto _l84 = fview(i_sub_band_gas);
    for (int _i77 = 1; _i77 <= _l84.ext[0]; ++_i77)
      _l84.at(_i77) = 0;
  }
  {
    const auto _l92 = fview(sp.map.list_sub_band_k);
    for (int _i87 = 1; _i87 <= _l92.ext[2]; ++_i87)
      for (int _i86 = 1; _i86 <= _l92.ext[1]; ++_i86)
        for (int _i85 = 1; _i85 <= _l92.ext[0]; ++_i85)
          _l92.at(_i85, _i86, _i87) = 0;
  }
  {
    const auto _l100 = fview(sp.map.weight_sub_band_k);
    for (int _i95 = 1; _i95 <= _l100.ext[2]; ++_i95)
      for (int _i94 = 1; _i94 <= _l100.ext[1]; ++_i94)
        for (int _i93 = 1; _i93 <= _l100.ext[0]; ++_i93)
          _l100.at(_i93, _i94, _i95) = 0.0;
  }
  {
    const auto _l108 = fview(sp.map.list_k_sub_band);
    for (int _i103 = 1; _i103 <= _l108.ext[2]; ++_i103)
      for (int _i102 = 1; _i102 <= _l108.ext[1]; ++_i102)
        for (int _i101 = 1; _i101 <= _l108.ext[0]; ++_i101)
          _l108.at(_i101, _i102, _i103) = 0;
  }
  {
    const auto _l116 = fview(sp.map.weight_k_sub_band);
    for (int _i111 = 1; _i111 <= _l116.ext[2]; ++_i111)
      for (int _i110 = 1; _i110 <= _l116.ext[1]; ++_i110)
        for (int _i109 = 1; _i109 <= _l116.ext[0]; ++_i109)
          _l116.at(_i109, _i110, _i111) = 0.0;
  }
  {
    const auto _l124 = fview(sp.map.weight_k_major);
    for (int _i120 = 1; _i120 <= _l124.ext[3]; ++_i120)
      for (int _i119 = 1; _i119 <= _l124.ext[2]; ++_i119)
        for (int _i118 = 1; _i118 <= _l124.ext[1]; ++_i118)
          for (int _i117 = 1; _i117 <= _l124.ext[0]; ++_i117)
            _l124.at(_i117, _i118, _i119, _i120) = 0.0;
  }
  { const int _e125 = sp.var.n_sub_band;
  for (i_sub = 1; i_sub <= _e125; ++i_sub) {
    i_band = sp.var.index_sub_band(1, i_sub);
    i_k = sp.var.index_sub_band(2, i_sub);
    recip_total_energy = (1.0 / (((1.0 / sp.var.wavelength_sub_band(1, i_sub)) - (1.0 / sp.var.wavelength_sub_band(2, i_sub)))));
    if ((i_k == 0)) {
      {
        const auto _l133 = fview(sp.map.list_sub_band_k.sec<1>(IX(1), RG(sp.map.list_sub_band_k.lbound(2), sp.map.list_sub_band_k.ubound(2), 1), IX(i_band)));
        for (int _i126 = 1; _i126 <= _l133.ext[0]; ++_i126)
          _l133.at(_i126) = i_sub;
      }
      if ((sp.gas.n_band_absorb(i_band) > 0)) {
        i_gas = sp.gas.index_absorb(1, i_band);
        {
          const auto _l141 = fview(sp.map.n_sub_band_k.sec<1>(RG(sp.map.n_sub_band_k.lbound(1), sp.map.n_sub_band_k.ubound(1), 1), IX(i_band)));
          for (int _i134 = 1; _i134 <= _l141.ext[0]; ++_i134)
            _l141.at(_i134) = 1;
        }
        {
          const auto _l150 = fview(sp.map.weight_sub_band_k.sec<1>(IX(1), RG(sp.map.weight_sub_band_k.lbound(2), sp.map.weight_sub_band_k.ubound(2), 1), IX(i_band)));
          const auto _v149 = fview(sp.gas.w.sec<1>(RG(sp.gas.w.lbound(1), sp.gas.w.ubound(1), 1), IX(i_band), IX(i_gas)));
          for (int _i142 = 1; _i142 <= _l150.ext[0]; ++_i142)
            _l150.at(_i142) = _v149.at(_i142);
        }
        { const int _e151 = sp.gas.i_band_k(i_band, i_gas);
        for (n_k = 1; n_k <= _e151; ++n_k) {
          sp.map.list_k_sub_band(n_k, i_gas, i_sub) = n_k;
          sp.map.weight_k_sub_band(n_k, i_gas, i_sub) = sp.gas.w(n_k, i_band, i_gas);
        } }
      }
    } else {
      i_gas = sp.gas.index_absorb(1, i_band);
      i_sub_band_gas(i_band) = (i_sub_band_gas(i_band) + 1);
      sp.map.n_sub_band_k(i_k, i_band) = (sp.map.n_sub_band_k(i_k, i_band) + 1);
      sp.map.list_sub_band_k(sp.map.n_sub_band_k(i_k, i_band), i_k, i_band) = i_sub;
      if ((sp.gas.sub_band_k(1, i_band, i_gas) == 0)) {
        sp.map.weight_sub_band_k(sp.map.n_sub_band_k(i_k, i_band), i_k, i_band) = sp.gas.w(i_k, i_band, i_gas);
      } else {
        sp.map.weight_sub_band_k(sp.map.n_sub_band_k(i_k, i_band), i_k, i_band) = sp.gas.sub_band_w(i_sub_band_gas(i_band), i_band, i_gas);
      }
      sp.map.list_k_sub_band(1, i_gas, i_sub) = i_k;
      sp.map.weight_k_sub_band(1, i_gas, i_sub) = 1.0;
    }
    { const int _e152 = sp.gas.n_band_absorb(i_band);
    for (i = 2; i <= _e152; ++i) {
      i_gas = sp.gas.index_absorb(i, i_band);
      if (((sp.gas.sub_band_k(1, i_band, i_gas) == 0) || (i_k == 0))) {
        { const int _e153 = sp.gas.i_band_k(i_band, i_gas);
        for (n_k = 1; n_k <= _e153; ++n_k) {
          sp.map.list_k_sub_band(n_k, i_gas, i_sub) = n_k;
          sp.map.weight_k_sub_band(n_k, i_gas, i_sub) = sp.gas.w(n_k, i_band, i_gas);
          if ((i_k == 0)) {
            {
              const auto _l161 = fview(sp.map.weight_k_major.sec<1>(IX(n_k), IX(i), RG(sp.map.weight_k_major.lbound(3), sp.map.weight_k_major.ubound(3), 1), IX(i_band)));
              for (int _i154 = 1; _i154 <= _l161.ext[0]; ++_i154)
                _l161.at(_i154) = sp.gas.w(n_k, i_band, i_gas);
            }
          } else {
            sp.map.weight_k_major(n_k, i, i_k, i_band) = sp.gas.w(n_k, i_band, i_gas);
          }
        } }
      } else {
        j_first = 0;
        { const int _e162 = sp.gas.n_sub_band_gas(i_band, i_gas);
        for (j = 1; j <= _e162; ++j) {
          if ((sp.gas.wavelength_sub_band(1, j, i_band, i_gas) >= sp.var.wavelength_sub_band(2, i_sub))) break;
          if ((sp.gas.wavelength_sub_band(2, j, i_band, i_gas) > sp.var.wavelength_sub_band(1, i_sub))) {
            if ((j_first == 0)) j_first = j;
            j_last = j;
          }
        } }
        if ((j_first > 0)) {
          i_k_min = [&]() { const auto _v170 = fview(sp.gas.sub_band_k.sec<1>(RG(j_first, j_last, 1), IX(i_band), IX(i_gas))); int _acc = std::numeric_limits<int>::max(); for (int _i163 = 1; _i163 <= _v170.ext[0]; ++_i163) { { const auto _x = _v170.at(_i163); if (_x < _acc) _acc = _x; } } return _acc; }();
          i_k_max = [&]() { const auto _v178 = fview(sp.gas.sub_band_k.sec<1>(RG(j_first, j_last, 1), IX(i_band), IX(i_gas))); int _acc = std::numeric_limits<int>::lowest(); for (int _i171 = 1; _i171 <= _v178.ext[0]; ++_i171) { { const auto _x = _v178.at(_i171); if (_x > _acc) _acc = _x; } } return _acc; }();
          n_k = 0;
          { for (;;) {
            n_k = (n_k + 1);
            sp.map.list_k_sub_band(n_k, i_gas, i_sub) = i_k_min;
            { const int _e179 = j_last;
            for (j = j_first; j <= _e179; ++j) {
              if ((sp.gas.sub_band_k(j, i_band, i_gas) == i_k_min)) {
                sp.map.weight_k_sub_band(n_k, i_gas, i_sub) = (sp.map.weight_k_sub_band(n_k, i_gas, i_sub) + ((((1.0 / fmax2(sp.gas.wavelength_sub_band(1, j, i_band, i_gas), sp.var.wavelength_sub_band(1, i_sub))) - (1.0 / fmin2(sp.gas.wavelength_sub_band(2, j, i_band, i_gas), sp.var.wavelength_sub_band(2, i_sub))))) * recip_total_energy));
              }
            } }
            sp.map.weight_k_major(i_k_min, i, i_k, i_band) = (sp.map.weight_k_major(i_k_min, i, i_k, i_band) + ((sp.map.weight_k_sub_band(n_k, i_gas, i_sub) * sp.map.weight_sub_band_k(sp.map.n_sub_band_k(i_k, i_band), i_k, i_band)) / sp.gas.w(i_k, i_band, sp.gas.index_absorb(1, i_band))));
            if ((i_k_min >= i_k_max)) break;
            i_k_min = [&]() { const auto _v187 = fview(sp.gas.sub_band_k.sec<1>(RG(j_first, j_last, 1), IX(i_band), IX(i_gas))); const auto _v188 = fview(sp.gas.sub_band_k.sec<1>(RG(j_first, j_last, 1), IX(i_band), IX(i_gas))); int _acc = std::numeric_limits<int>::max(); for (int _i180 = 1; _i180 <= _v187.ext[0]; ++_i180) { if ((_v188.at(_i180) > i_k_min)) { { const auto _x = _v187.at(_i180); if (_x < _acc) _acc = _x; } } } return _acc; }();
          } }
        }
      }
    } }
  } }
  sp.dim.nd_sub_band_gas = 0;
  sp.gas.sub_band_k.deallocate();
  sp.gas.sub_band_w.deallocate();
  sp.gas.wavelength_sub_band.deallocate();
  allocate_spectrum(sp);
}

}  // namespace lfric::physics
