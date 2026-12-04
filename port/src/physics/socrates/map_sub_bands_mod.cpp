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
        throw std::runtime_error("map_sub_bands: lines 78-101 not ported (not run in the reference cases)");
      }
    } }
  } }
  sp.dim.nd_sub_band_k = [&]() { const auto _v34 = fview(sp.map.n_sub_band_k); int _acc = std::numeric_limits<int>::lowest(); for (int _i28 = 1; _i28 <= _v34.ext[1]; ++_i28) for (int _i27 = 1; _i27 <= _v34.ext[0]; ++_i27) { { const auto _x = _v34.at(_i27, _i28); if (_x > _acc) _acc = _x; } } return _acc; }();
  sp.dim.nd_k_sub_band = [&]() { const auto _v42 = fview(sp.map.n_k_sub_band); int _acc = std::numeric_limits<int>::lowest(); for (int _i36 = 1; _i36 <= _v42.ext[1]; ++_i36) for (int _i35 = 1; _i35 <= _v42.ext[0]; ++_i35) { { const auto _x = _v42.at(_i35, _i36); if (_x > _acc) _acc = _x; } } return _acc; }();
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
    const auto _l50 = fview(sp.map.n_sub_band_k);
    for (int _i44 = 1; _i44 <= _l50.ext[1]; ++_i44)
      for (int _i43 = 1; _i43 <= _l50.ext[0]; ++_i43)
        _l50.at(_i43, _i44) = 0;
  }
  {
    const auto _l58 = fview(i_sub_band_gas);
    for (int _i51 = 1; _i51 <= _l58.ext[0]; ++_i51)
      _l58.at(_i51) = 0;
  }
  {
    const auto _l66 = fview(sp.map.list_sub_band_k);
    for (int _i61 = 1; _i61 <= _l66.ext[2]; ++_i61)
      for (int _i60 = 1; _i60 <= _l66.ext[1]; ++_i60)
        for (int _i59 = 1; _i59 <= _l66.ext[0]; ++_i59)
          _l66.at(_i59, _i60, _i61) = 0;
  }
  {
    const auto _l74 = fview(sp.map.weight_sub_band_k);
    for (int _i69 = 1; _i69 <= _l74.ext[2]; ++_i69)
      for (int _i68 = 1; _i68 <= _l74.ext[1]; ++_i68)
        for (int _i67 = 1; _i67 <= _l74.ext[0]; ++_i67)
          _l74.at(_i67, _i68, _i69) = 0.0;
  }
  {
    const auto _l82 = fview(sp.map.list_k_sub_band);
    for (int _i77 = 1; _i77 <= _l82.ext[2]; ++_i77)
      for (int _i76 = 1; _i76 <= _l82.ext[1]; ++_i76)
        for (int _i75 = 1; _i75 <= _l82.ext[0]; ++_i75)
          _l82.at(_i75, _i76, _i77) = 0;
  }
  {
    const auto _l90 = fview(sp.map.weight_k_sub_band);
    for (int _i85 = 1; _i85 <= _l90.ext[2]; ++_i85)
      for (int _i84 = 1; _i84 <= _l90.ext[1]; ++_i84)
        for (int _i83 = 1; _i83 <= _l90.ext[0]; ++_i83)
          _l90.at(_i83, _i84, _i85) = 0.0;
  }
  {
    const auto _l98 = fview(sp.map.weight_k_major);
    for (int _i94 = 1; _i94 <= _l98.ext[3]; ++_i94)
      for (int _i93 = 1; _i93 <= _l98.ext[2]; ++_i93)
        for (int _i92 = 1; _i92 <= _l98.ext[1]; ++_i92)
          for (int _i91 = 1; _i91 <= _l98.ext[0]; ++_i91)
            _l98.at(_i91, _i92, _i93, _i94) = 0.0;
  }
  { const int _e99 = sp.var.n_sub_band;
  for (i_sub = 1; i_sub <= _e99; ++i_sub) {
    i_band = sp.var.index_sub_band(1, i_sub);
    i_k = sp.var.index_sub_band(2, i_sub);
    recip_total_energy = (1.0 / (((1.0 / sp.var.wavelength_sub_band(1, i_sub)) - (1.0 / sp.var.wavelength_sub_band(2, i_sub)))));
    if ((i_k == 0)) {
      {
        const auto _l107 = fview(sp.map.list_sub_band_k.sec<1>(IX(1), RG(sp.map.list_sub_band_k.lbound(2), sp.map.list_sub_band_k.ubound(2), 1), IX(i_band)));
        for (int _i100 = 1; _i100 <= _l107.ext[0]; ++_i100)
          _l107.at(_i100) = i_sub;
      }
      if ((sp.gas.n_band_absorb(i_band) > 0)) {
        i_gas = sp.gas.index_absorb(1, i_band);
        {
          const auto _l115 = fview(sp.map.n_sub_band_k.sec<1>(RG(sp.map.n_sub_band_k.lbound(1), sp.map.n_sub_band_k.ubound(1), 1), IX(i_band)));
          for (int _i108 = 1; _i108 <= _l115.ext[0]; ++_i108)
            _l115.at(_i108) = 1;
        }
        {
          const auto _l124 = fview(sp.map.weight_sub_band_k.sec<1>(IX(1), RG(sp.map.weight_sub_band_k.lbound(2), sp.map.weight_sub_band_k.ubound(2), 1), IX(i_band)));
          const auto _v123 = fview(sp.gas.w.sec<1>(RG(sp.gas.w.lbound(1), sp.gas.w.ubound(1), 1), IX(i_band), IX(i_gas)));
          for (int _i116 = 1; _i116 <= _l124.ext[0]; ++_i116)
            _l124.at(_i116) = _v123.at(_i116);
        }
        { const int _e125 = sp.gas.i_band_k(i_band, i_gas);
        for (n_k = 1; n_k <= _e125; ++n_k) {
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
        throw std::runtime_error("map_sub_bands: lines 190-191 not ported (not run in the reference cases)");
      } else {
        sp.map.weight_sub_band_k(sp.map.n_sub_band_k(i_k, i_band), i_k, i_band) = sp.gas.sub_band_w(i_sub_band_gas(i_band), i_band, i_gas);
      }
      sp.map.list_k_sub_band(1, i_gas, i_sub) = i_k;
      sp.map.weight_k_sub_band(1, i_gas, i_sub) = 1.0;
    }
    { const int _e126 = sp.gas.n_band_absorb(i_band);
    for (i = 2; i <= _e126; ++i) {
      i_gas = sp.gas.index_absorb(i, i_band);
      if (((sp.gas.sub_band_k(1, i_band, i_gas) == 0) || (i_k == 0))) {
        { const int _e127 = sp.gas.i_band_k(i_band, i_gas);
        for (n_k = 1; n_k <= _e127; ++n_k) {
          sp.map.list_k_sub_band(n_k, i_gas, i_sub) = n_k;
          sp.map.weight_k_sub_band(n_k, i_gas, i_sub) = sp.gas.w(n_k, i_band, i_gas);
          if ((i_k == 0)) {
            {
              const auto _l135 = fview(sp.map.weight_k_major.sec<1>(IX(n_k), IX(i), RG(sp.map.weight_k_major.lbound(3), sp.map.weight_k_major.ubound(3), 1), IX(i_band)));
              for (int _i128 = 1; _i128 <= _l135.ext[0]; ++_i128)
                _l135.at(_i128) = sp.gas.w(n_k, i_band, i_gas);
            }
          } else {
            sp.map.weight_k_major(n_k, i, i_k, i_band) = sp.gas.w(n_k, i_band, i_gas);
          }
        } }
      } else {
        throw std::runtime_error("map_sub_bands: lines 226-272 not ported (not run in the reference cases)");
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
