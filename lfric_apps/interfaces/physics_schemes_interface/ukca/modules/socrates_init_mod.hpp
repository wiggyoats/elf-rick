// Bridge to socrates_init_mod's module variables for the translated RADAER code: the band counts are references
// to the SOCRATES mirror's, the exclusion tables are copied into UKCA-typed arrays by sync() (before each kernel).
#pragma once

#include "physics/comorph/cm_rt.hpp"
#include "physics/socrates/modules/socrates_init_mod.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk::socrates_init_mod {

inline int& n_sw_band = ::lfric::physics::socrates_init_mod::n_sw_band;
inline int& n_lw_band = ::lfric::physics::socrates_init_mod::n_lw_band;
inline A1<int> sw_n_band_exclude;
inline A2<int> sw_index_exclude;
inline A1<int> lw_n_band_exclude;
inline A2<int> lw_index_exclude;

inline void sync() {
  namespace s = ::lfric::physics::socrates_init_mod;
  auto copy1 = [](const auto& f, A1<int>& a) {
    a = A1<int>(f.lbound(1), f.ubound(1));
    for (int i = f.lbound(1); i <= f.ubound(1); ++i) a(i) = f(i);
  };
  auto copy2 = [](const auto& f, A2<int>& a) {
    a = A2<int>(f.lbound(1), f.ubound(1), f.lbound(2), f.ubound(2));
    for (int j = f.lbound(2); j <= f.ubound(2); ++j)
      for (int i = f.lbound(1); i <= f.ubound(1); ++i) a(i, j) = f(i, j);
  };
  copy1(s::sw_n_band_exclude, sw_n_band_exclude);
  copy1(s::lw_n_band_exclude, lw_n_band_exclude);
  copy2(s::sw_index_exclude, sw_index_exclude);
  copy2(s::lw_index_exclude, lw_index_exclude);
}

}  // namespace lfric::physics::uk::socrates_init_mod
