// spherical_path (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/spherical_path.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

// spherical_path (spherical_path.f90 lines 25-264)
void spherical_path(strdim& dimen, stratm& atm, strbound& bound, strsphgeo& sph) {
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SPHERICAL_PATH";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> impact_sq; impact_sq.allocate(1, dimen.nd_profile, 0, (dimen.nd_layer + 1));
  [[maybe_unused]] Fal<double, 2> r_layer_sq; r_layer_sq.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> r_level_sq; r_level_sq.allocate(1, dimen.nd_profile, 0, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> recip_layer_depth; recip_layer_depth.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] double path_upper = uninit_value<double>();
  [[maybe_unused]] double path_lower = uninit_value<double>();
  [[maybe_unused]] double path_weight = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  ii = 0;
  { const int _e1 = atm.n_profile;
  for (l = 1; l <= _e1; ++l) {
    r_level_sq(l, 0) = (atm.r_level(l, 0) * atm.r_level(l, 0));
    if ((bound.cos_zen(l, ii) < 0.0)) {
      impact_sq(l, ii) = (r_level_sq(l, 0) * ((1.0 - (bound.cos_zen(l, ii) * bound.cos_zen(l, ii)))));
    }
  } }
  { const int _e2 = atm.n_layer;
  for (i = 1; i <= _e2; ++i) {
    { const int _e3 = atm.n_profile;
    for (l = 1; l <= _e3; ++l) {
      recip_layer_depth(l, i) = (1.0 / ((atm.r_level(l, (i - 1)) - atm.r_level(l, i))));
      r_level_sq(l, i) = (atm.r_level(l, i) * atm.r_level(l, i));
      if ((bound.cos_zen(l, ii) < 0.0)) {
        if ((impact_sq(l, ii) >= r_level_sq(l, (i - 1)))) {
          sph.common.path(l, i, ii) = 0.0;
        } else if ((impact_sq(l, ii) >= r_level_sq(l, i))) {
          sph.common.path(l, i, ii) = ((2.0 * std::sqrt((r_level_sq(l, (i - 1)) - impact_sq(l, ii)))) * recip_layer_depth(l, i));
        } else {
          sph.common.path(l, i, ii) = ((2.0 * ((std::sqrt((r_level_sq(l, (i - 1)) - impact_sq(l, ii))) - std::sqrt((r_level_sq(l, i) - impact_sq(l, ii)))))) * recip_layer_depth(l, i));
        }
      } else {
        sph.common.path(l, i, ii) = 0.0;
      }
    } }
  } }
  { const int _e4 = atm.n_layer;
  for (ii = 1; ii <= _e4; ++ii) {
    { const int _e5 = atm.n_profile;
    for (l = 1; l <= _e5; ++l) {
      if ((bound.lit(l, ii) > 0.0)) {
        r_layer_sq(l, ii) = (atm.r_layer(l, ii) * atm.r_layer(l, ii));
        impact_sq(l, ii) = (r_layer_sq(l, ii) * ((1.0 - (bound.cos_zen(l, ii) * bound.cos_zen(l, ii)))));
      }
    } }
    { const int _e6 = atm.n_layer;
    for (i = 1; i <= _e6; ++i) {
      { const int _e7 = atm.n_profile;
      for (l = 1; l <= _e7; ++l) {
        if ((bound.lit(l, ii) > 0.0)) {
          if (((bound.cos_zen(l, ii) >= 0.0) || (impact_sq(l, ii) >= r_level_sq(l, ii)))) {
            if ((i < ii)) {
              sph.common.path(l, i, ii) = (((std::sqrt((r_level_sq(l, (i - 1)) - impact_sq(l, ii))) - std::sqrt((r_level_sq(l, i) - impact_sq(l, ii))))) * recip_layer_depth(l, i));
            } else {
              sph.common.path(l, i, ii) = 0.0;
            }
          } else {
            if ((i <= ii)) {
              sph.common.path(l, i, ii) = (((std::sqrt((r_level_sq(l, (i - 1)) - impact_sq(l, ii))) - std::sqrt((r_level_sq(l, i) - impact_sq(l, ii))))) * recip_layer_depth(l, i));
            } else {
              if ((impact_sq(l, ii) >= r_level_sq(l, (i - 1)))) {
                sph.common.path(l, i, ii) = 0.0;
              } else if ((impact_sq(l, ii) >= r_level_sq(l, i))) {
                sph.common.path(l, i, ii) = ((2.0 * std::sqrt((r_level_sq(l, (i - 1)) - impact_sq(l, ii)))) * recip_layer_depth(l, i));
              } else {
                sph.common.path(l, i, ii) = ((2.0 * ((std::sqrt((r_level_sq(l, (i - 1)) - impact_sq(l, ii))) - std::sqrt((r_level_sq(l, i) - impact_sq(l, ii)))))) * recip_layer_depth(l, i));
              }
            }
          }
        } else {
          sph.common.path(l, i, ii) = 0.0;
        }
      } }
    } }
    { const int _e8 = atm.n_profile;
    for (l = 1; l <= _e8; ++l) {
      if ((bound.lit(l, ii) > 0.0)) {
        if ((bound.cos_zen(l, ii) >= 0.0)) {
          sph.common.path_div(l, ii) = (((std::sqrt((r_level_sq(l, (ii - 1)) - impact_sq(l, ii))) - std::sqrt((r_layer_sq(l, ii) - impact_sq(l, ii))))) / ((atm.r_level(l, (ii - 1)) - atm.r_layer(l, ii))));
        } else if ((impact_sq(l, ii) >= r_level_sq(l, ii))) {
          sph.common.path(l, ii, ii) = (std::sqrt((r_level_sq(l, (ii - 1)) - impact_sq(l, ii))) + std::sqrt((r_layer_sq(l, ii) - impact_sq(l, ii))));
          path_upper = std::sqrt((r_level_sq(l, (ii - 1)) - r_layer_sq(l, ii)));
          path_lower = std::sqrt((r_layer_sq(l, ii) - r_level_sq(l, ii)));
          path_weight = (((atm.r_layer(l, ii) - std::sqrt(impact_sq(l, ii)))) / ((atm.r_layer(l, ii) - atm.r_level(l, ii))));
          sph.common.path(l, ii, ii) = ((((sph.common.path(l, ii, ii) - (path_upper * ((1.0 - path_weight)))) - (path_lower * path_weight))) * recip_layer_depth(l, ii));
          sph.common.path_div(l, ii) = (((path_upper * ((1.0 - path_weight))) / ((atm.r_level(l, (ii - 1)) - atm.r_layer(l, ii)))) + ((path_lower * path_weight) / ((atm.r_layer(l, ii) - atm.r_level(l, ii)))));
        } else {
          sph.common.path_div(l, ii) = (((std::sqrt((r_layer_sq(l, ii) - impact_sq(l, ii))) - std::sqrt((r_level_sq(l, ii) - impact_sq(l, ii))))) / ((atm.r_layer(l, ii) - atm.r_level(l, ii))));
        }
      } else {
        sph.common.path_div(l, ii) = 1.0;
      }
    } }
  } }
  ii = (atm.n_layer + 1);
  { const int _e9 = atm.n_profile;
  for (l = 1; l <= _e9; ++l) {
    if ((bound.lit(l, ii) > 0.0)) {
      impact_sq(l, ii) = (r_level_sq(l, atm.n_layer) * ((1.0 - (bound.cos_zen(l, ii) * bound.cos_zen(l, ii)))));
    }
  } }
  { const int _e10 = atm.n_layer;
  for (i = 1; i <= _e10; ++i) {
    { const int _e11 = atm.n_profile;
    for (l = 1; l <= _e11; ++l) {
      if ((bound.lit(l, ii) > 0.0)) {
        sph.common.path(l, i, ii) = (((std::sqrt((r_level_sq(l, (i - 1)) - impact_sq(l, ii))) - std::sqrt((r_level_sq(l, i) - impact_sq(l, ii))))) * recip_layer_depth(l, i));
      } else {
        sph.common.path(l, i, ii) = 0.0;
      }
    } }
  } }
  {
    const auto _l19 = fview(sph.common.path_base.sec<2>(RG(sph.common.path_base.lbound(1), sph.common.path_base.ubound(1), 1), RG(sph.common.path_base.lbound(2), sph.common.path_base.ubound(2), 1)));
    for (int _i13 = 1; _i13 <= _l19.ext[1]; ++_i13)
      for (int _i12 = 1; _i12 <= _l19.ext[0]; ++_i12)
        _l19.at(_i12, _i13) = 1;
  }
  { const int _e20 = (atm.n_layer + 1);
  for (ii = 0; ii <= _e20; ++ii) {
    { const int _e21 = atm.n_layer;
    for (i = 1; i <= _e21; ++i) {
      { const int _e22 = atm.n_profile;
      for (l = 1; l <= _e22; ++l) {
        if ((sph.common.path(l, i, ii) > 0.0)) {
          sph.common.path_base(l, ii) = i;
        }
      } }
    } }
  } }
}

}  // namespace lfric::physics
