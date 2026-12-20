// spherical_trans_coeff (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/spherical_trans_coeff.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/vectlib_mod.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// spherical_trans_coeff (spherical_trans_coeff.f90 lines 25-99)
void spherical_trans_coeff(int n_profile, int n_layer, int n_cloud_top, str_ss_prop& ss_prop, strsphgeo& sph) {
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SPHERICAL_TRANS_COEFF";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> tau_sph; tau_sph.allocate(1, n_profile);
  [[maybe_unused]] Fal<double, 1> tau_sph_layer; tau_sph_layer.allocate(1, n_profile);
  [[maybe_unused]] int path_base = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = (n_layer + 1);
  for (ii = 0; ii <= _e1; ++ii) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      path_base = std::min<int>(sph.common.path_base(l, ii), (n_cloud_top - 1));
      tau_sph(l) = [&]() { const auto _v10 = fview(sph.common.path.sec<1>(IX(l), RG(1, path_base, 1), IX(ii))); const auto _v11 = fview(ss_prop.tau_clr.sec<1>(IX(l), RG(1, path_base, 1))); double _acc = double(0); for (int _i3 = 1; _i3 <= _v10.ext[0]; ++_i3) { _acc = _acc + ((-(_v10.at(_i3) * _v11.at(_i3)))); } return _acc; }();
    } }
    exp_v(n_profile, tau_sph.p, sph.allsky.trans_0.sec<1>(RG(1, n_profile, 1), IX(ii)).p);
    { const int _e12 = n_layer;
    for (i = n_cloud_top; i <= _e12; ++i) {
      { const int _e13 = n_profile;
      for (l = 1; l <= _e13; ++l) {
        tau_sph_layer(l) = (-(sph.common.path(l, i, ii) * ss_prop.tau(l, i, 0)));
        tau_sph(l) = (tau_sph(l) + tau_sph_layer(l));
      } }
      exp_v(n_profile, tau_sph_layer.p, sph.common.trans_0_cloud.sec<1>(RG(1, n_profile, 1), IX(i), IX(ii)).p);
    } }
    if ((n_cloud_top <= n_layer)) {
      exp_v(n_profile, tau_sph.p, sph.clear.trans_0.sec<1>(RG(1, n_profile, 1), IX(ii)).p);
    }
  } }
}

}  // namespace lfric::physics
