// set_cloud_geometry (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/set_cloud_geometry.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// set_cloud_geometry (set_cloud_geometry.f90 lines 31-117)
void set_cloud_geometry(int n_profile, int n_layer, lg l_global_cloud_top, double* w_cloud_p, int& n_cloud_top, int* n_cloud_profile_p, int* i_cloud_profile_p, int nd_profile, int nd_layer, int id_ct) {
  Fa<double, 2> w_cloud(w_cloud_p, 1, nd_profile, id_ct, nd_layer);
  Fa<int, 1> n_cloud_profile(n_cloud_profile_p, id_ct, nd_layer);
  Fa<int, 2> i_cloud_profile(i_cloud_profile_p, 1, nd_profile, id_ct, nd_layer);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "SET_CLOUD_GEOMETRY";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_layer;
  for (i = id_ct; i <= _e1; ++i) {
    n_cloud_profile(i) = 0;
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      if ((w_cloud(l, i) > 0.0e+00)) {
        n_cloud_profile(i) = (n_cloud_profile(i) + 1);
        i_cloud_profile(n_cloud_profile(i), i) = l;
      }
    } }
  } }
  if (l_global_cloud_top) {
    n_cloud_top = id_ct;
  } else {
    n_cloud_top = id_ct;
    { while ((((n_cloud_top < n_layer)) && ((n_cloud_profile(n_cloud_top) == 0)))) {
      n_cloud_top = (n_cloud_top + 1);
    } }
  }
}

}  // namespace lfric::physics
