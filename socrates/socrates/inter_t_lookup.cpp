// inter_t_lookup (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/inter_t_lookup.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

// inter_t_lookup (inter_t_lookup.f90 lines 27-104)
void inter_t_lookup(int nd_profile, int nd_layer, int nd_t_lookup_cont, int n_profile, int n_layer, double* t_p, double* t_lookup_cont_p, double* wt_ct_p, int* jt_ct_p) {
  Fa<double, 2> t(t_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> t_lookup_cont(t_lookup_cont_p, 1, nd_t_lookup_cont);
  Fa<double, 2> wt_ct(wt_ct_p, 1, nd_profile, 1, nd_layer);
  Fa<int, 2> jt_ct(jt_ct_p, 1, nd_profile, 1, nd_layer);
  constexpr double eps = std::numeric_limits<double>::epsilon();
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "INTER_T_LOOKUP";
  [[maybe_unused]] double t_layer = uninit_value<double>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = n_layer;
  for (i = 1; i <= _e1; ++i) {
    { const int _e2 = n_profile;
    for (l = 1; l <= _e2; ++l) {
      t_layer = fmin2(fmax2(t(l, i), (t_lookup_cont(1) * ((1.0 + eps)))), (t_lookup_cont(nd_t_lookup_cont) * ((1.0 - eps))));
      jt_ct(l, i) = [&]() { const auto _v10 = fview(t_lookup_cont.sec<1>(RG(t_lookup_cont.lbound(1), t_lookup_cont.ubound(1), 1))); const auto _v11 = fview(t_lookup_cont.sec<1>(RG(t_lookup_cont.lbound(1), t_lookup_cont.ubound(1), 1))); int _acc = 0; double _best = 0; for (int _i3 = 1; _i3 <= _v10.ext[0]; ++_i3) { if (((t_layer - _v11.at(_i3)) >= 0.0)) { const double _x = (t_layer - _v10.at(_i3)); if (_acc == 0 || _x < _best) { _best = _x; _acc = _i3; } } } return _acc; }();
      wt_ct(l, i) = (1.0 - (((t_layer - t_lookup_cont(jt_ct(l, i)))) / ((t_lookup_cont((jt_ct(l, i) + 1)) - t_lookup_cont(jt_ct(l, i))))));
    } }
  } }
}

}  // namespace lfric::physics
