// conv_ll_kernel_mod (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/conv_ll_kernel_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/llcs.hpp"

namespace lfric::physics {

// conv_ll_code (conv_ll_kernel_mod.f90 lines 86-198)
void conv_ll_code(int nlayers, double* dt_conv_p, double* dmv_conv_p, double* dmcl_conv_p, double* dcfl_conv_p, double* theta_star_p, double* m_v_p, double* m_cl_p, double* exner_in_wth_p, double* exner_in_w3_p, double* conv_rain_2d_p, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_2d, int undf_2d, int* map_2d_p) {
  using nlsizes_namelist_mod::row_length;
  using nlsizes_namelist_mod::rows;
  using planet_constants_mod::p_zero;
  using planet_constants_mod::kappa;
  V1<double> dt_conv{dt_conv_p, 1};
  V1<double> dmv_conv{dmv_conv_p, 1};
  V1<double> dmcl_conv{dmcl_conv_p, 1};
  V1<double> dcfl_conv{dcfl_conv_p, 1};
  V1<double> theta_star{theta_star_p, 1};
  V1<double> m_v{m_v_p, 1};
  V1<double> m_cl{m_cl_p, 1};
  V1<double> exner_in_wth{exner_in_wth_p, 1};
  V1<double> exner_in_w3{exner_in_w3_p, 1};
  V1<double> conv_rain_2d{conv_rain_2d_p, 1};
  V1<int> map_wth{map_wth_p, 1};
  V1<int> map_w3{map_w3_p, 1};
  V1<int> map_2d{map_2d_p, 1};
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] A3<double> theta_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> q_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> theta_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> q_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> qcl_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> cf_liquid_inc(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> p_theta_levels(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> qcl_conv(1, row_length, 1, rows, 1, nlayers);
  [[maybe_unused]] A3<double> p_rho_minus_one(1, row_length, 1, rows, 0, nlayers);
  [[maybe_unused]] A2<double> conv_rain(1, row_length, 1, rows);
  [[maybe_unused]] A2<double> p_star(1, row_length, 1, rows);
  const int _np = nlayers > 0 ? undf_wth / (nlayers + 1) : 1;
  for (int _cell = 1; _cell <= _np; ++_cell) {
    const int mw = map_wth(((_cell - 1) * ndf_wth + 1));
    const int mw3 = map_w3(((_cell - 1) * ndf_w3 + 1));
    const int m2 = map_2d(((_cell - 1) * ndf_2d + 1));
  { const int _e1 = nlayers;
  for (k = 1; k <= _e1; ++k) {
    theta_conv(1, 1, k) = theta_star((mw + k));
    q_conv(1, 1, k) = m_v((mw + k));
    qcl_conv(1, 1, k) = m_cl((mw + k));
    p_theta_levels(1, 1, k) = (p_zero * frpow((exner_in_wth((mw + k))), ((1.0 / kappa))));
  } }
  p_rho_minus_one(1, 1, 0) = (p_zero * frpow((exner_in_wth(mw)), ((1.0 / kappa))));
  { const int _e2 = (nlayers - 1);
  for (k = 1; k <= _e2; ++k) {
    p_rho_minus_one(1, 1, k) = (p_zero * frpow((exner_in_w3((mw3 + k))), ((1.0 / kappa))));
  } }
  p_rho_minus_one(1, 1, nlayers) = 0.0;
  for (int _i5 = 1; _i5 <= nlayers; ++_i5)
    for (int _i4 = 1; _i4 <= rows; ++_i4)
      for (int _i3 = 1; _i3 <= row_length; ++_i3)
        theta_inc(_i3, _i4, _i5) = 0.0;
  for (int _i8 = 1; _i8 <= nlayers; ++_i8)
    for (int _i7 = 1; _i7 <= rows; ++_i7)
      for (int _i6 = 1; _i6 <= row_length; ++_i6)
        q_inc(_i6, _i7, _i8) = 0.0;
  for (int _i11 = 1; _i11 <= nlayers; ++_i11)
    for (int _i10 = 1; _i10 <= rows; ++_i10)
      for (int _i9 = 1; _i9 <= row_length; ++_i9)
        qcl_inc(_i9, _i10, _i11) = 0.0;
  for (int _i14 = 1; _i14 <= nlayers; ++_i14)
    for (int _i13 = 1; _i13 <= rows; ++_i13)
      for (int _i12 = 1; _i12 <= row_length; ++_i12)
        cf_liquid_inc(_i12, _i13, _i14) = 0.0;
  for (int _i16 = 1; _i16 <= rows; ++_i16)
    for (int _i15 = 1; _i15 <= row_length; ++_i15)
      conv_rain(_i15, _i16) = 0.0;
  llcs_control(row_length, rows, ptr(theta_conv), ptr(q_conv), ptr(qcl_conv), ptr(p_rho_minus_one), ptr(p_theta_levels), ptr(theta_inc), ptr(q_inc), ptr(qcl_inc), ptr(cf_liquid_inc), ptr(conv_rain));
  { const int _e17 = nlayers;
  for (k = 1; k <= _e17; ++k) {
    theta_inc(1, 1, k) = (theta_inc(1, 1, k) - theta_conv(1, 1, k));
    q_inc(1, 1, k) = (q_inc(1, 1, k) - q_conv(1, 1, k));
    dt_conv((mw + k)) = (theta_inc(1, 1, k) * exner_in_wth((mw + k)));
    dmv_conv((mw + k)) = q_inc(1, 1, k);
    dmcl_conv((mw + k)) = qcl_inc(1, 1, k);
    dcfl_conv((mw + k)) = cf_liquid_inc(1, 1, k);
  } }
  dt_conv(mw) = (theta_inc(1, 1, 1) * exner_in_wth(mw));
  dmv_conv(mw) = dmv_conv((mw + 1));
  dmcl_conv(mw) = dmcl_conv((mw + 1));
  dcfl_conv(mw) = dcfl_conv((mw + 1));
  conv_rain_2d(m2) = conv_rain(1, 1);
  }  // cell loop
}

}  // namespace lfric::physics
