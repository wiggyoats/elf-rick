// interp_diag_conv_cloud_a (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/interp_diag_conv_cloud_a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"

namespace lfric::physics::cm {

// interp_diag_conv_cloud_a (interp_diag_conv_cloud_a.f90 lines 31-183)
void interp_diag_conv_cloud_a(int n_points, int n_points_res, int n_points_prev, int n_points_next, float* prev_height_p, float* next_height_p, float* sat_height_p, float* prev_cf_conv_p, float* next_cf_conv_p, float* prev_q_cl_conv_p, float* next_q_cl_conv_p, float* prev_q_cf_conv_p, float* next_q_cf_conv_p, float* par_prev_cloudfracs_p, float* par_next_cloudfracs_p, float* convcloud_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::half;
  using comorph_constants_mod::i_convcloud;
  using comorph_constants_mod::i_convcloud_mph;
  using cloudfracs_type_mod::i_frac_liq;
  using cloudfracs_type_mod::i_frac_ice;
  using cloudfracs_type_mod::i_frac_bulk;
  using cloudfracs_type_mod::n_convcloud;
  using cloudfracs_type_mod::i_frac_liq_conv;
  using cloudfracs_type_mod::i_frac_bulk_conv;
  using cloudfracs_type_mod::i_q_cl_conv;
  V1<float> prev_height{prev_height_p, 1};
  V1<float> next_height{next_height_p, 1};
  V1<float> sat_height{sat_height_p, 1};
  V1<float> prev_cf_conv{prev_cf_conv_p, 1};
  V1<float> next_cf_conv{next_cf_conv_p, 1};
  V1<float> prev_q_cl_conv{prev_q_cl_conv_p, 1};
  V1<float> next_q_cl_conv{next_q_cl_conv_p, 1};
  V1<float> prev_q_cf_conv{prev_q_cf_conv_p, 1};
  V1<float> next_q_cf_conv{next_q_cf_conv_p, 1};
  V2<float> par_prev_cloudfracs{par_prev_cloudfracs_p, 1, (n_points_prev), i_frac_liq, (i_frac_bulk) - (i_frac_liq) + 1};
  V2<float> par_next_cloudfracs{par_next_cloudfracs_p, 1, (n_points_next), i_frac_liq, (i_frac_bulk) - (i_frac_liq) + 1};
  V2<float> convcloud{convcloud_p, 1, (n_points_res), 1, (n_convcloud)};
  [[maybe_unused]] float interp = uninit_value<float>();
  [[maybe_unused]] float frac_ice_tmp = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  if ((!((((i_frac_liq_conv > 0) && (i_frac_bulk_conv > 0)) && (i_q_cl_conv > 0))))) {
    throw std::runtime_error("interp_diag_conv_cloud_a: lines 96-99 not ported (not run in the BOMEX reference)");
  }
  { const int _e1 = n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    convcloud(ic, i_frac_liq_conv) = (((half * prev_cf_conv(ic)) * par_prev_cloudfracs(ic, i_frac_liq)) + ((half * next_cf_conv(ic)) * par_next_cloudfracs(ic, i_frac_liq)));
    convcloud(ic, i_frac_bulk_conv) = (((half * prev_cf_conv(ic)) * par_prev_cloudfracs(ic, i_frac_bulk)) + ((half * next_cf_conv(ic)) * par_next_cloudfracs(ic, i_frac_bulk)));
    convcloud(ic, i_q_cl_conv) = ((half * prev_q_cl_conv(ic)) + (half * next_q_cl_conv(ic)));
  } }
  if ((i_convcloud == i_convcloud_mph)) {
    throw std::runtime_error("interp_diag_conv_cloud_a: lines 125-135 not ported (not run in the BOMEX reference)");
  }
  { const int _e2 = n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    if ((sat_height(ic) > zero)) {
      if ((((!(par_prev_cloudfracs(ic, i_frac_liq) > zero))) && (par_next_cloudfracs(ic, i_frac_liq) > zero))) {
        interp = (((next_height(ic) - sat_height(ic))) / ((next_height(ic) - prev_height(ic))));
        convcloud(ic, i_frac_liq_conv) = ((interp * next_cf_conv(ic)) * par_next_cloudfracs(ic, i_frac_liq));
        convcloud(ic, i_q_cl_conv) = (interp * next_q_cl_conv(ic));
      } else if (((par_prev_cloudfracs(ic, i_frac_liq) > zero) && ((!(par_next_cloudfracs(ic, i_frac_liq) > zero))))) {
        interp = (((sat_height(ic) - prev_height(ic))) / ((next_height(ic) - prev_height(ic))));
        convcloud(ic, i_frac_liq_conv) = ((interp * prev_cf_conv(ic)) * par_prev_cloudfracs(ic, i_frac_liq));
        convcloud(ic, i_q_cl_conv) = (interp * prev_q_cl_conv(ic));
      }
      frac_ice_tmp = (((half * prev_cf_conv(ic)) * par_prev_cloudfracs(ic, i_frac_ice)) + ((half * next_cf_conv(ic)) * par_next_cloudfracs(ic, i_frac_ice)));
      convcloud(ic, i_frac_bulk_conv) = fmax2(fmin2(convcloud(ic, i_frac_bulk_conv), (convcloud(ic, i_frac_liq_conv) + frac_ice_tmp)), fmax2(convcloud(ic, i_frac_liq_conv), frac_ice_tmp));
    }
  } }
  return;
}

}  // namespace lfric::physics::cm
