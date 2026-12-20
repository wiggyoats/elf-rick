// finalise_init_parcel (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/finalise_init_parcel.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"

namespace lfric::physics::cm {

// finalise_init_parcel (finalise_init_parcel.f90 lines 29-78)
void finalise_init_parcel(int n_points, int nc, int* index_ic_p, float* q_vap_k_p, float* par_mean_p, float* par_core_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::l_par_core;
  using comorph_constants_mod::max_qpert;
  using comorph_constants_mod::par_gen_core_fac;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_q_vap;
  V1<int> index_ic{index_ic_p, 1};
  V1<float> q_vap_k{q_vap_k_p, 1};
  V2<float> par_mean{par_mean_p, 1, (n_points), 1, (n_fields)};
  V2<float> par_core{par_core_p, 1, (n_points), 1, (n_fields)};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  { const int _e1 = nc;
  for (ic2 = 1; ic2 <= _e1; ++ic2) {
    ic = index_ic(ic2);
    par_mean(ic, i_q_vap) = fmin2(fmax2(par_mean(ic, i_q_vap), zero), (((one + max_qpert)) * q_vap_k(ic)));
  } }
  if (l_par_core) {
    { const int _e2 = nc;
    for (ic2 = 1; ic2 <= _e2; ++ic2) {
      ic = index_ic(ic2);
      par_core(ic, i_q_vap) = fmin2(fmax2(par_core(ic, i_q_vap), zero), (((one + (max_qpert * par_gen_core_fac))) * q_vap_k(ic)));
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
