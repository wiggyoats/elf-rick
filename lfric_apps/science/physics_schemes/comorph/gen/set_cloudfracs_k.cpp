// set_cloudfracs_k (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/set_cloudfracs_k.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/compress.hpp"

namespace lfric::physics::cm {

// set_cloudfracs_k (set_cloudfracs_k.f90 lines 31-138)
void set_cloudfracs_k(int max_points, int n_fields_tot, int k, cmpr_type& cmpr, float* fields_k_p, cloudfracs_type& cloudfracs, float* cloudfracs_k_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::l_cv_cloudfrac;
  using cloudfracs_type_mod::n_cloudfracs;
  using cloudfracs_type_mod::i_frac_liq;
  using cloudfracs_type_mod::i_frac_bulk;
  using cloudfracs_type_mod::i_frac_precip;
  using fields_type_mod::i_cf_liq;
  V2<float> fields_k{fields_k_p, 1, (max_points), 1, (n_fields_tot)};
  V2<float> cloudfracs_k{cloudfracs_k_p, 1, (max_points), 1, (n_cloudfracs)};
  [[maybe_unused]] A1<int> lb(1, 3);
  [[maybe_unused]] A1<int> ub(1, 3);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_frac = uninit_value<int>();
  if (l_cv_cloudfrac) {
    { const int _e1 = i_frac_bulk;
    for (i_frac = i_frac_liq; i_frac <= _e1; ++i_frac) {
      i_field = ((i_cf_liq - 1) + i_frac);
      { const int _e2 = cmpr.n_points;
      for (ic = 1; ic <= _e2; ++ic) {
        cloudfracs_k(ic, i_frac) = fields_k(ic, i_field);
      } }
    } }
  } else {
    throw std::runtime_error("set_cloudfracs_k: lines 92-120 not ported (not run in the BOMEX reference)");
  }
  for (int _i3 = 1; _i3 <= 3; ++_i3)
    lb(_i3) = cloudfracs.frac_precip.lb(_i3 - (1) + 1);
  for (int _i4 = 1; _i4 <= 3; ++_i4)
    ub(_i4) = cloudfracs.frac_precip.ub(_i4 - (1) + 1);
  compress(cmpr, &lb(1), &ub(1), &cloudfracs.frac_precip(cloudfracs.frac_precip.lb(1), cloudfracs.frac_precip.lb(2), k), &cloudfracs_k(1, i_frac_precip));
  { const int _e5 = cmpr.n_points;
  for (ic = 1; ic <= _e5; ++ic) {
    cloudfracs_k(ic, i_frac_precip) = fmax2(cloudfracs_k(ic, i_frac_precip), zero);
  } }
  return;
}

}  // namespace lfric::physics::cm
