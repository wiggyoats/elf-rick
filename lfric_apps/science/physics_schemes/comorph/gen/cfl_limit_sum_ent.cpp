// cfl_limit_sum_ent (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/cfl_limit_sum_ent.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/res_source_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"

namespace lfric::physics::cm {

// cfl_limit_sum_ent (cfl_limit_sum_ent.f90 lines 32-104)
void cfl_limit_sum_ent(int ij_first, int ij_last, int n_points_res, int n_fields_tot, float* scaling_p, cmpr_type& res_source_cmpr, float* res_source_super_p, float* res_source_fields_p, float* sum_ent_k_p, float* sum_res_source_q_k_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::i_cfl_closure;
  using comorph_constants_mod::i_cfl_closure_mass_q;
  using res_source_type_mod::n_res;
  using res_source_type_mod::i_ent;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_last;
  V1<float> scaling{scaling_p, ij_first};
  V2<float> res_source_super{res_source_super_p, 1, (n_points_res), 1, (n_res)};
  V2<float> res_source_fields{res_source_fields_p, 1, (n_points_res), 1, (n_fields_tot)};
  V1<float> sum_ent_k{sum_ent_k_p, ij_first};
  V2<float> sum_res_source_q_k{sum_res_source_q_k_p, ij_first, (ij_last) - (ij_first) + 1, i_q_vap, (i_qc_last) - (i_q_vap) + 1};
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = res_source_cmpr.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    i = res_source_cmpr.index_i(ic);
    j = res_source_cmpr.index_j(ic);
    ij = ((nx_full * ((j - 1))) + i);
    sum_ent_k(ij) = (sum_ent_k(ij) + (res_source_super(ic, i_ent) * scaling(ij)));
  } }
  if ((i_cfl_closure == i_cfl_closure_mass_q)) {
    { const int _e2 = i_qc_last;
    for (i_field = i_q_vap; i_field <= _e2; ++i_field) {
      { const int _e3 = res_source_cmpr.n_points;
      for (ic = 1; ic <= _e3; ++ic) {
        i = res_source_cmpr.index_i(ic);
        j = res_source_cmpr.index_j(ic);
        ij = ((nx_full * ((j - 1))) + i);
        sum_res_source_q_k(ij, i_field) = (sum_res_source_q_k(ij, i_field) + (res_source_fields(ic, i_field) * scaling(ij)));
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
