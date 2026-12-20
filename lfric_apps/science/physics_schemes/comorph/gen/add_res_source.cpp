// add_res_source (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/add_res_source.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/res_source_type_mod.hpp"

namespace lfric::physics::cm {

// add_res_source (add_res_source.f90 lines 29-106)
void add_res_source(int n_points_super, int n_points_res, int n_fields_tot, int ij_first, int ij_last, int* index_ic_k_p, cmpr_type& res_source_cmpr, float* res_source_super_p, float* res_source_fields_p, float* fields_k_super_p, float* layer_mass_k_p) {
  using comorph_constants_mod::comorph_timestep;
  using comorph_constants_mod::nx_full;
  using res_source_type_mod::n_res;
  using res_source_type_mod::i_ent;
  using res_source_type_mod::i_det;
  V1<int> index_ic_k{index_ic_k_p, ij_first};
  V2<float> res_source_super{res_source_super_p, 1, (n_points_res), 1, (n_res)};
  V2<float> res_source_fields{res_source_fields_p, 1, (n_points_res), 1, (n_fields_tot)};
  V2<float> fields_k_super{fields_k_super_p, 1, (n_points_super), 1, (n_fields_tot)};
  V1<float> layer_mass_k{layer_mass_k_p, 1};
  [[maybe_unused]] A1<int> ic_any(1, n_points_super);
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  { const int _e1 = res_source_cmpr.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    i = res_source_cmpr.index_i(ic);
    j = res_source_cmpr.index_j(ic);
    ij = ((nx_full * ((j - 1))) + i);
    ic_any(ic) = index_ic_k(ij);
  } }
  { const int _e2 = res_source_cmpr.n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    layer_mass_k(ic_any(ic)) = (layer_mass_k(ic_any(ic)) + (((res_source_super(ic, i_det) - res_source_super(ic, i_ent))) * comorph_timestep));
  } }
  { const int _e3 = n_fields_tot;
  for (i_field = 1; i_field <= _e3; ++i_field) {
    { const int _e4 = res_source_cmpr.n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      fields_k_super(ic_any(ic), i_field) = (fields_k_super(ic_any(ic), i_field) + (res_source_fields(ic, i_field) * comorph_timestep));
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
