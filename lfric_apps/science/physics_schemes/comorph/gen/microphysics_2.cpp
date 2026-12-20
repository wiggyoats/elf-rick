// microphysics_2 (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/microphysics_2.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/autoconversion.hpp"

namespace lfric::physics::cm {

// microphysics_2 (microphysics_2.f90 lines 33-97)
void microphysics_2(int n_points, int n_points_super, int* nc_p, int* index_ic_p, float* delta_t_p, float* vert_len_p, float* wf_cond_p, float* q_cond_p, lg l_diags, moist_proc_diags_type& moist_proc_diags, int n_points_diag, int n_diags, float* diags_super_p) {
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::i_cond_cl;
  using comorph_constants_mod::i_cond_rain;
  using comorph_constants_mod::l_cv_rain;
  V1<int> nc{nc_p, 1};
  V2<int> index_ic{index_ic_p, 1, (n_points), 1, (n_cond_species)};
  V1<float> delta_t{delta_t_p, 1};
  V1<float> vert_len{vert_len_p, 1};
  V2<float> wf_cond{wf_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> q_cond{q_cond_p, 1, (n_points_super), 1, (n_cond_species)};
  V2<float> diags_super{diags_super_p, 1, (n_points_diag), 1, (n_diags)};
  if (((nc(i_cond_cl) > 0) && l_cv_rain)) {
    autoconversion(n_points, nc(i_cond_cl), &index_ic(1, i_cond_cl), ptr(delta_t), ptr(vert_len), &wf_cond(1, i_cond_cl), &q_cond(1, i_cond_cl), &q_cond(1, i_cond_rain), l_diags, moist_proc_diags.diags_cl, moist_proc_diags.diags_rain, n_points_diag, n_diags, ptr(diags_super));
  }
  return;
}

}  // namespace lfric::physics::cm
