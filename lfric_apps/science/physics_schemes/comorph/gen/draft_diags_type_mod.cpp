// draft_diags_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/draft_diags_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/gen/parcel_diags_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/plume_model_diags_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/diags_super_type_mod.hpp"

namespace lfric::physics::cm {

// draft_diags_assign (draft_diags_type_mod.f90 lines 87-197)
void draft_diags_assign(std::string parent_name, lg l_count_diags, draft_diags_type& draft_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag) {
  V1<diag_list_type> parent_list = rebase(parent_list_v, 1);
  dom_type doms;
  std::string par_name;
  [[maybe_unused]] int i_diag = uninit_value<int>();
  if (l_count_diags) {
    draft_diags.list = parent_list.view();
  } else {
    draft_diags.list = V1<diag_list_type>{&parent_list((parent_i_diag + 1)), 1, ((parent_i_diag + draft_diags.n_diags)) - ((parent_i_diag + 1)) + 1};
  }
  i_diag = 0;
  doms.x_y_z = true;
  doms.x_y_z_typ = true;
  doms.x_y_z_lay_typ = true;
  if (((draft_diags.par.n_diags > 0) || l_count_diags)) {
    par_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_par"));
    parcel_diags_assign(std::string(par_name), l_count_diags, doms, draft_diags.par, draft_diags.list.view(), i_diag);
  }
  if (((draft_diags.gen.n_diags > 0) || l_count_diags)) {
    par_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_gen"));
    parcel_diags_assign(std::string(par_name), l_count_diags, doms, draft_diags.gen, draft_diags.list.view(), i_diag);
  }
  if (((draft_diags.plume_model.n_diags > 0) || l_count_diags)) {
    plume_model_diags_assign(std::string(parent_name), l_count_diags, doms, draft_diags.plume_model, draft_diags.list.view(), i_diag);
  }
  parent_i_diag = (parent_i_diag + i_diag);
  if (l_count_diags) {
    draft_diags.n_diags = i_diag;
    draft_diags.list = decltype(draft_diags.list){};
  }
  return;
}

// draft_diags_compute_means (draft_diags_type_mod.f90 lines 268-343)
void draft_diags_compute_means(int n_conv_types, int n_conv_layers, int max_points, int ij_first, int ij_last, draft_diags_type& draft_diags, draft_diags_super_type& draft_diags_super) {
  if ((draft_diags.par.n_diags > 0)) {
    diags_super_compute_means(n_conv_types, n_conv_layers, max_points, ij_first, ij_last, draft_diags.par.n_diags, draft_diags.par.n_diags_super, ptr(draft_diags.par.l_weight), ptr(draft_diags.par.list), ptr(draft_diags_super.par), &draft_diags.par.mean, &draft_diags.par.core);
  }
  if ((draft_diags.gen.n_diags > 0)) {
    throw std::runtime_error("draft_diags_compute_means: lines 310-318 not ported (not run in the BOMEX reference)");
  }
  if ((draft_diags.plume_model.n_diags > 0)) {
    diags_super_compute_means(n_conv_types, n_conv_layers, max_points, ij_first, ij_last, draft_diags.plume_model.n_diags, draft_diags.plume_model.n_diags_super, ptr(draft_diags.plume_model.l_weight), ptr(draft_diags.plume_model.list), ptr(draft_diags_super.plume_model), &draft_diags.plume_model.ent_fields, &draft_diags.plume_model.det_fields);
  }
  draft_diags_super.plume_model = decltype(draft_diags_super.plume_model)();
  draft_diags_super.gen = decltype(draft_diags_super.gen)();
  draft_diags_super.par = decltype(draft_diags_super.par)();
  return;
}

// draft_diags_scaling (draft_diags_type_mod.f90 lines 203-261)
void draft_diags_scaling(int n_conv_types, int n_conv_layers, int ij_first, int ij_last, float* draft_scaling_p, draft_diags_type& draft_diags, draft_diags_super_type& draft_diags_super) {
  V3<float> draft_scaling{draft_scaling_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_conv_types), 1, (n_conv_layers)};
  if ((draft_diags.par.n_diags > 0)) {
    diags_super_scaling(n_conv_types, n_conv_layers, ij_first, ij_last, ptr(draft_scaling), draft_diags.par.n_diags_super, ptr(draft_diags.par.l_weight), ptr(draft_diags_super.par));
  }
  if ((draft_diags.gen.n_diags > 0)) {
    throw std::runtime_error("draft_diags_scaling: lines 244-248 not ported (not run in the BOMEX reference)");
  }
  if ((draft_diags.plume_model.n_diags > 0)) {
    diags_super_scaling(n_conv_types, n_conv_layers, ij_first, ij_last, ptr(draft_scaling), draft_diags.plume_model.n_diags_super, ptr(draft_diags.plume_model.l_weight), ptr(draft_diags_super.plume_model));
  }
  return;
}

}  // namespace lfric::physics::cm
