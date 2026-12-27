// plume_model_diags_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/plume_model_diags_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/gen/diag_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/moist_proc_diags_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/fields_diags_type_mod.hpp"

namespace lfric::physics::cm {

// plume_model_diags_assign (plume_model_diags_type_mod.f90 lines 106-320)
void plume_model_diags_assign(std::string parent_name, lg l_count_diags, dom_type& doms, plume_model_diags_type& plume_model_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag) {
  V1<diag_list_type> parent_list = rebase(parent_list_v, 1);
  const lg l_mean_true = true;
  const std::string routinename = "PLUME_MODEL_DIAGS_ASSIGN";
  [[maybe_unused]] int i_super = uninit_value<int>();
  std::string diag_name;
  [[maybe_unused]] int i_diag = uninit_value<int>();
  if (l_count_diags) {
    plume_model_diags.list = parent_list.view();
  } else {
    plume_model_diags.list = V1<diag_list_type>{&parent_list((parent_i_diag + 1)), 1, ((parent_i_diag + plume_model_diags.n_diags)) - ((parent_i_diag + 1)) + 1};
    i_super = 0;
  }
  i_diag = 0;
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_massflux_d_k"));
  diag_assign(std::string(diag_name), l_count_diags, doms, plume_model_diags.massflux_d_k, plume_model_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_delta_t"));
  diag_assign(std::string(diag_name), l_count_diags, doms, plume_model_diags.delta_t, plume_model_diags.list.view(), i_diag, i_super, nullptr);
  if (((plume_model_diags.moist_proc.n_diags > 0) || l_count_diags)) {
    moist_proc_diags_assign(std::string(parent_name), l_count_diags, doms, plume_model_diags.moist_proc, plume_model_diags.list.view(), i_diag, i_super);
  }
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_core_mean_ratio"));
  diag_assign(std::string(diag_name), l_count_diags, doms, plume_model_diags.core_mean_ratio, plume_model_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_core_ent_ratio"));
  diag_assign(std::string(diag_name), l_count_diags, doms, plume_model_diags.core_ent_ratio, plume_model_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_ent_mass_d"));
  diag_assign(std::string(diag_name), l_count_diags, doms, plume_model_diags.ent_mass_d, plume_model_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_ent"));
  fields_diags_assign(std::string(diag_name), l_count_diags, doms, plume_model_diags.ent_fields, plume_model_diags.list.view(), i_diag, i_super, cm_tmp(l_mean_true));
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_det_mass_d"));
  diag_assign(std::string(diag_name), l_count_diags, doms, plume_model_diags.det_mass_d, plume_model_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_det"));
  fields_diags_assign(std::string(diag_name), l_count_diags, doms, plume_model_diags.det_fields, plume_model_diags.list.view(), i_diag, i_super, cm_tmp(l_mean_true));
  parent_i_diag = (parent_i_diag + i_diag);
  if (l_count_diags) {
    plume_model_diags.n_diags = i_diag;
    plume_model_diags.list = decltype(plume_model_diags.list){};
    if (((((plume_model_diags.moist_proc.n_diags > 0) || plume_model_diags.delta_t.flag) || plume_model_diags.core_mean_ratio.flag) || plume_model_diags.core_ent_ratio.flag)) {
      plume_model_diags.massflux_d_k.flag = true;
    }
    if ((plume_model_diags.ent_fields.n_diags > 0)) {
      plume_model_diags.ent_mass_d.flag = true;
    }
    if ((plume_model_diags.det_fields.n_diags > 0)) {
      plume_model_diags.det_mass_d.flag = true;
    }
  } else {
    plume_model_diags.n_diags_super = i_super;
    if (plume_model_diags.l_weight.allocated()) {
      plume_model_diags.l_weight = decltype(plume_model_diags.l_weight)();
    }
    plume_model_diags.l_weight = A1<lg>(1, i_super);
    { const int _e1 = plume_model_diags.n_diags_super;
    for (i_super = 1; i_super <= _e1; ++i_super) {
      plume_model_diags.l_weight(i_super) = false;
    } }
    if (plume_model_diags.massflux_d_k.flag) {
      i_super = plume_model_diags.massflux_d_k.i_super;
      plume_model_diags.l_weight(i_super) = true;
    }
    if (plume_model_diags.ent_mass_d.flag) {
      i_super = plume_model_diags.ent_mass_d.i_super;
      plume_model_diags.l_weight(i_super) = true;
    }
    if (plume_model_diags.det_mass_d.flag) {
      i_super = plume_model_diags.det_mass_d.i_super;
      plume_model_diags.l_weight(i_super) = true;
    }
    if ((!plume_model_diags.l_weight(1))) {
      throw std::runtime_error("plume_model_diags_assign: lines 309-313 not ported (not run in the BOMEX reference)");
    }
  }
  return;
}

}  // namespace lfric::physics::cm
