// comorph_diags_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/comorph_diags_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/fields_diags_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/diag_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/genesis_diags_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/draft_diags_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/diags_2d_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/init_diag_array.hpp"

namespace lfric::physics::cm {

// comorph_diags_assign (comorph_diags_type_mod.f90 lines 152-401)
void comorph_diags_assign(lg l_count_diags, comorph_diags_type& comorph_diags) {
  using comorph_constants_mod::n_updraft_types;
  using comorph_constants_mod::n_dndraft_types;
  using comorph_constants_mod::l_updraft_fallback;
  using comorph_constants_mod::l_dndraft_fallback;
  dom_type doms;
  std::string diag_name;
  [[maybe_unused]] int i_diag = uninit_value<int>();
  [[maybe_unused]] int i_super = uninit_value<int>();
  if (l_count_diags) {
    comorph_diags.list = A1<diag_list_type>(1, 1);
  } else {
    comorph_diags.list = A1<diag_list_type>(1, comorph_diags.n_diags);
  }
  i_diag = 0;
  i_super = 0;
  doms.x_y_z = true;
  if (((comorph_diags.fields_inp.n_diags > 0) || l_count_diags)) {
    diag_name = "conv_inp";
    fields_diags_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.fields_inp, comorph_diags.list.view(), i_diag, i_super, nullptr);
  }
  if (((comorph_diags.fields_out.n_diags > 0) || l_count_diags)) {
    diag_name = "conv_out";
    fields_diags_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.fields_out, comorph_diags.list.view(), i_diag, i_super, nullptr);
  }
  if (((comorph_diags.fields_incr.n_diags > 0) || l_count_diags)) {
    diag_name = "conv_incr";
    fields_diags_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.fields_incr, comorph_diags.list.view(), i_diag, i_super, nullptr);
  }
  diag_name = "layer_mass";
  diag_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.layer_mass, comorph_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = "pressure_incr_env";
  diag_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.pressure_incr_env, comorph_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = "massflux_d_net";
  diag_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.massflux_d_net, comorph_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = "massflux_w_net";
  diag_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.massflux_w_net, comorph_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = "conv_cf_liq";
  diag_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.conv_cf_liq, comorph_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = "conv_cf_ice";
  diag_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.conv_cf_ice, comorph_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = "conv_cf_bulk";
  diag_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.conv_cf_bulk, comorph_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = "conv_q_cl";
  diag_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.conv_q_cl, comorph_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = "conv_q_cf";
  diag_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.conv_q_cf, comorph_diags.list.view(), i_diag, i_super, nullptr);
  if (((comorph_diags.turb_fields_pert.n_diags > 0) || l_count_diags)) {
    diag_name = "turb_pert";
    fields_diags_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.turb_fields_pert, comorph_diags.list.view(), i_diag, i_super, nullptr);
  }
  diag_name = "turb_radius";
  diag_assign(std::string(diag_name), l_count_diags, doms, comorph_diags.turb_radius, comorph_diags.list.view(), i_diag, i_super, nullptr);
  genesis_diags_assign(l_count_diags, comorph_diags.genesis_diags, comorph_diags.list.view(), i_diag);
  if ((n_updraft_types > 0)) {
    if (((comorph_diags.updraft.n_diags > 0) || l_count_diags)) {
      diag_name = "updraft";
      draft_diags_assign(std::string(diag_name), l_count_diags, comorph_diags.updraft, comorph_diags.list.view(), i_diag);
    }
    if (l_updraft_fallback) {
      if (((comorph_diags.updraft_fallback.n_diags > 0) || l_count_diags)) {
        diag_name = "updraft_fallback";
        draft_diags_assign(std::string(diag_name), l_count_diags, comorph_diags.updraft_fallback, comorph_diags.list.view(), i_diag);
      }
    }
    if (((comorph_diags.updraft_diags_2d.n_diags > 0) || l_count_diags)) {
      diag_name = "updraft";
      diags_2d_assign(std::string(diag_name), l_count_diags, comorph_diags.updraft_diags_2d, comorph_diags.list.view(), i_diag);
    }
  }
  if ((n_dndraft_types > 0)) {
    if (((comorph_diags.dndraft.n_diags > 0) || l_count_diags)) {
      diag_name = "dndraft";
      draft_diags_assign(std::string(diag_name), l_count_diags, comorph_diags.dndraft, comorph_diags.list.view(), i_diag);
    }
    if (l_dndraft_fallback) {
      if (((comorph_diags.dndraft_fallback.n_diags > 0) || l_count_diags)) {
        diag_name = "dndraft_fallback";
        draft_diags_assign(std::string(diag_name), l_count_diags, comorph_diags.dndraft_fallback, comorph_diags.list.view(), i_diag);
      }
    }
    if (((comorph_diags.dndraft_diags_2d.n_diags > 0) || l_count_diags)) {
      diag_name = "dndraft";
      diags_2d_assign(std::string(diag_name), l_count_diags, comorph_diags.dndraft_diags_2d, comorph_diags.list.view(), i_diag);
    }
  }
  if (l_count_diags) {
    comorph_diags.n_diags = i_diag;
    comorph_diags.list = decltype(comorph_diags.list)();
  } else {
    { const int _e1 = comorph_diags.n_diags;
    for (i_diag = 1; i_diag <= _e1; ++i_diag) {
      init_diag_array((*comorph_diags.list(i_diag).pt));
    } }
  }
  return;
}

// comorph_diags_dealloc (comorph_diags_type_mod.f90 lines 407-441)
void comorph_diags_dealloc(comorph_diags_type& comorph_diags) {
  using comorph_constants_mod::n_updraft_types;
  using comorph_constants_mod::n_dndraft_types;
  using comorph_constants_mod::l_updraft_fallback;
  using comorph_constants_mod::l_dndraft_fallback;
  if ((n_dndraft_types > 0)) {
    if (l_dndraft_fallback) {
      comorph_diags.dndraft_fallback.plume_model.moist_proc.diags_cond = decltype(comorph_diags.dndraft_fallback.plume_model.moist_proc.diags_cond)();
    }
    comorph_diags.dndraft.plume_model.moist_proc.diags_cond = decltype(comorph_diags.dndraft.plume_model.moist_proc.diags_cond)();
  }
  if ((n_updraft_types > 0)) {
    if (l_updraft_fallback) {
      comorph_diags.updraft_fallback.plume_model.moist_proc.diags_cond = decltype(comorph_diags.updraft_fallback.plume_model.moist_proc.diags_cond)();
    }
    comorph_diags.updraft.plume_model.moist_proc.diags_cond = decltype(comorph_diags.updraft.plume_model.moist_proc.diags_cond)();
  }
  if ((comorph_diags.n_diags > 0)) comorph_diags.list = decltype(comorph_diags.list)();
  return;
}

}  // namespace lfric::physics::cm
