// moist_proc_diags_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/moist_proc_diags_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/diag_type_mod.hpp"

namespace lfric::physics::cm {

// moist_proc_diags_assign (moist_proc_diags_type_mod.f90 lines 103-263)
void moist_proc_diags_assign(std::string parent_name, lg l_count_diags, dom_type& doms, moist_proc_diags_type& moist_proc_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag, int& i_super) {
  using comorph_constants_mod::n_cond_species;
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::i_cond_cl;
  using comorph_constants_mod::i_cond_rain;
  using comorph_constants_mod::i_cond_cf;
  using comorph_constants_mod::i_cond_snow;
  using comorph_constants_mod::i_cond_graup;
  using comorph_constants_mod::l_cv_rain;
  using comorph_constants_mod::l_cv_cf;
  using comorph_constants_mod::l_cv_snow;
  using comorph_constants_mod::l_cv_graup;
  V1<diag_list_type> parent_list = rebase(parent_list_v, 1);
  std::string name_tmp;
  std::string diag_name;
  [[maybe_unused]] int i_diag = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  if (l_count_diags) {
    moist_proc_diags.diags_cond = A1<diags_cond_list_type>(1, n_cond_species);
    moist_proc_diags.diags_cond(i_cond_cl).pt = &moist_proc_diags.diags_cl;
    if (l_cv_rain) moist_proc_diags.diags_cond(i_cond_rain).pt = &moist_proc_diags.diags_rain;
    if (l_cv_cf) moist_proc_diags.diags_cond(i_cond_cf).pt = &moist_proc_diags.diags_cf;
    if (l_cv_snow) moist_proc_diags.diags_cond(i_cond_snow).pt = &moist_proc_diags.diags_snow;
    if (l_cv_graup) moist_proc_diags.diags_cond(i_cond_graup).pt = &moist_proc_diags.diags_graup;
  }
  if (l_count_diags) {
    moist_proc_diags.list = parent_list.view();
  } else {
    moist_proc_diags.list = V1<diag_list_type>{&parent_list((parent_i_diag + 1)), 1, ((parent_i_diag + moist_proc_diags.n_diags)) - ((parent_i_diag + 1)) + 1};
  }
  i_diag = 0;
  { const int _e1 = n_cond_species;
  for (i_cond = 1; i_cond <= _e1; ++i_cond) {
    name_tmp = fadjustl(std::string((std::string((std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_dq_"))) + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))))));
    diag_name = (std::string(ftrim(std::string(name_tmp))) + std::string("_fall"));
    diag_assign(std::string(diag_name), l_count_diags, doms, moist_proc_diags.diags_cond(i_cond).pt->dq_fall, moist_proc_diags.list.view(), i_diag, i_super, nullptr);
    diag_name = (std::string(ftrim(std::string(name_tmp))) + std::string("_cond"));
    diag_assign(std::string(diag_name), l_count_diags, doms, moist_proc_diags.diags_cond(i_cond).pt->dq_cond, moist_proc_diags.list.view(), i_diag, i_super, nullptr);
    diag_name = (std::string(ftrim(std::string(name_tmp))) + std::string("_frzmlt"));
    diag_assign(std::string(diag_name), l_count_diags, doms, moist_proc_diags.diags_cond(i_cond).pt->dq_frzmlt, moist_proc_diags.list.view(), i_diag, i_super, nullptr);
    diag_name = (std::string(ftrim(std::string(name_tmp))) + std::string("_col"));
    diag_assign(std::string(diag_name), l_count_diags, doms, moist_proc_diags.diags_cond(i_cond).pt->dq_col, moist_proc_diags.list.view(), i_diag, i_super, nullptr);
    diag_name = (std::string(ftrim(std::string(name_tmp))) + std::string("_aut"));
    diag_assign(std::string(diag_name), l_count_diags, doms, moist_proc_diags.diags_cond(i_cond).pt->dq_aut, moist_proc_diags.list.view(), i_diag, i_super, nullptr);
    name_tmp = fadjustl(std::string((std::string((std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_"))) + std::string(ftrim(std::string(fadjustl(std::string(cond_params(i_cond).pt->cond_name))))))));
    diag_name = (std::string(ftrim(std::string(name_tmp))) + std::string("_fall_speed"));
    diag_assign(std::string(diag_name), l_count_diags, doms, moist_proc_diags.diags_cond(i_cond).pt->fall_speed, moist_proc_diags.list.view(), i_diag, i_super, nullptr);
    diag_name = (std::string(ftrim(std::string(name_tmp))) + std::string("_temp"));
    diag_assign(std::string(diag_name), l_count_diags, doms, moist_proc_diags.diags_cond(i_cond).pt->cond_temp, moist_proc_diags.list.view(), i_diag, i_super, nullptr);
  } }
  parent_i_diag = (parent_i_diag + i_diag);
  if (l_count_diags) {
    moist_proc_diags.n_diags = i_diag;
    moist_proc_diags.list = decltype(moist_proc_diags.list){};
  }
  return;
}

}  // namespace lfric::physics::cm
