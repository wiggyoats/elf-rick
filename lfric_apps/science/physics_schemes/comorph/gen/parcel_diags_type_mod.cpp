// parcel_diags_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/parcel_diags_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/diag_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/fields_diags_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/raise_error.hpp"

namespace lfric::physics::cm {

// parcel_diags_assign (parcel_diags_type_mod.f90 lines 92-284)
void parcel_diags_assign(std::string parent_name, lg l_count_diags, dom_type& doms, parcel_diags_type& parcel_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag) {
  using comorph_constants_mod::newline;
  using comorph_constants_mod::l_par_core;
  using parcel_type_mod::i_massflux_d;
  using parcel_type_mod::i_radius;
  using parcel_type_mod::i_edge_virt_temp;
  V1<diag_list_type> parent_list = rebase(parent_list_v, 1);
  const lg l_mean_true = true;
  const std::string routinename = "PARCEL_DIAGS_ASSIGN";
  [[maybe_unused]] int i_super = uninit_value<int>();
  std::string diag_name;
  [[maybe_unused]] int i_diag = uninit_value<int>();
  if (l_count_diags) {
    parcel_diags.list = parent_list.view();
  } else {
    parcel_diags.list = V1<diag_list_type>{&parent_list((parent_i_diag + 1)), 1, ((parent_i_diag + parcel_diags.n_diags)) - ((parent_i_diag + 1)) + 1};
    i_super = 0;
  }
  i_diag = 0;
  if (((parcel_diags.n_diags > 0) || l_count_diags)) {
    diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_massflux_d"));
    diag_assign(std::string(diag_name), l_count_diags, doms, parcel_diags.massflux_d, parcel_diags.list.view(), i_diag, i_super, &i_massflux_d);
    diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_radius"));
    diag_assign(std::string(diag_name), l_count_diags, doms, parcel_diags.radius, parcel_diags.list.view(), i_diag, i_super, &i_radius);
    diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_edge_virt_temp"));
    diag_assign(std::string(diag_name), l_count_diags, doms, parcel_diags.edge_virt_temp, parcel_diags.list.view(), i_diag, i_super, &i_edge_virt_temp);
  }
  if (l_count_diags) parcel_diags.n_diags_par = i_diag;
  if (((parcel_diags.mean.n_diags > 0) || l_count_diags)) {
    diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_mean"));
    fields_diags_assign(std::string(diag_name), l_count_diags, doms, parcel_diags.mean, parcel_diags.list.view(), i_diag, i_super, cm_tmp(l_mean_true));
  }
  if (((parcel_diags.core.n_diags > 0) || l_count_diags)) {
    diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_core"));
    fields_diags_assign(std::string(diag_name), l_count_diags, doms, parcel_diags.core, parcel_diags.list.view(), i_diag, i_super, cm_tmp(l_mean_true));
  }
  if (((parcel_diags.core.n_diags > 0) && ((!l_par_core)))) {
    raise_fatal(std::string(routinename), std::string((std::string((std::string((std::string("Diagnostics have been requested for parcel core ") + std::string("properties, but l_par_core is set to "))) + std::string(newline))) + std::string("false, so the parcel core properties don't exist!"))));
  }
  parent_i_diag = (parent_i_diag + i_diag);
  if (l_count_diags) {
    parcel_diags.n_diags = i_diag;
    parcel_diags.list = decltype(parcel_diags.list){};
    if ((parcel_diags.n_diags > 0)) {
      parcel_diags.massflux_d.flag = true;
    }
  } else {
    parcel_diags.n_diags_super = i_super;
    if (parcel_diags.l_weight.allocated()) {
      parcel_diags.l_weight = decltype(parcel_diags.l_weight)();
    }
    parcel_diags.l_weight = A1<lg>(1, i_super);
    { const int _e1 = parcel_diags.n_diags_super;
    for (i_super = 1; i_super <= _e1; ++i_super) {
      parcel_diags.l_weight(i_super) = false;
    } }
    if (parcel_diags.massflux_d.flag) {
      i_super = parcel_diags.massflux_d.i_super;
      parcel_diags.l_weight(i_super) = true;
    }
    if ((!parcel_diags.l_weight(1))) {
      throw std::runtime_error("parcel_diags_assign: lines 273-277 not ported (not run in the BOMEX reference)");
    }
  }
  return;
}

// parcel_diags_copy (parcel_diags_type_mod.f90 lines 291-386)
void parcel_diags_copy(int n_fields_tot, parcel_diags_type& parcel_diags, parcel_type& parcel, float* pressure_p, float* diags_super_p) {
  using comorph_constants_mod::l_par_core;
  V1<float> pressure{pressure_p, 1};
  V2<float> diags_super{diags_super_p, 1, (parcel.cmpr.n_points), 1, (parcel_diags.n_diags_super)};
  const lg l_reverse = false;
  [[maybe_unused]] int n_points_super = uninit_value<int>();
  [[maybe_unused]] lg l_conserved_form = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_req = uninit_value<int>();
  [[maybe_unused]] int i_diag = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = parcel_diags.n_diags_par;
  for (i_req = 1; i_req <= _e1; ++i_req) {
    i_diag = parcel_diags.list(i_req).pt->i_super;
    i_field = parcel_diags.list(i_req).pt->i_field;
    { const int _e2 = parcel.cmpr.n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      diags_super(ic, i_diag) = parcel.par_super(ic, i_field);
    } }
  } }
  if (parcel_diags.massflux_d.flag) {
    if ((!parcel_diags.massflux_d.l_req)) {
      throw std::runtime_error("parcel_diags_copy: lines 345-348 not ported (not run in the BOMEX reference)");
    }
  }
  n_points_super = parcel.mean_super.size(1);
  if ((parcel_diags.mean.n_diags > 0)) {
    throw std::runtime_error("parcel_diags_copy: lines 358-364 not ported (not run in the BOMEX reference)");
  }
  if (((parcel_diags.core.n_diags > 0) && l_par_core)) {
    throw std::runtime_error("parcel_diags_copy: lines 369-382 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::cm
