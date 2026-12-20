// fields_diags_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/fields_diags_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/diag_type_mod.hpp"

namespace lfric::physics::cm {

// fields_diags_assign (fields_diags_type_mod.f90 lines 105-302)
void fields_diags_assign(std::string parent_name, lg l_count_diags, dom_type& doms, fields_diags_type& fields_diags, V1<diag_list_type> parent_list_v, int& parent_i_diag, int& i_super, lg* l_mean_p) {
  using comorph_constants_mod::n_tracers;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_v;
  using fields_type_mod::i_wind_w;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_q_cl;
  using fields_type_mod::i_q_rain;
  using fields_type_mod::i_q_cf;
  using fields_type_mod::i_q_snow;
  using fields_type_mod::i_q_graup;
  using fields_type_mod::i_cf_liq;
  using fields_type_mod::i_cf_ice;
  using fields_type_mod::i_cf_bulk;
  using fields_type_mod::n_fields;
  using fields_type_mod::field_names;
  V1<diag_list_type> parent_list = rebase(parent_list_v, 1);
  [[maybe_unused]] A1<diag_list_type> list_all(1, (n_fields + n_tracers));
  [[maybe_unused]] int n_fields_tot = uninit_value<int>();
  std::string diag_name;
  [[maybe_unused]] int i_diag = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  if (l_count_diags) {
    fields_diags.list = parent_list.view();
  } else {
    fields_diags.list = V1<diag_list_type>{&parent_list((parent_i_diag + 1)), 1, ((parent_i_diag + fields_diags.n_diags)) - ((parent_i_diag + 1)) + 1};
  }
  list_all(i_wind_u).pt = &fields_diags.wind_u;
  list_all(i_wind_v).pt = &fields_diags.wind_v;
  list_all(i_wind_w).pt = &fields_diags.wind_w;
  list_all(i_temperature).pt = &fields_diags.temperature;
  list_all(i_q_vap).pt = &fields_diags.q_vap;
  list_all(i_q_cl).pt = &fields_diags.q_cl;
  if ((i_q_rain > 0)) list_all(i_q_rain).pt = &fields_diags.q_rain;
  if ((i_q_cf > 0)) list_all(i_q_cf).pt = &fields_diags.q_cf;
  if ((i_q_snow > 0)) list_all(i_q_snow).pt = &fields_diags.q_snow;
  if ((i_q_graup > 0)) list_all(i_q_graup).pt = &fields_diags.q_graup;
  if ((i_cf_liq > 0)) list_all(i_cf_liq).pt = &fields_diags.cf_liq;
  if ((i_cf_ice > 0)) list_all(i_cf_ice).pt = &fields_diags.cf_ice;
  if ((i_cf_bulk > 0)) list_all(i_cf_bulk).pt = &fields_diags.cf_bulk;
  if (((n_tracers > 0) && fields_diags.tracers.allocated())) {
    throw std::runtime_error("fields_diags_assign: lines 194-198 not ported (not run in the BOMEX reference)");
  } else {
    n_fields_tot = n_fields;
  }
  i_diag = 0;
  { const int _e1 = n_fields_tot;
  for (i_field = 1; i_field <= _e1; ++i_field) {
    diag_name = (std::string((std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_"))) + std::string(ftrim(std::string(fadjustl(std::string(field_names(i_field)))))));
    diag_assign(std::string(diag_name), l_count_diags, doms, (*list_all(i_field).pt), fields_diags.list.view(), i_diag, i_super, &i_field);
  } }
  if (l_count_diags) fields_diags.n_diags_fields = i_diag;
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_q_tot"));
  diag_assign(std::string(diag_name), l_count_diags, doms, fields_diags.q_tot, fields_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_cp_tot"));
  diag_assign(std::string(diag_name), l_count_diags, doms, fields_diags.cp_tot, fields_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_virt_temp"));
  diag_assign(std::string(diag_name), l_count_diags, doms, fields_diags.virt_temp, fields_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_virt_temp_excess"));
  diag_assign(std::string(diag_name), l_count_diags, doms, fields_diags.virt_temp_excess, fields_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_qsat_liq"));
  diag_assign(std::string(diag_name), l_count_diags, doms, fields_diags.qsat_liq, fields_diags.list.view(), i_diag, i_super, nullptr);
  diag_name = (std::string(ftrim(std::string(fadjustl(std::string(parent_name))))) + std::string("_rel_hum_liq"));
  diag_assign(std::string(diag_name), l_count_diags, doms, fields_diags.rel_hum_liq, fields_diags.list.view(), i_diag, i_super, nullptr);
  parent_i_diag = (parent_i_diag + i_diag);
  if (l_count_diags) {
    fields_diags.n_diags = i_diag;
    fields_diags.list = decltype(fields_diags.list){};
    if ((l_mean_p != nullptr)) {
      if ((*l_mean_p)) {
        if (((fields_diags.cf_liq.flag || fields_diags.cf_ice.flag) || fields_diags.cf_bulk.flag)) {
          fields_diags.temperature.flag = true;
          fields_diags.q_vap.flag = true;
        }
        if (((fields_diags.wind_u.flag || fields_diags.wind_v.flag) || fields_diags.wind_w.flag)) {
          fields_diags.q_tot.flag = true;
        }
        if (fields_diags.temperature.flag) {
          fields_diags.cp_tot.flag = true;
        }
      }
    }
  }
  return;
}

}  // namespace lfric::physics::cm
