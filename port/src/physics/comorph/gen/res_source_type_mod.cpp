// res_source_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "physics/comorph/gen/res_source_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/comorph/types.hpp"
#include "physics/comorph/modules/res_source_type_mod.hpp"
#include "physics/comorph/modules/fields_type_mod.hpp"
#include "physics/comorph/modules/cloudfracs_type_mod.hpp"
#include "physics/comorph/modules/comorph_constants_mod.hpp"
#include "physics/comorph/gen/cmpr_type_mod.hpp"

namespace lfric::physics::cm {

// res_source_set_addresses (res_source_type_mod.f90 lines 89-107)
void res_source_set_addresses() {
  using res_source_type_mod::l_init_res_source_type_mod;
  using res_source_type_mod::n_res;
  using res_source_type_mod::i_ent;
  using res_source_type_mod::i_det;
  using res_source_type_mod::res_source_names;
  l_init_res_source_type_mod = true;
  i_ent = 1;
  i_det = 2;
  n_res = 2;
  res_source_names = A1<std::string>(1, n_res);
  res_source_names(i_ent) = "ent_mass_d";
  res_source_names(i_det) = "det_mass_d";
  return;
}

// res_source_alloc (res_source_type_mod.f90 lines 113-150)
void res_source_alloc(lg l_tracer, int n_points, res_source_type& res_source) {
  using fields_type_mod::n_fields;
  using cloudfracs_type_mod::n_convcloud;
  using comorph_constants_mod::n_tracers;
  using res_source_type_mod::n_res;
  [[maybe_unused]] int n_fields_tot = uninit_value<int>();
  cmpr_alloc(res_source.cmpr, n_points);
  res_source.res_super = A2<float>(1, n_points, 1, n_res);
  n_fields_tot = n_fields;
  if (l_tracer) n_fields_tot = (n_fields_tot + n_tracers);
  res_source.fields_super = A2<float>(1, n_points, 1, n_fields_tot);
  res_source.convcloud_super = A2<float>(1, n_points, 1, n_convcloud);
  return;
}

// res_source_init_zero (res_source_type_mod.f90 lines 184-232)
void res_source_init_zero(lg l_tracer, res_source_type& res_source) {
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::zero;
  using fields_type_mod::n_fields;
  using cloudfracs_type_mod::n_convcloud;
  using res_source_type_mod::n_res;
  [[maybe_unused]] int n_fields_tot = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  n_fields_tot = n_fields;
  if (l_tracer) n_fields_tot = (n_fields_tot + n_tracers);
  { const int _e1 = n_res;
  for (i_field = 1; i_field <= _e1; ++i_field) {
    { const int _e2 = res_source.cmpr.n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      res_source.res_super(ic, i_field) = zero;
    } }
  } }
  { const int _e3 = n_fields_tot;
  for (i_field = 1; i_field <= _e3; ++i_field) {
    { const int _e4 = res_source.cmpr.n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      res_source.fields_super(ic, i_field) = zero;
    } }
  } }
  if ((n_convcloud > 0)) {
    { const int _e5 = n_convcloud;
    for (i_field = 1; i_field <= _e5; ++i_field) {
      { const int _e6 = res_source.cmpr.n_points;
      for (ic = 1; ic <= _e6; ++ic) {
        res_source.convcloud_super(ic, i_field) = zero;
      } }
    } }
  }
  return;
}

// res_source_check_bad_values (res_source_type_mod.f90 lines 527-582)
void res_source_check_bad_values(res_source_type& res_source, int n_fields_tot, int k, std::string where_string) {
  [[maybe_unused]] int i_field = uninit_value<int>();
  throw std::runtime_error("res_source_check_bad_values: lines 555-581 not ported (not run in the BOMEX reference)");
}

// res_source_combine (res_source_type_mod.f90 lines 456-521)
void res_source_combine(lg l_tracer, int* index_ic_p, res_source_type& res_source_a, res_source_type& res_source_m) {
  using comorph_constants_mod::n_tracers;
  using fields_type_mod::n_fields;
  using cloudfracs_type_mod::n_convcloud;
  using res_source_type_mod::n_res;
  V1<int> index_ic{index_ic_p, 1};
  [[maybe_unused]] int n_fields_tot = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  n_fields_tot = n_fields;
  if (l_tracer) n_fields_tot = (n_fields_tot + n_tracers);
  { const int _e1 = n_res;
  for (i_field = 1; i_field <= _e1; ++i_field) {
    { const int _e2 = res_source_a.cmpr.n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      res_source_m.res_super(index_ic(ic), i_field) = (res_source_m.res_super(index_ic(ic), i_field) + res_source_a.res_super(ic, i_field));
    } }
  } }
  { const int _e3 = n_fields_tot;
  for (i_field = 1; i_field <= _e3; ++i_field) {
    { const int _e4 = res_source_a.cmpr.n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      res_source_m.fields_super(index_ic(ic), i_field) = (res_source_m.fields_super(index_ic(ic), i_field) + res_source_a.fields_super(ic, i_field));
    } }
  } }
  if ((n_convcloud > 0)) {
    { const int _e5 = n_convcloud;
    for (i_field = 1; i_field <= _e5; ++i_field) {
      { const int _e6 = res_source_a.cmpr.n_points;
      for (ic = 1; ic <= _e6; ++ic) {
        res_source_m.convcloud_super(index_ic(ic), i_field) = (res_source_m.convcloud_super(index_ic(ic), i_field) + res_source_a.convcloud_super(ic, i_field));
      } }
    } }
  }
  return;
}

// res_source_dealloc (res_source_type_mod.f90 lines 156-178)
void res_source_dealloc(res_source_type& res_source) {
  res_source.convcloud_super = decltype(res_source.convcloud_super)();
  res_source.fields_super = decltype(res_source.fields_super)();
  res_source.res_super = decltype(res_source.res_super)();
  cmpr_dealloc(res_source.cmpr);
  return;
}

}  // namespace lfric::physics::cm
