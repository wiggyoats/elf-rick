// res_source_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/res_source_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/res_source_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"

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

// res_source_expand (res_source_type_mod.f90 lines 323-449)
void res_source_expand(lg l_tracer, int n_points_new, int* index_ic_p, res_source_type& res_source) {
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::zero;
  using fields_type_mod::n_fields;
  using cloudfracs_type_mod::n_convcloud;
  using res_source_type_mod::n_res;
  V1<int> index_ic{index_ic_p, 1};
  [[maybe_unused]] int n_fields_tot = uninit_value<int>();
  [[maybe_unused]] int n_vacant = uninit_value<int>();
  [[maybe_unused]] A1<int> index_vacant(1, n_points_new);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int ic_first = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  n_fields_tot = n_fields;
  if (l_tracer) n_fields_tot = (n_fields_tot + n_tracers);
  ic_first = 0;
  { const int _e1 = res_source.cmpr.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    if ((!(index_ic(ic) == ic))) {
      ic_first = ic;
      goto over_n_points_exit;
    }
  } }
  over_n_points_exit:;
  if ((ic_first > 0)) {
    { const int _e2 = n_res;
    for (i_field = 1; i_field <= _e2; ++i_field) {
      { const int _e3 = ic_first; const int _s4 = (-1);
      for (ic = res_source.cmpr.n_points; _s4 > 0 ? ic <= _e3 : ic >= _e3; ic += _s4) {
        res_source.res_super(index_ic(ic), i_field) = res_source.res_super(ic, i_field);
      } }
    } }
    { const int _e5 = n_fields_tot;
    for (i_field = 1; i_field <= _e5; ++i_field) {
      { const int _e6 = ic_first; const int _s7 = (-1);
      for (ic = res_source.cmpr.n_points; _s7 > 0 ? ic <= _e6 : ic >= _e6; ic += _s7) {
        res_source.fields_super(index_ic(ic), i_field) = res_source.fields_super(ic, i_field);
      } }
    } }
    if ((n_convcloud > 0)) {
      { const int _e8 = n_convcloud;
      for (i_field = 1; i_field <= _e8; ++i_field) {
        { const int _e9 = ic_first; const int _s10 = (-1);
        for (ic = res_source.cmpr.n_points; _s10 > 0 ? ic <= _e9 : ic >= _e9; ic += _s10) {
          res_source.convcloud_super(index_ic(ic), i_field) = res_source.convcloud_super(ic, i_field);
        } }
      } }
    }
  }
  n_vacant = 0;
  { const int _e11 = n_points_new;
  for (ic2 = 1; ic2 <= _e11; ++ic2) {
    index_vacant(ic2) = 0;
  } }
  { const int _e12 = res_source.cmpr.n_points;
  for (ic = 1; ic <= _e12; ++ic) {
    index_vacant(index_ic(ic)) = 1;
  } }
  { const int _e13 = n_points_new;
  for (ic2 = 1; ic2 <= _e13; ++ic2) {
    if ((index_vacant(ic2) == 0)) {
      n_vacant = (n_vacant + 1);
      index_vacant(n_vacant) = ic2;
    }
  } }
  if ((n_vacant > 0)) {
    { const int _e14 = n_res;
    for (i_field = 1; i_field <= _e14; ++i_field) {
      { const int _e15 = n_vacant;
      for (ic = 1; ic <= _e15; ++ic) {
        res_source.res_super(index_vacant(ic), i_field) = zero;
      } }
    } }
    { const int _e16 = n_fields_tot;
    for (i_field = 1; i_field <= _e16; ++i_field) {
      { const int _e17 = n_vacant;
      for (ic = 1; ic <= _e17; ++ic) {
        res_source.fields_super(index_vacant(ic), i_field) = zero;
      } }
    } }
    if ((n_convcloud > 0)) {
      { const int _e18 = n_convcloud;
      for (i_field = 1; i_field <= _e18; ++i_field) {
        { const int _e19 = n_vacant;
        for (ic = 1; ic <= _e19; ++ic) {
          res_source.convcloud_super(index_vacant(ic), i_field) = zero;
        } }
      } }
    }
  }
  return;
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

// res_source_compress (res_source_type_mod.f90 lines 239-316)
void res_source_compress(int n_fields_tot, int n_points_new, int* index_ic_p, res_source_type& res_source) {
  using cloudfracs_type_mod::n_convcloud;
  using res_source_type_mod::n_res;
  V1<int> index_ic{index_ic_p, 1};
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int ic_first = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  ic_first = 0;
  { const int _e1 = n_points_new;
  for (ic2 = 1; ic2 <= _e1; ++ic2) {
    if ((!(index_ic(ic2) == ic2))) {
      ic_first = ic2;
      goto over_n_points_exit;
    }
  } }
  over_n_points_exit:;
  if ((ic_first > 0)) {
    { const int _e2 = n_points_new;
    for (ic2 = ic_first; ic2 <= _e2; ++ic2) {
      ic = index_ic(ic2);
      res_source.cmpr.index_i(ic2) = res_source.cmpr.index_i(ic);
      res_source.cmpr.index_j(ic2) = res_source.cmpr.index_j(ic);
    } }
    { const int _e3 = n_res;
    for (i_field = 1; i_field <= _e3; ++i_field) {
      { const int _e4 = n_points_new;
      for (ic2 = ic_first; ic2 <= _e4; ++ic2) {
        res_source.res_super(ic2, i_field) = res_source.res_super(index_ic(ic2), i_field);
      } }
    } }
    { const int _e5 = n_fields_tot;
    for (i_field = 1; i_field <= _e5; ++i_field) {
      { const int _e6 = n_points_new;
      for (ic2 = ic_first; ic2 <= _e6; ++ic2) {
        res_source.fields_super(ic2, i_field) = res_source.fields_super(index_ic(ic2), i_field);
      } }
    } }
    if ((n_convcloud > 0)) {
      { const int _e7 = n_convcloud;
      for (i_field = 1; i_field <= _e7; ++i_field) {
        { const int _e8 = n_points_new;
        for (ic2 = ic_first; ic2 <= _e8; ++ic2) {
          res_source.convcloud_super(ic2, i_field) = res_source.convcloud_super(index_ic(ic2), i_field);
        } }
      } }
    }
  }
  return;
}

}  // namespace lfric::physics::cm
