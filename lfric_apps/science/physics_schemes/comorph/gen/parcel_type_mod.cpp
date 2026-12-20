// parcel_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/parcel_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/core_combine.hpp"

namespace lfric::physics::cm {

// parcel_set_addresses (parcel_type_mod.f90 lines 111-155)
void parcel_set_addresses() {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::l_par_core;
  using fields_type_mod::field_min;
  using fields_type_mod::field_max;
  using fields_type_mod::i_temperature;
  using parcel_type_mod::l_init_parcel_type_mod;
  using parcel_type_mod::n_par;
  using parcel_type_mod::i_massflux_d;
  using parcel_type_mod::i_radius;
  using parcel_type_mod::i_edge_virt_temp;
  using parcel_type_mod::par_names;
  using parcel_type_mod::par_min;
  using parcel_type_mod::par_max;
  l_init_parcel_type_mod = true;
  i_massflux_d = 1;
  i_radius = 2;
  n_par = 2;
  if (l_par_core) {
    i_edge_virt_temp = (n_par + 1);
    n_par = (n_par + 1);
  }
  par_names = A1<std::string>(1, n_par);
  par_names(i_massflux_d) = "massflux_d";
  par_names(i_radius) = "radius";
  if (l_par_core) par_names(i_edge_virt_temp) = "edge_virt_temp";
  par_min = A1<float>(1, n_par);
  par_max = A1<float>(1, n_par);
  par_min(i_massflux_d) = zero;
  par_max(i_massflux_d) = 100.0f;
  par_min(i_radius) = zero;
  par_max(i_radius) = 5.0e4f;
  if (l_par_core) {
    par_min(i_edge_virt_temp) = field_min(i_temperature);
    par_max(i_edge_virt_temp) = field_max(i_temperature);
  }
  return;
}

// parcel_alloc (parcel_type_mod.f90 lines 161-202)
void parcel_alloc(lg l_tracer, int n_points, parcel_type& parcel) {
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::l_par_core;
  using fields_type_mod::n_fields;
  using parcel_type_mod::n_par;
  [[maybe_unused]] int n_fields_tot = uninit_value<int>();
  cmpr_alloc(parcel.cmpr, n_points);
  parcel.par_super = A2<float>(1, n_points, 1, n_par);
  n_fields_tot = n_fields;
  if (l_tracer) n_fields_tot = (n_fields_tot + n_tracers);
  parcel.mean_super = A2<float>(1, n_points, 1, n_fields_tot);
  if (l_par_core) {
    parcel.core_super = A2<float>(1, n_points, 1, n_fields_tot);
  } else {
    parcel.core_super = A2<float>(1, 1, 1, 1);
  }
  return;
}

// parcel_init_zero (parcel_type_mod.f90 lines 596-643)
void parcel_init_zero(lg l_tracer, parcel_type& parcel) {
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::zero;
  using comorph_constants_mod::l_par_core;
  using fields_type_mod::n_fields;
  using parcel_type_mod::n_par;
  [[maybe_unused]] int n_fields_tot = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  n_fields_tot = n_fields;
  if (l_tracer) n_fields_tot = (n_fields_tot + n_tracers);
  { const int _e1 = n_par;
  for (i_field = 1; i_field <= _e1; ++i_field) {
    { const int _e2 = parcel.cmpr.n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      parcel.par_super(ic, i_field) = zero;
    } }
  } }
  { const int _e3 = n_fields_tot;
  for (i_field = 1; i_field <= _e3; ++i_field) {
    { const int _e4 = parcel.cmpr.n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      parcel.mean_super(ic, i_field) = zero;
    } }
  } }
  if (l_par_core) {
    { const int _e5 = n_fields_tot;
    for (i_field = 1; i_field <= _e5; ++i_field) {
      { const int _e6 = parcel.cmpr.n_points;
      for (ic = 1; ic <= _e6; ++ic) {
        parcel.core_super(ic, i_field) = zero;
      } }
    } }
  }
  return;
}

// parcel_compress (parcel_type_mod.f90 lines 339-459)
void parcel_compress(lg l_tracer, parcel_type& parcel) {
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::zero;
  using comorph_constants_mod::l_par_core;
  using fields_type_mod::n_fields;
  using parcel_type_mod::n_par;
  using parcel_type_mod::i_massflux_d;
  [[maybe_unused]] int n_points_new = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic;
  [[maybe_unused]] int n_fields_tot = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic_first = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  n_fields_tot = n_fields;
  if (l_tracer) n_fields_tot = (n_fields_tot + n_tracers);
  ic_first = 0;
  { const int _e1 = parcel.cmpr.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    if ((!(parcel.par_super(ic, i_massflux_d) > zero))) {
      ic_first = ic;
      goto over_n_points_exit;
    }
  } }
  over_n_points_exit:;
  if ((ic_first > 0)) {
    n_points_new = (ic_first - 1);
    if ((ic_first < parcel.cmpr.n_points)) {
      index_ic = A1<int>(ic_first, parcel.cmpr.n_points);
      { const int _e2 = parcel.cmpr.n_points;
      for (ic = (ic_first + 1); ic <= _e2; ++ic) {
        if ((parcel.par_super(ic, i_massflux_d) > zero)) {
          n_points_new = (n_points_new + 1);
          index_ic(n_points_new) = ic;
        }
      } }
    }
    parcel.cmpr.n_points = n_points_new;
    if ((n_points_new >= ic_first)) {
      { const int _e3 = n_points_new;
      for (ic = ic_first; ic <= _e3; ++ic) {
        parcel.cmpr.index_i(ic) = parcel.cmpr.index_i(index_ic(ic));
        parcel.cmpr.index_j(ic) = parcel.cmpr.index_j(index_ic(ic));
      } }
      { const int _e4 = n_par;
      for (i_field = 1; i_field <= _e4; ++i_field) {
        { const int _e5 = n_points_new;
        for (ic = ic_first; ic <= _e5; ++ic) {
          parcel.par_super(ic, i_field) = parcel.par_super(index_ic(ic), i_field);
        } }
      } }
      { const int _e6 = n_fields_tot;
      for (i_field = 1; i_field <= _e6; ++i_field) {
        { const int _e7 = n_points_new;
        for (ic = ic_first; ic <= _e7; ++ic) {
          parcel.mean_super(ic, i_field) = parcel.mean_super(index_ic(ic), i_field);
        } }
      } }
      if (l_par_core) {
        { const int _e8 = n_fields_tot;
        for (i_field = 1; i_field <= _e8; ++i_field) {
          { const int _e9 = n_points_new;
          for (ic = ic_first; ic <= _e9; ++ic) {
            parcel.core_super(ic, i_field) = parcel.core_super(index_ic(ic), i_field);
          } }
        } }
      }
    }
  }
  return;
}

// parcel_check_bad_values (parcel_type_mod.f90 lines 767-829)
void parcel_check_bad_values(parcel_type& parcel, int n_fields_tot, int k, std::string where_string) {
  std::string field_name;
  [[maybe_unused]] int i_field = uninit_value<int>();
  throw std::runtime_error("parcel_check_bad_values: lines 797-828 not ported (not run in the BOMEX reference)");
}

// parcel_expand (parcel_type_mod.f90 lines 466-590)
void parcel_expand(lg l_tracer, int n_points_new, int* index_ic_p, parcel_type& parcel) {
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::zero;
  using comorph_constants_mod::l_par_core;
  using fields_type_mod::n_fields;
  using parcel_type_mod::n_par;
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
  { const int _e1 = parcel.cmpr.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    if ((!(index_ic(ic) == ic))) {
      ic_first = ic;
      goto over_n_points_exit;
    }
  } }
  over_n_points_exit:;
  if ((ic_first > 0)) {
    { const int _e2 = n_par;
    for (i_field = 1; i_field <= _e2; ++i_field) {
      { const int _e3 = ic_first; const int _s4 = (-1);
      for (ic = parcel.cmpr.n_points; _s4 > 0 ? ic <= _e3 : ic >= _e3; ic += _s4) {
        parcel.par_super(index_ic(ic), i_field) = parcel.par_super(ic, i_field);
      } }
    } }
    { const int _e5 = n_fields_tot;
    for (i_field = 1; i_field <= _e5; ++i_field) {
      { const int _e6 = ic_first; const int _s7 = (-1);
      for (ic = parcel.cmpr.n_points; _s7 > 0 ? ic <= _e6 : ic >= _e6; ic += _s7) {
        parcel.mean_super(index_ic(ic), i_field) = parcel.mean_super(ic, i_field);
      } }
    } }
    if (l_par_core) {
      { const int _e8 = n_fields_tot;
      for (i_field = 1; i_field <= _e8; ++i_field) {
        { const int _e9 = ic_first; const int _s10 = (-1);
        for (ic = parcel.cmpr.n_points; _s10 > 0 ? ic <= _e9 : ic >= _e9; ic += _s10) {
          parcel.core_super(index_ic(ic), i_field) = parcel.core_super(ic, i_field);
        } }
      } }
    }
  }
  n_vacant = 0;
  { const int _e11 = n_points_new;
  for (ic2 = 1; ic2 <= _e11; ++ic2) {
    index_vacant(ic2) = 0;
  } }
  { const int _e12 = parcel.cmpr.n_points;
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
    { const int _e14 = n_par;
    for (i_field = 1; i_field <= _e14; ++i_field) {
      { const int _e15 = n_vacant;
      for (ic = 1; ic <= _e15; ++ic) {
        parcel.par_super(index_vacant(ic), i_field) = zero;
      } }
    } }
    { const int _e16 = n_fields_tot;
    for (i_field = 1; i_field <= _e16; ++i_field) {
      { const int _e17 = n_vacant;
      for (ic = 1; ic <= _e17; ++ic) {
        parcel.mean_super(index_vacant(ic), i_field) = zero;
      } }
    } }
    if (l_par_core) {
      { const int _e18 = n_fields_tot;
      for (i_field = 1; i_field <= _e18; ++i_field) {
        { const int _e19 = n_vacant;
        for (ic = 1; ic <= _e19; ++ic) {
          parcel.core_super(index_vacant(ic), i_field) = zero;
        } }
      } }
    }
  }
  return;
}

// parcel_combine (parcel_type_mod.f90 lines 649-761)
void parcel_combine(lg l_tracer, lg l_down, int* index_ic_p, parcel_type& parcel_a, parcel_type& parcel_m) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::l_par_core;
  using fields_type_mod::n_fields;
  using parcel_type_mod::i_massflux_d;
  using parcel_type_mod::i_radius;
  using parcel_type_mod::i_edge_virt_temp;
  V1<int> index_ic{index_ic_p, 1};
  [[maybe_unused]] int n_fields_tot = uninit_value<int>();
  [[maybe_unused]] A1<float> weight_a(1, parcel_a.cmpr.n_points);
  [[maybe_unused]] A1<float> weight_m(1, parcel_a.cmpr.n_points);
  [[maybe_unused]] float norm = uninit_value<float>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  n_fields_tot = n_fields;
  if (l_tracer) n_fields_tot = (n_fields_tot + n_tracers);
  { const int _e1 = parcel_a.cmpr.n_points;
  for (ic = 1; ic <= _e1; ++ic) {
    ic2 = index_ic(ic);
    if ((!(parcel_m.par_super(ic2, i_massflux_d) > zero))) {
      weight_a(ic) = one;
      weight_m(ic) = zero;
    } else if ((!(parcel_a.par_super(ic, i_massflux_d) > zero))) {
      weight_a(ic) = zero;
      weight_m(ic) = one;
    } else {
      norm = (parcel_m.par_super(ic2, i_massflux_d) + parcel_a.par_super(ic, i_massflux_d));
      weight_a(ic) = (parcel_a.par_super(ic, i_massflux_d) / norm);
      weight_m(ic) = (parcel_m.par_super(ic2, i_massflux_d) / norm);
    }
  } }
  { const int _e2 = parcel_a.cmpr.n_points;
  for (ic = 1; ic <= _e2; ++ic) {
    ic2 = index_ic(ic);
    parcel_m.par_super(ic2, i_massflux_d) = (parcel_m.par_super(ic2, i_massflux_d) + parcel_a.par_super(ic, i_massflux_d));
  } }
  { const int _e3 = n_fields_tot;
  for (i_field = 1; i_field <= _e3; ++i_field) {
    { const int _e4 = parcel_a.cmpr.n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      ic2 = index_ic(ic);
      parcel_m.mean_super(ic2, i_field) = ((weight_m(ic) * parcel_m.mean_super(ic2, i_field)) + (weight_a(ic) * parcel_a.mean_super(ic, i_field)));
    } }
  } }
  { const int _e5 = parcel_a.cmpr.n_points;
  for (ic = 1; ic <= _e5; ++ic) {
    ic2 = index_ic(ic);
    parcel_m.par_super(ic2, i_radius) = ((weight_m(ic) * parcel_m.par_super(ic2, i_radius)) + (weight_a(ic) * parcel_a.par_super(ic, i_radius)));
  } }
  if (l_par_core) {
    core_combine(parcel_a.cmpr.n_points, parcel_m.cmpr.n_points, ptr(index_ic), parcel_a.cmpr.index_i.size(), parcel_m.cmpr.index_i.size(), 1, n_fields_tot, l_down, ptr(parcel_a.core_super), ptr(parcel_m.core_super), &parcel_a.par_super(parcel_a.par_super.lb(1), i_edge_virt_temp), &parcel_m.par_super(parcel_m.par_super.lb(1), i_edge_virt_temp));
  }
  return;
}

// parcel_copy (parcel_type_mod.f90 lines 236-332)
void parcel_copy(lg l_tracer, parcel_type& parcel, parcel_type& parcel_new, int* index_ic_p) {
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::l_par_core;
  using fields_type_mod::n_fields;
  using parcel_type_mod::n_par;
  V1<int> index_ic{index_ic_p, 1};
  [[maybe_unused]] int n_fields_tot = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  n_fields_tot = n_fields;
  if (l_tracer) n_fields_tot = (n_fields_tot + n_tracers);
  if ((index_ic_p != nullptr)) {
    { const int _e1 = parcel_new.cmpr.n_points;
    for (ic = 1; ic <= _e1; ++ic) {
      parcel_new.cmpr.index_i(ic) = parcel.cmpr.index_i(index_ic(ic));
      parcel_new.cmpr.index_j(ic) = parcel.cmpr.index_j(index_ic(ic));
    } }
    { const int _e2 = n_par;
    for (i_field = 1; i_field <= _e2; ++i_field) {
      { const int _e3 = parcel_new.cmpr.n_points;
      for (ic = 1; ic <= _e3; ++ic) {
        parcel_new.par_super(ic, i_field) = parcel.par_super(index_ic(ic), i_field);
      } }
    } }
    { const int _e4 = n_fields_tot;
    for (i_field = 1; i_field <= _e4; ++i_field) {
      { const int _e5 = parcel_new.cmpr.n_points;
      for (ic = 1; ic <= _e5; ++ic) {
        parcel_new.mean_super(ic, i_field) = parcel.mean_super(index_ic(ic), i_field);
      } }
    } }
    if (l_par_core) {
      { const int _e6 = n_fields_tot;
      for (i_field = 1; i_field <= _e6; ++i_field) {
        { const int _e7 = parcel_new.cmpr.n_points;
        for (ic = 1; ic <= _e7; ++ic) {
          parcel_new.core_super(ic, i_field) = parcel.core_super(index_ic(ic), i_field);
        } }
      } }
    }
  } else {
    parcel_new.cmpr.n_points = parcel.cmpr.n_points;
    { const int _e8 = parcel_new.cmpr.n_points;
    for (ic = 1; ic <= _e8; ++ic) {
      parcel_new.cmpr.index_i(ic) = parcel.cmpr.index_i(ic);
      parcel_new.cmpr.index_j(ic) = parcel.cmpr.index_j(ic);
    } }
    { const int _e9 = n_par;
    for (i_field = 1; i_field <= _e9; ++i_field) {
      { const int _e10 = parcel_new.cmpr.n_points;
      for (ic = 1; ic <= _e10; ++ic) {
        parcel_new.par_super(ic, i_field) = parcel.par_super(ic, i_field);
      } }
    } }
    { const int _e11 = n_fields_tot;
    for (i_field = 1; i_field <= _e11; ++i_field) {
      { const int _e12 = parcel_new.cmpr.n_points;
      for (ic = 1; ic <= _e12; ++ic) {
        parcel_new.mean_super(ic, i_field) = parcel.mean_super(ic, i_field);
      } }
    } }
    if (l_par_core) {
      { const int _e13 = n_fields_tot;
      for (i_field = 1; i_field <= _e13; ++i_field) {
        { const int _e14 = parcel_new.cmpr.n_points;
        for (ic = 1; ic <= _e14; ++ic) {
          parcel_new.core_super(ic, i_field) = parcel.core_super(ic, i_field);
        } }
      } }
    }
  }
  return;
}

}  // namespace lfric::physics::cm
