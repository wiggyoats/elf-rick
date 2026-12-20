// save_parcel_bl_top (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/save_parcel_bl_top.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_l_within_bl.hpp"
#include "science/physics_schemes/comorph/gen/cmpr_type_mod.hpp"

namespace lfric::physics::cm {

// save_parcel_bl_top (save_parcel_bl_top.f90 lines 32-143)
void save_parcel_bl_top(int n_fields_tot, int k, grid_type& grid, turb_type& turb, parcel_type& par_conv, parcel_type& par_bl_top) {
  using parcel_type_mod::i_massflux_d;
  [[maybe_unused]] A1<lg> l_within_bl_k(1, par_conv.cmpr.n_points);
  [[maybe_unused]] A1<lg> l_within_bl_km1(1, par_conv.cmpr.n_points);
  [[maybe_unused]] int nc = uninit_value<int>();
  [[maybe_unused]] A1<int> index_ic(1, par_conv.cmpr.n_points);
  [[maybe_unused]] A1<int> lb_h(1, 3);
  [[maybe_unused]] A1<int> ub_h(1, 3);
  [[maybe_unused]] A1<int> lb_t(1, 2);
  [[maybe_unused]] A1<int> ub_t(1, 2);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic0 = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  for (int _i1 = 1; _i1 <= 3; ++_i1)
    lb_h(_i1) = grid.height_half.lb(_i1 - (1) + 1);
  for (int _i2 = 1; _i2 <= 3; ++_i2)
    ub_h(_i2) = grid.height_half.ub(_i2 - (1) + 1);
  for (int _i3 = 1; _i3 <= 2; ++_i3)
    lb_t(_i3) = turb.z_bl_top.lb(_i3 - (1) + 1);
  for (int _i4 = 1; _i4 <= 2; ++_i4)
    ub_t(_i4) = turb.z_bl_top.ub(_i4 - (1) + 1);
  set_l_within_bl(par_conv.cmpr, k, ptr(lb_h), ptr(ub_h), ptr(grid.height_half), ptr(lb_t), ptr(ub_t), ptr(turb.z_bl_top), ptr(l_within_bl_k));
  set_l_within_bl(par_conv.cmpr, (k - 1), ptr(lb_h), ptr(ub_h), ptr(grid.height_half), ptr(lb_t), ptr(ub_t), ptr(turb.z_bl_top), ptr(l_within_bl_km1));
  nc = 0;
  { const int _e5 = par_conv.cmpr.n_points;
  for (ic = 1; ic <= _e5; ++ic) {
    if ((((!l_within_bl_k(ic))) && l_within_bl_km1(ic))) {
      nc = (nc + 1);
      index_ic(nc) = ic;
    }
  } }
  if ((nc > 0)) {
    par_bl_top.cmpr.n_points = nc;
    cmpr_alloc(par_bl_top.cmpr, nc);
    par_bl_top.par_super = A2<float>(1, nc, i_massflux_d, i_massflux_d);
    par_bl_top.mean_super = A2<float>(1, nc, 1, n_fields_tot);
    { const int _e6 = nc;
    for (ic0 = 1; ic0 <= _e6; ++ic0) {
      ic = index_ic(ic0);
      par_bl_top.cmpr.index_i(ic0) = par_conv.cmpr.index_i(ic);
      par_bl_top.cmpr.index_j(ic0) = par_conv.cmpr.index_j(ic);
    } }
    { const int _e7 = nc;
    for (ic0 = 1; ic0 <= _e7; ++ic0) {
      par_bl_top.par_super(ic0, i_massflux_d) = par_conv.par_super(index_ic(ic0), i_massflux_d);
    } }
    { const int _e8 = n_fields_tot;
    for (i_field = 1; i_field <= _e8; ++i_field) {
      { const int _e9 = nc;
      for (ic0 = 1; ic0 <= _e9; ++ic0) {
        par_bl_top.mean_super(ic0, i_field) = par_conv.mean_super(index_ic(ic0), i_field);
      } }
    } }
  }
  return;
}

}  // namespace lfric::physics::cm
