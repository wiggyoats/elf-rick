// ukca_emiss_struct_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_emiss_struct_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// ukca_em_struct_init (ukca_emiss_struct_mod.f90 lines 132-188)
void ukca_em_struct_init(V1<ukca_em_struct> emissions_v) {
  V1<ukca_em_struct> emissions = rebase(emissions_v, 1);
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_EM_STRUCT_INIT";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = emissions.lb(1); _i1 <= emissions.ub(1); ++_i1)
    emissions(_i1).var_name = [&]() { std::string _r, _s(" "); for (int _k = 0; _k < (80); ++_k) _r += _s; return _r; }();
  for (int _i2 = emissions.lb(1); _i2 <= emissions.ub(1); ++_i2)
    emissions(_i2).tracer_name = [&]() { std::string _r, _s(" "); for (int _k = 0; _k < (10); ++_k) _r += _s; return _r; }();
  for (int _i3 = emissions.lb(1); _i3 <= emissions.ub(1); ++_i3)
    emissions(_i3).l_omit_std_name = false;
  for (int _i4 = emissions.lb(1); _i4 <= emissions.ub(1); ++_i4)
    emissions(_i4).std_name = [&]() { std::string _r, _s(" "); for (int _k = 0; _k < (256); ++_k) _r += _s; return _r; }();
  for (int _i5 = emissions.lb(1); _i5 <= emissions.ub(1); ++_i5)
    emissions(_i5).lng_name = [&]() { std::string _r, _s(" "); for (int _k = 0; _k < (256); ++_k) _r += _s; return _r; }();
  for (int _i6 = emissions.lb(1); _i6 <= emissions.ub(1); ++_i6)
    emissions(_i6).units = [&]() { std::string _r, _s(" "); for (int _k = 0; _k < (30); ++_k) _r += _s; return _r; }();
  for (int _i7 = emissions.lb(1); _i7 <= emissions.ub(1); ++_i7)
    emissions(_i7).l_update = false;
  for (int _i8 = emissions.lb(1); _i8 <= emissions.ub(1); ++_i8)
    emissions(_i8).l_online = false;
  for (int _i9 = emissions.lb(1); _i9 <= emissions.ub(1); ++_i9)
    emissions(_i9).three_dim = false;
  for (int _i10 = emissions.lb(1); _i10 <= emissions.ub(1); ++_i10)
    emissions(_i10).vert_fact = [&]() { std::string _r, _s(" "); for (int _k = 0; _k < (30); ++_k) _r += _s; return _r; }();
  for (int _i11 = emissions.lb(1); _i11 <= emissions.ub(1); ++_i11)
    emissions(_i11).lowest_lev = 1;
  for (int _i12 = emissions.lb(1); _i12 <= emissions.ub(1); ++_i12)
    emissions(_i12).highest_lev = 1;
  for (int _i13 = emissions.lb(1); _i13 <= emissions.ub(1); ++_i13)
    emissions(_i13).base_fact = 1.0;
  for (int _i14 = emissions.lb(1); _i14 <= emissions.ub(1); ++_i14)
    emissions(_i14).hourly_fact = [&]() { std::string _r, _s(" "); for (int _k = 0; _k < (20); ++_k) _r += _s; return _r; }();
  for (int _i15 = emissions.lb(1); _i15 <= emissions.ub(1); ++_i15)
    emissions(_i15).daily_fact = [&]() { std::string _r, _s(" "); for (int _k = 0; _k < (20); ++_k) _r += _s; return _r; }();
  for (int _i16 = emissions.lb(1); _i16 <= emissions.ub(1); ++_i16)
    emissions(_i16).l_mode = false;
  for (int _i17 = emissions.lb(1); _i17 <= emissions.ub(1); ++_i17)
    emissions(_i17).l_mode_so2 = false;
  for (int _i18 = emissions.lb(1); _i18 <= emissions.ub(1); ++_i18)
    emissions(_i18).l_mode_biom = false;
  for (int _i19 = emissions.lb(1); _i19 <= emissions.ub(1); ++_i19)
    emissions(_i19).moment = (-1);
  for (int _i20 = emissions.lb(1); _i20 <= emissions.ub(1); ++_i20)
    emissions(_i20).mode = (-1);
  for (int _i21 = emissions.lb(1); _i21 <= emissions.ub(1); ++_i21)
    emissions(_i21).component = (-1);
  for (int _i22 = emissions.lb(1); _i22 <= emissions.ub(1); ++_i22)
    emissions(_i22).from_emiss = (-1);
  return;
}

// ukca_copy_emiss_struct (ukca_emiss_struct_mod.f90 lines 197-274)
void ukca_copy_emiss_struct(ukca_em_struct& srce, ukca_em_struct& targ) {
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_COPY_EMISS_STRUCT";
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  targ.var_name = srce.var_name;
  targ.tracer_name = srce.tracer_name;
  targ.std_name = srce.std_name;
  targ.lng_name = srce.lng_name;
  targ.units = srce.units;
  targ.l_update = srce.l_update;
  targ.l_online = srce.l_online;
  targ.three_dim = srce.three_dim;
  targ.vert_fact = srce.vert_fact;
  targ.lowest_lev = srce.lowest_lev;
  targ.highest_lev = srce.highest_lev;
  targ.base_fact = srce.base_fact;
  targ.hourly_fact = srce.hourly_fact;
  targ.daily_fact = srce.daily_fact;
  targ.l_mode = srce.l_mode;
  targ.l_mode_so2 = srce.l_mode_so2;
  targ.l_mode_biom = srce.l_mode_biom;
  targ.moment = srce.moment;
  targ.mode = srce.mode;
  targ.component = srce.component;
  targ.from_emiss = srce.from_emiss;
  if ((srce.values.p != nullptr)) {
    if ((targ.values.p != nullptr)) targ.values = decltype(targ.values)();
    targ.values = palloc(A3<double>(1, srce.values.size(1), 1, srce.values.size(2), 1, srce.values.size(3)));
    for (int _i3 = targ.values.lb(3); _i3 <= targ.values.ub(3); ++_i3)
      for (int _i2 = targ.values.lb(2); _i2 <= targ.values.ub(2); ++_i2)
        for (int _i1 = targ.values.lb(1); _i1 <= targ.values.ub(1); ++_i1)
          targ.values(_i1, _i2, _i3) = srce.values((_i1 - (targ.values.lb(1)) + (srce.values.lb(1))), (_i2 - (targ.values.lb(2)) + (srce.values.lb(2))), (_i3 - (targ.values.lb(3)) + (srce.values.lb(3))));
  }
  if ((srce.vert_scaling_3d.p != nullptr)) {
    if ((targ.vert_scaling_3d.p != nullptr)) targ.vert_scaling_3d = decltype(targ.vert_scaling_3d)();
    targ.vert_scaling_3d = palloc(A3<double>(1, srce.vert_scaling_3d.size(1), 1, srce.vert_scaling_3d.size(2), 1, srce.vert_scaling_3d.size(3)));
    for (int _i6 = targ.vert_scaling_3d.lb(3); _i6 <= targ.vert_scaling_3d.ub(3); ++_i6)
      for (int _i5 = targ.vert_scaling_3d.lb(2); _i5 <= targ.vert_scaling_3d.ub(2); ++_i5)
        for (int _i4 = targ.vert_scaling_3d.lb(1); _i4 <= targ.vert_scaling_3d.ub(1); ++_i4)
          targ.vert_scaling_3d(_i4, _i5, _i6) = srce.vert_scaling_3d((_i4 - (targ.vert_scaling_3d.lb(1)) + (srce.vert_scaling_3d.lb(1))), (_i5 - (targ.vert_scaling_3d.lb(2)) + (srce.vert_scaling_3d.lb(2))), (_i6 - (targ.vert_scaling_3d.lb(3)) + (srce.vert_scaling_3d.lb(3))));
  }
  if ((srce.diags.p != nullptr)) {
    throw std::runtime_error("ukca_copy_emiss_struct: lines 264-268 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
