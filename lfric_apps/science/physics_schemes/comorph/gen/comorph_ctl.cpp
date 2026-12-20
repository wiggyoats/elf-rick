// comorph_ctl (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/comorph_ctl.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/cloudfracs_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_2d_mod.hpp"
#include "science/physics_schemes/comorph/modules/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/res_source_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"
#include "science/physics_schemes/comorph/gen/set_dependent_constants.hpp"
#include "science/physics_schemes/comorph/gen/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/cloudfracs_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/fields_2d_mod.hpp"
#include "science/physics_schemes/comorph/gen/turb_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/parcel_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/res_source_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/sublevs_mod.hpp"
#include "science/physics_schemes/comorph/gen/check_bad_values.hpp"
#include "science/physics_schemes/comorph/gen/grid_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/comorph_diags_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_layer_mass.hpp"
#include "science/physics_schemes/comorph/gen/calc_virt_temp.hpp"
#include "science/physics_schemes/comorph/gen/interp_virt_temp.hpp"
#include "science/physics_schemes/comorph/gen/init_test.hpp"
#include "science/physics_schemes/comorph/gen/comorph_main.hpp"

namespace lfric::physics::cm {

// comorph_ctl (comorph_ctl.f90 lines 29-578)
void comorph_ctl(lg l_tracer, int n_segments, grid_type& grid, turb_type& turb, cloudfracs_type& cloudfracs, fields_type& fields_n, fields_type& fields_np1, comorph_diags_type& comorph_diags) {
  using comorph_constants_mod::l_init_constants;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::k_top_init;
  using comorph_constants_mod::n_tracers;
  using comorph_constants_mod::l_turb_par_gen;
  using comorph_constants_mod::i_check_bad_values_3d;
  using comorph_constants_mod::i_check_turb_consistent;
  using comorph_constants_mod::i_check_bad_none;
  using fields_type_mod::l_init_fields_type_mod;
  using fields_type_mod::field_names;
  using fields_type_mod::field_min;
  using fields_type_mod::field_max;
  using fields_type_mod::n_fields;
  using cloudfracs_type_mod::l_init_cloudfracs_type_mod;
  using fields_2d_mod::l_init_fields_2d_mod;
  using parcel_type_mod::l_init_parcel_type_mod;
  using res_source_type_mod::l_init_res_source_type_mod;
  using sublevs_mod::l_init_sublevs_mod;
  const lg l_tracer_false = false;
  [[maybe_unused]] A3<double> layer_mass(1, nx_full, 1, ny_full, k_bot_conv, k_top_conv);
  [[maybe_unused]] A3<double> virt_temp_n(1, nx_full, 1, ny_full, k_bot_conv, k_top_conv);
  [[maybe_unused]] A3<double> virt_temp_np1(1, nx_full, 1, ny_full, k_bot_conv, k_top_conv);
  [[maybe_unused]] A3<double> virt_temp_half(1, nx_full, 1, ny_full, k_bot_conv, (k_top_conv + 1));
  [[maybe_unused]] A3<lg> l_init_poss(1, nx_full, 1, ny_full, k_bot_conv, k_top_init);
  [[maybe_unused]] A1<int> seg_n_points(1, n_segments);
  [[maybe_unused]] A1<int> seg_ij_last(0, n_segments);
  [[maybe_unused]] int n_fields_tot = uninit_value<int>();
  [[maybe_unused]] lg l_count_diags = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A1<int> lb_rho(1, 3);
  [[maybe_unused]] A1<int> ub_rho(1, 3);
  [[maybe_unused]] A1<int> lb_rs(1, 2);
  [[maybe_unused]] A1<int> ub_rs(1, 2);
  [[maybe_unused]] A1<int> lb_h(1, 3);
  [[maybe_unused]] A1<int> ub_h(1, 3);
  [[maybe_unused]] A1<int> lb_t(1, 3);
  [[maybe_unused]] A1<int> ub_t(1, 3);
  [[maybe_unused]] A1<int> lb_v(1, 3);
  [[maybe_unused]] A1<int> ub_v(1, 3);
  [[maybe_unused]] A1<int> lb_l(1, 3);
  [[maybe_unused]] A1<int> ub_l(1, 3);
  [[maybe_unused]] A1<int> lb_r(1, 3);
  [[maybe_unused]] A1<int> ub_r(1, 3);
  [[maybe_unused]] A1<int> lb_f(1, 3);
  [[maybe_unused]] A1<int> ub_f(1, 3);
  [[maybe_unused]] A1<int> lb_s(1, 3);
  [[maybe_unused]] A1<int> ub_s(1, 3);
  [[maybe_unused]] A1<int> lb_g(1, 3);
  [[maybe_unused]] A1<int> ub_g(1, 3);
  [[maybe_unused]] A1<int> lb_1(1, 3);
  [[maybe_unused]] A1<int> ub_1(1, 3);
  [[maybe_unused]] A1<int> lb_2(1, 3);
  [[maybe_unused]] A1<int> ub_2(1, 3);
  [[maybe_unused]] A1<int> lb_3(1, 3);
  [[maybe_unused]] A1<int> ub_3(1, 3);
  [[maybe_unused]] A1<int> lb_4(1, 3);
  [[maybe_unused]] A1<int> ub_4(1, 3);
  std::string where_string;
  [[maybe_unused]] int i_seg = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  [[maybe_unused]] int i_diag = uninit_value<int>();
  if ((!l_init_constants)) set_dependent_constants();
  if ((!l_init_fields_type_mod)) fields_set_addresses();
  fields_list_make(l_tracer_false, fields_n);
  fields_list_make(l_tracer, fields_np1);
  if ((!l_init_cloudfracs_type_mod)) cloudfracs_set_addresses();
  cloudfracs_list_make(cloudfracs);
  if ((!l_init_fields_2d_mod)) fields_2d_set_addresses();
  if (l_turb_par_gen) turb_list_make(turb);
  if ((!l_init_parcel_type_mod)) parcel_set_addresses();
  if ((!l_init_res_source_type_mod)) res_source_set_addresses();
  if ((!l_init_sublevs_mod)) sublevs_set_addresses();
  n_fields_tot = n_fields;
  if (l_tracer) n_fields_tot = (n_fields_tot + n_tracers);
  if ((i_check_bad_values_3d > i_check_bad_none)) {
    where_string = "On input to CoMorph: start-of-timestep fields:";
    { const int _e1 = n_fields;
    for (i_field = 1; i_field <= _e1; ++i_field) {
      for (int _i2 = 1; _i2 <= 3; ++_i2)
        lb_1(_i2) = fields_n.list(i_field).pt.lb(_i2 - (1) + 1);
      for (int _i3 = 1; _i3 <= 3; ++_i3)
        ub_1(_i3) = fields_n.list(i_field).pt.ub(_i3 - (1) + 1);
      check_bad_values_3d(ptr(lb_1), ptr(ub_1), ptr(fields_n.list(i_field).pt), std::string(where_string), std::string(field_names(i_field)), &field_min(i_field), &field_max(i_field), nullptr, nullptr);
    } }
    where_string = "On input to CoMorph: latest fields:";
    { const int _e4 = n_fields_tot;
    for (i_field = 1; i_field <= _e4; ++i_field) {
      for (int _i5 = 1; _i5 <= 3; ++_i5)
        lb_1(_i5) = fields_np1.list(i_field).pt.lb(_i5 - (1) + 1);
      for (int _i6 = 1; _i6 <= 3; ++_i6)
        ub_1(_i6) = fields_np1.list(i_field).pt.ub(_i6 - (1) + 1);
      check_bad_values_3d(ptr(lb_1), ptr(ub_1), ptr(fields_np1.list(i_field).pt), std::string(where_string), std::string(field_names(i_field)), &field_min(i_field), &field_max(i_field), nullptr, nullptr);
    } }
    where_string = "On input to CoMorph: model-grid fields:";
    grid_check_bad_values(grid, std::string(where_string));
    where_string = "On input to CoMorph: cloud-fraction fields:";
    cloudfracs_check_bad_values(cloudfracs, std::string(where_string));
    if (l_turb_par_gen) {
      where_string = "On input to CoMorph: turbulence fields:";
      turb_check_bad_values(turb, std::string(where_string));
    }
  }
  if ((l_turb_par_gen && (i_check_turb_consistent > i_check_bad_none))) {
    turb_check_consistent(turb);
  }
  l_count_diags = true;
  comorph_diags_assign(l_count_diags, comorph_diags);
  if ((comorph_diags.n_diags > 0)) {
    l_count_diags = false;
    comorph_diags_assign(l_count_diags, comorph_diags);
  }
  for (int _i7 = 1; _i7 <= 3; ++_i7)
    lb_rho(_i7) = grid.rho_dry.lb(_i7 - (1) + 1);
  for (int _i8 = 1; _i8 <= 3; ++_i8)
    ub_rho(_i8) = grid.rho_dry.ub(_i8 - (1) + 1);
  for (int _i9 = 1; _i9 <= 2; ++_i9)
    lb_rs(_i9) = grid.r_surf.lb(_i9 - (1) + 1);
  for (int _i10 = 1; _i10 <= 2; ++_i10)
    ub_rs(_i10) = grid.r_surf.ub(_i10 - (1) + 1);
  for (int _i11 = 1; _i11 <= 3; ++_i11)
    lb_h(_i11) = grid.height_half.lb(_i11 - (1) + 1);
  for (int _i12 = 1; _i12 <= 3; ++_i12)
    ub_h(_i12) = grid.height_half.ub(_i12 - (1) + 1);
  calc_layer_mass(ptr(lb_rho), ptr(ub_rho), ptr(grid.rho_dry), ptr(lb_rs), ptr(ub_rs), ptr(grid.r_surf), ptr(lb_h), ptr(ub_h), ptr(grid.height_half), ptr(layer_mass));
  for (int _i13 = 1; _i13 <= 3; ++_i13)
    lb_t(_i13) = fields_n.temperature.lb(_i13 - (1) + 1);
  for (int _i14 = 1; _i14 <= 3; ++_i14)
    ub_t(_i14) = fields_n.temperature.ub(_i14 - (1) + 1);
  for (int _i15 = 1; _i15 <= 3; ++_i15)
    lb_v(_i15) = fields_n.q_vap.lb(_i15 - (1) + 1);
  for (int _i16 = 1; _i16 <= 3; ++_i16)
    ub_v(_i16) = fields_n.q_vap.ub(_i16 - (1) + 1);
  for (int _i17 = 1; _i17 <= 3; ++_i17)
    lb_l(_i17) = fields_n.q_cl.lb(_i17 - (1) + 1);
  for (int _i18 = 1; _i18 <= 3; ++_i18)
    ub_l(_i18) = fields_n.q_cl.ub(_i18 - (1) + 1);
  for (int _i19 = 1; _i19 <= 3; ++_i19)
    lb_r(_i19) = fields_n.q_rain.lb(_i19 - (1) + 1);
  for (int _i20 = 1; _i20 <= 3; ++_i20)
    ub_r(_i20) = fields_n.q_rain.ub(_i20 - (1) + 1);
  for (int _i21 = 1; _i21 <= 3; ++_i21)
    lb_f(_i21) = fields_n.q_cf.lb(_i21 - (1) + 1);
  for (int _i22 = 1; _i22 <= 3; ++_i22)
    ub_f(_i22) = fields_n.q_cf.ub(_i22 - (1) + 1);
  for (int _i23 = 1; _i23 <= 3; ++_i23)
    lb_s(_i23) = fields_n.q_snow.lb(_i23 - (1) + 1);
  for (int _i24 = 1; _i24 <= 3; ++_i24)
    ub_s(_i24) = fields_n.q_snow.ub(_i24 - (1) + 1);
  for (int _i25 = 1; _i25 <= 3; ++_i25)
    lb_g(_i25) = fields_n.q_graup.lb(_i25 - (1) + 1);
  for (int _i26 = 1; _i26 <= 3; ++_i26)
    ub_g(_i26) = fields_n.q_graup.ub(_i26 - (1) + 1);
  calc_virt_temp_3d(ptr(lb_t), ptr(ub_t), ptr(fields_n.temperature), ptr(lb_v), ptr(ub_v), ptr(fields_n.q_vap), ptr(lb_l), ptr(ub_l), ptr(fields_n.q_cl), ptr(lb_r), ptr(ub_r), ptr(fields_n.q_rain), ptr(lb_f), ptr(ub_f), ptr(fields_n.q_cf), ptr(lb_s), ptr(ub_s), ptr(fields_n.q_snow), ptr(lb_g), ptr(ub_g), ptr(fields_n.q_graup), ptr(virt_temp_n));
  for (int _i27 = 1; _i27 <= 3; ++_i27)
    lb_t(_i27) = fields_np1.temperature.lb(_i27 - (1) + 1);
  for (int _i28 = 1; _i28 <= 3; ++_i28)
    ub_t(_i28) = fields_np1.temperature.ub(_i28 - (1) + 1);
  for (int _i29 = 1; _i29 <= 3; ++_i29)
    lb_v(_i29) = fields_np1.q_vap.lb(_i29 - (1) + 1);
  for (int _i30 = 1; _i30 <= 3; ++_i30)
    ub_v(_i30) = fields_np1.q_vap.ub(_i30 - (1) + 1);
  for (int _i31 = 1; _i31 <= 3; ++_i31)
    lb_l(_i31) = fields_np1.q_cl.lb(_i31 - (1) + 1);
  for (int _i32 = 1; _i32 <= 3; ++_i32)
    ub_l(_i32) = fields_np1.q_cl.ub(_i32 - (1) + 1);
  for (int _i33 = 1; _i33 <= 3; ++_i33)
    lb_r(_i33) = fields_np1.q_rain.lb(_i33 - (1) + 1);
  for (int _i34 = 1; _i34 <= 3; ++_i34)
    ub_r(_i34) = fields_np1.q_rain.ub(_i34 - (1) + 1);
  for (int _i35 = 1; _i35 <= 3; ++_i35)
    lb_f(_i35) = fields_np1.q_cf.lb(_i35 - (1) + 1);
  for (int _i36 = 1; _i36 <= 3; ++_i36)
    ub_f(_i36) = fields_np1.q_cf.ub(_i36 - (1) + 1);
  for (int _i37 = 1; _i37 <= 3; ++_i37)
    lb_s(_i37) = fields_np1.q_snow.lb(_i37 - (1) + 1);
  for (int _i38 = 1; _i38 <= 3; ++_i38)
    ub_s(_i38) = fields_np1.q_snow.ub(_i38 - (1) + 1);
  for (int _i39 = 1; _i39 <= 3; ++_i39)
    lb_g(_i39) = fields_np1.q_graup.lb(_i39 - (1) + 1);
  for (int _i40 = 1; _i40 <= 3; ++_i40)
    ub_g(_i40) = fields_np1.q_graup.ub(_i40 - (1) + 1);
  calc_virt_temp_3d(ptr(lb_t), ptr(ub_t), ptr(fields_np1.temperature), ptr(lb_v), ptr(ub_v), ptr(fields_np1.q_vap), ptr(lb_l), ptr(ub_l), ptr(fields_np1.q_cl), ptr(lb_r), ptr(ub_r), ptr(fields_np1.q_rain), ptr(lb_f), ptr(ub_f), ptr(fields_np1.q_cf), ptr(lb_s), ptr(ub_s), ptr(fields_np1.q_snow), ptr(lb_g), ptr(ub_g), ptr(fields_np1.q_graup), ptr(virt_temp_np1));
  for (int _i41 = 1; _i41 <= 3; ++_i41)
    lb_1(_i41) = grid.height_full.lb(_i41 - (1) + 1);
  for (int _i42 = 1; _i42 <= 3; ++_i42)
    ub_1(_i42) = grid.height_full.ub(_i42 - (1) + 1);
  for (int _i43 = 1; _i43 <= 3; ++_i43)
    lb_2(_i43) = grid.height_half.lb(_i43 - (1) + 1);
  for (int _i44 = 1; _i44 <= 3; ++_i44)
    ub_2(_i44) = grid.height_half.ub(_i44 - (1) + 1);
  for (int _i45 = 1; _i45 <= 3; ++_i45)
    lb_3(_i45) = grid.pressure_full.lb(_i45 - (1) + 1);
  for (int _i46 = 1; _i46 <= 3; ++_i46)
    ub_3(_i46) = grid.pressure_full.ub(_i46 - (1) + 1);
  for (int _i47 = 1; _i47 <= 3; ++_i47)
    lb_4(_i47) = grid.pressure_half.lb(_i47 - (1) + 1);
  for (int _i48 = 1; _i48 <= 3; ++_i48)
    ub_4(_i48) = grid.pressure_half.ub(_i48 - (1) + 1);
  interp_virt_temp(ptr(lb_1), ptr(ub_1), ptr(grid.height_full), ptr(lb_2), ptr(ub_2), ptr(grid.height_half), ptr(lb_3), ptr(ub_3), ptr(grid.pressure_full), ptr(lb_4), ptr(ub_4), ptr(grid.pressure_half), ptr(virt_temp_np1), ptr(virt_temp_half));
  if (comorph_diags.layer_mass.flag) {
    throw std::runtime_error("comorph_ctl: lines 411-416 not ported (not run in the BOMEX reference)");
  }
  if ((l_turb_par_gen && (((comorph_diags.turb_fields_pert.n_diags > 0) || comorph_diags.turb_radius.flag)))) {
    throw std::runtime_error("comorph_ctl: lines 427-427 not ported (not run in the BOMEX reference)");
  }
  if ((comorph_diags.fields_inp.n_diags > 0)) {
    throw std::runtime_error("comorph_ctl: lines 432-441 not ported (not run in the BOMEX reference)");
  }
  init_test(grid, fields_n, ptr(virt_temp_n), ptr(l_init_poss));
  seg_ij_last(0) = 0;
  { const int _e49 = n_segments;
  for (i_seg = 1; i_seg <= _e49; ++i_seg) {
    seg_n_points(i_seg) = ((((nx_full * ny_full) - seg_ij_last((i_seg - 1)))) / ((n_segments - ((i_seg - 1)))));
    seg_ij_last(i_seg) = (seg_ij_last((i_seg - 1)) + seg_n_points(i_seg));
  } }
  { const int _e50 = n_segments;
  for (i_seg = 1; i_seg <= _e50; ++i_seg) {
    comorph_main(seg_n_points(i_seg), (seg_ij_last((i_seg - 1)) + 1), seg_ij_last(i_seg), n_fields_tot, l_tracer, grid, turb, cloudfracs, fields_np1, ptr(layer_mass), ptr(virt_temp_n), ptr(virt_temp_np1), ptr(virt_temp_half), ptr(l_init_poss), comorph_diags);
  } }
  if ((comorph_diags.fields_out.n_diags > 0)) {
    throw std::runtime_error("comorph_ctl: lines 528-537 not ported (not run in the BOMEX reference)");
  }
  if ((i_check_bad_values_3d > i_check_bad_none)) {
    where_string = "On output from CoMorph: latest fields:";
    { const int _e51 = n_fields_tot;
    for (i_field = 1; i_field <= _e51; ++i_field) {
      for (int _i52 = 1; _i52 <= 3; ++_i52)
        lb_1(_i52) = fields_np1.list(i_field).pt.lb(_i52 - (1) + 1);
      for (int _i53 = 1; _i53 <= 3; ++_i53)
        ub_1(_i53) = fields_np1.list(i_field).pt.ub(_i53 - (1) + 1);
      check_bad_values_3d(ptr(lb_1), ptr(ub_1), ptr(fields_np1.list(i_field).pt), std::string(where_string), std::string(field_names(i_field)), &field_min(i_field), &field_max(i_field), nullptr, nullptr);
    } }
    where_string = "On output from CoMorph: cloud-fraction fields:";
    cloudfracs_check_bad_values(cloudfracs, std::string(where_string));
  }
  comorph_diags_dealloc(comorph_diags);
  if (l_turb_par_gen) turb_list_clear(turb);
  cloudfracs_list_clear(cloudfracs);
  fields_list_clear(fields_np1);
  fields_list_clear(fields_n);
  return;
}

}  // namespace lfric::physics::cm
