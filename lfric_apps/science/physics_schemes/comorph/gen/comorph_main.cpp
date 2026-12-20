// comorph_main (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/comorph_main.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/gen/conv_genesis_ctl.hpp"
#include "science/physics_schemes/comorph/gen/conv_sweep_ctl.hpp"
#include "science/physics_schemes/comorph/gen/normalise_integrals.hpp"
#include "science/physics_schemes/comorph/gen/find_cmpr_any.hpp"
#include "science/physics_schemes/comorph/gen/conv_closure_ctl.hpp"
#include "science/physics_schemes/comorph/gen/conv_incr_ctl.hpp"
#include "science/physics_schemes/comorph/gen/draft_diags_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/diags_2d_type_mod.hpp"
#include "science/physics_schemes/comorph/gen/calc_diag_conv_cloud.hpp"

namespace lfric::physics::cm {

// comorph_main (comorph_main.f90 lines 31-576)
void comorph_main(int max_points, int ij_first, int ij_last, int n_fields_tot, lg l_tracer, grid_type& grid, turb_type& turb, cloudfracs_type& cloudfracs, fields_type& fields, double* layer_mass_p, double* virt_temp_n_p, double* virt_temp_np1_p, double* virt_temp_half_p, lg* l_init_poss_p, comorph_diags_type& comorph_diags) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::k_top_init;
  using comorph_constants_mod::n_updraft_types;
  using comorph_constants_mod::n_dndraft_types;
  using comorph_constants_mod::l_updraft_fallback;
  using comorph_constants_mod::l_dndraft_fallback;
  using comorph_constants_mod::l_calc_mfw_cape;
  using comorph_constants_mod::i_cfl_closure;
  using comorph_constants_mod::i_cfl_closure_none;
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<double> virt_temp_n{virt_temp_n_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<double> virt_temp_np1{virt_temp_np1_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<double> virt_temp_half{virt_temp_half_p, 1, (nx_full), 1, (ny_full), k_bot_conv, ((k_top_conv + 1)) - (k_bot_conv) + 1};
  V3<lg> l_init_poss{l_init_poss_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_init) - (k_bot_conv) + 1};
  [[maybe_unused]] A1<cmpr_type> cmpr_any;
  [[maybe_unused]] A3<parcel_type> updraft_par_gen;
  [[maybe_unused]] A3<parcel_type> dndraft_par_gen;
  [[maybe_unused]] A3<parcel_type> updraft_fallback_par_gen;
  [[maybe_unused]] A3<parcel_type> dndraft_fallback_par_gen;
  [[maybe_unused]] A3<res_source_type> updraft_res_source;
  [[maybe_unused]] A3<res_source_type> dndraft_res_source;
  [[maybe_unused]] A3<res_source_type> updraft_fallback_res_source;
  [[maybe_unused]] A3<res_source_type> dndraft_fallback_res_source;
  [[maybe_unused]] A4<float> updraft_fields_2d;
  [[maybe_unused]] A4<float> dndraft_fields_2d;
  [[maybe_unused]] int n_updraft_layers = uninit_value<int>();
  [[maybe_unused]] int n_dndraft_layers = uninit_value<int>();
  draft_diags_super_type updraft_diags_super;
  draft_diags_super_type dndraft_diags_super;
  draft_diags_super_type updraft_fallback_diags_super;
  draft_diags_super_type dndraft_fallback_diags_super;
  [[maybe_unused]] lg l_down = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_fallback = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l_output_fallback = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A1<int> lb_p(1, 3);
  [[maybe_unused]] A1<int> ub_p(1, 3);
  [[maybe_unused]] int k = uninit_value<int>();
  conv_genesis_ctl(max_points, ij_first, ij_last, n_fields_tot, l_tracer, grid, turb, cloudfracs, fields, ptr(layer_mass), ptr(virt_temp_n), ptr(l_init_poss), n_updraft_layers, updraft_par_gen, n_dndraft_layers, dndraft_par_gen, comorph_diags.genesis_diags);
  if (((n_updraft_layers > 0) || (n_dndraft_layers > 0))) {
    if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
      l_down = false;
      l_fallback = false;
      l_output_fallback = l_updraft_fallback;
      conv_sweep_ctl(n_fields_tot, n_updraft_types, n_updraft_layers, max_points, ij_first, ij_last, l_tracer, l_down, l_fallback, l_output_fallback, grid, ptr(layer_mass), turb, fields, ptr(virt_temp_np1), ptr(virt_temp_half), ptr(updraft_par_gen), updraft_res_source, updraft_fields_2d, comorph_diags.updraft, updraft_diags_super, updraft_fallback_par_gen);
      if (l_updraft_fallback) {
        l_down = true;
        l_fallback = true;
        l_output_fallback = false;
        conv_sweep_ctl(n_fields_tot, n_updraft_types, n_updraft_layers, max_points, ij_first, ij_last, l_tracer, l_down, l_fallback, l_output_fallback, grid, ptr(layer_mass), turb, fields, ptr(virt_temp_np1), ptr(virt_temp_half), ptr(updraft_fallback_par_gen), updraft_fallback_res_source, updraft_fields_2d, comorph_diags.updraft_fallback, updraft_fallback_diags_super, updraft_fallback_par_gen);
      }
      if (l_calc_mfw_cape) {
        normalise_integrals(ij_first, ij_last, n_updraft_types, n_updraft_layers, ptr(updraft_fields_2d));
      }
    }
    if ((!updraft_res_source.allocated())) {
      throw std::runtime_error("comorph_main: lines 315-315 not ported (not run in the BOMEX reference)");
    }
    if ((!updraft_fallback_res_source.allocated())) {
      updraft_fallback_res_source = A3<res_source_type>(1, 1, 1, 1, k_bot_conv, k_bot_conv);
    }
    if ((!updraft_fallback_par_gen.allocated())) {
      throw std::runtime_error("comorph_main: lines 321-321 not ported (not run in the BOMEX reference)");
    }
    if ((!updraft_fields_2d.allocated())) {
      throw std::runtime_error("comorph_main: lines 324-324 not ported (not run in the BOMEX reference)");
    }
    if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
      l_down = true;
      l_fallback = false;
      l_output_fallback = l_dndraft_fallback;
      conv_sweep_ctl(n_fields_tot, n_dndraft_types, n_dndraft_layers, max_points, ij_first, ij_last, l_tracer, l_down, l_fallback, l_output_fallback, grid, ptr(layer_mass), turb, fields, ptr(virt_temp_np1), ptr(virt_temp_half), ptr(dndraft_par_gen), dndraft_res_source, dndraft_fields_2d, comorph_diags.dndraft, dndraft_diags_super, dndraft_fallback_par_gen);
      if (l_dndraft_fallback) {
        l_down = false;
        l_fallback = true;
        l_output_fallback = false;
        conv_sweep_ctl(n_fields_tot, n_dndraft_types, n_dndraft_layers, max_points, ij_first, ij_last, l_tracer, l_down, l_fallback, l_output_fallback, grid, ptr(layer_mass), turb, fields, ptr(virt_temp_np1), ptr(virt_temp_half), ptr(dndraft_fallback_par_gen), dndraft_fallback_res_source, dndraft_fields_2d, comorph_diags.dndraft_fallback, dndraft_fallback_diags_super, dndraft_fallback_par_gen);
      }
      if (l_calc_mfw_cape) {
        normalise_integrals(ij_first, ij_last, n_dndraft_types, n_dndraft_layers, ptr(dndraft_fields_2d));
      }
    }
    if ((!dndraft_res_source.allocated())) {
      dndraft_res_source = A3<res_source_type>(1, 1, 1, 1, k_bot_conv, k_bot_conv);
    }
    if ((!dndraft_fallback_res_source.allocated())) {
      dndraft_fallback_res_source = A3<res_source_type>(1, 1, 1, 1, k_bot_conv, k_bot_conv);
    }
    if ((!dndraft_fallback_par_gen.allocated())) {
      dndraft_fallback_par_gen = A3<parcel_type>(1, 1, 1, 1, k_bot_conv, k_bot_conv);
    }
    if ((!dndraft_fields_2d.allocated())) {
      dndraft_fields_2d = A4<float>(1, 1, 1, 1, 1, 1, 1, 1);
    }
    cmpr_any = A1<cmpr_type>(k_bot_conv, k_top_conv);
    find_cmpr_any(n_updraft_layers, n_dndraft_layers, ij_first, ij_last, updraft_res_source.view(), updraft_fallback_res_source.view(), dndraft_res_source.view(), dndraft_fallback_res_source.view(), ptr(cmpr_any));
    if ((i_cfl_closure > i_cfl_closure_none)) {
      conv_closure_ctl(n_updraft_layers, n_dndraft_layers, ij_first, ij_last, n_fields_tot, ptr(cmpr_any), ptr(layer_mass), fields, updraft_fallback_par_gen.view(), dndraft_fallback_par_gen.view(), updraft_res_source.view(), updraft_fallback_res_source.view(), dndraft_res_source.view(), dndraft_fallback_res_source.view(), ptr(updraft_fields_2d), ptr(dndraft_fields_2d), comorph_diags, updraft_diags_super, updraft_fallback_diags_super, dndraft_diags_super, dndraft_fallback_diags_super);
    }
    for (int _i1 = 1; _i1 <= 3; ++_i1)
      lb_p(_i1) = grid.pressure_full.lb(_i1 - (1) + 1);
    for (int _i2 = 1; _i2 <= 3; ++_i2)
      ub_p(_i2) = grid.pressure_full.ub(_i2 - (1) + 1);
    conv_incr_ctl(n_updraft_layers, n_dndraft_layers, max_points, ij_first, ij_last, n_fields_tot, ptr(cmpr_any), updraft_res_source.view(), updraft_fallback_res_source.view(), dndraft_res_source.view(), dndraft_fallback_res_source.view(), ptr(lb_p), ptr(ub_p), ptr(grid.pressure_full), ptr(layer_mass), fields, cloudfracs, comorph_diags);
    if (((n_dndraft_types > 0) && (n_dndraft_layers > 0))) {
      if (l_dndraft_fallback) {
        draft_diags_compute_means(n_dndraft_types, n_dndraft_layers, max_points, ij_first, ij_last, comorph_diags.dndraft_fallback, dndraft_fallback_diags_super);
      }
      draft_diags_compute_means(n_dndraft_types, n_dndraft_layers, max_points, ij_first, ij_last, comorph_diags.dndraft, dndraft_diags_super);
      if ((comorph_diags.dndraft_diags_2d.n_diags > 0)) {
        throw std::runtime_error("comorph_main: lines 498-502 not ported (not run in the BOMEX reference)");
      }
    }
    if (((n_updraft_types > 0) && (n_updraft_layers > 0))) {
      if (l_updraft_fallback) {
        draft_diags_compute_means(n_updraft_types, n_updraft_layers, max_points, ij_first, ij_last, comorph_diags.updraft_fallback, updraft_fallback_diags_super);
      }
      draft_diags_compute_means(n_updraft_types, n_updraft_layers, max_points, ij_first, ij_last, comorph_diags.updraft, updraft_diags_super);
      if ((comorph_diags.updraft_diags_2d.n_diags > 0)) {
        l_down = false;
        diags_2d_compute_means(n_updraft_types, n_updraft_layers, ij_first, ij_last, l_down, comorph_diags.updraft_diags_2d, ptr(updraft_fields_2d));
      }
    }
    cmpr_any = decltype(cmpr_any)();
    dndraft_fields_2d = decltype(dndraft_fields_2d)();
    dndraft_fallback_par_gen = decltype(dndraft_fallback_par_gen)();
    dndraft_fallback_res_source = decltype(dndraft_fallback_res_source)();
    dndraft_res_source = decltype(dndraft_res_source)();
    updraft_fields_2d = decltype(updraft_fields_2d)();
    updraft_fallback_par_gen = decltype(updraft_fallback_par_gen)();
    updraft_fallback_res_source = decltype(updraft_fallback_res_source)();
    updraft_res_source = decltype(updraft_res_source)();
  } else {
    cmpr_any = A1<cmpr_type>(k_bot_conv, k_top_conv);
    { const int _e3 = k_top_conv;
    for (k = k_bot_conv; k <= _e3; ++k) {
      cmpr_any(k).n_points = 0;
      zero_diag_conv_cloud(ij_first, ij_last, k, ptr(cmpr_any), cloudfracs);
    } }
    cmpr_any = decltype(cmpr_any)();
  }
  dndraft_par_gen = decltype(dndraft_par_gen)();
  updraft_par_gen = decltype(updraft_par_gen)();
  return;
}

}  // namespace lfric::physics::cm
