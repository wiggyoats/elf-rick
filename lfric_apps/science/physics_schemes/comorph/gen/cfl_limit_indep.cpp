// cfl_limit_indep (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/cfl_limit_indep.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"
#include "science/physics_schemes/comorph/modules/res_source_type_mod.hpp"

namespace lfric::physics::cm {

// cfl_limit_indep_fallback (cfl_limit_indep.f90 lines 182-447)
void cfl_limit_indep_fallback(int n_conv_types, int n_conv_layers, int ij_first, int ij_last, cmpr_type* cmpr_any_p, double* layer_mass_p, fields_type& fields_np1, res_source_type* res_source_p, res_source_type* fallback_res_source_p, parcel_type* fallback_par_gen_p, float* scaling_p) {
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  V1<cmpr_type> cmpr_any{cmpr_any_p, k_bot_conv};
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<res_source_type> res_source{res_source_p, 1, (n_conv_types), 1, (n_conv_layers), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<res_source_type> fallback_res_source{fallback_res_source_p, 1, (n_conv_types), 1, (n_conv_layers), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<parcel_type> fallback_par_gen{fallback_par_gen_p, 1, (n_conv_types), 1, (n_conv_layers), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<float> scaling{scaling_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_conv_types), 1, (n_conv_layers)};
  [[maybe_unused]] A1<float> sum_ent(ij_first, ij_last);
  [[maybe_unused]] A1<float> layer_mass_cmpr(ij_first, ij_last);
  [[maybe_unused]] float q_cmpr = uninit_value<float>();
  [[maybe_unused]] float q_removed = uninit_value<float>();
  [[maybe_unused]] float q_available = uninit_value<float>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  throw std::runtime_error("cfl_limit_indep_fallback: lines 254-446 not ported (not run in the BOMEX reference)");
}

// cfl_limit_indep (cfl_limit_indep.f90 lines 33-172)
void cfl_limit_indep(int n_conv_types, int n_conv_layers, int ij_first, int ij_last, cmpr_type* cmpr_any_p, double* layer_mass_p, fields_type& fields_np1, res_source_type* res_source_p, float* scaling_p) {
  using comorph_constants_mod::zero;
  using comorph_constants_mod::nx_full;
  using comorph_constants_mod::ny_full;
  using comorph_constants_mod::k_bot_conv;
  using comorph_constants_mod::k_top_conv;
  using comorph_constants_mod::max_cfl;
  using comorph_constants_mod::comorph_timestep;
  using comorph_constants_mod::sqrt_min_float;
  using comorph_constants_mod::i_cfl_closure;
  using comorph_constants_mod::i_cfl_closure_mass_q;
  using fields_type_mod::i_q_vap;
  using fields_type_mod::i_qc_last;
  using res_source_type_mod::i_ent;
  V1<cmpr_type> cmpr_any{cmpr_any_p, k_bot_conv};
  V3<double> layer_mass{layer_mass_p, 1, (nx_full), 1, (ny_full), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<res_source_type> res_source{res_source_p, 1, (n_conv_types), 1, (n_conv_layers), k_bot_conv, (k_top_conv) - (k_bot_conv) + 1};
  V3<float> scaling{scaling_p, ij_first, (ij_last) - (ij_first) + 1, 1, (n_conv_types), 1, (n_conv_layers)};
  [[maybe_unused]] A1<float> layer_mass_cmpr(ij_first, ij_last);
  [[maybe_unused]] float q_cmpr = uninit_value<float>();
  [[maybe_unused]] float q_removed = uninit_value<float>();
  [[maybe_unused]] float q_available = uninit_value<float>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int ij = uninit_value<int>();
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  [[maybe_unused]] int i_layr = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = k_top_conv;
  for (k = k_bot_conv; k <= _e1; ++k) {
    if ((cmpr_any(k).n_points > 0)) {
      { const int _e2 = cmpr_any(k).n_points;
      for (ic = 1; ic <= _e2; ++ic) {
        i = cmpr_any(k).index_i(ic);
        j = cmpr_any(k).index_j(ic);
        ij = ((nx_full * ((j - 1))) + i);
        layer_mass_cmpr(ij) = static_cast<float>(layer_mass(i, j, k));
      } }
      { const int _e3 = n_conv_layers;
      for (i_layr = 1; i_layr <= _e3; ++i_layr) {
        { const int _e4 = n_conv_types;
        for (i_type = 1; i_type <= _e4; ++i_type) {
          if ((res_source(i_type, i_layr, k).cmpr.n_points > 0)) {
            { const int _e5 = res_source(i_type, i_layr, k).cmpr.n_points;
            for (ic = 1; ic <= _e5; ++ic) {
              i = res_source(i_type, i_layr, k).cmpr.index_i(ic);
              j = res_source(i_type, i_layr, k).cmpr.index_j(ic);
              ij = ((nx_full * ((j - 1))) + i);
              scaling(ij, i_type, i_layr) = fmin2(scaling(ij, i_type, i_layr), ((max_cfl * layer_mass_cmpr(ij)) / ((comorph_timestep * fmax2(res_source(i_type, i_layr, k).res_super(ic, i_ent), sqrt_min_float)))));
            } }
            if ((i_cfl_closure == i_cfl_closure_mass_q)) {
              { const int _e6 = i_qc_last;
              for (i_field = i_q_vap; i_field <= _e6; ++i_field) {
                { const int _e7 = res_source(i_type, i_layr, k).cmpr.n_points;
                for (ic = 1; ic <= _e7; ++ic) {
                  if ((res_source(i_type, i_layr, k).fields_super(ic, i_field) < zero)) {
                    i = res_source(i_type, i_layr, k).cmpr.index_i(ic);
                    j = res_source(i_type, i_layr, k).cmpr.index_j(ic);
                    ij = ((nx_full * ((j - 1))) + i);
                    q_cmpr = fmax2(static_cast<float>(fields_np1.list(i_field).pt(i, j, k)), zero);
                    q_removed = (-(comorph_timestep * res_source(i_type, i_layr, k).fields_super(ic, i_field)));
                    q_available = ((max_cfl * q_cmpr) * layer_mass_cmpr(ij));
                    if ((q_removed > q_available)) {
                      scaling(ij, i_type, i_layr) = fmin2(scaling(ij, i_type, i_layr), (q_available / q_removed));
                    }
                  }
                } }
              } }
            }
          }
        } }
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::cm
