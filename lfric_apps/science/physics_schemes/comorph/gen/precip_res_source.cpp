// precip_res_source (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/precip_res_source.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/fields_type_mod.hpp"

namespace lfric::physics::cm {

// precip_res_source (precip_res_source.f90 lines 32-149)
void precip_res_source(int n_points, int n_points_src_super, int n_points_res_super, lg l_fall_in, float* dt_over_rhod_lz_p, float* massflux_d_p, float* flux_cond_p, float* src_air_fields_p, float* res_source_fields_p) {
  using comorph_constants_mod::cond_params;
  using comorph_constants_mod::n_cond_species;
  using fields_type_mod::n_fields;
  using fields_type_mod::i_qc_first;
  using fields_type_mod::i_temperature;
  using fields_type_mod::i_wind_u;
  using fields_type_mod::i_wind_w;
  V1<float> dt_over_rhod_lz{dt_over_rhod_lz_p, 1};
  V1<float> massflux_d{massflux_d_p, 1};
  V2<float> flux_cond{flux_cond_p, 1, (n_points), 1, (n_cond_species)};
  V2<float> src_air_fields{src_air_fields_p, 1, (n_points_src_super), 1, (n_fields)};
  V2<float> res_source_fields{res_source_fields_p, 1, (n_points_res_super), 1, (n_fields)};
  [[maybe_unused]] A2<float> dmass_cond(1, n_points, 1, n_cond_species);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int i_cond = uninit_value<int>();
  [[maybe_unused]] int i_field = uninit_value<int>();
  { const int _e1 = n_cond_species;
  for (i_cond = 1; i_cond <= _e1; ++i_cond) {
    { const int _e2 = n_points;
    for (ic = 1; ic <= _e2; ++ic) {
      dmass_cond(ic, i_cond) = ((flux_cond(ic, i_cond) * dt_over_rhod_lz(ic)) * massflux_d(ic));
    } }
  } }
  if (l_fall_in) {
    throw std::runtime_error("precip_res_source: lines 108-112 not ported (not run in the BOMEX reference)");
  }
  { const int _e3 = n_cond_species;
  for (i_cond = 1; i_cond <= _e3; ++i_cond) {
    i_field = ((i_qc_first - 1) + i_cond);
    { const int _e4 = n_points;
    for (ic = 1; ic <= _e4; ++ic) {
      res_source_fields(ic, i_field) = (res_source_fields(ic, i_field) + dmass_cond(ic, i_cond));
    } }
    { const int _e5 = n_points;
    for (ic = 1; ic <= _e5; ++ic) {
      res_source_fields(ic, i_temperature) = (res_source_fields(ic, i_temperature) + ((dmass_cond(ic, i_cond) * src_air_fields(ic, i_temperature)) * cond_params(i_cond).pt->cp));
    } }
    { const int _e6 = i_wind_w;
    for (i_field = i_wind_u; i_field <= _e6; ++i_field) {
      { const int _e7 = n_points;
      for (ic = 1; ic <= _e7; ++ic) {
        res_source_fields(ic, i_field) = (res_source_fields(ic, i_field) + (dmass_cond(ic, i_cond) * src_air_fields(ic, i_field)));
      } }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
