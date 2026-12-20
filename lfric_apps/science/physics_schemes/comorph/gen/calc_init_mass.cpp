// calc_init_mass (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/calc_init_mass.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/comorph/modules/comorph_constants_mod.hpp"
#include "science/physics_schemes/comorph/modules/sublevs_mod.hpp"
#include "science/physics_schemes/comorph/modules/subregion_mod.hpp"

namespace lfric::physics::cm {

// calc_init_mass (calc_init_mass.f90 lines 29-214)
void calc_init_mass(int n_points, int nc, int* index_ic_p, int n_conv_types, int i_region, int* i_next_p, int* i_sat_p, float* sublevs_p, float* layer_mass_k_p, float* next_height_p, float* virt_temp_next_cmpr_p, float* frac_r_t_p, float* init_mass_t_p, float* nsq_p) {
  using comorph_constants_mod::min_delta;
  using comorph_constants_mod::zero;
  using comorph_constants_mod::one;
  using comorph_constants_mod::gravity;
  using comorph_constants_mod::par_gen_mass_fac;
  using sublevs_mod::max_sublevs;
  using sublevs_mod::n_sublev_vars;
  using sublevs_mod::i_prev;
  using sublevs_mod::j_height;
  using sublevs_mod::j_mean_buoy;
  using subregion_mod::n_regions;
  V1<int> index_ic{index_ic_p, 1};
  V1<int> i_next{i_next_p, 1};
  V1<int> i_sat{i_sat_p, 1};
  V3<float> sublevs{sublevs_p, 1, (nc), 1, (n_sublev_vars), 1, (max_sublevs)};
  V1<float> layer_mass_k{layer_mass_k_p, 1};
  V1<float> next_height{next_height_p, 1};
  V1<float> virt_temp_next_cmpr{virt_temp_next_cmpr_p, 1};
  V3<float> frac_r_t{frac_r_t_p, 1, (n_points), 1, (n_regions), 1, (n_conv_types)};
  V2<float> init_mass_t{init_mass_t_p, 1, (n_points), 1, (n_conv_types)};
  V1<float> nsq{nsq_p, 1};
  const float min_precision = (100.0f * min_delta);
  const std::string routinename = "CALC_INIT_MASS";
  [[maybe_unused]] float nsq_next = uninit_value<float>();
  [[maybe_unused]] float ramp = uninit_value<float>();
  [[maybe_unused]] A1<int> i_lev(1, nc);
  [[maybe_unused]] int ic = uninit_value<int>();
  [[maybe_unused]] int ic2 = uninit_value<int>();
  [[maybe_unused]] int i_type = uninit_value<int>();
  { const int _e1 = nc;
  for (ic2 = 1; ic2 <= _e1; ++ic2) {
    i_lev(ic2) = i_prev;
    if ((std::abs((sublevs(ic2, j_height, (i_prev + 1)) - sublevs(ic2, j_height, i_prev))) < (min_precision * sublevs(ic2, j_height, i_prev)))) {
      i_lev(ic2) = (i_lev(ic2) + 1);
      if ((i_lev(ic2) >= i_next(ic2))) {
        throw std::runtime_error("calc_init_mass: lines 131-138 not ported (not run in the BOMEX reference)");
      }
    }
  } }
  { const int _e2 = nc;
  for (ic2 = 1; ic2 <= _e2; ++ic2) {
    nsq(ic2) = (-((((gravity / virt_temp_next_cmpr(ic2))) * ((sublevs(ic2, j_mean_buoy, (i_lev(ic2) + 1)) - sublevs(ic2, j_mean_buoy, i_lev(ic2))))) / ((sublevs(ic2, j_height, (i_lev(ic2) + 1)) - sublevs(ic2, j_height, i_lev(ic2))))));
  } }
  { const int _e3 = n_conv_types;
  for (i_type = 1; i_type <= _e3; ++i_type) {
    { const int _e4 = nc;
    for (ic2 = 1; ic2 <= _e4; ++ic2) {
      ic = index_ic(ic2);
      init_mass_t(ic2, i_type) = (((par_gen_mass_fac * layer_mass_k(ic)) * frac_r_t(ic, i_region, i_type)) * std::sqrt(fmax2((-nsq(ic2)), zero)));
      if (((i_sat(ic2) == (i_next(ic2) - 1)) && (init_mass_t(ic2, i_type) > zero))) {
        if ((std::abs((sublevs(ic2, j_height, i_next(ic2)) - sublevs(ic2, j_height, i_sat(ic2)))) > (min_precision * sublevs(ic2, j_height, i_sat(ic2))))) {
          nsq_next = (-((((gravity / virt_temp_next_cmpr(ic2))) * ((sublevs(ic2, j_mean_buoy, i_next(ic2)) - sublevs(ic2, j_mean_buoy, i_sat(ic2))))) / ((sublevs(ic2, j_height, i_next(ic2)) - sublevs(ic2, j_height, i_sat(ic2))))));
          if ((nsq_next > zero)) {
            ramp = (((sublevs(ic2, j_height, i_sat(ic2)) - next_height(ic))) / ((sublevs(ic2, j_height, i_next(ic2)) - next_height(ic))));
            ramp = fmax2(fmin2(ramp, one), zero);
            init_mass_t(ic2, i_type) = (init_mass_t(ic2, i_type) * ramp);
          }
        }
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::cm
