// sparm_jls_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/sparm_jls_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"
#include "jules/modules/jules_vegetation_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/modules/jules_snow_mod.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/gen/pft_sparm_jls_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/gen/nvg_sparm_jls_mod.hpp"

namespace lfric::physics::uk {

// sparm (sparm_jls_mod.f90 lines 35-287)
void sparm(int land_pts, int nsurft, int* surft_pts_p, int* surft_index_p, double* frac_surft_p, double* canht_pft_p, double* lai_pft_p, double* z0m_soil_gb_p, double* catch_snow_surft_p, double* catch_surft_p, double* z0_surft_p, double* z0h_bare_surft_p, double* ztm_gb_p) {
  using jules_surface_types_mod::npft;
  using jules_surface_types_mod::ntype;
  using jules_vegetation_mod::can_model;
  using jules_surface_mod::l_aggregate;
  using jules_snow_mod::cansnowtile;
  using jules_snow_mod::snowloadlai;
  using stochastic_physics_run_mod::l_rp2;
  using stochastic_physics_run_mod::i_rp_scheme;
  using stochastic_physics_run_mod::i_rp2b;
  V1<int> surft_pts{surft_pts_p, 1};
  V2<int> surft_index{surft_index_p, 1, (land_pts), 1, (ntype)};
  V2<double> frac_surft{frac_surft_p, 1, (land_pts), 1, (ntype)};
  V2<double> canht_pft{canht_pft_p, 1, (land_pts), 1, (npft)};
  V2<double> lai_pft{lai_pft_p, 1, (land_pts), 1, (npft)};
  V1<double> z0m_soil_gb{z0m_soil_gb_p, 1};
  V2<double> catch_snow_surft{catch_snow_surft_p, 1, (land_pts), 1, (nsurft)};
  V2<double> catch_surft{catch_surft_p, 1, (land_pts), 1, (nsurft)};
  V2<double> z0_surft{z0_surft_p, 1, (land_pts), 1, (nsurft)};
  V2<double> z0h_bare_surft{z0h_bare_surft_p, 1, (land_pts), 1, (nsurft)};
  V1<double> ztm_gb{ztm_gb_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SPARM";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] A1<int> tile_pts(1, ntype);
  [[maybe_unused]] A2<int> tile_index(1, land_pts, 1, ntype);
  [[maybe_unused]] A1<double> catch_(1, land_pts);
  [[maybe_unused]] A2<double> catch_t(1, land_pts, 1, ntype);
  [[maybe_unused]] A1<double> fz0(1, land_pts);
  [[maybe_unused]] A1<double> fz0h(1, land_pts);
  [[maybe_unused]] A1<double> z0(1, land_pts);
  [[maybe_unused]] A1<double> z0h(1, land_pts);
  [[maybe_unused]] A2<double> z0_t(1, land_pts, 1, ntype);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((l_rp2 && (i_rp_scheme == i_rp2b))) {
    throw std::runtime_error("sparm: lines 142-145 not ported (not run in the BOMEX reference)");
  }
  if ((!l_aggregate)) {
    { const int _e1 = npft;
    for (n = 1; n <= _e1; ++n) {
      pft_sparm(land_pts, n, surft_pts(n), &surft_index(1, n), &canht_pft(1, n), &lai_pft(1, n), &catch_surft(1, n), &z0_surft(1, n));
    } }
    if ((can_model == 4)) {
      { const int _e2 = npft;
      for (n = 1; n <= _e2; ++n) {
        if (cansnowtile[std::size_t((n) - 1)]) {
          { const int _e3 = surft_pts(n);
          for (j = 1; j <= _e3; ++j) {
            l = surft_index(j, n);
            catch_snow_surft(l, n) = (snowloadlai * lai_pft(l, n));
          } }
        }
      } }
    }
    nvg_sparm(land_pts, ptr(surft_pts), ptr(surft_index), ptr(z0m_soil_gb), ptr(ztm_gb), ptr(catch_surft), ptr(z0_surft));
  } else {
    throw std::runtime_error("sparm: lines 183-244 not ported (not run in the BOMEX reference)");
  }
  if ((l_rp2 && (i_rp_scheme == i_rp2b))) {
    throw std::runtime_error("sparm: lines 250-282 not ported (not run in the BOMEX reference)");
  }
  return;
}

}  // namespace lfric::physics::uk
