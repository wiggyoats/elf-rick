// nvg_sparm_jls_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/nvg_sparm_jls_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/jules/modules/jules_surface_types_mod.hpp"
#include "physics/jules/modules/nvegparm_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_urban_mod.hpp"
#include "physics/jules/modules/dust_parameters_mod.hpp"

namespace lfric::physics::uk {

// nvg_sparm (nvg_sparm_jls_mod.f90 lines 26-136)
void nvg_sparm(int land_pts, int* surft_pts_p, int* surft_index_p, double* z0m_soil_gb_p, double* ztm_gb_p, double* catch_t_p, double* z0_t_p) {
  using jules_surface_types_mod::npft;
  using jules_surface_types_mod::ntype;
  using jules_surface_types_mod::soil;
  using nvegparm::catch_nvg;
  using nvegparm::z0_nvg;
  using nvegparm::l_z0_nvg;
  using jules_surface_mod::l_vary_z0m_soil;
  using jules_urban_mod::l_moruses;
  using dust_parameters_mod::z0_soil;
  V1<int> surft_pts{surft_pts_p, 1};
  V2<int> surft_index{surft_index_p, 1, (land_pts), 1, (ntype)};
  V1<double> z0m_soil_gb{z0m_soil_gb_p, 1};
  V1<double> ztm_gb{ztm_gb_p, 1};
  V2<double> catch_t{catch_t_p, 1, (land_pts), 1, (ntype)};
  V2<double> z0_t{z0_t_p, 1, (land_pts), 1, (ntype)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "NVG_SPARM";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ntype;
  for (n = (npft + 1); n <= _e1; ++n) {
    { const int _e2 = surft_pts(n);
    for (j = 1; j <= _e2; ++j) {
      l = surft_index(j, n);
      catch_t(l, n) = catch_nvg[std::size_t(((n - npft)) - 1)];
    } }
  } }
  { const int _e3 = ntype;
  for (n = (npft + 1); n <= _e3; ++n) {
    if (l_z0_nvg[std::size_t(((n - npft)) - 1)]) {
      { const int _e4 = surft_pts(n);
      for (j = 1; j <= _e4; ++j) {
        l = surft_index(j, n);
        z0_t(l, n) = z0_nvg[std::size_t(((n - npft)) - 1)];
      } }
    }
  } }
  if (l_vary_z0m_soil) {
    n = soil;
    { const int _e5 = surft_pts(n);
    for (j = 1; j <= _e5; ++j) {
      l = surft_index(j, n);
      z0_t(l, n) = z0m_soil_gb(l);
    } }
  }
  if (l_moruses) {
    throw std::runtime_error("nvg_sparm: lines 116-121 not ported (not run in the BOMEX reference)");
  }
  z0_soil = z0_nvg[std::size_t(((soil - npft)) - 1)];
  return;
}

}  // namespace lfric::physics::uk
