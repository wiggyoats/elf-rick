// pft_sparm_jls_mod (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/pft_sparm_jls_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "jules/modules/jules_vegetation_mod.hpp"
#include "jules/modules/pftparm_mod.hpp"

namespace lfric::physics::uk {

// pft_sparm (pft_sparm_jls_mod.f90 lines 34-133)
void pft_sparm(int land_pts, int ipft, int surft_pts, int* surft_index_p, double* canht_p, double* lai_p, double* catch__p, double* z0_p) {
  using jules_vegetation_mod::l_spec_veg_z0;
  using pftparm::z0v;
  using pftparm::catch0;
  using pftparm::dcatch_dlai;
  V1<int> surft_index{surft_index_p, 1};
  V1<double> canht{canht_p, 1};
  V1<double> lai{lai_p, 1};
  V1<double> catch_{catch__p, 1};
  V1<double> z0{z0_p, 1};
  const double z0_soil = 3.0e-4;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "PFT_SPARM";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] A1<double> z0h(1, land_pts);
  [[maybe_unused]] A1<double> zdt(1, land_pts);
  [[maybe_unused]] A1<double> array_zero(1, land_pts);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (l_spec_veg_z0) {
    { const int _e1 = surft_pts;
    for (j = 1; j <= _e1; ++j) {
      l = surft_index(j);
      z0(l) = z0v[std::size_t((ipft) - 1)];
    } }
  } else {
    throw std::runtime_error("pft_sparm: lines 106-117 not ported (not run in the BOMEX reference)");
  }
  { const int _e2 = surft_pts;
  for (j = 1; j <= _e2; ++j) {
    l = surft_index(j);
    if ((z0(l) < z0_soil)) {
      z0(l) = z0_soil;
    }
    catch_(l) = (catch0[std::size_t((ipft) - 1)] + (dcatch_dlai[std::size_t((ipft) - 1)] * lai(l)));
  } }
  return;
}

}  // namespace lfric::physics::uk
