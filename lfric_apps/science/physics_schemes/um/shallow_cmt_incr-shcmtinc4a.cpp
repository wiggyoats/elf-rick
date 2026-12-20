// shallow_cmt_incr-shcmtinc4a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/shallow_cmt_incr-shcmtinc4a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

// shallow_cmt_incr (shallow_cmt_incr-shcmtinc4a.f90 lines 28-123)
void shallow_cmt_incr(int np_field, int npnts, int n_cumulus, int nlevs, int nterm, int* cu_ind_p, int* cu_full_p, int* nlcl_p, int* ntop_p, double* uw_p, double* vw_p, double* phalf_p, double* rho_p, double* zlcl_p, double* dubydt_p, double* dvbydt_p) {
  using planet_constants_mod::g;
  V1<int> cu_ind{cu_ind_p, 1};
  V1<int> cu_full{cu_full_p, 1};
  V1<int> nlcl{nlcl_p, 1};
  V1<int> ntop{ntop_p, 1};
  V2<double> uw{uw_p, 1, (nlevs), 1};
  V2<double> vw{vw_p, 1, (nlevs), 1};
  V2<double> phalf{phalf_p, 1, (nlevs), 1};
  V2<double> rho{rho_p, 1, (nlevs), 1};
  V1<double> zlcl{zlcl_p, 1};
  V2<double> dubydt{dubydt_p, 1, (np_field), 1};
  V2<double> dvbydt{dvbydt_p, 1, (np_field), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "SHALLOW_CMT_INCR";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int m = uninit_value<int>();
  [[maybe_unused]] double dudt_bl = uninit_value<double>();
  [[maybe_unused]] double dvdt_bl = uninit_value<double>();
  [[maybe_unused]] double rhodz = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = nterm;
  for (i = 1; i <= _e1; ++i) {
    j = cu_ind(i);
    m = cu_full(i);
    dudt_bl = (-(uw(nlcl(j), j) / zlcl(m)));
    dvdt_bl = (-(vw(nlcl(j), j) / zlcl(m)));
    { const int _e2 = (nlcl(j) - 1);
    for (k = 1; k <= _e2; ++k) {
      dubydt(m, k) = (dudt_bl / rho(k, j));
      dvbydt(m, k) = (dvdt_bl / rho(k, j));
    } }
    { const int _e3 = ntop(j);
    for (k = nlcl(j); k <= _e3; ++k) {
      rhodz = (-(((phalf((k + 1), j) - phalf(k, j))) / g));
      dubydt(m, k) = (-(((uw((k + 1), j) - uw(k, j))) / rhodz));
      dvbydt(m, k) = (-(((vw((k + 1), j) - vw(k, j))) / rhodz));
    } }
  } }
  return;
}

}  // namespace lfric::physics
