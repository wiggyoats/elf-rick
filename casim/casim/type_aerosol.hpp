// Mirror of type_aerosol (CASIM): the aerosol derived types. The pointer array components are 1-based
// Column objects (casim_common.hpp): x.N(imode).
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

struct aerosol_type {
  int nmodes = 0;
  Column nd, rd, sigma, vanthoff, massmole, density, epsv, beta;
};
struct aerosol_phys {
  int nmodes = 0;
  Column N, M, rd, sigma, rpart;  // N, M are the Fortran's N, M (case-insensitive: n, m)
};
struct aerosol_chem {
  int nmodes = 0;
  Column vanthoff, massmole, density, epsv, beta, bk;
};
struct aerosol_active {
  double rcrit = 999.0, mact = 0.0, nact = 0.0, mact_mean = 0.0, rd = 0.0, sigma = 0.0;
  double rcrit1 = 999.0, mact1 = 0.0, nact1 = 0.0, nratio1 = 0.0, mact1_mean = 0.0;
  double rcrit2 = 999.0, mact2 = 0.0, nact2 = 0.0, nratio2 = 0.0, mact2_mean = 0.0;
  double rcrit3 = 999.0, mact3 = 0.0, nact3 = 0.0, nratio3 = 0.0, mact3_mean = 0.0;
};

}  // namespace lfric::physics::casim
