// ukca_trop_hetchem (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_trop_hetchem.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_mode_setup.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"

namespace lfric::physics::uk {

// ukca_trop_hetchem (ukca_trop_hetchem.f90 lines 90-378)
void ukca_trop_hetchem(int nbox, int nhet, double* temp_p, double* rh_p, double* aird_p, double* pvol_p, double* wetdp_p, double* sarea_p, double* het_rates_p) {
  using ukca_mode_setup::nmodes;
  using ukca_config_specification_mod::glomap_variables;
  V1<double> temp{temp_p, 1};
  V1<double> rh{rh_p, 1};
  V1<double> aird{aird_p, 1};
  V3<double> pvol{pvol_p, 1, (nbox), 1, (nmodes), 1, (glomap_variables.ncp)};
  V2<double> wetdp{wetdp_p, 1, (nbox), 1, (nmodes)};
  V2<double> sarea{sarea_p, 1, (nbox), 1, (nmodes)};
  V2<double> het_rates{het_rates_p, 1, (nbox), 1, (nhet)};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_TROP_HETCHEM";
  [[maybe_unused]] V2<lg> component;
  [[maybe_unused]] V1<lg> mode;
  [[maybe_unused]] int* ncp = nullptr;
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int imode = uninit_value<int>();
  [[maybe_unused]] int icp = uninit_value<int>();
  [[maybe_unused]] A1<double> molec_weight(1, nhet);
  [[maybe_unused]] A3<double> sticking_cf(1, nbox, 1, nhet, 1, glomap_variables.ncp);
  [[maybe_unused]] A2<double> total_vol(1, nbox, 1, nmodes);
  [[maybe_unused]] A3<double> frac_vol(1, nbox, 1, nmodes, 1, glomap_variables.ncp);
  [[maybe_unused]] A3<double> mode_gamma(1, nbox, 1, nhet, 1, nmodes);
  [[maybe_unused]] A3<double> mode_rate(1, nbox, 1, nhet, 1, nmodes);
  [[maybe_unused]] A1<double> total_sa(1, nbox);
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  throw std::runtime_error("ukca_trop_hetchem: lines 145-376 not ported (not run in the BOMEX reference)");
}

}  // namespace lfric::physics::uk
