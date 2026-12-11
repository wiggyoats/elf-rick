// ukca_chemistry_cleanup (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_chemistry_cleanup.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/modules/ukca_cspecies.hpp"

namespace lfric::physics::uk {

// ukca_chemistry_cleanup (ukca_chemistry_cleanup.f90 lines 50-209)
void ukca_chemistry_cleanup(int row_length, int rows, int model_levels, int ntracers, double secs_per_step, double* pres_p, double* drain_p, double* crain_p, double* latitude_p, double* env_ozone3d_p, double* qcf_p, double* r_theta_levels_p, double* mass_p, double z_top_of_model, double* shno3_3d_p, double* nat_psc_p, double* tracer_p) {
  using ukca_config_specification_mod::ukca_config;
  using ukca_cspecies::nn_cl;
  V3<double> pres{pres_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> drain{drain_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> crain{crain_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V2<double> latitude{latitude_p, 1, (row_length), 1, (rows)};
  V3<double> env_ozone3d{env_ozone3d_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> qcf{qcf_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> r_theta_levels{r_theta_levels_p, 1, (row_length), 1, (rows), 0, (model_levels) - (0) + 1};
  V3<double> mass{mass_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> shno3_3d{shno3_3d_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V3<double> nat_psc{nat_psc_p, 1, (row_length), 1, (rows), 1, (model_levels)};
  V4<double> tracer{tracer_p, 1, (row_length), 1, (rows), 1, (model_levels), 1, (ntracers)};
  const lg after_chem = false;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CHEMISTRY_CLEANUP";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  std::string cmessage;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (ukca_config.l_ukca_offline_be) return;
  if ((nn_cl > 0)) {
    throw std::runtime_error("ukca_chemistry_cleanup: lines 128-129 not ported (not run in the BOMEX reference)");
  }
  if ((((ukca_config.l_ukca_strat || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_cristrat)) {
    throw std::runtime_error("ukca_chemistry_cleanup: lines 135-195 not ported (not run in the BOMEX reference)");
  } else if ((!ukca_config.l_ukca_offline)) {
    throw std::runtime_error("ukca_chemistry_cleanup: lines 201-203 not ported (not run in the BOMEX reference)");
  }
}

}  // namespace lfric::physics::uk
