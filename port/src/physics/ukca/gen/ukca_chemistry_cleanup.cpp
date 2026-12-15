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
#include "physics/ukca/gen/ukca_conserve_mod.hpp"

namespace lfric::physics::uk {

// ukca_chemistry_cleanup (ukca_chemistry_cleanup.f90 lines 50-209)
void ukca_chemistry_cleanup(int row_length, int rows, int model_levels, int ntracers, double secs_per_step, double* pres_p, double* drain_p, double* crain_p, double* latitude_p, double* env_ozone3d_p, double* qcf_p, double* r_theta_levels_p, double* mass_p, double z_top_of_model, double* shno3_3d_p, double* nat_psc_p, double* tracer_p) {
  using ukca_config_specification_mod::ukca_config;
  using ukca_config_specification_mod::i_top_2levh2o;
  using ukca_config_specification_mod::i_top_1lev;
  using ukca_config_specification_mod::i_top_bc;
  using ukca_cspecies::n_h2o;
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
    ukca_conserve(row_length, rows, model_levels, ntracers, ptr(tracer), ptr(pres), ptr(drain), ptr(crain), after_chem);
  }
  if ((((ukca_config.l_ukca_strat || ukca_config.l_ukca_stratcfc) || ukca_config.l_ukca_strattrop) || ukca_config.l_ukca_cristrat)) {
    if (ukca_config.l_ukca_het_psc) {
      throw std::runtime_error("ukca_chemistry_cleanup: lines 139-145 not ported (not run in the BOMEX reference)");
    }
    if ((ukca_config.i_ukca_topboundary == i_top_2levh2o)) {
      { const int _e1 = rows;
      for (i = 1; i <= _e1; ++i) {
        { const int _e2 = row_length;
        for (j = 1; j <= _e2; ++j) {
          { const int _e3 = ntracers;
          for (k = 1; k <= _e3; ++k) {
            if ((k != n_h2o)) {
              tracer(j, i, model_levels, k) = tracer(j, i, (model_levels - 2), k);
              tracer(j, i, (model_levels - 1), k) = tracer(j, i, (model_levels - 2), k);
            }
          } }
        } }
      } }
    } else if ((ukca_config.i_ukca_topboundary == i_top_1lev)) {
      throw std::runtime_error("ukca_chemistry_cleanup: lines 165-171 not ported (not run in the BOMEX reference)");
    } else if ((ukca_config.i_ukca_topboundary >= i_top_bc)) {
      throw std::runtime_error("ukca_chemistry_cleanup: lines 176-189 not ported (not run in the BOMEX reference)");
    }
    if (ukca_config.l_ukca_het_psc) {
      for (int _i6 = 1; _i6 <= model_levels; ++_i6)
        for (int _i5 = 1; _i5 <= rows; ++_i5)
          for (int _i4 = 1; _i4 <= row_length; ++_i4)
            nat_psc(_i4, _i5, _i6) = shno3_3d(_i4, _i5, _i6);
    }
  } else if ((!ukca_config.l_ukca_offline)) {
    throw std::runtime_error("ukca_chemistry_cleanup: lines 201-203 not ported (not run in the BOMEX reference)");
  }
}

}  // namespace lfric::physics::uk
