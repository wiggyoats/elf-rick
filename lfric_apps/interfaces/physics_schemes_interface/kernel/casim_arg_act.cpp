// casim_arg_act_kernel_mod: the Abdul-Razzak and Ghan (2000) activation of the liquid cloud the fast physics has
// made, from the GLOMAP-mode aerosol (CASIM with full UKCA, casim_activation = 'arg').
#include <cfloat>
#include <cmath>

#include "interfaces/physics_schemes_interface/casim/casim_init.hpp"
#include "interfaces/physics_schemes_interface/casim/casim_ukca_aerosol.hpp"
#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "interfaces/physics_schemes_interface/ukca/um_ukca_init.hpp"
#include "support/farray.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"

namespace lfric::physics {

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  const auto& nml = ctx.config;
  timestep_mod::init(nml);
  planet_constants_mod::init(nml);
  mphys_inputs_mod::init(nml);
  casim::casim_init(nml);
  const int nlayers = r.i4s("nlayers_mr");
  const int ndf_wth = r.i4s("ndf_wtheta"), undf_wth = r.i4s("undf_wtheta");
  uk::um_ukca_init(nml, undf_wth / (nlayers + 1), nml.get_real("timestepping", "dt"));
  const int32_t* map_wth = r.i4("map_wtheta");
  const double* m_cl = r.r8("mr_data");
  const double* m_cl_pre_fast = r.r8("m_cl_pre_fast_data");
  const double* rho_in_wth = r.r8("rho_wth_data");
  const double* theta = r.r8("theta_data");
  const double* exner_in_wth = r.r8("exner_wth_data");
  const double* cf_liq = r.r8("cf_liq_data");
  const double* cf_liq_pre_fast = r.r8("cf_liq_pre_fast_data");
  const double* w_in_wth = r.r8("w_in_wth_data");
  const double* wvar = r.r8("wvar_data");
  double* nl_mphys = r.r8("nl_mphys_data");
  static const char* const names[21] = {
      "n_ait_sol_data", "ait_sol_su_data", "ait_sol_bc_data", "ait_sol_om_data", "n_acc_sol_data",
      "acc_sol_su_data", "acc_sol_bc_data", "acc_sol_om_data", "acc_sol_ss_data", "n_cor_sol_data",
      "cor_sol_su_data", "cor_sol_bc_data", "cor_sol_om_data", "cor_sol_ss_data", "n_ait_ins_data",
      "ait_ins_bc_data", "ait_ins_om_data", "n_acc_ins_data", "acc_ins_du_data", "n_cor_ins_data",
      "cor_ins_du_data"};
  const double* tr[21];
  for (int i = 0; i < 21; ++i) tr[i] = r.r8(names[i]);
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  const double wvarfac = mphys_inputs_mod::wvarfac;
  constexpr double min_velocity = 0.01, max_velocity = 4.00;  // ms-1
  const double eps = DBL_EPSILON;
  const int np = undf_wth / (nlayers + 1);
  for (int cell = 1; cell <= np; ++cell) {
    const int wb = map_wth[(cell - 1) * ndf_wth] - 1;  // 0-based index of level 0
    A2<double> tracer_ukca = casim::casim_ukca_tracer_column(nlayers, wb, tr);
    A1<double> cloud_mass_post_qtbal(1, nlayers), cloud_mass_pre_ap2(1, nlayers), rho_col(1, nlayers),
        t_col(1, nlayers), p_col(1, nlayers), cf_liquid(1, nlayers), cf_liquid_pre_ap2(1, nlayers),
        w_tke(1, nlayers), cloudnumber_col(1, nlayers);
    for (int k = 1; k <= nlayers; ++k) {
      const int j = wb + k;
      cloud_mass_post_qtbal(k) = m_cl[j];
      cloud_mass_pre_ap2(k) = m_cl_pre_fast[j];
      rho_col(k) = rho_in_wth[j];
      t_col(k) = exner_in_wth[j] * theta[j];
      p_col(k) = p_zero * frpow(exner_in_wth[j], 1.0 / kappa);
      cf_liquid(k) = cf_liq[j];
      cf_liquid_pre_ap2(k) = cf_liq_pre_fast[j];
      cloudnumber_col(k) = nl_mphys[j];
      if (wvar[j] > eps)
        w_tke(k) = w_in_wth[j] + wvarfac * std::sqrt(wvar[j]);
      else
        w_tke(k) = w_in_wth[j];
      w_tke(k) = fmin2(max_velocity, fmax2(min_velocity, w_tke(k)));
    }
    casim::activate_column_ukca(cloud_mass_post_qtbal, cloud_mass_pre_ap2, rho_col, t_col, p_col, cf_liquid,
                                cf_liquid_pre_ap2, w_tke, cloudnumber_col, tracer_ukca);
    for (int k = 1; k <= nlayers; ++k) nl_mphys[wb + k] = cloudnumber_col(k);
    nl_mphys[wb] = nl_mphys[wb + 1];
  }
}

}  // namespace

LFRIC_KCAP_KERNEL("casim_arg_act", run);

}  // namespace lfric::physics
