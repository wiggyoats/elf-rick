// cor_engy_mod-6a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/cor_engy_mod-6a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/cv_dependent_switch_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"
#include "science/physics_schemes/um/modules/wtrac_conv_mod.hpp"

namespace lfric::physics {

// cor_engy_6a (cor_engy_mod-6a.f90 lines 49-608)
void cor_engy_6a(int npnts, int nconv, int nlev, int n_wtrac, int* index1_p, double timestep, double* p_layer_boundaries_p, double* exner_layer_centres_p, double* exner_rho_p, double* r_theta_p, double* r_rho_p, double* rho_dry_p, double* r2rho_p, double* rho_theta_p, double* rho_dry_theta_p, double* dr_across_rh_p, double* dubydt_p, double* dvbydt_p, double* dqclbydt_p, double* dqcfbydt_p, double* rain_p, double* snow_p, double* q_p, double* qcl_p, double* qcf_p, double* u_p, double* v_p, double* dthbydt_p, double* dqbydt_p, void* wtrac_e_p) {
  const auto& ra2 = planet_constants_mod::recip_a2;
  using planet_constants_mod::cp;
  using gen_phys_inputs_mod::l_mr_physics;
  using water_constants_mod::lc;
  using water_constants_mod::lf;
  using cv_param_mod::method_en_rho;
  using cv_param_mod::method_en_mx_rho;
  using cv_param_mod::method_en_qx_p;
  using cv_dependent_switch_mod::cor_method;
  using science_fixes_mod::l_improve_cv_cons;
  using wtrac_conv_mod::l_wtrac_conv;
  V1<int> index1{index1_p, 1};
  V2<double> p_layer_boundaries{p_layer_boundaries_p, 1, (npnts), 0};
  V2<double> exner_layer_centres{exner_layer_centres_p, 1, (npnts), 0};
  V2<double> exner_rho{exner_rho_p, 1, (npnts), 1};
  V2<double> r_theta{r_theta_p, 1, (npnts), 0};
  V2<double> r_rho{r_rho_p, 1, (npnts), 1};
  V2<double> rho_dry{rho_dry_p, 1, (npnts), 1};
  V2<double> r2rho{r2rho_p, 1, (npnts), 1};
  V2<double> rho_theta{rho_theta_p, 1, (npnts), 1};
  V2<double> rho_dry_theta{rho_dry_theta_p, 1, (npnts), 1};
  V2<double> dr_across_rh{dr_across_rh_p, 1, (npnts), 1};
  V2<double> dubydt{dubydt_p, 1, (npnts), 1};
  V2<double> dvbydt{dvbydt_p, 1, (npnts), 1};
  V2<double> dqclbydt{dqclbydt_p, 1, (npnts), 1};
  V2<double> dqcfbydt{dqcfbydt_p, 1, (npnts), 1};
  V1<double> rain{rain_p, 1};
  V1<double> snow{snow_p, 1};
  V2<double> q{q_p, 1, (npnts), 1};
  V2<double> qcl{qcl_p, 1, (npnts), 1};
  V2<double> qcf{qcf_p, 1, (npnts), 1};
  V2<double> u{u_p, 1, (npnts), 1};
  V2<double> v{v_p, 1, (npnts), 1};
  V2<double> dthbydt{dthbydt_p, 1, (npnts), 1};
  V2<double> dqbydt{dqbydt_p, 1, (npnts), 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "COR_ENGY_6A";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] double factor = uninit_value<double>();
  [[maybe_unused]] double sumdqxbydt = uninit_value<double>();
  [[maybe_unused]] A2<double> mv(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> mcl(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> mcf(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> mv_rho(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> mcl_rho(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> mcf_rho(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> dmvbydt(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> dmclbydt(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> dmvbydt_rho(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> dmclbydt_rho(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> dqbydt_rho(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> dqclbydt_rho(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> dqcfbydt_rho(1, nconv, 1, nlev);
  [[maybe_unused]] A2<double> dthbydt_rho(1, nconv, 1, nlev);
  [[maybe_unused]] A1<double> dekbydt(1, nconv);
  [[maybe_unused]] A1<double> deibydt(1, nconv);
  [[maybe_unused]] A1<double> dembydt(1, nconv);
  [[maybe_unused]] A1<double> flux_in(1, nconv);
  [[maybe_unused]] A1<double> debydt(1, nconv);
  [[maybe_unused]] A1<double> dtcwbydt(1, nconv);
  [[maybe_unused]] A1<double> dtcvbydt(1, nconv);
  [[maybe_unused]] A1<double> corr(1, nconv);
  [[maybe_unused]] A1<double> tcwcorr(1, nconv);
  [[maybe_unused]] double r2_rhod_dr = uninit_value<double>();
  [[maybe_unused]] double r2_rhow_dr = uninit_value<double>();
  [[maybe_unused]] double weight1 = uninit_value<double>();
  [[maybe_unused]] double weight2 = uninit_value<double>();
  [[maybe_unused]] double weight3 = uninit_value<double>();
  [[maybe_unused]] double ww1 = uninit_value<double>();
  [[maybe_unused]] double ww2 = uninit_value<double>();
  [[maybe_unused]] double deltap = uninit_value<double>();
  [[maybe_unused]] A1<double> dtscale(1, nconv);
  [[maybe_unused]] A1<double> dmvscale(1, nconv);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((cor_method == method_en_mx_rho)) {
    { const int _e1 = nconv;
    for (j = 1; j <= _e1; ++j) {
      i = index1(j);
      dqbydt_rho(j, 1) = dqbydt(i, 1);
      dqclbydt_rho(j, 1) = dqclbydt(i, 1);
      dqcfbydt_rho(j, 1) = dqcfbydt(i, 1);
    } }
    { const int _e2 = nlev;
    for (k = 2; k <= _e2; ++k) {
      { const int _e3 = nconv;
      for (j = 1; j <= _e3; ++j) {
        i = index1(j);
        weight1 = (r_theta(i, k) - r_rho(i, k));
        weight2 = (r_rho(i, k) - r_theta(i, (k - 1)));
        weight3 = (r_theta(i, k) - r_theta(i, (k - 1)));
        ww1 = (weight1 / weight3);
        ww2 = (weight2 / weight3);
        dqbydt_rho(j, k) = ((ww2 * dqbydt(i, k)) + (ww1 * dqbydt(i, (k - 1))));
        dqclbydt_rho(j, k) = ((ww2 * dqclbydt(i, k)) + (ww1 * dqclbydt(i, (k - 1))));
        dqcfbydt_rho(j, k) = ((ww2 * dqcfbydt(i, k)) + (ww1 * dqcfbydt(i, (k - 1))));
      } }
    } }
  }
  if (((cor_method == method_en_mx_rho) || (cor_method == method_en_qx_p))) {
    { const int _e4 = nconv;
    for (j = 1; j <= _e4; ++j) {
      dmvscale(j) = 0.0;
      dtcvbydt(j) = 0.0;
      dtcwbydt(j) = 0.0;
    } }
  }
  if ((cor_method == method_en_mx_rho)) {
    { const int _e5 = nlev;
    for (k = 1; k <= _e5; ++k) {
      { const int _e6 = nconv;
      for (j = 1; j <= _e6; ++j) {
        i = index1(j);
        r2_rhow_dr = (r2rho(i, k) * dr_across_rh(i, k));
        dtcvbydt(j) = (dtcvbydt(j) + ((ra2 * r2_rhow_dr) * dqbydt_rho(j, k)));
        dtcwbydt(j) = (dtcwbydt(j) + ((ra2 * r2_rhow_dr) * (((dqbydt_rho(j, k) + dqclbydt_rho(j, k)) + dqcfbydt_rho(j, k)))));
      } }
    } }
  } else if ((cor_method == method_en_qx_p)) {
    throw std::runtime_error("cor_engy_6a: lines 340-350 not ported (not run in the BOMEX reference)");
  }
  if (((cor_method == method_en_mx_rho) || (cor_method == method_en_qx_p))) {
    { const int _e7 = nconv;
    for (j = 1; j <= _e7; ++j) {
      i = index1(j);
      tcwcorr(j) = (((-rain(i)) - snow(i)) - dtcwbydt(j));
      if ((std::abs(dtcvbydt(j)) > (1.0e-6 * std::abs(tcwcorr(j))))) {
        dmvscale(j) = (1.0 + (tcwcorr(j) / dtcvbydt(j)));
      } else {
        dmvscale(j) = 1.0;
      }
      if (((dmvscale(j) > 1.25) || (dmvscale(j) < 0.75))) {
        dmvscale(j) = 1.0;
      }
    } }
    if (l_wtrac_conv) {
      throw std::runtime_error("cor_engy_6a: lines 381-382 not ported (not run in the BOMEX reference)");
    }
    { const int _e8 = nlev;
    for (k = 1; k <= _e8; ++k) {
      { const int _e9 = nconv;
      for (j = 1; j <= _e9; ++j) {
        i = index1(j);
        dqbydt(i, k) = (dqbydt(i, k) * dmvscale(j));
      } }
    } }
  }
  if (((cor_method == method_en_mx_rho) || (cor_method == method_en_rho))) {
    if ((l_mr_physics || l_improve_cv_cons)) {
      { const int _e10 = nlev;
      for (k = 1; k <= _e10; ++k) {
        { const int _e11 = nconv;
        for (j = 1; j <= _e11; ++j) {
          i = index1(j);
          factor = (rho_theta(i, k) / rho_dry_theta(i, k));
          mv(j, k) = (factor * q(i, k));
          mcl(j, k) = (factor * qcl(i, k));
          mcf(j, k) = (factor * qcf(i, k));
          dmvbydt(j, k) = (factor * dqbydt(i, k));
          dmclbydt(j, k) = (factor * dqclbydt(i, k));
        } }
      } }
    } else {
      throw std::runtime_error("cor_engy_6a: lines 433-445 not ported (not run in the BOMEX reference)");
    }
    { const int _e12 = nconv;
    for (j = 1; j <= _e12; ++j) {
      i = index1(j);
      mv_rho(j, 1) = mv(j, 1);
      mcl_rho(j, 1) = mcl(j, 1);
      mcf_rho(j, 1) = mcf(j, 1);
      dthbydt_rho(j, 1) = dthbydt(i, 1);
      dmvbydt_rho(j, 1) = dmvbydt(j, 1);
      dmclbydt_rho(j, 1) = dmclbydt(j, 1);
    } }
    { const int _e13 = nlev;
    for (k = 2; k <= _e13; ++k) {
      { const int _e14 = nconv;
      for (j = 1; j <= _e14; ++j) {
        i = index1(j);
        weight1 = (r_theta(i, k) - r_rho(i, k));
        weight2 = (r_rho(i, k) - r_theta(i, (k - 1)));
        weight3 = (r_theta(i, k) - r_theta(i, (k - 1)));
        ww1 = (weight1 / weight3);
        ww2 = (weight2 / weight3);
        mv_rho(j, k) = ((ww2 * mv(j, k)) + (ww1 * mv(j, (k - 1))));
        mcl_rho(j, k) = ((ww2 * mcl(j, k)) + (ww1 * mcl(j, (k - 1))));
        mcf_rho(j, k) = ((ww2 * mcf(j, k)) + (ww1 * mcf(j, (k - 1))));
        dthbydt_rho(j, k) = ((ww2 * dthbydt(i, k)) + (ww1 * dthbydt(i, (k - 1))));
        dmvbydt_rho(j, k) = ((ww2 * dmvbydt(j, k)) + (ww1 * dmvbydt(j, (k - 1))));
        dmclbydt_rho(j, k) = ((ww2 * dmclbydt(j, k)) + (ww1 * dmclbydt(j, (k - 1))));
      } }
    } }
  }
  { const int _e15 = nconv;
  for (j = 1; j <= _e15; ++j) {
    dtscale(j) = 0.0;
    dekbydt(j) = 0.0;
    deibydt(j) = 0.0;
    dembydt(j) = 0.0;
  } }
  if (((cor_method == method_en_mx_rho) || (cor_method == method_en_rho))) {
    if (l_improve_cv_cons) {
      { const int _e16 = nlev;
      for (k = 1; k <= _e16; ++k) {
        { const int _e17 = nconv;
        for (j = 1; j <= _e17; ++j) {
          i = index1(j);
          r2_rhod_dr = (((r_rho(i, k) * r_rho(i, k)) * rho_dry(i, k)) * dr_across_rh(i, k));
          dekbydt(j) = (dekbydt(j) + ((ra2 * r2_rhod_dr) * (((u(i, k) * dubydt(i, k)) + (v(i, k) * dvbydt(i, k))))));
          dembydt(j) = (dembydt(j) + ((ra2 * r2_rhod_dr) * (((((lc + lf)) * dmvbydt_rho(j, k)) + (lf * dmclbydt_rho(j, k))))));
          deibydt(j) = (deibydt(j) + ((((ra2 * r2_rhod_dr) * cp) * exner_rho(i, k)) * dthbydt_rho(j, k)));
        } }
      } }
    } else {
      throw std::runtime_error("cor_engy_6a: lines 523-547 not ported (not run in the BOMEX reference)");
    }
  } else if ((cor_method == method_en_qx_p)) {
    throw std::runtime_error("cor_engy_6a: lines 553-568 not ported (not run in the BOMEX reference)");
  }
  { const int _e18 = nconv;
  for (j = 1; j <= _e18; ++j) {
    i = index1(j);
    flux_in(j) = (-(lf * rain(i)));
    debydt(j) = ((dekbydt(j) + dembydt(j)) + deibydt(j));
    corr(j) = (flux_in(j) - debydt(j));
    if ((std::abs(deibydt(j)) > (1.0e-6 * std::abs(corr(j))))) {
      dtscale(j) = (1.0 + (corr(j) / deibydt(j)));
    } else {
      dtscale(j) = 1.0;
    }
    if (((dtscale(j) > 1.25) || (dtscale(j) < 0.75))) {
      dtscale(j) = 1.0;
    }
  } }
  { const int _e19 = nlev;
  for (k = 1; k <= _e19; ++k) {
    { const int _e20 = nconv;
    for (j = 1; j <= _e20; ++j) {
      i = index1(j);
      dthbydt(i, k) = (dthbydt(i, k) * dtscale(j));
    } }
  } }
  return;
}

}  // namespace lfric::physics
