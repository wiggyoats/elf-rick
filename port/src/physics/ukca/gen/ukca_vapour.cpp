// ukca_vapour (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_vapour.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/glomap_clim_option_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/ukca/gen/vectlib_mod.hpp"

namespace lfric::physics::uk {

// ukca_vapour (ukca_vapour.f90 lines 60-254)
void ukca_vapour(int nbox, double* t_p, double* pmid_p, double* s_p, double* rp_p, double* wts_p, double* rhosol_strat_p) {
  using ukca_config_constants_mod::rmol;
  using ukca_config_constants_mod::rho_so4;
  using glomap_clim_option_mod::l_glomap_clim_radaer;
  using ukca_constants::mmsul;
  using ukca_config_specification_mod::glomap_config;
  V1<double> t{t_p, 1};
  V1<double> pmid{pmid_p, 1};
  V1<double> s{s_p, 1};
  V1<double> rp{rp_p, 1};
  V1<double> wts{wts_p, 1};
  V1<double> rhosol_strat{rhosol_strat_p, 1};
  const int ndata = 12;
  A1<int> percent = mk1<int>(1, {40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95});
  A1<double> k_diff = mk1<double>(1, {0.80, 0.82, 0.84, 0.86, 0.87, 0.89, 0.92, 0.95, 0.98, 1.02, 1.06, 1.10});
  A1<double> data253 = mk1<double>(1, {1333.8, 1381.1, 1431.0, 1483.3, 1537.3, 1592.4, 1647.6, 1701.6, 1753.0, 1800.1, 1840.9, 1873.2});
  const double xsb_eps = 1.0e-6;
  const double p0 = 101325.0;
  const double ks1 = (-21.661);
  const double ks2 = 2724.2;
  const double ks3 = 51.81;
  const double ks4 = (-15732.0);
  const double ks5 = 47.004;
  const double ks6 = (-6969.0);
  const double ks7 = (-4.6183);
  const double surften = 0.0728;
  const double bminatm = 2.0e-8;
  const double bmaxatm = 2.0e-6;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_VAPOUR";
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] A1<double> bh2o(1, nbox);
  [[maybe_unused]] double patm = uninit_value<double>();
  [[maybe_unused]] A1<double> ws(1, nbox);
  [[maybe_unused]] double a = uninit_value<double>();
  [[maybe_unused]] double b = uninit_value<double>();
  [[maybe_unused]] A1<double> xsb(1, nbox);
  [[maybe_unused]] A1<double> msb(1, nbox);
  [[maybe_unused]] A1<double> pwlog(1, nbox);
  [[maybe_unused]] A1<double> tlog(1, nbox);
  [[maybe_unused]] A1<double> ust(1, nbox);
  [[maybe_unused]] A1<double> muh2so4(1, nbox);
  [[maybe_unused]] A1<double> ph2so4(1, nbox);
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] A1<int> round(1, nbox);
  [[maybe_unused]] A1<double> t_diff(1, nbox);
  [[maybe_unused]] double c = uninit_value<double>();
  [[maybe_unused]] double d = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  [[maybe_unused]] double term1 = uninit_value<double>();
  [[maybe_unused]] A1<double> kelvin(1, nbox);
  [[maybe_unused]] A1<double> kelvin_out(1, nbox);
  [[maybe_unused]] A1<double> tmp2(1, nbox);
  [[maybe_unused]] A1<double> tmp2_out(1, nbox);
  [[maybe_unused]] A1<double> wts_m40(1, nbox);
  [[maybe_unused]] A1<double> tmp4(1, nbox);
  { const int _e1 = nbox;
  for (jl = 1; jl <= _e1; ++jl) {
    patm = (pmid(jl) / p0);
    bh2o(jl) = ((1.609 * s(jl)) * patm);
    if ((bh2o(jl) < bminatm)) bh2o(jl) = bminatm;
    if ((bh2o(jl) > bmaxatm)) bh2o(jl) = bmaxatm;
    ust(jl) = (1 / t(jl));
  } }
  log_v(nbox, ptr(t), ptr(tlog));
  log_v(nbox, ptr(bh2o), ptr(pwlog));
  { const int _e2 = nbox;
  for (jl = 1; jl <= _e2; ++jl) {
    a = (ks1 + (ks2 * ust(jl)));
    b = (ks3 + (ks4 * ust(jl)));
    c = (((ks5 + (ks6 * ust(jl))) + (ks7 * tlog(jl))) - pwlog(jl));
    d = ((a * a) - ((4.0 * b) * c));
    if ((d < 0.0)) d = 0.0;
    xsb(jl) = ((((-a) - std::sqrt(d))) / ((2.0 * b)));
    if ((xsb(jl) < xsb_eps)) xsb(jl) = xsb_eps;
    msb(jl) = ((55.51 * xsb(jl)) / ((1.0 - xsb(jl))));
    ws(jl) = ((msb(jl) * 0.098076) / ((1.0 + (msb(jl) * 0.098076))));
    if ((glomap_config.l_fix_neg_pvol_wat || l_glomap_clim_radaer)) {
      wts(jl) = fmin2(99.0, fmax2(41.0, (ws(jl) * 100.0)));
    } else {
      wts(jl) = fmax2(41.0, (ws(jl) * 100.0));
    }
    wts_m40(jl) = (wts(jl) - 40.0);
  } }
  powr_v(nbox, ptr(wts_m40), (*cm_tmp(0.1)), ptr(tmp4));
  for (int _i3 = 1; _i3 <= nbox; ++_i3)
    tmp2(_i3) = (360.0 / t(_i3));
  log_v(nbox, ptr(tmp2), ptr(tmp2_out));
  term1 = ((2.0 * surften) * mmsul);
  for (int _i4 = 1; _i4 <= nbox; ++_i4)
    kelvin(_i4) = (term1 / ((((rho_so4 * rmol) * t(_i4)) * rp(_i4))));
  exp_v(nbox, ptr(kelvin), ptr(kelvin_out));
  { const int _e5 = nbox;
  for (jl = 1; jl <= _e5; ++jl) {
    muh2so4(jl) = (4.184 * ((((1.514e4 - (286.0 * wts_m40(jl))) + (1.080 * fipow(wts_m40(jl), 2))) - (3941.0 / tmp4(jl)))));
    ph2so4(jl) = ((-11.9521) + (10156.0 * ((((-((1.0 / t(jl)))) + ((1.0 / 360.0))) + ((0.38 / ((905.0 - 360.0))) * (((1.0 + tmp2_out(jl)) - ((360.0 / t(jl))))))))));
    ph2so4(jl) = std::exp((ph2so4(jl) - (muh2so4(jl) / ((8.314 * t(jl))))));
    rhosol_strat(jl) = 1300.0;
    round(jl) = ((fnint((wts(jl) / 5))) * 5);
    t_diff(jl) = (253.0 - t(jl));
    { const int _e6 = ndata;
    for (k = 1; k <= _e6; ++k) {
      if ((round(jl) == percent(k))) {
        rhosol_strat(jl) = (data253(k) + (k_diff(k) * t_diff(jl)));
      }
    } }
  } }
  return;
}

}  // namespace lfric::physics::uk
