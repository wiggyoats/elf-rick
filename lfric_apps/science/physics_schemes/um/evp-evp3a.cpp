// evp-evp3a (UM convection), ported from the preprocessed Fortran; draft by f2c.py
#include "science/physics_schemes/um/evp-evp3a.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/fortran.hpp"
#include "support/farray.hpp"
#include "support/f2c_rt.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/cv_param_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"

namespace lfric::physics {

// evp (evp-evp3a.f90 lines 29-224)
void evp(int npnts, int iphase, lg* bevap_p, double area_fac, double* precip_p, double* tevp_p, double* cca_p, double* rho_p, double* delq_p, double* delpkm1_p, double* pkm1_p, double* evap_p, lg* full_evap_p) {
  using planet_constants_mod::g;
  using cv_param_mod::p_lq1;
  using cv_param_mod::p_lq2;
  using cv_param_mod::p_ice1;
  using cv_param_mod::rho_lqp2;
  using cv_param_mod::rho_lqa;
  using cv_param_mod::rho_lqb;
  using cv_param_mod::p_ice2;
  using cv_param_mod::rho_icp2;
  using cv_param_mod::rho_icea;
  using cv_param_mod::rho_iceb;
  using cv_param_mod::ice_a;
  using cv_param_mod::ice_b;
  using cv_param_mod::ice_c;
  using cv_param_mod::ice_d;
  using cv_param_mod::lq_a;
  using cv_param_mod::lq_b;
  using cv_param_mod::lq_c;
  using science_fixes_mod::l_fix_conv_precip_evap;
  V1<lg> bevap{bevap_p, 1};
  V1<double> precip{precip_p, 1};
  V1<double> tevp{tevp_p, 1};
  V1<double> cca{cca_p, 1};
  V1<double> rho{rho_p, 1};
  V1<double> delq{delq_p, 1};
  V1<double> delpkm1{delpkm1_p, 1};
  V1<double> pkm1{pkm1_p, 1};
  V1<double> evap{evap_p, 1};
  V1<lg> full_evap{full_evap_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "EVP";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] double econ = uninit_value<double>();
  [[maybe_unused]] double c1 = uninit_value<double>();
  [[maybe_unused]] double c2 = uninit_value<double>();
  [[maybe_unused]] double lrate = uninit_value<double>();
  [[maybe_unused]] double area = uninit_value<double>();
  [[maybe_unused]] double tl1 = uninit_value<double>();
  [[maybe_unused]] double ti1 = uninit_value<double>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  for (int _i1 = 1; _i1 <= npnts; ++_i1)
    full_evap(_i1) = false;
  tl1 = (0.5 * p_lq1);
  ti1 = (0.5 * p_ice1);
  if ((iphase == 1)) {
    { const int _e2 = npnts;
    for (i = 1; i <= _e2; ++i) {
      if (bevap(i)) {
        if ((precip(i) > 0.0)) {
          econ = (((((((lq_a * tevp(i)) + lq_b)) * tevp(i)) + lq_c)) * ((100000.0 / pkm1(i))));
          area = (area_fac * cca(i));
          lrate = (precip(i) / area);
          if (l_fix_conv_precip_evap) {
            c1 = (rho_lqa * frpow((((lrate * lrate) * rho(i))), tl1));
            c2 = ((rho_lqb * (frpow(lrate, p_lq2))) * (frpow(rho(i), rho_lqp2)));
            evap(i) = ((((econ * ((c1 + c2))) * delq(i)) * delpkm1(i)) / g);
            if ((evap(i) >= lrate)) {
              evap(i) = lrate;
              full_evap(i) = true;
            }
          } else {
            c1 = (((rho_lqa * area)) * frpow((((lrate * lrate) * rho(i))), tl1));
            c2 = ((((rho_lqb * area)) * (frpow(lrate, p_lq2))) * (frpow(rho(i), rho_lqp2)));
            evap(i) = fmin2(((((econ * (c1 + c2)) * delq(i)) * delpkm1(i)) / g), lrate);
            if ((evap(i) == lrate)) full_evap(i) = true;
          }
        } else {
          evap(i) = 0.0;
        }
      }
    } }
  } else if ((iphase == 2)) {
    { const int _e3 = npnts;
    for (i = 1; i <= _e3; ++i) {
      if (bevap(i)) {
        if ((precip(i) > 0.0)) {
          if ((tevp(i) <= 243.58)) {
            econ = ((ice_d * ((100000.0 / pkm1(i)))));
          } else {
            econ = (((((((ice_a * tevp(i)) + ice_b)) * tevp(i)) + ice_c)) * ((100000.0 / pkm1(i))));
          }
          area = (area_fac * cca(i));
          lrate = (precip(i) / area);
          if (l_fix_conv_precip_evap) {
            c1 = (rho_icea * frpow((((lrate * lrate) * rho(i))), ti1));
            c2 = ((rho_iceb * (frpow(lrate, p_ice2))) * (frpow(rho(i), rho_icp2)));
            evap(i) = ((((econ * ((c1 + c2))) * delq(i)) * delpkm1(i)) / g);
            if ((evap(i) >= lrate)) {
              evap(i) = lrate;
              full_evap(i) = true;
            } else if ((evap(i) < 0.0)) {
              evap(i) = 0.0;
            }
          } else {
            c1 = (((rho_icea * area)) * frpow((((lrate * lrate) * rho(i))), ti1));
            c2 = ((((rho_iceb * area)) * (frpow(lrate, p_ice2))) * (frpow(rho(i), rho_icp2)));
            evap(i) = fmax2(0.0, fmin2(((((econ * (c1 + c2)) * delq(i)) * delpkm1(i)) / g), lrate));
            if ((evap(i) == lrate)) full_evap(i) = true;
          }
        } else {
          evap(i) = 0.0;
        }
      }
    } }
  }
  return;
}

}  // namespace lfric::physics
