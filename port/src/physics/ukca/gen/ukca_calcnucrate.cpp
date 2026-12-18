// ukca_calcnucrate (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_calcnucrate.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/ukca_config_constants_mod.hpp"
#include "physics/ukca/modules/ukca_constants.hpp"
#include "physics/ukca/gen/ukca_binapara_mod.hpp"

namespace lfric::physics::uk {

// ukca_calcnucrate (ukca_calcnucrate.f90 lines 63-443)
void ukca_calcnucrate(int nbox, double dtz, double* t_p, double* s_p, double* rh_p, double* aird_p, double* h2so4_p, double* delh2so4_nucl_p, double* sec_org_p, int bln_on, int ibln, int i_nuc_method, double* height_p, double* htpblg_p, double* s_cond_s_p) {
  using ukca_config_constants_mod::boltzmann;
  using ukca_constants::nmol;
  using ukca_constants::conc_eps;
  V1<double> t{t_p, 1};
  V1<double> s{s_p, 1};
  V1<double> rh{rh_p, 1};
  V1<double> aird{aird_p, 1};
  V1<double> h2so4{h2so4_p, 1};
  V1<double> delh2so4_nucl{delh2so4_nucl_p, 1};
  V1<double> sec_org{sec_org_p, 1};
  V1<double> height{height_p, 1};
  V1<double> htpblg{htpblg_p, 1};
  V1<double> s_cond_s{s_cond_s_p, 1};
  const int i_bhn_method_kulmala = 1;
  const int i_bhn_method_vekhamaki = 2;
  const double zmaxbln = 6000.0;
  const double afac_pna = 5.0e-13;
  const double afac_act = 5.0e-7;
  const double afac_kin = 4.0e-13;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_CALCNUCRATE";
  std::string cmessage;
  [[maybe_unused]] int i_bhn_method = uninit_value<int>();
  [[maybe_unused]] int errcode = uninit_value<int>();
  [[maybe_unused]] int jl = uninit_value<int>();
  [[maybe_unused]] A1<double> jrate(1, nbox);
  [[maybe_unused]] A1<double> cort(1, nbox);
  [[maybe_unused]] A1<double> corrh(1, nbox);
  [[maybe_unused]] double h2so4old2 = uninit_value<double>();
  [[maybe_unused]] double acons = uninit_value<double>();
  [[maybe_unused]] double bcons = uninit_value<double>();
  [[maybe_unused]] double delta = uninit_value<double>();
  [[maybe_unused]] double a2 = uninit_value<double>();
  [[maybe_unused]] double b2 = uninit_value<double>();
  [[maybe_unused]] double c2 = uninit_value<double>();
  [[maybe_unused]] double d2 = uninit_value<double>();
  [[maybe_unused]] double e2 = uninit_value<double>();
  [[maybe_unused]] double ncrit = uninit_value<double>();
  [[maybe_unused]] double nsulf = uninit_value<double>();
  [[maybe_unused]] double pp = uninit_value<double>();
  [[maybe_unused]] double svp = uninit_value<double>();
  [[maybe_unused]] double nwp = uninit_value<double>();
  [[maybe_unused]] double xal = uninit_value<double>();
  [[maybe_unused]] double rac = uninit_value<double>();
  [[maybe_unused]] double theta = uninit_value<double>();
  [[maybe_unused]] double jkul = uninit_value<double>();
  [[maybe_unused]] double jbln = uninit_value<double>();
  [[maybe_unused]] double japp_bln = uninit_value<double>();
  [[maybe_unused]] double dpbln = uninit_value<double>();
  [[maybe_unused]] lg l1 = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] lg l2 = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] A1<double> jveh(1, nbox);
  [[maybe_unused]] A1<double> rc(1, nbox);
  [[maybe_unused]] A1<double> japp(1, nbox);
  [[maybe_unused]] A1<double> zbl(1, nbox);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  i_bhn_method = i_bhn_method_vekhamaki;
  { const int _e1 = nbox;
  for (jl = 1; jl <= _e1; ++jl) {
    zbl(jl) = fmin2(htpblg(jl), zmaxbln);
  } }
  if ((((ibln >= 1)) && ((ibln <= 3)))) dpbln = 1.5;
  for (int _i2 = 1; _i2 <= nbox; ++_i2)
    corrh(_i2) = rh(_i2);
  for (int _i3 = 1; _i3 <= nbox; ++_i3)
    cort(_i3) = t(_i3);
  for (int _i4 = 1; _i4 <= nbox; ++_i4) {
    const bool _m5 = (corrh(_i4) < 0.1);
    if (_m5) corrh(_i4) = 0.1;
  }
  for (int _i6 = 1; _i6 <= nbox; ++_i6) {
    const bool _m7 = (corrh(_i6) > 0.9);
    if (_m7) corrh(_i6) = 0.9;
  }
  for (int _i8 = 1; _i8 <= nbox; ++_i8) {
    const bool _m9 = (cort(_i8) < 233.0);
    if (_m9) cort(_i8) = 233.0;
  }
  for (int _i10 = 1; _i10 <= nbox; ++_i10) {
    const bool _m11 = (cort(_i10) > 298.0);
    if (_m11) cort(_i10) = 298.0;
  }
  for (int _i12 = 1; _i12 <= nbox; ++_i12)
    jrate(_i12) = 0.0;
  for (int _i13 = 1; _i13 <= nbox; ++_i13)
    delh2so4_nucl(_i13) = 0.0;
  if (((((i_nuc_method < 2) || (i_nuc_method > 3))) || (((ibln < 1) || (ibln > 3))))) {
    throw std::runtime_error("ukca_calcnucrate: lines 293-295 not ported (not run in the BOMEX reference)");
  }
  if ((((i_nuc_method == 2)) || ((i_nuc_method == 3)))) {
    if ((i_bhn_method == i_bhn_method_vekhamaki)) {
      ukca_binapara(nbox, ptr(t), ptr(rh), ptr(h2so4), ptr(jveh), ptr(rc));
    }
    l2 = (((i_nuc_method == 3) && (ibln == 3)));
    { const int _e14 = nbox;
    for (jl = 1; jl <= _e14; ++jl) {
      l1 = (((i_nuc_method == 2) && (((height(jl) > zbl(jl)) || (bln_on == 0)))));
      if ((l1 || l2)) {
        if ((i_bhn_method == i_bhn_method_kulmala)) {
          if ((h2so4(jl) > conc_eps)) {
            delta = (1.0 + (((cort(jl) - 273.15)) / 273.15));
            a2 = ((25.1289 - ((4890.8 / cort(jl)))) - ((2.2479 * delta) * corrh(jl)));
            b2 = (((7643.4 / cort(jl))) - ((1.9712 * delta) / corrh(jl)));
            c2 = (-(1743.3 / cort(jl)));
            ncrit = std::exp(((((-14.5125) + (0.1335 * cort(jl))) - (10.5462 * corrh(jl))) + ((1958.4 * corrh(jl)) / cort(jl))));
            nsulf = std::log((h2so4(jl) / ncrit));
            svp = std::exp((27.78492066 - (10156.0 / t(jl))));
            nwp = ((aird(jl) * 1.609) * s(jl));
            pp = (((h2so4(jl) * 1.0e6) * boltzmann) * t(jl));
            rac = (pp / svp);
            if ((nwp > 0.0)) {
              d2 = (((1.2233 - (((0.0154 * rac) / ((rac + corrh(jl)))))) - (0.0415 * std::log(nwp))) + (0.0016 * cort(jl)));
            } else {
              d2 = ((1.2233 - (((0.0154 * rac) / ((rac + corrh(jl)))))) + (0.0016 * cort(jl)));
            }
            e2 = 0.0102;
            xal = (d2 + (e2 * std::log(h2so4(jl))));
            theta = (((a2 * nsulf) + (b2 * xal)) + c2);
            jkul = std::exp(theta);
            if ((jkul > 1.0e-3)) {
              acons = ((std::exp(((b2 * d2) + c2))) * frpow(((1.0 / ncrit)), a2));
              bcons = (a2 + (b2 * e2));
              h2so4old2 = h2so4(jl);
              h2so4(jl) = frpow(((frpow(h2so4(jl), ((1.0 - bcons))) + (((((bcons - 1.0)) * nmol) * acons) * dtz))), (((1.0 / ((1.0 - bcons))))));
              if ((h2so4(jl) > h2so4old2)) h2so4(jl) = h2so4old2;
              if ((h2so4(jl) < 0.0)) h2so4(jl) = 0.0;
              delh2so4_nucl(jl) = ((delh2so4_nucl(jl) + h2so4old2) - h2so4(jl));
              jrate(jl) = (jrate(jl) + ((nmol * acons) * frpow(h2so4old2, bcons)));
            }
          }
        } else if ((i_bhn_method == i_bhn_method_vekhamaki)) {
          if ((((((h2so4(jl) > conc_eps)) && ((jveh(jl) > 0.0))) && ((s_cond_s(jl) > 0.0))) && ((rc(jl) > 0.0)))) {
            // hand: Vehkamaki apparent nucleation rate (japp), then the sulfuric acid it removes
            japp(jl) = (jveh(jl) * std::exp((((0.23 * (((1.0 / 3.0) - (1.0 / ((2 * rc(jl))))))) * s_cond_s(jl)) / (((1.0e6 * h2so4(jl)) * 1.0e-13)))));
            if ((japp(jl) > 1.0e-3)) {
              jrate(jl) = (jrate(jl) + japp(jl));
              h2so4old2 = h2so4(jl);
              h2so4(jl) = (h2so4(jl) - ((jrate(jl) * nmol) * dtz));
              if ((h2so4(jl) > h2so4old2)) h2so4(jl) = h2so4old2;
              if ((h2so4(jl) < 0.0)) h2so4(jl) = 0.0;
              delh2so4_nucl(jl) = ((delh2so4_nucl(jl) + h2so4old2) - h2so4(jl));
            }
          }
        } else {
          cmessage = " I_BHN_METHOD is incorrect";
          errcode = 1;
          throw std::runtime_error("ukca_calcnucrate: error exit (ereport)");
        }
      }
      if ((!l1)) {
        // hand: boundary-layer nucleation
        if ((h2so4(jl) > conc_eps)) {
          if ((ibln == 1)) {
            jbln = (afac_act * h2so4(jl));
          } else if ((ibln == 2)) {
            jbln = ((afac_kin * h2so4(jl)) * h2so4(jl));
          } else if ((ibln == 3)) {
            jbln = ((afac_pna * h2so4(jl)) * sec_org(jl));
          } else {
            cmessage = " Value of IBLN outside range";
            errcode = 1;
            throw std::runtime_error("ukca_calcnucrate: error exit (ereport)");
          }
          japp_bln = (jbln * std::exp((((0.23 * (((1.0 / 3.0) - (1.0 / dpbln)))) * s_cond_s(jl)) / (((1.0e6 * h2so4(jl)) * 1.0e-13)))));
          if ((japp_bln > 1.0e-3)) {
            jrate(jl) = (jrate(jl) + japp_bln);
            h2so4old2 = h2so4(jl);
            h2so4(jl) = (h2so4(jl) - ((japp_bln * nmol) * dtz));
            if ((h2so4(jl) > h2so4old2)) h2so4(jl) = h2so4old2;
            if ((h2so4(jl) < 0.0)) h2so4(jl) = 0.0;
            delh2so4_nucl(jl) = ((delh2so4_nucl(jl) + h2so4old2) - h2so4(jl));
          }
        }
      }
    } }
  }
  return;
}

}  // namespace lfric::physics::uk
