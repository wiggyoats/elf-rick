// lspcon (UM large_scale_precipitation/lspcon-lspcon3c.f90): microphysics constants.
// Ported: the UM (not CASIM) scheme with the generic ice PSD (l_psd, l_diff_icevt), no crystals
// (l_crystals), with graupel (modified), no random parameters, no droplet tapering.
#include "science/physics_schemes/um/lspcon-lspcon3c.hpp"

#include <cmath>
#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/gammaf-lspcon3c.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/lsp_autoc_consts_mod.hpp"
#include "science/physics_schemes/um/modules/lsp_dif_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_bypass_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_constants_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_psd_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_radar_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "jules/host/stochastic_physics_run_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

namespace {
// x**y of two compile-time constants: gfortran folds it (correctly rounded) at compile time.
double cpow(double x, double y) { return double(powl((long double)x, (long double)y)); }
}  // namespace

// lspcon
void lspcon() {
  using namespace mphys_psd_mod;
  using namespace mphys_constants_mod;
  using namespace mphys_inputs_mod;
  using namespace lsp_dif_mod;
  using conversions_mod::pi;
  using planet_constants_mod::g;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;
  using water_constants_mod::lc;
  using water_constants_mod::lf;
  using water_constants_mod::rho_water;
  double(&cx)[201] = mphys_constants_mod::cx;
  double(&constp)[201] = mphys_constants_mod::constp;
  (void)g;

  double temp, g1, g2, g3, gb1, gb2, gb3, gbd1, gd3, gd52, gdr3, gdr4, gdr52, gd1r3, gd2r3, gd1r4, gd2r4, gr2, gr4,
      gr5, gr6, g7, gref1x4i, ci, di, cic, dic, gg1 = 0.0, ggb1 = 0.0, ggbd1 = 0.0, gg2 = 0.0, gdg52 = 0.0,
      gdg3 = 0.0, gg3 = 0.0, gref1x4g = 0.0;
  (void)gb2;

  if (mphys_bypass_mod::l_crystals) throw std::runtime_error("lspcon: l_crystals not ported");
  if (!l_mcr_qrain) throw std::runtime_error("lspcon: .not. l_mcr_qrain not ported");
  if (l_ice_shape_parameter) throw std::runtime_error("lspcon: l_ice_shape_parameter not ported");

  for (int n = 0; n < 201; ++n) {
    cx[n] = rmdi;
    constp[n] = rmdi;
  }
  const double aic = ai;
  const double bic = bi;
  (void)aic;
  (void)bic;
  if (!l_diff_icevt || !l_psd) throw std::runtime_error("lspcon: fall speeds without the generic PSD not ported");
  cic = cic_input;
  dic = dic_input;
  ci = ci_input;
  di = di_input;
  // fall speeds for random parameters 2
  if (stochastic_physics_run_mod::l_rp2) {
    ci = ci * stochastic_physics_run_mod::m_ci_rp[stochastic_physics_run_mod::rp_idx - 1];
    cic = cic * stochastic_physics_run_mod::m_ci_rp[stochastic_physics_run_mod::rp_idx - 1];
  }

  if (l_shape_rime) {
    qclmin_rime = qclrime;
    area_ratio_prefac = a_ratio_fac;
    area_ratio_expn = a_ratio_exp;
  } else {
    qclmin_rime = 0.0;
    area_ratio_prefac = 1.0;
    area_ratio_expn = 0.0;
  }

  if (graupel_option == gr_field_psd) {
    x1g = x1gf;
    x2g = x2gf;
    x4g = x4gf;
  } else {
    x1g = x1gl;
    x2g = x2gl;
    x4g = x4gl;
  }

  cx[23] = di / (bi + 1.0 + x4i - x2i);
  cx[24] = (2.0 + x4i - x2i) / (bi + 1.0 + x4i - x2i);
  cx[25] = (5.0 + di + 2.0 * x4i - 2.0 * x2i) * 0.5 / (bi + 1.0 + x4i - x2i);
  cx[26] = (3.0 + di + x4i - x2i) / (bi + 1.0 + x4i - x2i);
  cx[27] = 1.0 / (x2i - x4i - 1.0 - bi);
  cx[28] = 1.0 + x4i;
  cx[29] = 2.0 + x4i;
  cx[30] = 3.0 + x4i;
  cx[31] = x2i;
  cx[32] = x3i;
  cx[33] = 3.0 + x4i + bi;
  cx[34] = 2.0 + x4i + bi;
  cx[35] = 1.0 + x4i + bi;

  cx[41] = dr / (4.0 + dr - x2r + x4r);
  cx[42] = 1.0 / (4.0 + dr - x2r + x4r);
  cx[43] = 6.0 + x4r;
  cx[44] = 5.0 + x4r;
  cx[45] = 4.0 + x4r;
  cx[46] = x2r;
  cx[47] = 2.0 + x4r - x2r;
  cx[48] = 1.0 / (4.0 + x4r + dr - x2r);
  cx[49] = (dr + 5.0) * 0.5 - x2r + x4r;
  cx[50] = (3.0 + dr - x2r + x4r) / (4.0 + dr - x2r + x4r);
  cx[51] = dr / (4.0 - x2r + x4r);
  cx[52] = 1.0 / (4.0 - x2r + x4r);
  cx[53] = (3.0 + dr - x2r + x4r) / (4.0 - x2r + x4r);
  cx[56] = h1r;
  cx[57] = h2r;
  cx[59] = 4.0 + d1r + x4r;
  cx[60] = 4.0 + d2r + x4r;
  cx[61] = 3.0 + d1r + x4r;
  cx[62] = 3.0 + d2r + x4r;

  // Graupel
  if (l_mcr_qgraup) {
    cx[63] = dg / (bg + 1.0 + x4g - x2g);
    cx[64] = (2.0 + x4g - x2g) / (bg + 1.0 + x4g - x2g);
    cx[65] = (5.0 + dg + 2.0 * x4g - 2.0 * x2g) * 0.5 / (bg + 1.0 + x4g - x2g);
    cx[66] = (3.0 + dg + x4g - x2g) / (bg + 1.0 + x4g - x2g);
    cx[67] = 1.0 / (x2g - x4g - 1.0 - bg);
    cx[68] = 1.0 + x4g;
    cx[69] = 2.0 + x4g;
    cx[70] = 3.0 + x4g;
    cx[71] = x2g;
    cx[73] = 3.0 + x4g + bg;
    cx[74] = 2.0 + x4g + bg;
    cx[75] = 1.0 + x4g + bg;
  }

  cx[81] = 2.0 + di;
  cx[82] = di + bi;
  cx[83] = 1.0 + bi;
  cx[84] = 1.0;
  cx[85] = 1.0 + 0.5 * (di + 1.0);

  {
    const double t1 = 6.0 * ((ai / pi) / 900.0);
    cx[90] = 0.224 * (t1 * t1);
  }
  cx[91] = 6.0 / (pi * rho_water);
  cx[92] = x2r - (1.0 + (2.0 * 3.0) + x4r);
  if (l_mcr_qgraup) {
    cx[93] = 1.0 / (bg + 1.0 + x4g - x2g);
    cx[96] = -1.0 * (1.0 + x4g + (2.0 * bg) - x2g);
  }
  cx[95] = 1.0 / (bi + 1.0 + x4i - x2i);
  cx[98] = -1.0 * (1.0 + x4i + (2.0 * bi) - x2i);
  cx[181] = 2.0 + dic;
  cx[182] = dic + bi;
  cx[185] = 1.0 + 0.5 * (dic + 1.0);

  temp = 1.0 + x4i;
  gammaf(temp, g1);
  temp = bi + 1.0 + x4i;
  gammaf(temp, gb1);
  temp = bi + 2.0 + x4i;
  gammaf(temp, gb2);
  temp = bi + 3.0 + x4i;
  gammaf(temp, gb3);
  temp = bi + di + 1.0 + x4i;
  gammaf(temp, gbd1);
  temp = 2.0 + x4i;
  gammaf(temp, g2);
  temp = (di + 5.0 + 2.0 * x4i) * 0.5;
  gammaf(temp, gd52);
  temp = di + 3.0 + x4i;
  gammaf(temp, gd3);
  temp = 3.0 + x4i;
  gammaf(temp, g3);
  temp = dr + 4.0 + x4r;
  gammaf(temp, gdr4);
  temp = 4.0 + x4r;
  gammaf(temp, gr4);
  temp = 6.0 + x4r;
  gammaf(temp, gr6);
  temp = 5.0 + x4r;
  gammaf(temp, gr5);
  temp = 2.0 + x4r;
  gammaf(temp, gr2);
  temp = (dr + 5.0 + 2.0 * x4r) * 0.5;
  gammaf(temp, gdr52);
  temp = dr + 3.0 + x4r;
  gammaf(temp, gdr3);
  temp = 3.0 + d1r + x4r;
  gammaf(temp, gd1r3);
  temp = 3.0 + d2r + x4r;
  gammaf(temp, gd2r3);
  temp = 4.0 + d1r + x4r;
  gammaf(temp, gd1r4);
  temp = 4.0 + d2r + x4r;
  gammaf(temp, gd2r4);
  // Graupel
  if (l_mcr_qgraup) {
    temp = 1.0 + x4g;
    gammaf(temp, gg1);
    temp = bg + 1.0 + x4g;
    gammaf(temp, ggb1);
    temp = bg + dg + 1.0 + x4g;
    gammaf(temp, ggbd1);
    temp = 2.0 + x4g;
    gammaf(temp, gg2);
    temp = (dg + 5.0 + 2.0 * x4g) * 0.5;
    gammaf(temp, gdg52);
    temp = dg + 3.0 + x4g;
    gammaf(temp, gdg3);
    temp = 3.0 + x4g;
    gammaf(temp, gg3);
  }
  temp = 1.0 + (2.0 * 3.0) + x4r;
  gammaf(temp, g7);
  if (l_mcr_qgraup) {
    temp = 1.0 + x4g + (2.0 * bg);
    gammaf(temp, gref1x4g);
  }
  temp = 1.0 + x4i + (2.0 * bi);
  gammaf(temp, gref1x4i);

  // sc**(1.0/3.0) and air_viscosity0**0.5 are folded at compile time
  const double sc_third = cpow(sc, 1.0 / 3.0);
  const double visc_half = cpow(air_viscosity0, 0.5);

  // x1r from random parameters 2b (UPSTREAM_ISSUES N18: lfric_atm never sets x1r_rp, so this is rmdi)
  {
    namespace rp = stochastic_physics_run_mod;
    if (rp::l_rp2 && rp::i_rp_scheme == rp::i_rp2b) mphys_inputs_mod::x1r = rp::x1r_rp[rp::rp_idx - 1];
  }

  constp[24] = ci * gbd1 / gb1;
  constp[25] = 1.0 / (ai * x1i * gb1);
  constp[26] = 2.0 * pi * x1i;
  constp[27] = vent_ice1 * g2;
  constp[28] = vent_ice2 * sc_third / visc_half * std::sqrt(ci) * gd52;
  constp[29] = pi * 0.25 * x1i * ci * gd3;
  constp[30] = 5.0 * g1;
  constp[31] = 2.0 * g2;
  constp[32] = 0.25 * g3;
  constp[33] = (pi * pi) * rho_water * x1i * x1r;
  constp[34] = 2.0 * pi * air_conductivity0 / lf * x1i;
  constp[35] = ar;
  if (ar > 1.0) {
    throw std::runtime_error("lspcon: ar > 1 not ported");
  } else if (ar == 1.0) {
    constp[35] = 1.0;
  } else {
    throw std::runtime_error("lspcon: ar < 1 not ported");
  }
  constp[26] = constp[26] * constp[35];
  constp[34] = constp[34] * constp[35];

  constp[41] = 6.0 * cr * gdr4 / gr4;
  constp[42] = pi * rho_water / 6.0 * x1r * gdr4 * cr;
  constp[43] = 1.0 / 120.0 * gr6;
  constp[44] = 1.0 / 24.0 * gr5;
  constp[45] = 1.0 / 6.0 * gr4;
  constp[46] = 2.0 * pi * x1r;
  constp[47] = vent_rain1 * gr2;
  constp[48] = vent_rain2 * sc_third / visc_half * gdr52 * std::sqrt(cr);
  constp[49] = pi * 0.25 * x1r * cr * gdr3;
  constp[50] = 1.0 / (pi * rho_water * x1r * gr4 / 6.0);
  constp[51] = c1r * x1r * pi * 0.25 * gd1r3;
  constp[52] = c2r * x1r * pi * 0.25 * gd2r3;
  constp[53] = gr4;
  constp[54] = c1r * gd1r4;
  constp[55] = c2r * gd2r4;
  constp[56] = (pi / 6.0) * rho_water * x1r * frpow(lam_evap_enh, x2r);
  constp[57] = (pi / 6.0) * rho_water * x1r;
  constp[58] = 20.0 * pi * pi * rho_water * x1r;

  // Graupel
  if (l_mcr_qgraup) {
    constp[64] = cg * ggbd1 / ggb1;
    constp[65] = 1.0 / (ag * x1g * ggb1);
    constp[67] = vent_rain1 * gg2;
    constp[68] = vent_rain2 * sc_third / visc_half * std::sqrt(cg) * gdg52;
    constp[69] = pi * 0.25 * x1g * cg * gdg3;
    constp[74] = 2.0 * pi * air_conductivity0 * x1g / lf;
    constp[76] = gg1 * gb3;
    constp[77] = 2.0 * gg2 * gb2;
    constp[78] = gg3 * gb1;
    constp[79] = ai * x1g * x1i * pi / 4.0;
    constp[80] = pi * pi / 24.0 * x1g * ag;
  }

  constp[81] = pi * 0.25 * ci;
  constp[82] = ci * ai;
  constp[83] = 2.0 * pi * constp[35];
  constp[84] = vent_ice1;
  constp[85] = vent_ice2 * sc_third / visc_half * std::sqrt(ci);
  constp[86] = pi * pi / 24.0 * rho_water * x1r;
  constp[87] = gr6;
  constp[88] = 2.0 * gr5;
  constp[89] = gr4;
  constp[90] = 2.0 * pi * constp[35] * air_conductivity0 / lf;
  constp[91] = gb3;
  constp[92] = 2.0 * gb2;
  constp[93] = gb1;
  if (l_mcr_qgraup) constp[100] = ag * x1g * ggb1;
  constp[102] = ai * x1i * gb1;
  if (l_mcr_qgraup) {
    const double q = 6.0 / (pi * mphys_radar_mod::rho_g);
    constp[103] = x1g * (ag * ag) * gref1x4g * (q * q);
  }
  {
    const double q = 6.0 / (pi * mphys_radar_mod::rho_i);
    constp[105] = x1i * (ai * ai) * gref1x4i * (q * q);
  }
  constp[106] = 1.0 / constp[50];
  constp[107] = g7 * x1r;
  constp[181] = pi * 0.25 * cic;
  constp[182] = cic * ai;
  constp[185] = vent_ice2 * sc_third / visc_half * std::sqrt(cic);

  n0_murk = lsp_autoc_consts_mod::n0_clark;
  // m0_murk (murk only) is not ported

  apb1 = (lc + lf) * (lc + lf) * repsilon / (r * air_conductivity0);
  apb2 = (lc + lf) / air_conductivity0;
  apb3 = r / (repsilon * air_pressure0 * air_diffusivity0);
  apb4 = lc * lc * repsilon / (r * air_conductivity0);
  apb5 = lc / air_conductivity0;
  apb6 = r / (repsilon * air_pressure0 * air_diffusivity0);

  if (l_calc_mp_const) {
    const double timestep = timestep_mod::timestep;
    switch (i_mcr_iter) {
      case i_mcr_iter_none:
        niters_mp = 1;
        mphys_constants_mod::timestep_mp = timestep;
        break;
      case i_mcr_iter_niters:
        mphys_constants_mod::timestep_mp = timestep / niters_mp;
        break;
      case i_mcr_iter_tstep:
        if (timestep_mp_in < timestep) {
          niters_mp = fnint(timestep / timestep_mp_in);
          mphys_constants_mod::timestep_mp = timestep / niters_mp;
        } else {
          niters_mp = 1;
          mphys_constants_mod::timestep_mp = timestep;
        }
        break;
      default:
        break;
    }
    if (l_droplet_tpr) throw std::runtime_error("lspcon: l_droplet_tpr not ported");
  }
  l_calc_mp_const = false;
  m_ci_sav = stochastic_physics_run_mod::m_ci_rp[stochastic_physics_run_mod::rp_idx - 1];
}

}  // namespace lfric::physics
