// beta_precip (UM large_scale_precipitation/beta_precip-btprec3c.f90).
#include "science/physics_schemes/um/beta_precip.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/gammaf-lspcon3c.hpp"
#include "science/physics_schemes/um/lsp_moments.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_constants_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_psd_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"

namespace lfric::physics {

// beta_precip_mod: beta_precip
void beta_precip(const double* ls_rain, const double* ls_snow, const double* c_rain, const double* c_snow, const double* qcf,
                 const double* rho, const double* t, const double* pressure, const double* lca, const double* cca, bool pct, bool avg,
                 int p_field, int points, int k1stpt, double* beta_ls_rain, double* beta_ls_snow, double* beta_c_rain,
                 double* beta_c_snow) {
  using namespace mphys_psd_mod;
  const double pi = conversions_mod::pi;
  const double rho_water = water_constants_mod::rho_water;
  const double pref = planet_constants_mod::pref;
  const double x1r = mphys_inputs_mod::x1r, x2r = mphys_inputs_mod::x2r;
  const double bi = mphys_inputs_mod::bi, ai = mphys_inputs_mod::ai;
  const double x1i = mphys_constants_mod::x1i, x4r = mphys_constants_mod::x4r;
  const double smallvalue = 1.0e-7;
  if (mphys_inputs_mod::l_casim) throw std::runtime_error("beta_precip: l_casim (the CASIM rain and snow numbers) not ported");
  if ((k1stpt + points - 1) > p_field) throw std::runtime_error("beta_precip: field size smaller than the points to process");

  std::vector<double> pfactor(p_field), inst_ls_rain(p_field), inst_ls_snow(p_field), inst_c_rain(p_field), inst_c_snow(p_field),
      lcai(p_field), m_si(p_field);
  const int i0 = k1stpt - 1, i1 = k1stpt - 1 + points;
  for (int i = i0; i < i1; ++i) pfactor[i] = frpow(pref / pressure[i], 0.4);

  const double powerr = (3.0 - x2r + x4r) / (dr + 4.0 - x2r + x4r);
  const double poweri = (1.0 + si - x2i + x4i) / (bi + di0 + 1.0 - x2i + x4i);
  const double factorr1 = 0.5 * pi * x1r;
  const double factorr2 = pi / 6.0 * rho_water * cr * x1r;
  const double factori1 = 2.0 * ri * x1i;
  const double factori2 = ai * ci0 * x1i;
  double gammar, gammar1, gammai, gammai1;
  gammaf(x4r + dr + 4.0, gammar);
  gammaf(x4r + 3.0, gammar1);
  gammaf(x4i + bi + di0 + 1.0, gammai);
  gammaf(x4i + si + 1.0, gammai1);

  if (mphys_inputs_mod::l_psd) {
    for (int i = 0; i < p_field; ++i) lcai[i] = 1.0 / fmax2(lca[i], 0.01);
    lsp_moments(p_field, rho, t, qcf, lcai.data(), si, m_si.data());
  }

  if (avg) {
    if (pct) {
      for (int i = i0; i < i1; ++i) {
        if (lca[i] > smallvalue && cca[i] < 100.0) {
          inst_ls_rain[i] = 10000.0 * ls_rain[i] / (100.0 - cca[i]) / lca[i];
          inst_ls_snow[i] = 10000.0 * ls_snow[i] / (100.0 - cca[i]) / lca[i];
        } else {
          inst_ls_rain[i] = 0.0;
          inst_ls_snow[i] = 0.0;
        }
        if (cca[i] > smallvalue) {
          inst_c_rain[i] = 100.0 * c_rain[i] / cca[i];
          inst_c_snow[i] = 100.0 * c_snow[i] / cca[i];
        } else {
          inst_c_rain[i] = 0.0;
          inst_c_snow[i] = 0.0;
        }
      }
    } else {
      for (int i = i0; i < i1; ++i) {
        if (lca[i] > smallvalue && cca[i] < 1.0) {
          inst_ls_rain[i] = ls_rain[i] / (1.0 - cca[i]) / lca[i];
          inst_ls_snow[i] = ls_snow[i] / (1.0 - cca[i]) / lca[i];
        } else {
          inst_ls_rain[i] = 0.0;
          inst_ls_snow[i] = 0.0;
        }
        if (cca[i] > smallvalue) {
          inst_c_rain[i] = c_rain[i] / cca[i];
          inst_c_snow[i] = c_snow[i] / cca[i];
        } else {
          inst_c_rain[i] = 0.0;
          inst_c_snow[i] = 0.0;
        }
      }
    }
  } else {
    for (int i = i0; i < i1; ++i) {
      inst_ls_rain[i] = ls_rain[i];
      inst_ls_snow[i] = ls_snow[i];
      inst_c_rain[i] = c_rain[i];
      inst_c_snow[i] = c_snow[i];
    }
  }

  for (int i = i0; i < i1; ++i) {
    if (inst_ls_rain[i] > smallvalue) {
      beta_ls_rain[i] = factorr1 * gammar1 * frpow(inst_ls_rain[i] / (pfactor[i] * factorr2 * gammar), powerr);
    } else {
      beta_ls_rain[i] = 0.0;
    }
    if (inst_ls_snow[i] > smallvalue) {
      if (mphys_inputs_mod::l_psd) {
        beta_ls_snow[i] = 2.0 * ri * m_si[i];
      } else {
        beta_ls_snow[i] = factori1 * gammai1 * frpow(inst_ls_snow[i] / (pfactor[i] * factori2 * gammai), poweri);
      }
    } else {
      beta_ls_snow[i] = 0.0;
    }
    if (inst_c_rain[i] > smallvalue) {
      beta_c_rain[i] = factorr1 * gammar1 * frpow(inst_c_rain[i] / (pfactor[i] * factorr2 * gammar), powerr);
    } else {
      beta_c_rain[i] = 0.0;
    }
    if (inst_c_snow[i] > smallvalue) {
      beta_c_snow[i] = factori1 * gammai1 * frpow(inst_c_snow[i] / (pfactor[i] * factori2 * gammai), poweri);
    } else {
      beta_c_snow[i] = 0.0;
    }
  }
}

}  // namespace lfric::physics
