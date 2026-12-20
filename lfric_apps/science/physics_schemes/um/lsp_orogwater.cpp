// lsp_orogwater (UM large_scale_precipitation/lsp_orogwater.f90).
#include "science/physics_schemes/um/lsp_orogwater.hpp"

#include <cmath>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_orogwater
void lsp_orogwater(int points, const float* hmteff, const float* zb, const float* r_theta_levels_c,
                   const float* r_theta_surf_c, const float* fv_cos_theta_latitude_c, const float* p,
                   const float* t, const float* q, const float* qsl, const float* esw, const float* qcl,
                   float* ql_orog, float* cf_orog) {
  constexpr float d1 = float(0.61), dalr = float(9.8e-3), a1 = float(17.625), b1 = float(243.04), c1 = float(610.94);
  float altitude, gridspacing, waveno, tdew, dzcond, salr, xlim, ydis, dqldz, maxdisp, gridspacing_surf;
  float tmidcld, pmidcld, esatmidcld, qsatmidcld, dewlr, satdz, evapdist, satdzmin, hmin, tc, tdewc, tmidcldc;

  for (int i = 1; i <= points; ++i) {
    ql_orog[i - 1] = zero;
    cf_orog[i - 1] = zero;
  }

  hmin = one;
  satdzmin = 0.1f;

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    altitude = fmax2(zero, r_theta_levels_c[j] - r_theta_surf_c[j]);

    if (altitude > zb[j] && (half * hmteff[j]) > hmin && q[j] > zero) {
      gridspacing = std::sqrt(r_theta_levels_c[j] * delta_lambda * r_theta_levels_c[j] * delta_phi *
                              fv_cos_theta_latitude_c[j]);
      gridspacing_surf = std::sqrt(r_theta_surf_c[j] * delta_lambda * r_theta_surf_c[j] * delta_phi *
                                   fv_cos_theta_latitude_c[j]);
      waveno = two * pi / gridspacing_surf;
      maxdisp = half * hmteff[j] * std::exp(-altitude * waveno / nscalesf);

      if (qcl[j] > qcfmin && q[j] / qsl[j] > one) {
        dqldz = fmax2(zero, g * (one + lc * q[j] / r / t[j]) /
                                    (cp + repsilon * lc * lc * q[j] / r / t[j] / t[j]) * (repsilon + qsl[j]) * qsl[j] *
                                        lc / r / t[j] / t[j] -
                                qsl[j] * p[j] * g / (p[j] - esw[j]) / r / t[j]);
        evapdist = qcl[j] / dqldz;
        if (maxdisp > evapdist) {
          xlim = (one / waveno) * std::acos(-evapdist / maxdisp);
          ydis = maxdisp * two * std::sin(waveno * xlim) / waveno - two * evapdist * ((half * gridspacing) - xlim);
          ql_orog[j] = fmax2(zero, dqldz * ydis / gridspacing);
          ql_orog[j] = fmin2(ql_orog[j], q[j]);
          cf_orog[j] = fmax2(zero, two * xlim / gridspacing);
        }
      } else {
        tc = t[j] - zerodegc;
        tdewc = b1 * (std::log(q[j] / qsl[j]) + (a1 * tc / (b1 + tc))) /
                (a1 - std::log(q[j] / qsl[j]) - (a1 * tc / (b1 + tc)));
        tdew = tdewc + zerodegc;
        dewlr = (tdew * tdew * g * rv) / (lc * r * t[j]);
        dzcond = fmax2((t[j] - tdew) / (dalr - dewlr), zero);
        satdz = half * (maxdisp - dzcond);
        if (satdz > satdzmin) {
          tmidcld = t[j] - (dzcond * dalr);
          salr = g * (one + (lc * q[j]) / (r * tmidcld)) / (cp + (lc * lc * q[j] * repsilon) / (r * tmidcld * tmidcld));
          tmidcld = tmidcld - (satdz * salr);
          pmidcld = p[j] * std::exp(-((dzcond + satdz) * g) / (r * half * (t[j] + tmidcld) * (one + d1 * q[j])));
          tmidcldc = tmidcld - zerodegc;
          esatmidcld = c1 * std::exp(a1 * tmidcldc / (tmidcldc + b1));
          qsatmidcld = repsilon * esatmidcld / pmidcld;
          salr = g * (one + (lc * qsatmidcld) / (r * tmidcld)) /
                 (cp + (lc * lc * qsatmidcld * repsilon) / (r * tmidcld * tmidcld));
          dqldz = fmax2(zero, salr * (repsilon + qsatmidcld) * qsatmidcld * lc / r / tmidcld / tmidcld -
                                  qsatmidcld * pmidcld * g / (pmidcld - esatmidcld) / r / tmidcld);
          xlim = (one / waveno) * std::acos(dzcond / maxdisp);
          ydis = maxdisp * two * std::sin(waveno * xlim) / waveno - (two * xlim * dzcond);
          ql_orog[j] = fmax2(zero, dqldz * ydis / gridspacing);
          ql_orog[j] = fmin2(ql_orog[j], q[j]);
          cf_orog[j] = fmax2(zero, two * xlim / gridspacing);
        }
      }
    }
  }
}

}  // namespace lfric::physics
