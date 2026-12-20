// calc_fsat_mod: calc_fsat (JULES), the topographic-index saturated fraction.
#include "physics/jules/calc_fsat_mod.hpp"

#include <cfloat>
#include <cmath>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/jules/modules/c_topog_mod.hpp"
#include "physics/jules/modules/jules_hydrology_mod.hpp"

namespace lfric::physics {

void calc_fsat(int npnts, int soil_pts, bool l_gamtot, const int* soil_index, const double* ti_mean,
               const double* ti_sig, const double* top_crit, const double* wutot, double* gamtot, double* fsat,
               double* fwetl) {
  using c_topog::dti;
  using c_topog::sigma_logk;
  const double ti_wetl = jules_hydrology_mod::ti_wetl;
  const double log_ti_sc_const = std::log(2.7);
  const double log_tiny = std::log(DBL_MIN);  // LOG(TINY(ti_sc))

  double alf, alf_ksat, cum, ti_sc, dti_sc, calc, ticr_sc, ticr_sc_w, fbox_s, fbox_w;
  int mti, mti_w;
  std::vector<double> ti_sig_use(npnts), ti_max_use(npnts), dti_use(npnts);

  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index[j - 1] - 1;
    ti_sig_use[i] = fmax2(ti_sig[i], 0.5);
    ti_max_use[i] = ti_mean[i] + 5.0 * ti_sig_use[i];
    dti_use[i] = dti / (ti_sig_use[i] * ti_sig_use[i]);
  }

  if (l_gamtot) {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index[j - 1] - 1;
      mti = fnint(ti_max_use[i] / dti_use[i]);
      dti_sc = dti_use[i] / ti_mean[i];
      alf = fipow(ti_mean[i] / ti_sig_use[i], 2);
      alf_ksat = 1.0 / (1.0 / alf + fipow(sigma_logk / ti_mean[i], 2));
      for (int nti = 1; nti <= mti; ++nti) {
        ti_sc = (nti - 0.5) * dti_sc;
        if ((alf_ksat - 1.0) * std::log(ti_sc) > log_tiny) {
          calc = (alf_ksat - 1.0) * (std::log(ti_sc) + log_ti_sc_const) - (alf_ksat * ti_sc);
          gamtot[i] = gamtot[i] + std::exp(calc);
        }
      }
    }
  } else {
    for (int j = 1; j <= soil_pts; ++j) {
      const int i = soil_index[j - 1] - 1;
      if (top_crit[i] < ti_max_use[i]) {
        ticr_sc = top_crit[i] / ti_mean[i] + 1.0;
        ticr_sc_w = ticr_sc + ti_wetl / ti_mean[i];
        if (ticr_sc * ti_mean[i] < ti_max_use[i]) {
          alf = fipow(ti_mean[i] / ti_sig_use[i], 2);
          alf_ksat = 1.0 / (1.0 / alf + fipow(sigma_logk / ti_mean[i], 2));
          dti_sc = dti_use[i] / ti_mean[i];
          mti = fint(ticr_sc / dti_sc);
          cum = 0.0;
          for (int nti = 1; nti <= mti; ++nti) {
            ti_sc = (nti - 0.5) * dti_sc;
            if ((alf_ksat - 1.0) * std::log(ti_sc) > log_tiny) {
              calc = (alf_ksat - 1.0) * (std::log(ti_sc) + log_ti_sc_const) - (alf_ksat * ti_sc);
              cum = cum + std::exp(calc);
            }
          }
          fbox_s = (ticr_sc - mti * dti_sc) / dti_sc;
          ti_sc = (mti + 0.5 * fbox_s) * dti_sc;
          if ((alf_ksat - 1.0) * std::log(ti_sc) > log_tiny) {
            calc = (alf_ksat - 1.0) * (std::log(ti_sc) + log_ti_sc_const) - (alf_ksat * ti_sc);
            cum = cum + std::exp(calc) * fbox_s;
          }
          fsat[i] = 1.0 - cum / gamtot[i];

          if (ticr_sc_w * ti_mean[i] < ti_max_use[i]) {
            mti_w = fint(ticr_sc_w / dti_sc);
            if (mti_w == mti) {
              fbox_w = (ticr_sc_w - mti * dti_sc) / dti_sc;
            } else {
              fbox_w = 1.0;
            }
            ti_sc = (mti + 0.5 * fbox_w) * dti_sc;
            if ((alf_ksat - 1.0) * std::log(ti_sc) > log_tiny) {
              calc = (alf_ksat - 1.0) * (std::log(ti_sc) + log_ti_sc_const) - (alf_ksat * ti_sc);
              cum = cum + std::exp(calc) * (fbox_w - fbox_s);
            }
            for (int nti = mti + 2; nti <= mti_w; ++nti) {
              ti_sc = (nti - 0.5) * dti_sc;
              if ((alf_ksat - 1.0) * std::log(ti_sc) > log_tiny) {
                calc = (alf_ksat - 1.0) * (std::log(ti_sc) + log_ti_sc_const) - (alf_ksat * ti_sc);
                cum = cum + std::exp(calc);
              }
            }
            fbox_w = (ticr_sc_w - mti_w * dti_sc) / dti_sc;
            ti_sc = (mti_w + 0.5 * fbox_w) * dti_sc;
            if ((alf_ksat - 1.0) * std::log(ti_sc) > log_tiny) {
              calc = (alf_ksat - 1.0) * (std::log(ti_sc) + log_ti_sc_const) - (alf_ksat * ti_sc);
              cum = cum + std::exp(calc) * fbox_w;
            }
            fwetl[i] = -1.0 + cum / gamtot[i] + fsat[i];
          }

          if (fwetl[i] < 0.0) fwetl[i] = 0.0;
          if (fsat[i] < 0.0) fsat[i] = 0.0;
          if (fwetl[i] > fsat[i]) fwetl[i] = fsat[i];
          fwetl[i] = fwetl[i] * wutot[i] + fsat[i] * (1.0 - wutot[i]);
        }
      }
    }
  }
}

}  // namespace lfric::physics
