// calc_fit_fsat_mod: calc_fit_fsat, fits the exponential parameters of the saturated/wetland fractions.
#include "physics/jules/calc_fit_fsat.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/jules/calc_fsat_mod.hpp"
#include "physics/jules/modules/jules_hydrology_mod.hpp"

namespace lfric::physics {

void calc_fit_fsat(int soil_pts, const int* soil_index, int npnts, const double* fexp, const double* ti_mean,
                   const double* ti_sig, double* gamtot, double zdepth, double* a_fsat, double* c_fsat,
                   double* a_fwet, double* c_fwet) {
  (void)npnts;
  const int nfita = jules_hydrology_mod::nfita;
  const double zw_max = jules_hydrology_mod::zw_max;
  constexpr int nzw = 200;
  constexpr double cfitmin = 0.0, thr_err = 5.0e-3;
  const double cfitmax = 0.15 * nfita;

  double fsat_calc[nzw], fsat_fit[nzw], fwet_calc[nzw], fwet_fit[nzw], top_crit[nzw], dumzw[nzw], top_crit1z[nzw];
  double dumfsat[1], dumfwetl[1], wutot[1], gamtot1[1];
  const int soil_index1[1] = {1};
  const bool l_gamtot = false;
  std::vector<int> indexi(soil_pts);

  const double dzw = 1.0 / double(nzw) * zw_max;
  for (int iz = 1; iz <= nzw; ++iz) dumzw[iz - 1] = double(iz - 1) * dzw;

  int jtot = 0;
  for (int j = 1; j <= soil_pts; ++j) {
    const int i = soil_index[j - 1];
    if (ti_mean[i - 1] > 0.0 && ti_sig[i - 1] > 0.0) {
      jtot = jtot + 1;
      indexi[jtot - 1] = i;
    }
  }

  wutot[0] = 1.0;
  dumfsat[0] = 0.0;
  dumfwetl[0] = 0.0;

  for (int j = 1; j <= jtot; ++j) {
    const int i = indexi[j - 1] - 1;  // 0-based

    const double top_min = 1.0 / fexp[i] * std::exp(-fexp[i] * (zw_max - zdepth));
    const double temp1 = zdepth + 1.0 / fexp[i] - top_min;
    for (int iz = 1; iz <= nzw; ++iz) {
      if (dumzw[iz - 1] <= zdepth) {
        top_crit1z[iz - 1] = -std::log(1 - (dumzw[iz - 1] / temp1));
      } else {
        top_crit1z[iz - 1] =
            std::log(temp1 / (1.0 / fexp[i] * std::exp(-fexp[i] * (dumzw[iz - 1] - zdepth)) - top_min));
      }
    }

    for (int iz = 1; iz <= nzw; ++iz) {
      gamtot1[0] = gamtot[i];
      calc_fsat(1, 1, l_gamtot, soil_index1, &ti_mean[i], &ti_sig[i], &top_crit1z[iz - 1], wutot, gamtot1, dumfsat,
                dumfwetl);
      gamtot[i] = gamtot1[0];
      fsat_calc[iz - 1] = dumfsat[0];
      fwet_calc[iz - 1] = dumfwetl[0];
      top_crit[iz - 1] = top_crit1z[iz - 1];
      if (iz == 1) {
        a_fsat[i] = fsat_calc[iz - 1];
        a_fwet[i] = fwet_calc[iz - 1];
      }
    }

    double rmsold = 1.0e10, rmswold = 1.0e10;
    for (int ifita = 1; ifita <= nfita; ++ifita) {
      const double cfit = cfitmax * (ifita) / double(nfita);
      double rms = 0.0, rmsw = 0.0;
      for (int iz = 1; iz <= nzw; ++iz) {
        fsat_fit[iz - 1] = a_fsat[i] * std::exp(-cfit * top_crit[iz - 1]);
        fwet_fit[iz - 1] = a_fwet[i] * std::exp(-cfit * top_crit[iz - 1]);
        rms = rms + fipow(fsat_calc[iz - 1] - fsat_fit[iz - 1], 2);
        rmsw = rmsw + fipow(fwet_calc[iz - 1] - fwet_fit[iz - 1], 2);
      }
      rms = rms / double(nzw);
      rmsw = rmsw / double(nzw);
      if (rms < rmsold) {
        rmsold = rms;
        c_fsat[i] = cfit;
      }
      if (rmsw < rmswold) {
        rmswold = rmsw;
        c_fwet[i] = cfit;
      }
    }

    if (rmsold >= thr_err * thr_err) {
      if (c_fsat[i] <= cfitmin || c_fsat[i] >= cfitmax) throw std::runtime_error("Error in CFIT FSAT in LSH model setup");
    }
    if (rmswold >= thr_err * thr_err) {
      if (c_fwet[i] <= cfitmin || c_fwet[i] >= cfitmax) throw std::runtime_error("Error in CFIT FWET in LSH model setup");
    }
    // PrintStatus diagnostics (umPrint only): not ported, no effect on results.
  }
}

}  // namespace lfric::physics
