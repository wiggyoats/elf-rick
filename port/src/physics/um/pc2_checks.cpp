// pc2_checks (UM large_scale_cloud/pc2_checks.f90), ported bit for bit for
// the options the BOMEX case uses.
#include "physics/um/pc2_checks.hpp"

#include <stdexcept>
#include <vector>

#include "physics/fortran.hpp"
#include "physics/um/modules/pc2_checks_options_mod.hpp"
#include "physics/um/modules/pc2_constants_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics {

void pc2_checks(const double* p_theta_levels, const double* /*p_rho_levels*/, double* t, double* cf, double* cfl,
                double* cff, double* q, double* qcl, double* qcf, bool l_mixing_ratio, int row_length, int rows,
                int model_levels, double* qcf2) {
  using namespace pc2_checks_options_mod;
  using namespace pc2_constants_mod;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::lfrcp;
  using planet_constants_mod::lsrcp;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;

  constexpr double thomo = -40.0;       // mphys_ice_mod
  constexpr double zerodegc = 273.15;   // conversions_mod
  constexpr double lc = planet_constants_mod::latent_heat_h2o_condensation;  // water_constants_mod
  constexpr int original = 0, force_cfl_cf_unity = 1, set_cfl_via_gi = 3;

  if (row_length != 1 || rows != 1) throw std::runtime_error("pc2_checks: only single columns ported");
  if (l_wtrac) throw std::runtime_error("pc2_checks: water tracers not ported");
  if (l_ensure_max_in_cloud_pc2) throw std::runtime_error("pc2_checks: l_ensure_max_in_cloud_pc2 not ported");

  double alpha, al, sd, cfl_old;
  double qsl_t[1];

  // 1-based views (the Fortran t(1,1,k) is T[k]).
  double* T = t - 1;
  double* CF = cf - 1;
  double* CFL = cfl - 1;
  double* CFF = cff - 1;
  double* Q = q - 1;
  double* QCL = qcl - 1;
  double* QCF = qcf - 1;
  double* QCF2 = qcf2 - 1;

  for (int k = 1; k <= model_levels; ++k) {
    const double p_theta_k = p_theta_levels[k - 1];
    if (l_mixing_ratio) {
      qsat_wat_mix(qsl_t, &T[k], &p_theta_k, row_length);
    } else {
      qsat_wat(qsl_t, &T[k], &p_theta_k, row_length);
    }

    {  // j = 1, i = 1
      alpha = repsilon * lc * qsl_t[0] / (r * fipow(T[k], 2));
      al = 1.0 / (1.0 + lcrcp * alpha);
      sd = al * (qsl_t[0] - Q[k]);

      if (CFL[k] > (1.0 - cloud_rounding_tol)) {
        CFL[k] = 1.0;
        CF[k] = 1.0;
      }
      if (QCL[k] < condensate_limit || CFL[k] < cloud_rounding_tol) {
        CFL[k] = 0.0;
        CF[k] = CFF[k];
      }

      if (sd < 0.0) {
        Q[k] = Q[k] + sd;
        QCL[k] = QCL[k] - sd;
        T[k] = T[k] - sd * lcrcp;
        if (i_pc2_checks_cld_frac_method != original) {
          if (i_pc2_checks_cld_frac_method == force_cfl_cf_unity) {
            CFL[k] = 1.0;
            CF[k] = 1.0;
          } else {
            cfl_old = CFL[k];
            if (CFL[k] > 0.0 && (QCL[k] + sd) > 0.0) {
              CFL[k] = fmax2(0.0, fmin2(1.0, QCL[k] * CFL[k] / (QCL[k] + sd)));
            } else {
              if (i_pc2_checks_cld_frac_method >= set_cfl_via_gi) {
                CFL[k] = fmax2(fmin2(5.57 * frpow(QCL[k] * 1000.0, 0.775), 1.0), 0.5);
              } else {
                CFL[k] = fmax2(0.0, fmin2(1.0, QCL[k] / wcgrow));
              }
            }
            CF[k] = fmax2(fmin2(CF[k] + CFL[k] - cfl_old, 1.0), 0.0);
          }
        }
      }

      if (sd > 0.0 && CFL[k] == 1.0) {
        if (QCL[k] > sd) {
          Q[k] = Q[k] + sd;
          QCL[k] = QCL[k] - sd;
          T[k] = T[k] - sd * lcrcp;
        } else if (l_pc2_checks_sdfix) {
          Q[k] = Q[k] + QCL[k];
          T[k] = T[k] - QCL[k] * lcrcp;
          QCL[k] = 0.0;
          CFL[k] = 0.0;
          CF[k] = CFF[k];
        }
      }

      if (QCL[k] < condensate_limit || (QCL[k] > 0.0 && CFL[k] == 0.0)) {
        Q[k] = Q[k] + QCL[k];
        T[k] = T[k] - QCL[k] * lcrcp;
        QCL[k] = 0.0;
      }

      if (CFF[k] > (1.0 - cloud_rounding_tol)) {
        CFF[k] = 1.0;
        CF[k] = 1.0;
      }

      if (l_mcr_qcf2) {
        if ((QCF[k] < condensate_limit && QCF2[k] < condensate_limit) || CFF[k] < cloud_rounding_tol) {
          CFF[k] = 0.0;
          CF[k] = CFL[k];
        }
        if (QCF[k] < condensate_limit) {
          Q[k] = Q[k] + QCF[k];
          T[k] = T[k] - QCF[k] * lsrcp;
          QCF[k] = 0.0;
        }
        if (QCF2[k] < condensate_limit) {
          Q[k] = Q[k] + QCF2[k];
          T[k] = T[k] - QCF2[k] * lsrcp;
          QCF2[k] = 0.0;
        }
        if ((QCF[k] + QCF2[k]) > 0.0 && CFF[k] == 0.0) {
          CFF[k] = fmin2((QCF[k] + QCF2[k]) * one_over_qcf0, 1.0);
        }
        if (l_ensure_min_in_cloud_qcf) {
          if (CFF[k] > 0.0) {
            if ((QCF[k] + QCF2[k]) / CFF[k] < min_in_cloud_qcf) {
              CFF[k] = (QCF[k] + QCF2[k]) * one_over_min_in_cloud_qcf;
            }
          }
        }
      } else {
        if (QCF[k] < condensate_limit || CFF[k] < cloud_rounding_tol) {
          CFF[k] = 0.0;
          CF[k] = CFL[k];
        }
        if (QCF[k] < condensate_limit) {
          Q[k] = Q[k] + QCF[k];
          T[k] = T[k] - QCF[k] * lsrcp;
          QCF[k] = 0.0;
        }
        if (QCF[k] > 0.0 && CFF[k] == 0.0) {
          CFF[k] = fmin2(QCF[k] * one_over_qcf0, 1.0);
        }
        if (l_ensure_min_in_cloud_qcf) {
          if (CFF[k] > 0.0) {
            if (QCF[k] / CFF[k] < min_in_cloud_qcf) {
              CFF[k] = QCF[k] * one_over_min_in_cloud_qcf;
            }
          }
        }
      }

      if (CF[k] < fmax2(CFL[k], CFF[k])) {
        CF[k] = fmax2(CFL[k], CFF[k]);
      }
      if (CF[k] > fmin2((CFL[k] + CFF[k]), 1.0)) {
        CF[k] = fmin2((CFL[k] + CFF[k]), 1.0);
      }

      if (T[k] < (zerodegc + thomo) && !l_casim) {
        if (QCL[k] > 0.0) {
          CFF[k] = CF[k];
          CFL[k] = 0.0;
        }
        QCF[k] = QCF[k] + QCL[k];
        T[k] = T[k] + QCL[k] * lfrcp;
        QCL[k] = 0.0;
      }
    }
  }
}

}  // namespace lfric::physics
