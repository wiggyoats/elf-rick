// pc2_hom_conv (UM large_scale_cloud/pc2_hom_conv.f90) for npnts points, callable from host and device code (the
// options and constants it reads from module variables are in Pc2HomConvCfg, passed by value). Bit for bit for the
// hybrid sides-only erosion with the "cf" G method (the other options are in the host function's checks: make()
// returns false for them and the caller keeps to the host code, which throws where the Fortran port always did).
#pragma once

#include <Kokkos_Core.hpp>

#include <cmath>
#include <stdexcept>

#include "support/device_libm.hpp"
#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_inline.hpp"

namespace lfric::physics {

// An option the port does not handle: the host throws as the code always did; a device thread traps (the device runner
// only runs with options Pc2HomConvCfg::supported() accepts, so it is not reached).
KOKKOS_INLINE_FUNCTION void pc2_unsupported([[maybe_unused]] const char* what) {
  KOKKOS_IF_ON_HOST((throw std::runtime_error(what);))
  KOKKOS_IF_ON_DEVICE((__trap();))
}

struct Pc2HomConvCfg {
  bool l_mr_physics, l_fixbug_pc2_mixph;
  int i_pc2_erosion_method, i_pc2_erosion_numerics, i_pc2_homog_g_method;
  double lcrcp, r, repsilon;
  const double* es_wat;

  // The module variables' values. Throws for l_fixbug_pc2_* = false, as the host code always did.
  static Pc2HomConvCfg make(const double* es_wat) {
    namespace ci = cloud_inputs_mod;
    if (!ci::l_fixbug_pc2_qcl_incr || !ci::l_fixbug_pc2_mixph)
      throw std::runtime_error("pc2_hom_conv: l_fixbug_pc2_* = false not ported");
    return {gen_phys_inputs_mod::l_mr_physics, ci::l_fixbug_pc2_mixph, ci::i_pc2_erosion_method,
            ci::i_pc2_erosion_numerics, ci::i_pc2_homog_g_method, planet_constants_mod::lcrcp, planet_constants_mod::r, planet_constants_mod::repsilon,
            es_wat};
  }
  // Whether the options are the ones the device code handles without a throw (hybrid sides-only erosion, a known G
  // method and erosion numerics).
  bool supported() const {
    return i_pc2_erosion_method == pc2_constants_mod::pc2eros_hybrid_sidesonly &&
           (i_pc2_homog_g_method == pc2_constants_mod::i_pc2_homog_g_cf ||
            i_pc2_homog_g_method == pc2_constants_mod::i_pc2_homog_g_width ||
            i_pc2_homog_g_method == pc2_constants_mod::i_pc2_homog_g_rev) &&
           (i_pc2_erosion_numerics >= 1 && i_pc2_erosion_numerics <= 3);
  }
};

KOKKOS_INLINE_FUNCTION void pc2_hom_conv_col(const Pc2HomConvCfg& cfg, const double* p_theta_levels, double timestep,
                                             const double* t, const double* q, const double* qcl, const double* cf,
                                             const double* cfl, const double* cff, const double* dtin,
                                             const double* dqin, const double* dqclin, const double* dpdt,
                                             const double* dcflin, double* dtpc2, double* dqpc2, double* dqclpc2,
                                             double* dcfpc2, double* dcflpc2, double pc2mixingrate, double dbsdtbs1,
                                             int npnts) {
  using namespace pc2_constants_mod;
  const double lcrcp = cfg.lcrcp, r = cfg.r, repsilon = cfg.repsilon;
  using water_constants_mod::lc;
  const int i_pc2_erosion_method = cfg.i_pc2_erosion_method, i_pc2_erosion_numerics = cfg.i_pc2_erosion_numerics,
            i_pc2_homog_g_method = cfg.i_pc2_homog_g_method;
  const bool l_fixbug_pc2_mixph = cfg.l_fixbug_pc2_mixph;

  constexpr double b_factor = (pdf_power + 1.0) / (pdf_power + 2.0);
  constexpr double smallp = 1.0e-10;
  (void)dbsdtbs1;  // used only with pc2eros_exp_rh (not ported)
  const bool l_mr_physics = cfg.l_mr_physics;
  const double* es_wat = cfg.es_wat;

  double alpha = 0, alpha_p = 0, al = 0, c_1 = 0, dbsdtbs = 0, dqcdt = 0, deltal = 0, cfl_to_m = 0, sky_to_m = 0;
  double g_mqc = 0, qc = 0, sd = 0, dcs = 0;
  double qsl_t = 0, qsl_tl = 0, tl = 0;
  double sde = 0, cfc = 0, s1 = 0, s2 = 0, cfc1 = 0, sde1 = 0, cfl1 = 0, qcl1 = 0, cfl2 = 0, qcl2 = 0, cfc2 = 0,
         sde2 = 0, w1 = 0, w2 = 0, dqcfac = 0, cfl_diff = 0, qcl_diff = 0, a_coef = 0, b_coef = 0, c_coef = 0,
         qsl_new = 0, factor = 0, c_term = 0, b_term = 0, alpha_lcrcp = 0, p2al = 0, qcl0 = 0, cfl0 = 0, sde0 = 0, cfc0 = 0;
  double dqcl = 0, dcl = 0, midpoint_qcl = 0, tmp = 0, exposed_area = 0, satdiff = 0;

  for (int i = 1; i <= npnts; ++i) {
    const int x = i - 1;  // element (i,1)

    if (cfl[x] > cloud_rounding_tol && cfl[x] < (1.0 - cloud_rounding_tol)) {
      qsl_t = l_mr_physics ? qsat_wat_mix_point(t[x], p_theta_levels[x], es_wat, repsilon)
                           : qsat_wat_point(t[x], p_theta_levels[x], es_wat, repsilon);

      alpha = repsilon * lc * qsl_t / (r * fipow(t[x], 2));
      al = 1.0 / (1.0 + lcrcp * alpha);
      alpha_p = -qsl_t / p_theta_levels[x];

      sd = al * (qsl_t - q[x]);

      if (i_pc2_homog_g_method == i_pc2_homog_g_cf) {
        if (qcl[x] > smallp && sd > smallp) {
          cfl_to_m = frpow(cfl[x], pdf_merge_power);
          sky_to_m = frpow(1.0 - cfl[x], pdf_merge_power);

          g_mqc = b_factor * (fipow(1.0 - cfl[x], 2) * cfl_to_m / (sd * (cfl_to_m + sky_to_m)) +
                              fipow(cfl[x], 2) * sky_to_m / (qcl[x] * (cfl_to_m + sky_to_m)));
        } else {
          g_mqc = 0.0;
        }
      } else if (i_pc2_homog_g_method == i_pc2_homog_g_width) {
        g_mqc = b_factor / (fmax2(qcl[x] / cfl[x], smallp) + fmax2(sd / (1.0 - cfl[x]), smallp));
      }

      dqcdt = al * (dqin[x] - alpha * dtin[x] - alpha_p * dpdt[x]) + dqclin[x];

      if (dcflin[x] > 0.0) {
        dcs = dcflin[x] / (1.0 - cfl[x]);
      } else if (dcflin[x] < 0.0) {
        dcs = dcflin[x] / (-cfl[x]);
      } else {
        dcs = 0.0;
      }
      dcs = fmax2(fmin2(dcs, 1.0), 0.0);

      dqcdt = dqcdt - al * dcs * (qsl_t - q[x]);

      tl = t[x] - lcrcp * qcl[x];
      qsl_tl = l_mr_physics ? qsat_wat_mix_point(tl, p_theta_levels[x], es_wat, repsilon)
                            : qsat_wat_point(tl, p_theta_levels[x], es_wat, repsilon);

      qc = al * (q[x] + qcl[x] - qsl_tl);

      if (i_pc2_erosion_method == pc2eros_exp_rh) {
        pc2_unsupported("pc2_hom_conv: pc2eros_exp_rh not ported");
      } else if (i_pc2_erosion_method == pc2eros_hybrid_sidesonly) {
        dbsdtbs = 0.0;
      } else {
        pc2_unsupported("PC2_hom_conv: Attempting to use undefined i_pc2_erosion_method");
      }

      if (i_pc2_homog_g_method == i_pc2_homog_g_rev) {
        // Estimate change in cfl and qcl by integrating the PDF over a finite interval
        g_mqc = 0.0;

        sde = qcl[x] - qc;
        cfc = 1.0 - cfl[x];
        s1 = (pdf_power + 2.0) * sde / cfc;
        s2 = (pdf_power + 2.0) * qcl[x] / cfl[x];

        if (s1 < smallp || s2 < smallp || std::fabs(dqcdt) < smallp) {
          dcflpc2[x] = 0.0;
          deltal = 0.0;
        } else {
          if (dqcdt >= s1) {
            dcflpc2[x] = 1.0 - cfl[x];
            deltal = qc + dqcdt - qcl[x];
          } else if (dqcdt <= -s2) {
            dcflpc2[x] = -cfl[x];
            deltal = -qcl[x];
          } else {
            cfc1 = cfc * frpow(1.0 - dqcdt / s1, pdf_power + 1.0);
            sde1 = sde * frpow(1.0 - dqcdt / s1, pdf_power + 2.0);
            cfl1 = 1.0 - cfc1;
            qcl1 = qc + dqcdt + sde1;

            cfl2 = cfl[x] * frpow(1.0 + dqcdt / s2, pdf_power + 1.0);
            qcl2 = qcl[x] * frpow(1.0 + dqcdt / s2, pdf_power + 2.0);
            cfc2 = 1.0 - cfl2;
            sde2 = qcl2 - (qc + dqcdt);

            if (std::fabs(cfl2 - cfl1) < smallp * fmin2(fmin2(fmin2(cfl1, cfl2), cfc1), cfc2)) {
              w2 = 0.5 - fsign(0.5, dqcdt);
              w1 = 1.0 - w2;
            } else {
              w1 = s1 - 0.5 * dqcdt;
              w2 = s2 + 0.5 * dqcdt;
              dqcfac = 0.5 * (s1 + s2) * dqcdt / (pdf_power + 2.0);
              cfl_diff = cfl2 - cfl1;
              qcl_diff = qcl2 - qcl1;
              a_coef = cfl_diff * (qcl_diff * (s1 + s2) - dqcfac * cfl_diff);
              b_coef = (sde1 * w2 + qcl1 * w1 - dqcfac * (cfl1 - cfc1)) * cfl_diff +
                       (cfl1 * w2 - cfc1 * w1) * qcl_diff;
              c_coef = sde1 * cfl1 * w2 - qcl1 * cfc1 * w1 + dqcfac * cfl1 * cfc1;
              w2 = -(2.0 * c_coef / b_coef) / (1.0 + std::sqrt(1.0 - 4.0 * a_coef * c_coef / fipow(b_coef, 2)));
              w2 = fmin2(fmax2(w2, 0.0), 1.0);
              if (dqcdt < 0.0) {
                if (qcl1 < 0.0) w2 = fmax2(w2, fmin2(-qcl1 / qcl_diff + smallp, 1.0));
                if (cfl1 < 0.0) w2 = fmax2(w2, fmin2(-cfl1 / cfl_diff + smallp, 1.0));
              } else {
                if (sde2 < 0.0) w2 = fmin2(w2, fmax2(-sde1 / qcl_diff - smallp, 0.0));
                if (cfc2 < 0.0) w2 = fmin2(w2, fmax2(cfc1 / cfl_diff - smallp, 0.0));
              }
              w1 = 1.0 - w2;
              qsl_new = qsl_tl + alpha * dtin[x] + alpha_p * dpdt[x];
              alpha_lcrcp = alpha * lcrcp;
              p2al = (pdf_power + 2.0) / al;
              if (p2al * (w1 * sde1 + w2 * sde2) / (w1 * cfc1 + w2 * cfc2) >
                  qsl_new + alpha_lcrcp * (w1 * qcl1 + w2 * qcl2)) {
                a_coef = alpha_lcrcp * qcl_diff * cfl_diff;
                b_coef = cfl_diff * (qsl_new + alpha_lcrcp * qcl1) + qcl_diff * (p2al - cfc1 * alpha_lcrcp);
                c_coef = sde1 * p2al - cfc1 * (qsl_new + alpha_lcrcp * qcl1);
                w1 = -(2.0 * c_coef / b_coef) / (1.0 + std::sqrt(1.0 - 4.0 * a_coef * c_coef / fipow(b_coef, 2)));
                if (dqcdt < 0.0) {
                  w2 = fmin2(fmax2(w1, w2), 1.0);
                } else {
                  w2 = fmin2(fmax2(w1, 0.0), w2);
                }
                w1 = 1.0 - w2;
              }
            }

            dcflpc2[x] = w1 * cfl1 + w2 * cfl2 - cfl[x];
            deltal = w1 * qcl1 + w2 * qcl2 - qcl[x];
          }
        }

        // PDF height at the saturation boundary, for the erosion calculations
        if (i_pc2_erosion_numerics == i_pc2_erosion_analytic) {
          qcl0 = qcl[x] + deltal;
          cfl0 = cfl[x] + dcflpc2[x];
          sde0 = qcl0 - (qc + dqcdt);
          cfc0 = 1.0 - cfl0;
          if (cfl0 > 0.0 && qcl0 > smallp * cfl0 && cfc0 > 0.0 && sde0 > smallp * cfc0) {
            g_mqc = b_factor * cfl0 * cfc0 * (cfc0 / sde0 + cfl0 / qcl0);
          }
        } else {
          if (qcl[x] > smallp * cfl[x] && sde > smallp * cfc) {
            g_mqc = b_factor * cfl[x] * cfc * (cfc / sde + cfl[x] / qcl[x]);
          }
        }
      } else {
        dcflpc2[x] = g_mqc * (dqcdt - (qc + dqcdt) * dbsdtbs);

        c_1 = fmax2(0.0, fmin2((cfl[x] + dcflpc2[x]), 1.0));

        dcflpc2[x] = c_1 - cfl[x];

        c_1 = 0.5 * (c_1 + cfl[x]);

        // l_fixbug_pc2_qcl_incr
        deltal = (c_1 * dqcdt) + ((qcl[x] - (qc * c_1)) * dbsdtbs);

        if (cfl[x] + dcflpc2[x] == 0.0) deltal = -qcl[x];
      }

      if (i_pc2_erosion_method == pc2eros_exp_rh) {
        pc2_unsupported("pc2_hom_conv: pc2eros_exp_rh not ported");
      }

    } else if ((cfl[x] >= (1.0 - cloud_rounding_tol) && cfl[x] <= (1.0 + cloud_rounding_tol)) ||
               (cfl[x] >= (1.0 - cloud_rounding_tol) && l_fixbug_pc2_mixph)) {
      dcfpc2[x] = 0.0;
      dcflpc2[x] = 0.0;

      qsl_t = l_mr_physics ? qsat_wat_mix_point(t[x], p_theta_levels[x], es_wat, repsilon)
                           : qsat_wat_point(t[x], p_theta_levels[x], es_wat, repsilon);

      alpha = repsilon * lc * qsl_t / (r * fipow(t[x], 2));
      al = 1.0 / (1.0 + lcrcp * alpha);
      alpha_p = -qsl_t / p_theta_levels[x];
      deltal = al * (dqin[x] - alpha * dtin[x] - alpha_p * dpdt[x]) + dqclin[x];
    } else {
      dcfpc2[x] = 0.0;
      dcflpc2[x] = 0.0;

      deltal = 0.0;
    }

    // Hybrid PC2 erosion
    if (i_pc2_erosion_method == pc2eros_hybrid_sidesonly) {
      if (cfl[x] > cloud_rounding_tol && cfl[x] < (1.0 - cloud_rounding_tol)) {
        if (i_pc2_erosion_numerics == i_pc2_erosion_explicit) {
          satdiff = qsl_t - q[x];

          exposed_area = (2.0 * cfl[x]) - (2.0 * cfl[x] * cfl[x]);
          dqcl = -exposed_area * pc2mixingrate * satdiff * timestep;

          midpoint_qcl = qcl[x] + (0.5 * dqcl);
          tmp = (midpoint_qcl - (qc * cfl[x]));
          dcl = -g_mqc * qc * dqcl / tmp;

        } else if (i_pc2_erosion_numerics == i_pc2_erosion_implicit) {
          satdiff = qsl_t - q[x];
          exposed_area = (2.0 * cfl[x]) - (2.0 * cfl[x] * cfl[x]);
          dqcl = -exposed_area * pc2mixingrate * satdiff * timestep;

          dcl = -g_mqc * qc * dqcl / (qcl[x] - (qc * cfl[x]));

          if (dcl < 0.0 && dqcl < 0.0) {
            if (qcl[x] + deltal <= 0.0 || cfl[x] + dcflpc2[x] <= 0.0) {
              dqcl = 0.0;
              dcl = 0.0;
            } else {
              dqcl = dqcl * (qcl[x] + deltal) / (qcl[x] - dqcl);
              dcl = dcl * (cfl[x] + dcflpc2[x]) / (cfl[x] - dcl);
            }
          }
        } else if (i_pc2_erosion_numerics == i_pc2_erosion_analytic) {
          qc = qc + dqcdt;
          qcl0 = qcl[x] + deltal;
          cfl0 = cfl[x] + dcflpc2[x];
          sde0 = qcl0 - qc;
          cfc0 = 1.0 - cfl0;

          if (cfl0 > 0.0 && cfc0 > 0.0 && qcl0 > 0.0 && sde0 > 0.0) {
            if (qc < -smallp) {
              qcl2 = qcl0;
              cfl2 = cfl0;

              factor = (pc2mixingrate / al) * 2.0 * cfl0 * timestep / qcl0;
              if (g_mqc > 0.0) {
                c_term = g_mqc * qcl0 / fipow(cfl0, 2);
              } else {
                c_term = b_factor;
              }

              for (int n = 1; n <= 5; ++n) {
                b_term = c_term * qc * 0.5 * (1.0 / (qc - qcl0 / cfl0) + 1.0 / (qc - qcl2 / fmax2(cfl2, smallp)));
                b_term = fmin2(b_term, 0.999);

                qcl2 = qcl0 * frpow(fmax2(1.0 - (1.0 - b_term) * factor * (1.0 - 0.5 * (cfl0 + cfl2)) *
                                                    (0.5 * (qcl0 + qcl2) - qc),
                                          0.0),
                                    1.0 / (1.0 - b_term));

                cfl2 = cfl0 * frpow(qcl2 / qcl0, b_term);
              }

              dqcl = qcl2 - qcl0;
              dcl = cfl2 - cfl0;
            } else if (qc > smallp) {
              sde1 = sde0;
              cfc1 = cfc0;

              factor = (pc2mixingrate / al) * 2.0 * cfc0 * timestep;
              if (g_mqc > 0.0) {
                c_term = g_mqc * sde0 / fipow(cfc0, 2);
              } else {
                c_term = b_factor;
              }

              for (int n = 1; n <= 5; ++n) {
                b_term = c_term * qc * 0.5 * (1.0 / (qc + sde0 / cfc0) + 1.0 / (qc + sde1 / fmax2(cfc1, smallp)));
                b_term = fmin2(b_term, 0.999);

                sde1 = sde0 * frpow(1.0 + b_term * factor * (1.0 - 0.5 * (cfc0 + cfc1)), -1.0 / b_term);

                cfc1 = cfc0 * frpow(sde1 / sde0, b_term);
              }

              dqcl = sde1 - sde0;
              dcl = cfc0 - cfc1;
            } else {
              sde1 = sde0 * lfric::dlibm::exp(-(pc2mixingrate / al) * 2.0 * (1.0 - cfc0) * cfc0 * timestep);

              dqcl = sde1 - sde0;
              dcl = 0.0;
            }
          } else {
            dqcl = 0.0;
            dcl = 0.0;
          }
        }
      } else if ((cfl[x] >= (1.0 - cloud_rounding_tol) && cfl[x] <= (1.0 + cloud_rounding_tol)) ||
                 (cfl[x] >= (1.0 - cloud_rounding_tol) && l_fixbug_pc2_mixph)) {
        dqcl = 0.0;
        dcl = 0.0;
      } else {
        dcl = 0.0;
        dqcl = 0.0;
      }

      dcflpc2[x] = dcflpc2[x] + dcl;

      deltal = deltal + dqcl;

      if (qcl[x] + deltal <= 0.0) {
        dcflpc2[x] = -cfl[x];
        deltal = -qcl[x];
      }

      if (cfl[x] + dcflpc2[x] <= 0.0) {
        dcflpc2[x] = -cfl[x];
        deltal = -qcl[x];
      }

      if (cfl[x] + dcflpc2[x] > 1.0) dcflpc2[x] = 1.0 - cfl[x];

      // l_fixbug_pc2_mixph
      if (dcflpc2[x] > 0.0) {
        dcfpc2[x] = fmin2(dcflpc2[x], (1.0 - cf[x]));
      } else if (dcflpc2[x] < 0.0) {
        dcfpc2[x] = fmax2(dcflpc2[x], (cff[x] - cf[x]));
      } else {
        dcfpc2[x] = 0.0;
      }
    }

    dqclpc2[x] = deltal - dqclin[x];

    // l_fixbug_pc2_qcl_incr
    if (qcl[x] + dqclpc2[x] < 0.0) dqclpc2[x] = -qcl[x];

    dqpc2[x] = -dqclpc2[x];
    dtpc2[x] = lcrcp * dqclpc2[x];
  }
}

}  // namespace lfric::physics
