// pc2_bl_forced_cu (UM large_scale_cloud/pc2_bl_forced_cu.f90).
#include "science/physics_schemes/um/pc2_bl_forced_cu.hpp"

#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_constants_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void pc2_bl_forced_cu(int n, int nlayers, V1<double> zhnl, V1<double> dzh, V1<double> zlcl, V1<double> bl_type_3,
                      V1<double> bl_type_6, V2<double> z_theta, V1<double> qcl_inv_top, V2<double> cca0,
                      V2<double> ccw0, V1<int> ccb0, V1<int> cct0, V1<int> lcbase0, V2<double> cfl_latest,
                      V2<double> cf_latest, V2<double> qcl_latest, V2<double> q_latest, V2<double> t_latest,
                      bool l_wtrac_bl) {
  using cloud_inputs_mod::cbl_and_cu;
  using cloud_inputs_mod::forced_cu;
  using cloud_inputs_mod::forced_cu_cca;
  using cloud_inputs_mod::forced_cu_fac;
  using mphys_constants_mod::mprog_min;
  const double lcrcp = planet_constants_mod::lcrcp;
  constexpr double qcl_forced_min = 0.00005, qcl_max_factor = 0.1, cf_top = 0.1;
  if (l_wtrac_bl) throw std::runtime_error("pc2_bl_forced_cu: water tracers (l_wtrac) not ported");

  double qcl_forced = 0.0, cf_forced = 0.0, dqcl = 0.0, dcfl = 0.0, qcl_tol = 0.0, cf_base = 0.0, zc_depth;

  for (int i = 1; i <= n; ++i) {
    zc_depth = zhnl(i) + dzh(i) - zlcl(i);
    if (zc_depth > 1.0 && bl_type_3(i) > 0.5) {
      for (int k = 1; k <= nlayers; ++k) {
        if (z_theta(i, k) >= zlcl(i) && z_theta(i, k) <= zhnl(i) + dzh(i) && cfl_latest(i, k) < 0.5) {
          cf_base = fmax2(cf_top, 0.3 * fmin2(1.0, zc_depth / 300.0));
          cf_forced = cf_base - (cf_base - cf_top) * (z_theta(i, k) - zlcl(i)) / zc_depth;
          qcl_forced = fmax2(qcl_forced_min, qcl_inv_top(i) * (z_theta(i, k) - zlcl(i)) / zc_depth);
          qcl_forced = forced_cu_fac * qcl_forced;
          qcl_forced = qcl_forced * cf_forced;
          if (forced_cu == forced_cu_cca) {
            qcl_forced = fmin2(qcl_forced, fmin2(qcl_max_factor * q_latest(i, k), q_latest(i, k) - mprog_min));
            ccw0(i, k) = fmax2(ccw0(i, k) * cca0(i, k), qcl_forced);
            cca0(i, k) = fmax2(cca0(i, k), cf_forced);
            ccw0(i, k) = ccw0(i, k) / cca0(i, k);
            if (ccb0(i) == 0 || (k < ccb0(i) && ccb0(i) == lcbase0(i))) ccb0(i) = k;
            if (k > cct0(i)) cct0(i) = k;
            if (lcbase0(i) == 0 || k < lcbase0(i)) lcbase0(i) = k;
          } else {
            dqcl = 0.0;
            if (qcl_forced > qcl_latest(i, k)) {
              dqcl = qcl_forced - qcl_latest(i, k);
              qcl_tol = qcl_max_factor * q_latest(i, k);
              if (qcl_forced > qcl_tol) {
                qcl_forced = qcl_tol;
                dqcl = fmax2(0.0, qcl_forced - qcl_latest(i, k));
                qcl_forced = qcl_latest(i, k) + dqcl;
              }
              if (q_latest(i, k) - dqcl < mprog_min) {
                qcl_forced = qcl_latest(i, k);
                dqcl = 0.0;
              }
              qcl_latest(i, k) = qcl_forced;
              t_latest(i, k) = t_latest(i, k) + lcrcp * dqcl;
              q_latest(i, k) = q_latest(i, k) - dqcl;
            }
            if (cf_forced > cfl_latest(i, k) && dqcl > qcl_max_factor * mprog_min) {
              dcfl = cf_forced - cfl_latest(i, k);
              cfl_latest(i, k) = cf_forced;
              cf_latest(i, k) = cf_latest(i, k) + dcfl;
            }
          }
        }
      }
    }
  }

  if (bl_option_mod::kprof_cu >= bl_option_mod::on && (forced_cu == cbl_and_cu || forced_cu == forced_cu_cca)) {
    for (int i = 1; i <= n; ++i) {
      zc_depth = zhnl(i) - zlcl(i);
      if (zc_depth > 1.0 && bl_type_6(i) > 0.5) {
        for (int k = 1; k <= nlayers; ++k) {
          if (z_theta(i, k) >= zlcl(i) && z_theta(i, k) <= zhnl(i) && cfl_latest(i, k) < 0.5) {
            cf_base = fmax2(cf_top, 0.3 * fmin2(1.0, zc_depth / 300.0));
            cf_forced = cf_base - (cf_base - cf_top) * (z_theta(i, k) - zlcl(i)) / zc_depth;
            qcl_forced = fmax2(qcl_forced_min, qcl_inv_top(i) * (z_theta(i, k) - zlcl(i)) / 300.0);
            qcl_forced = forced_cu_fac * qcl_forced;
            qcl_forced = qcl_forced * cf_forced;
            if (forced_cu == forced_cu_cca) {
              qcl_forced = fmin2(qcl_forced, fmin2(qcl_max_factor * q_latest(i, k), q_latest(i, k) - mprog_min));
              ccw0(i, k) = fmax2(ccw0(i, k) * cca0(i, k), qcl_forced);
              cca0(i, k) = fmax2(cca0(i, k), cf_forced);
              ccw0(i, k) = ccw0(i, k) / cca0(i, k);
              if (ccb0(i) == 0 || (k < ccb0(i) && ccb0(i) == lcbase0(i))) ccb0(i) = k;
              if (k > cct0(i)) cct0(i) = k;
              if (lcbase0(i) == 0 || k < lcbase0(i)) lcbase0(i) = k;
            } else {
              dqcl = 0.0;
              if (qcl_forced > qcl_latest(i, k)) {
                dqcl = qcl_forced - qcl_latest(i, k);
                qcl_tol = qcl_max_factor * q_latest(i, k);
                if (qcl_forced > qcl_tol) {
                  qcl_forced = qcl_tol;
                  dqcl = fmax2(0.0, qcl_forced - qcl_latest(i, k));
                  qcl_forced = qcl_latest(i, k) + dqcl;
                }
                if (q_latest(i, k) - dqcl < mprog_min) {
                  qcl_forced = qcl_latest(i, k);
                  dqcl = 0.0;
                }
                qcl_latest(i, k) = qcl_forced;
                t_latest(i, k) = t_latest(i, k) + lcrcp * dqcl;
                q_latest(i, k) = q_latest(i, k) - dqcl;
              }
              if (cf_forced > cfl_latest(i, k) && dqcl > qcl_max_factor * mprog_min) {
                dcfl = cf_forced - cfl_latest(i, k);
                cfl_latest(i, k) = cf_forced;
                cf_latest(i, k) = cf_latest(i, k) + dcfl;
              }
            }
          }
        }
      }
    }
  }
}

}  // namespace lfric::physics
