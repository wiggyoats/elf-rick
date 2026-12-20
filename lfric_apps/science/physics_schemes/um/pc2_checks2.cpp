// pc2_checks2 (UM large_scale_cloud/pc2_checks2.f90), ported bit for bit.
#include "science/physics_schemes/um/pc2_checks2.hpp"

#include <stdexcept>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/water_constants_mod.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics {

void pc2_checks2(const double* p_theta_levels, const double* rhcrit, int rhc_row_length, int rhc_rows, double* t,
                 double* cf, double* cfl, double* cff, double* q, double* qcl, bool l_mixing_ratio, int row_length,
                 int model_levels) {
  using cloud_inputs_mod::cloud_pc2_tol;
  using cloud_inputs_mod::cloud_pc2_tol_2;
  using planet_constants_mod::lcrcp;
  using planet_constants_mod::r;
  using planet_constants_mod::repsilon;
  using water_constants_mod::lc;

  if (free_tracers_inputs_mod::l_wtrac) throw std::runtime_error("pc2_checks2: water tracers not ported");

  int multrhc;
  if (rhc_row_length * rhc_rows > 1) {
    multrhc = 1;
  } else {
    multrhc = 0;
  }

  const double c_thresh_low = cloud_pc2_tol;
  const double c_thresh_low_2 = cloud_pc2_tol_2;
  const double c_thresh_high = 1.0 - cloud_pc2_tol;
  const double c_thresh_high_2 = 1.0 - cloud_pc2_tol_2;

  double qsl_t, qsl_tl, tl, rht, alpha, al, sd;

  for (int k = 1; k <= model_levels; ++k) {
    for (int i = 1; i <= row_length; ++i) {
      const std::size_t ik = std::size_t(i - 1) + std::size_t(row_length) * (k - 1);
      if (cfl[ik] >= c_thresh_high || (cfl[ik] <= c_thresh_low && cfl[ik] > 0.0)) {
        const int irhi = (multrhc * (i - 1)) + 1;
        const int irhj = 1;  // (multrhc * (j - 1)) + 1 with j = 1
        const double rhc =
            rhcrit[std::size_t(irhi - 1) + std::size_t(rhc_row_length) * (irhj - 1) +
                   std::size_t(rhc_row_length) * rhc_rows * (k - 1)];

        tl = t[ik] - lcrcp * qcl[ik];
        if (l_mixing_ratio) {
          qsat_wat_mix(&qsl_tl, &tl, &p_theta_levels[ik], 1);
        } else {
          qsat_wat(&qsl_tl, &tl, &p_theta_levels[ik], 1);
        }

        rht = (q[ik] + qcl[ik]) / qsl_tl;

        if ((rht > (2.0 - rhc) && (cfl[ik] >= c_thresh_high)) || (cfl[ik] >= c_thresh_high_2)) {
          cfl[ik] = 1.0;
          cf[ik] = 1.0;

          if (l_mixing_ratio) {
            qsat_wat_mix(&qsl_t, &t[ik], &p_theta_levels[ik], 1);
          } else {
            qsat_wat(&qsl_t, &t[ik], &p_theta_levels[ik], 1);
          }

          alpha = repsilon * lc * qsl_t / (r * fipow(t[ik], 2));
          al = 1.0 / (1.0 + lcrcp * alpha);
          sd = al * (qsl_t - q[ik]);

          qcl[ik] = qcl[ik] - sd;
          q[ik] = q[ik] + sd;
          t[ik] = t[ik] - sd * lcrcp;
        }

        if (rht < rhc && (cfl[ik] <= c_thresh_low)) {
          cfl[ik] = 0.0;
          cf[ik] = cff[ik];
          q[ik] = q[ik] + qcl[ik];
          t[ik] = t[ik] - qcl[ik] * lcrcp;
          qcl[ik] = 0.0;
        }
      }

      if (cfl[ik] <= c_thresh_low_2) {
        cfl[ik] = 0.0;
        cf[ik] = cff[ik];
        q[ik] = q[ik] + qcl[ik];
        t[ik] = t[ik] - qcl[ik] * lcrcp;
        qcl[ik] = 0.0;
      }
    }
  }
}

}  // namespace lfric::physics
