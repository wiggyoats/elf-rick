// lsp_settle (UM large_scale_precipitation/lsp_settle.f90).
// Ported: i_fix_mphys_drop_settle == second_fix (the LFRic setting).
#include "support/scratch_alloc.hpp"
#include "science/physics_schemes/um/lsp_settle.hpp"

#include <stdexcept>
#include <vector>

#include "support/fortran32.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"

namespace lfric::physics {

using namespace lsprec_mod;

// lsp_settle
void lsp_settle(int points, float one_over_tsi, float* q, float* qcl, float* t, float* droplet_flux,
                const bool* /*bland*/, const float* cfliq, const float* rho, const float* rhor, const float* corr2,
                float lcrcp, const float* dhi, const float* dhir, const float* n_drop_tpr, float* ptransfer_qcl,
                float* ptransfer_q) {
  if (science_fixes_mod::i_fix_mphys_drop_settle != science_fixes_mod::second_fix)
    throw std::runtime_error("lsp_settle: i_fix_mphys_drop_settle /= second_fix not ported");
  const float two_thirds = 2.0f / 3.0f;
  svec<float> fqirqi(points), flux_into_cloud(points);
  float vt_droplet, flux_into_clear_sky, dqcl, dq;

  for (int i = 1; i <= points; ++i) {
    const int j = i - 1;
    if (qcl[j] > mprog_min) {
      vt_droplet = 1.339e6f * frpow(qcl[j] * rho[j] / n_drop_tpr[j], two_thirds) / corr2[j];
      fqirqi[j] = rho[j] * qcl[j] * fmin2(vt_droplet, dhir[j]);
    } else {
      fqirqi[j] = zero;
    }

    if (droplet_flux[j] > zero || fqirqi[j] > zero) {
      flux_into_cloud[j] = cfliq[j] * droplet_flux[j];
      flux_into_clear_sky = (one - cfliq[j]) * droplet_flux[j];
      dqcl = (flux_into_cloud[j] - fqirqi[j]) * dhi[j] * rhor[j];
      dq = flux_into_clear_sky * dhi[j] * rhor[j];

      if (qcl[j] + dqcl < mprog_abs) {
        ptransfer_qcl[j] = ptransfer_qcl[j] - (one_over_tsi * qcl[j]);
        fqirqi[j] = fqirqi[j] + (qcl[j] + dqcl) / (dhi[j] * rhor[j]);
        qcl[j] = zero;
      } else {
        qcl[j] = qcl[j] + dqcl;
        ptransfer_qcl[j] = ptransfer_qcl[j] + dqcl * one_over_tsi;
      }
      droplet_flux[j] = fqirqi[j];
      ptransfer_q[j] = ptransfer_q[j] + dq * one_over_tsi;
      q[j] = q[j] + dq;
      t[j] = t[j] - lcrcp * dq;
    }
  }
}

}  // namespace lfric::physics
