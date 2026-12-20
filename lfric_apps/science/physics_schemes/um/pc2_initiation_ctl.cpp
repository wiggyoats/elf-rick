// pc2_initiation_ctl (UM large_scale_cloud/pc2_initiation_ctl.f90), ported bit for bit
// for the PC2 bimodal initiation (pc2_init_method bimodal).
#include "science/physics_schemes/um/pc2_initiation_ctl.hpp"

#include <cstddef>
#include <stdexcept>
#include <vector>

#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_checks_options_mod.hpp"
#include "science/physics_schemes/um/modules/pc2_constants_mod.hpp"
#include "science/physics_schemes/um/pc2_bm_initiate.hpp"
#include "science/physics_schemes/um/pc2_checks.hpp"
#include "science/physics_schemes/um/pc2_checks2.hpp"

namespace lfric::physics {

namespace {

// pc2_checks on every column (the columns are independent; pc2_checks itself takes one).
void pc2_checks_columns(int row_length, int nlevels, const double* p_theta_levels, const double* p, double* t,
                        double* cf, double* cfl, double* cff, double* q, double* qcl, double* qcf,
                        bool l_mixing_ratio, double* qcf2) {
  std::vector<double> pt(nlevels), c_t(nlevels), c_cf(nlevels), c_cfl(nlevels), c_cff(nlevels), c_q(nlevels),
      c_qcl(nlevels), c_qcf(nlevels), c_qcf2(nlevels), prho(nlevels);
  for (int i = 1; i <= row_length; ++i) {
    for (int k = 1; k <= nlevels; ++k) {
      const std::size_t ik = std::size_t(i - 1) + std::size_t(row_length) * (k - 1);
      pt[k - 1] = p_theta_levels[ik];
      prho[k - 1] = p[ik];  // p_rho_levels(i,1,k)
      c_t[k - 1] = t[ik];
      c_cf[k - 1] = cf[ik];
      c_cfl[k - 1] = cfl[ik];
      c_cff[k - 1] = cff[ik];
      c_q[k - 1] = q[ik];
      c_qcl[k - 1] = qcl[ik];
      c_qcf[k - 1] = qcf[ik];
      c_qcf2[k - 1] = qcf2[ik];
    }
    pc2_checks(pt.data(), prho.data(), c_t.data(), c_cf.data(), c_cfl.data(), c_cff.data(), c_q.data(), c_qcl.data(),
               c_qcf.data(), l_mixing_ratio, 1, 1, nlevels, c_qcf2.data());
    for (int k = 1; k <= nlevels; ++k) {
      const std::size_t ik = std::size_t(i - 1) + std::size_t(row_length) * (k - 1);
      t[ik] = c_t[k - 1];
      cf[ik] = c_cf[k - 1];
      cfl[ik] = c_cfl[k - 1];
      cff[ik] = c_cff[k - 1];
      q[ik] = c_q[k - 1];
      qcl[ik] = c_qcl[k - 1];
      qcf[ik] = c_qcf[k - 1];
      qcf2[ik] = c_qcf2[k - 1];
    }
  }
}

}  // namespace

void pc2_initiation_ctl(int row_length, int rhc_row_length, int rhc_rows, const double* zlcl_mixed,
                        const double* r_theta_levels, bool l_mixing_ratio, bool l_wtrac, double* t, double* q,
                        double* qcl, double* qcf, double* qcf2, double* cf, double* cfl, double* cff,
                        const double* p, const double* p_theta_levels, const bool* cumulus, const double* rhcrit,
                        const double* tgrad_bm, const double* bl_w_var, const double* tau_dec_bm,
                        const double* tau_hom_bm, const double* tau_mph_bm, const double* z_theta,
                        const double* ri_bm, const double* mix_len_bm, const double* zh, const double* zhsc,
                        const double* dzh, const double* bl_type_7, bool calculate_increments, double* sskew,
                        double* svar_turb, double* svar_bm, int nlevels) {
  using namespace cloud_inputs_mod;
  using namespace pc2_constants_mod;

  if (calculate_increments) throw std::runtime_error("pc2_initiation_ctl: calculate_increments not ported");
  if (l_wtrac) throw std::runtime_error("pc2_initiation_ctl: water tracers not ported");
  // i_cld_area is acf_off for the pc2 scheme (um_physics_init_mod); acf_cusack is not ported.

  const std::size_t n3 = std::size_t(row_length) * nlevels;
  const bool l_mcr_qcf2 = pc2_checks_options_mod::l_mcr_qcf2;

  pc2_checks_columns(row_length, nlevels, p_theta_levels, p, t, cf, cfl, cff, q, qcl, qcf, l_mixing_ratio, qcf2);

  if (i_pc2_init_method == pc2init_bimodal) {
    std::vector<double> qcf_total(n3);
    for (std::size_t e = 0; e < n3; ++e) {
      qcf_total[e] = qcf[e];
      if (l_mcr_qcf2) {
        qcf_total[e] = qcf_total[e] + qcf2[e];
      }
    }

    pc2_bm_initiate(row_length, p_theta_levels, cumulus, tgrad_bm, bl_w_var, tau_dec_bm, tau_hom_bm, tau_mph_bm,
                    ri_bm, mix_len_bm, zh, zhsc, dzh, bl_type_7, nlevels, zlcl_mixed, r_theta_levels, z_theta, t, cf,
                    cfl, cff, q, qcl, qcf_total.data(), sskew, svar_turb, svar_bm, calculate_increments,
                    l_mixing_ratio);
  } else {
    throw std::runtime_error("pc2_initiation_ctl: pc2_init_method smith not ported");
  }

  if (cloud_pc2_tol > cloud_rounding_tol) {
    pc2_checks2(p_theta_levels, rhcrit, rhc_row_length, rhc_rows, t, cf, cfl, cff, q, qcl, l_mixing_ratio,
                row_length, nlevels);
  }

  pc2_checks_columns(row_length, nlevels, p_theta_levels, p, t, cf, cfl, cff, q, qcl, qcf, l_mixing_ratio, qcf2);
}

}  // namespace lfric::physics
