// lsp_precfrac_checks_kernel_mod: prognostic precipitation-fraction safety checks.
// Ports the kernel wrapper plus lsp_precfrac_checks (lsp_precfrac_checks.f90) for
// one column per cell (row_length = rows = 1), both the improved and legacy branches.
#include "interfaces/physics_schemes_interface/kernel/lsp_precfrac_checks.hpp"

#include <cmath>
#include <limits>
#include <vector>

#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

namespace {

constexpr double max_in_cloud_qcf = 2.0e-3;
constexpr double qp_max_fac = 1000.0;

void lsp_precfrac_checks(const std::vector<double>& prho, const std::vector<double>& q,
                         const std::vector<double>& qcl, const std::vector<double>& qcf,
                         const std::vector<double>& qcf2, const std::vector<double>& qrain,
                         const std::vector<double>& qgraup, std::vector<double>& precfrac, int kend,
                         bool l_improve, bool l_qcf2, bool l_qrain, bool l_qgraup, bool l_subgrid) {
  const double zero = 0.0, one = 1.0;
  const double min_float = std::numeric_limits<double>::min();
  if (l_improve) {
    std::vector<double> qp(kend + 2, 0.0);
    for (int k = 1; k <= kend; ++k) {
      double v = fmax2(q[k], zero) + fmax2(qcl[k], zero) + fmax2(qcf[k], zero);
      if (l_qcf2) v = v + fmax2(qcf2[k], zero);
      if (l_qrain) v = v + fmax2(qrain[k], zero);
      if (l_qgraup) v = v + fmax2(qgraup[k], zero);
      qp[k] = fmax2(v * qp_max_fac, min_float);
    }
    for (int k = 2; k <= kend - 1; ++k)
      qp[k] = (qp[k - 1] * (prho[1] - prho[k]) + qp[k] * (prho[k] - prho[k + 1])) / (prho[1] - prho[k + 1]);
    qp[kend] = qp[kend - 1];
    for (int k = 1; k <= kend; ++k) {
      if (l_qgraup && l_subgrid) {
        precfrac[k] = fmin2(fmax2(precfrac[k], std::sqrt((fmax2(qrain[k], zero) + fmax2(qgraup[k], zero)) / qp[k])), one);
        if (!(qrain[k] > zero || qgraup[k] > zero)) precfrac[k] = zero;
      } else {
        precfrac[k] = fmin2(fmax2(precfrac[k], std::sqrt(fmax2(qrain[k], zero) / qp[k])), one);
        if (!(qrain[k] > zero)) precfrac[k] = zero;
      }
    }
  } else {
    for (int k = 1; k <= kend; ++k) {
      if (l_subgrid)
        precfrac[k] = fmax2(precfrac[k], (qrain[k] + qgraup[k]) / max_in_cloud_qcf);
      else
        precfrac[k] = fmax2(precfrac[k], qrain[k] / max_in_cloud_qcf);
      precfrac[k] = fmax2(fmin2(precfrac[k], one), zero);
    }
  }
}

}  // namespace

void lsp_precfrac_checks_code(int32_t nlayers, const double* exner_w3, const double* mv, const double* ml,
                              const double* mi, const double* ms, const double* mr, const double* mg,
                              double* precfrac_wth, int32_t ndf_w3, int32_t undf_w3, const int32_t* map_w3,
                              int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth, bool l_improve,
                              bool l_qcf2, bool l_qrain, bool l_qgraup, bool l_subgrid) {
  using planet_constants_mod::kappa;
  using planet_constants_mod::p_zero;
  const int np = nlayers > 0 ? undf_wth / (nlayers + 1) : 0;
  std::vector<double> prho(nlayers + 2), q(nlayers + 2), qcl(nlayers + 2), qcf(nlayers + 2),
      qcf2(nlayers + 2), qrain(nlayers + 2), qgraup(nlayers + 2), precfrac(nlayers + 2);
  for (int i = 1; i <= np; ++i) {
    const int bw = map_wth[(i - 1) * ndf_wth];  // map_wth(1,i), 1-based
    const int b3 = map_w3[(i - 1) * ndf_w3];    // map_w3(1,i), 1-based
    for (int k = 1; k <= nlayers; ++k) {
      const int j = bw + k - 1;                        // 0-based dof (level k)
      prho[k] = p_zero * frpow(exner_w3[b3 + k - 2], 1.0 / kappa);  // exner_w3(map_w3(1)+k-1)
      q[k] = mv[j];
      qcl[k] = ml[j];
      qcf2[k] = mi[j];
      qcf[k] = ms[j];
      qrain[k] = mr[j];
      qgraup[k] = mg[j];
      precfrac[k] = precfrac_wth[j];
    }
    lsp_precfrac_checks(prho, q, qcl, qcf, qcf2, qrain, qgraup, precfrac, nlayers, l_improve, l_qcf2,
                        l_qrain, l_qgraup, l_subgrid);
    for (int k = 1; k <= nlayers; ++k) precfrac_wth[bw + k - 1] = precfrac[k];
    precfrac_wth[bw - 1] = precfrac_wth[bw];  // level-0 = level-1
  }
}

namespace {

void run(kcap::Record& r, const kcap::Context& ctx) {
  planet_constants_mod::init(ctx.config);
  const bool l_improve = ctx.config.get_logical("microphysics", "l_improve_precfrac_checks", false);
  const std::string gs = ctx.config.get_string("microphysics", "graupel_scheme", "none");
  const bool l_qgraup = gs != "none";
  const bool l_subgrid = ctx.config.get_logical("microphysics", "l_mcr_precfrac", false);  // = l_subgrid_graupel_frac
  lsp_precfrac_checks_code(r.i4s("nlayers_exner"), r.r8("exner_data"), r.r8("mr_data"), r.r8("mr_1_data"),
                           r.r8("mr_2_data"), r.r8("mr_3_data"), r.r8("mr_4_data"), r.r8("mr_5_data"),
                           r.r8("precfrac_data"), r.i4s("ndf_w3"), r.i4s("undf_w3"), r.i4("map_w3"),
                           r.i4s("ndf_wtheta"), r.i4s("undf_wtheta"), r.i4("map_wtheta"), l_improve,
                           /*l_qcf2=*/false, /*l_qrain=*/true, l_qgraup, l_subgrid);
}

}  // namespace

LFRIC_KCAP_KERNEL("lsp_precfrac_checks", run);

}  // namespace lfric::physics
