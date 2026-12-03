// ex_flux_tq (UM boundary_layer/ex_flux_tq.f90), ported for the lfric_atm
// BOMEX configuration (flux_grad = off, l_converge_ga false, no water tracers).
#include "physics/um/ex_flux_tq.hpp"

#include <stdexcept>

#include "physics/um/modules/bl_option_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void ex_flux_tq(int n, int bl_levels, BLDiag& BL_diag, V2<double> tl, V2<double> qw, V2<double> rdz, V2<double> rhokh,
                V2<double> rhokhz, V1<double> grad_t_adj, V1<double> grad_q_adj, V2<double> rhof2, V2<double> rhofsc,
                V2<double> ft_nt, V2<double> fq_nt, V1<double> ft_nt_dscb, V1<double> fq_nt_dscb, V1<double> tothf_zh,
                V1<double> tothf_zhsc, V1<double> totqf_zh, V1<double> totqf_zhsc, V2<double> weight_1dbl,
                V1<int> ntml, V1<int> ntdsc, V1<int> nbdsc, V2<double> ftl, V2<double> fqw) {
  using namespace bl_option_mod;
  (void)BL_diag; (void)rhof2; (void)rhofsc; (void)ft_nt; (void)fq_nt; (void)ft_nt_dscb; (void)fq_nt_dscb; (void)tothf_zh;
  (void)tothf_zhsc; (void)totqf_zh; (void)totqf_zhsc; (void)ntdsc; (void)nbdsc;
  if (l_converge_ga) throw std::runtime_error("ex_flux_tq: l_converge_ga not ported");
  if (flux_grad == LockWhelan2006) throw std::runtime_error("ex_flux_tq: flux_grad LockWhelan2006 not ported");
  const int p1 = 0;
  const double grcp = planet_constants_mod::grcp;

  for (int k = 2; k <= bl_levels; ++k) {
    for (int i = 1; i <= n; ++i) {
      const double grad_ftl = -rhokh(i, k) * (((tl(i, k) - tl(i, k - 1)) * rdz(i, k)) + grcp);
      const double grad_fqw = -rhokh(i, k) * (qw(i, k) - qw(i, k - 1)) * rdz(i, k);
      ftl(i, k) = weight_1dbl(i, k) * ftl(i, k) + grad_ftl;
      fqw(i, k) = weight_1dbl(i, k) * fqw(i, k) + grad_fqw;
      if (k <= ntml(i) + p1) {
        const double non_grad_ftl = weight_1dbl(i, k) * rhokhz(i, k) * grad_t_adj(i);
        const double non_grad_fqw = weight_1dbl(i, k) * rhokhz(i, k) * grad_q_adj(i);
        ftl(i, k) = ftl(i, k) + non_grad_ftl;
        fqw(i, k) = fqw(i, k) + non_grad_fqw;
      }
    }
  }
}

}  // namespace lfric::physics
