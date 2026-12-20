// vis_precip (UM atmosphere_service/vis_precip.f90) and vis_dust (atmosphere_service/vis_dust.f90).
#include "science/physics_schemes/um/vis_precip.hpp"

#include <vector>

#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/visbty_constants_mod.hpp"

namespace lfric::physics {

using namespace visbty_constants_mod;

// vis_precip_mod: vis_precip
void vis_precip(const double* vis_no_precip, const double* lca, const double* cca, bool pct, const double* beta_ls_rain,
                const double* beta_ls_snow, const double* beta_c_rain, const double* beta_c_snow, int p_field, int points, int k1stpt,
                double* vis_overall, double* vis_lsp, double* vis_cp, int& i_error) {
  std::vector<double> p_lsp(p_field), p_cp(p_field);
  i_error = 0;
  if ((k1stpt + points - 1) > p_field) {
    i_error = 1;
    return;
  }
  if (pct) {
    for (int i = k1stpt - 1; i < k1stpt - 1 + points; ++i) {
      p_cp[i] = cca[i] / 100.0;
      p_lsp[i] = (1.0 - p_cp[i]) * lca[i] / 100.0;
    }
  } else {
    for (int i = k1stpt - 1; i < k1stpt - 1 + points; ++i) {
      p_cp[i] = cca[i];
      p_lsp[i] = (1.0 - p_cp[i]) * lca[i];
    }
  }
  for (int i = k1stpt - 1; i < k1stpt - 1 + points; ++i) {
    const double beta_no_precip = -lnliminalcontrast / vis_no_precip[i];
    if (p_lsp[i] > 0.0) {
      vis_lsp[i] = -lnliminalcontrast / (beta_no_precip + beta_ls_rain[i] + beta_ls_snow[i]);
    } else {
      vis_lsp[i] = vis_no_precip[i];
    }
    if (p_cp[i] > 0.0) {
      vis_cp[i] = -lnliminalcontrast / (beta_no_precip + beta_c_rain[i] + beta_c_snow[i]);
    } else {
      vis_cp[i] = vis_no_precip[i];
    }
    vis_overall[i] =
        fmin2((1.0 - p_cp[i] - p_lsp[i]) * vis_no_precip[i] + p_lsp[i] * vis_lsp[i] + p_cp[i] * vis_cp[i], vis_no_precip[i]);
  }
}

// vis_dust_mod: vis_dust
void vis_dust(const double* base_vis, const double* t1p5m, const double* p_star, const double* acc_ins_du, const double* cor_ins_du,
              double* vis_with_dust, double* vis_overall) {
  const double k_ext[2] = {700.367, 141.453};
  const double beta_air = -lnliminalcontrast * recipvisair;
  const double rho = p_star[0] / (t1p5m[0] * planet_constants_mod::r);
  const double beta_dust = rho * (acc_ins_du[0] * k_ext[0] + cor_ins_du[0] * k_ext[1]);
  double beta_tot = -lnliminalcontrast / base_vis[0];
  beta_tot = beta_tot + beta_dust;
  vis_overall[0] = -lnliminalcontrast / beta_tot;
  vis_with_dust[0] = -lnliminalcontrast / (beta_dust + beta_air);
}

}  // namespace lfric::physics
