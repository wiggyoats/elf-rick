// vis_precip (UM atmosphere_service/vis_precip.f90): visibility with precipitation.
#pragma once

namespace lfric::physics {

// vis_precip_mod: vis_precip. Arrays have p_field points; the points k1stpt .. k1stpt+points-1 (1-based) are set.
void vis_precip(const double* vis_no_precip, const double* lca, const double* cca, bool pct, const double* beta_ls_rain,
                const double* beta_ls_snow, const double* beta_c_rain, const double* beta_c_snow, int p_field, int points, int k1stpt,
                double* vis_overall, double* vis_lsp, double* vis_cp, int& i_error);

// vis_dust_mod: vis_dust (atmosphere_service/vis_dust.f90): one point.
void vis_dust(const double* base_vis, const double* t1p5m, const double* p_star, const double* acc_ins_du, const double* cor_ins_du,
              double* vis_with_dust, double* vis_overall);

}  // namespace lfric::physics
