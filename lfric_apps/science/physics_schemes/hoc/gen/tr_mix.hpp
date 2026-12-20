// tr_mix (HoC boundary layer and Smith cloud)
#pragma once

#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/hoc/types.hpp"

namespace lfric::physics::hoc {

void tr_mix(double* r_theta_levels_p, double* r_rho_levels_p, array_dims& r_dims, int bl_levels, double* gamma_in_p, V2<double> rhokh_rdz_v, V1<double> rhokh_1_v, V2<double> dtrdz_v, V1<double> surf_em_v, V1<double> res_factor_v, V1<int> kent_v, V2<double> we_lim_v, V2<double> t_frac_v, V2<double> zrzi_v, V1<int> kent_dsc_v, V2<double> we_lim_dsc_v, V2<double> t_frac_dsc_v, V2<double> zrzi_dsc_v, V1<double> zhnl_v, V1<double> zhsc_v, V2<double> z_uv_v, V2<double> field_v, V2<double> f_field_v, V1<double> surf_dep_flux_v);

}  // namespace lfric::physics::hoc
