// calc_air_dens (JULES jules/science/surface/calc_air_dens_jls_mod.f90).
#include "physics/jules/calc_air_dens_jls_mod.hpp"

#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void calc_air_dens(bool l_mr_physics, V2<double> qv_star, V2<double> rhostar, V2<double> rhostar_mom) {
  using planet_constants_mod::repsilon;
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;
  if (l_mr_physics) {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        rhostar(i, j) = rhostar_mom(i, j) / (1.0 + (1.0 / repsilon) * qv_star(i, j));
        rhostar_mom(i, j) = rhostar(i, j) * (1.0 + qv_star(i, j));
      }
  } else {
    for (int j = 1; j <= t_j_length; ++j)
      for (int i = 1; i <= t_i_length; ++i) {
        rhostar_mom(i, j) = rhostar_mom(i, j) / (1.0 + ((1.0 / repsilon) - 1.0) * qv_star(i, j));
        rhostar(i, j) = rhostar_mom(i, j);
      }
  }
}

}  // namespace lfric::physics
