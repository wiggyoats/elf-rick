// jules_gridinit_sf_explicit (JULES jules/science/surface/jules_gridinit_sf_explicit_jls.f90).
#include "physics/jules/jules_gridinit_sf_explicit_jls.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/jules_sea_seaice_mod.hpp"
#include "physics/jules/modules/theta_field_sizes_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"

namespace lfric::physics {

void jules_gridinit_sf_explicit(V2<double> flandg, V2<double> pstar, V2<double> tstar, V2<double> u_1_px,
                                V2<double> v_1_px, V2<double> u_0_px, V2<double> v_0_px, strnewsfdiag& sf_diag,
                                V2<double> fqw_1, V2<double> ftl_1, V2<double> /*flandfac*/, V2<double> /*fseafac*/,
                                V2<double> cdr10m, V2<double> t1_sd, V2<double> q1_sd, V2<double> rhostar,
                                V2<double> vshr, V2<double> vshr_land, V2<double> vshr_ssi) {
  using planet_constants_mod::r;
  const int t_i_length = theta_field_sizes::t_i_length;
  const int t_j_length = theta_field_sizes::t_j_length;

  for (int j = 1; j <= t_j_length; ++j) {
    for (int i = 1; i <= t_i_length; ++i) {
      rhostar(i, j) = pstar(i, j) / (r * tstar(i, j));
      ftl_1(i, j) = 0.0;
      fqw_1(i, j) = 0.0;
      q1_sd(i, j) = 0.0;
      t1_sd(i, j) = 0.0;
      cdr10m(i, j) = 0.0;
    }
  }
  if (sf_diag.l_tau_1) throw std::runtime_error("jules_gridinit_sf_explicit: sf_diag%l_tau_1 not ported");

  for (int j = 1; j <= t_j_length; ++j) {
    for (int i = 1; i <= t_i_length; ++i) {
      if (flandg(i, j) < 1.0) {
        const double ushear = u_1_px(i, j) - u_0_px(i, j);
        const double vshear = v_1_px(i, j) - v_0_px(i, j);
        const double vshr2 = fmax2(1.0e-6, ushear * ushear + vshear * vshear);
        vshr_ssi(i, j) = std::sqrt(vshr2);
      } else {
        vshr_ssi(i, j) = 0.0;
      }
      if (flandg(i, j) > 0.0) {
        const double vshr2 = fmax2(1.0e-6, u_1_px(i, j) * u_1_px(i, j) + v_1_px(i, j) * v_1_px(i, j));
        vshr_land(i, j) = std::sqrt(vshr2);
      } else {
        vshr_land(i, j) = 0.0;
      }
      vshr(i, j) = flandg(i, j) * vshr_land(i, j) + (1.0 - flandg(i, j)) * vshr_ssi(i, j);
    }
  }

  if (jules_sea_seaice_mod::l_ctile && jules_sea_seaice_mod::buddy_sea_on)
    throw std::runtime_error("jules_gridinit_sf_explicit: buddy_sea on not ported");
}

}  // namespace lfric::physics
