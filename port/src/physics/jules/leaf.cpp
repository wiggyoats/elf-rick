// leaf (JULES jules/science/surface/leaf_jls_mod.f90).
#include "physics/jules/leaf.hpp"

#include <cmath>
#include <stdexcept>

#include "physics/fortran.hpp"
#include "physics/jules/modules/c_rmol_mod.hpp"
#include "physics/jules/modules/jules_surface_mod.hpp"
#include "physics/jules/modules/jules_vegetation_mod.hpp"
#include "physics/jules/modules/pftparm_mod.hpp"

namespace lfric::physics {

void leaf(int clos_pts, int ft, int land_field, int open_pts, int pft_photo_model, int veg_pts, V1<int> clos_index,
          V1<int> open_index, V1<int> veg_index, V1<double> ca, V1<double> ci, V1<double> fsmc, V1<double> /*o3mol*/,
          V1<double> /*ra*/, V1<double> tl, V1<double> wcarb, V1<double> wexpt, V1<double> wlite, V1<double> rd,
          V1<double> al, V1<double> /*flux_o3*/, V1<double> /*fo3*/, V1<double> gl) {
  using namespace jules_vegetation_mod;
  using jules_surface_mod::beta1;
  using jules_surface_mod::beta2;
  using jules_surface_mod::ratio;
  if (l_o3_damage) throw std::runtime_error("leaf: l_o3_damage not ported");
  if (pft_photo_model != photo_collatz) throw std::runtime_error("leaf: photo_farquhar not ported");
  (void)veg_pts;

  A1<double> b1(1, land_field), b2(1, land_field), b3(1, land_field), conv(1, land_field), glco2(1, land_field),
      wl(1, land_field), wp(1, land_field);
  A1<int> land_grid_index(1, open_pts > 0 ? open_pts : 1);

  for (int j = 1; j <= open_pts; ++j) land_grid_index(j) = veg_index(open_index(j));
  const double glmin_ft = pftparm::glmin[ft - 1];

  // photo_collatz: smoothed minimum of the three limiting rates
  const double beta1p2m4 = 4 * beta1 * beta1;
  const double beta2p2m4 = 4 * beta2 * beta2;
  for (int j = 1; j <= open_pts; ++j) {
    const int l = land_grid_index(j);
    b1(l) = beta1;
    b2(l) = -(wcarb(l) + wlite(l));
    b3(l) = wcarb(l) * wlite(l);
    wp(l) = -b2(l) / (2.0 * b1(l)) - std::sqrt(b2(l) * b2(l) / beta1p2m4 - b3(l) / b1(l));

    b1(l) = beta2;
    b2(l) = -(wp(l) + wexpt(l));
    b3(l) = wp(l) * wexpt(l);
    wl(l) = -b2(l) / (2.0 * b1(l)) - std::sqrt(b2(l) * b2(l) / beta2p2m4 - b3(l) / b1(l));
  }

  // Net photosynthesis and leaf conductance (open stomata)
  for (int j = 1; j <= open_pts; ++j) {
    const int l = land_grid_index(j);
    al(l) = (wl(l) - rd(l)) * fsmc(l);
    conv(l) = c_rmol::rmol * tl(l);
    glco2(l) = (al(l) * conv(l)) / (ca(l) - ci(l));
    gl(l) = ratio * glco2(l);
  }

  // Close the stomata if the conductance is below its minimum or the net photosynthesis is not positive
  for (int j = 1; j <= open_pts; ++j) {
    const int l = land_grid_index(j);
    if (gl(l) <= glmin_ft || al(l) <= 0.0) {
      gl(l) = glmin_ft;
      al(l) = -rd(l) * fsmc(l);
    }
  }

  // Closed stomata
  for (int j = 1; j <= clos_pts; ++j) {
    const int l = veg_index(clos_index(j));
    gl(l) = glmin_ft;
    al(l) = -rd(l) * fsmc(l);
  }
  (void)ci;
}

}  // namespace lfric::physics
