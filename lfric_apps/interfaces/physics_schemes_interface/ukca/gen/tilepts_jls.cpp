// tilepts_jls (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "interfaces/physics_schemes_interface/ukca/gen/tilepts_jls.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "ukca/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"
#include "jules/modules/jules_surface_mod.hpp"
#include "jules/modules/jules_surface_types_mod.hpp"

namespace lfric::physics::uk {

// tilepts (tilepts_jls.f90 lines 27-123)
void tilepts(int land_pts, double* frac_p, int* surft_pts_p, int* surft_index_p, lg* l_lice_point_p, lg* l_lice_surft_p) {
  using jules_surface_mod::all_tiles;
  using jules_surface_mod::l_elev_land_ice;
  using jules_surface_types_mod::ntype;
  using jules_surface_types_mod::ice;
  using jules_surface_types_mod::elev_ice;
  using jules_surface_types_mod::elev_rock;
  V2<double> frac{frac_p, 1, (land_pts), 1, (ntype)};
  V1<int> surft_pts{surft_pts_p, 1};
  V2<int> surft_index{surft_index_p, 1, (land_pts), 1, (ntype)};
  V1<lg> l_lice_point{l_lice_point_p, 1};
  V1<lg> l_lice_surft{l_lice_surft_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "TILEPTS";
  [[maybe_unused]] lg use_tile = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int c = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  { const int _e1 = ntype;
  for (n = 1; n <= _e1; ++n) {
    c = 0;
    l_lice_surft(n) = (((n == ice) || [&]() { for (int _i2 = 1; _i2 <= (25); ++_i2) if ((elev_ice[std::size_t((_i2) - 1)] == n)) return true; return false; }()));
    { const int _e3 = land_pts;
    for (l = 1; l <= _e3; ++l) {
      surft_index(l, n) = 0;
      if ((all_tiles == 0)) {
        use_tile = ((frac(l, n) > 0.0));
        if (((l_elev_land_ice && l_lice_point(l)) && l_lice_surft(n))) use_tile = true;
      } else {
        use_tile = true;
        if ((!l_lice_point(l))) {
          if ((l_lice_surft(n) || [&]() { for (int _i4 = 1; _i4 <= (25); ++_i4) if ((elev_rock[std::size_t((_i4) - 1)] == n)) return true; return false; }())) use_tile = false;
        } else {
          if ((!((l_lice_surft(n) || [&]() { for (int _i5 = 1; _i5 <= (25); ++_i5) if ((elev_rock[std::size_t((_i5) - 1)] == n)) return true; return false; }())))) use_tile = false;
        }
      }
      if (use_tile) {
        c = (c + 1);
        surft_index(c, n) = l;
      }
    } }
    surft_pts(n) = c;
  } }
  return;
}

}  // namespace lfric::physics::uk
