// leaf (JULES jules/science/surface/leaf_jls_mod.f90): leaf-level net photosynthesis and stomatal
// conductance from the co-limited rates.
//
// Not ported (throws): photo_farquhar, l_o3_damage (flux_o3 / fo3 are then never touched; o3mol unused).
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

void leaf(int clos_pts, int ft, int land_field, int open_pts, int pft_photo_model, int veg_pts, V1<int> clos_index,
          V1<int> open_index, V1<int> veg_index, V1<double> ca, V1<double> ci, V1<double> fsmc, V1<double> o3mol,
          V1<double> ra, V1<double> tl, V1<double> wcarb, V1<double> wexpt, V1<double> wlite, V1<double> rd,
          V1<double> al, V1<double> flux_o3, V1<double> fo3, V1<double> gl);

}  // namespace lfric::physics
