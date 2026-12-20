// bl_lsp (UM boundary_layer/bl_lsp.f90): remove ice from Tl and qT in the boundary layer.
#pragma once

#include "physics/um/farray.hpp"

namespace lfric::physics {

// n = tdims%i_end (i_start = 1); arrays are (n, bl_levels).
void bl_lsp(int n, int bl_levels, V2<double> qcf, V2<double> q, V2<double> t);

}  // namespace lfric::physics
