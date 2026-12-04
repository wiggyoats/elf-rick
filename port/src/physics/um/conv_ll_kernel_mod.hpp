// conv_ll_kernel_mod (UM convection)
#pragma once

#include <string>

#include "physics/um/f2c_rt.hpp"

namespace lfric::physics {

void conv_ll_code(int nlayers, double* dt_conv_p, double* dmv_conv_p, double* dmcl_conv_p, double* dcfl_conv_p, double* theta_star_p, double* m_v_p, double* m_cl_p, double* exner_in_wth_p, double* exner_in_w3_p, double* conv_rain_2d_p, int ndf_wth, int undf_wth, int* map_wth_p, int ndf_w3, int undf_w3, int* map_w3_p, int ndf_2d, int undf_2d, int* map_2d_p);

}  // namespace lfric::physics
