// lsp_precfrac_checks_kernel_mod
#pragma once

#include <cstdint>

namespace lfric::physics {

void lsp_precfrac_checks_code(int32_t nlayers, const double* exner_w3, const double* mv, const double* ml,
                              const double* mi, const double* ms, const double* mr, const double* mg,
                              double* precfrac_wth, int32_t ndf_w3, int32_t undf_w3, const int32_t* map_w3,
                              int32_t ndf_wth, int32_t undf_wth, const int32_t* map_wth, bool l_improve,
                              bool l_qcf2, bool l_qrain, bool l_qgraup, bool l_subgrid);

}  // namespace lfric::physics
