#pragma once
#include <cstdint>

namespace lfric::physics {

// flexchem_bs1999_kernel_mod: flexchem_bs1999_code (arguments as the Fortran, one cell). The Burrows and Sharp (1999)
// equilibrium gas abundances of a hot Jupiter, from the pressure and temperature of every level of the column.
void flexchem_bs1999_code(int32_t nlayers, const double* pressure_in_wth, const double* temperature_in_wth, double* h2o,
                          double* co, double* ch4, double* nh3, double* h2, double* he, double* tio, double* vo, double* na,
                          double* k, double* li, double* rb, double* cs, int32_t ndf_wth, int32_t undf_wth,
                          const int32_t* map_wth);

}  // namespace lfric::physics
