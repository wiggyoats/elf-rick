// urbanz0 and get_us (JULES jules/science/surface/urbanz0.f90, get_us.f90): MORUSES bulk roughness length for
// heat of the urban canyon and roof tiles.
#pragma once

namespace lfric::physics {

constexpr double z0m_mat = 0.05;  // urban_param_mod

// get_us: u_us is an input (INTENT(IN) in the Fortran); returns the bulk resistance rbulk.
double get_us(double u1, double v1, double bht, double hwr, double z0m, double z0t, double z1_u, double disp,
              double u_us);

// urbanz0: zth is left untouched when z0m - 1e-6 > ztm (the Fortran returns after printing an error).
void urbanz0(int n, double z1_uv, double z1_tq, double hgt, double hwr, double disp, double z0m, double ztm,
             double& zth);

}  // namespace lfric::physics
