// Mirror of mphys_psd_mod (UM): particle size distribution parameters.
#pragma once

namespace lfric::physics::mphys_psd_mod {

constexpr bool l_calcfall = true;
constexpr double cr = 386.8, dr = 0.67, c1r = 4845.1, d1r = 1.0, h1r = 195.0;
constexpr double c2r = -446.009, d2r = 0.782127, h2r = 4085.35;
constexpr double x2i = 0.0, x3i = 0.1222, x4i = 0.0, ri = 0.131, si = 1.88, ci0 = 14.3, di0 = 0.416;
constexpr double x2ic = 0.0, x3ic = 0.1222, x4ic = 0.0, ric = 0.131, sic = 1.88, cic0 = 74.5, dic0 = 0.640;
constexpr double x1gl = 5.0e25, x2gl = -4.0, x4gl = 2.5;
inline double x1g = x1gl, x2g = x2gl, x4g = x4gl;  // um_physics_init_mod: x1g = x1gl etc.
constexpr double x1gf = 7.9e9, x2gf = -2.58, x4gf = 0.0;
constexpr double ag = 261.8, bg = 3.0, cg = 253.0, dg = 0.734;

}  // namespace lfric::physics::mphys_psd_mod
