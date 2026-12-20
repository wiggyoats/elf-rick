// Coordinate transforms, checked bit for bit against values produced by
// LFRic's own Fortran routines (reference/scripts/gen_coordinate_values.f90,
// gfortran 15.2 on an x86-64 CPU with FMA).
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstdint>
#include <cstring>

#include "components/science/coordinates.hpp"

using namespace lfric;
using namespace lfric::coords;

namespace {

std::uint64_t bits(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, sizeof b);
  return b;
}

// The stretch LFRic derives from a mesh file with no equatorial latitude:
// its missing-data value, converted from degrees to radians.
r_def missing_data_stretch() {
  const r_def e = degrees_to_radians * (-32768.0 * 32768.0);
  return std::sqrt((1.0 - std::sin(e)) / (1.0 + std::sin(e)));
}

struct Case {
  r_def lon, lat;
  std::uint64_t inv[3], abr[3], xyz[3], ll[2], js[9];
};

const Case cases[4] = {
    {0.3, 0.4,
     {0x40CC71B82C145CC1, 0x40B198FFE2C1E5C5, 0x40E7BF9882AAC5B3},
     {0xBFF4552E8777604C, 0x3FF7A7AAE74F9899, 0x40E8E33A9FBE76C9},
     {0x40CD2CA2C34B5615, 0x40E794046C7DDB8E, 0x40BC8209CE3AFDBD},
     {0x3FF4552E8777604B, 0x3FC25ABC3DB8050E},
     {0x3FDFC8D2605FA86A, 0xBF94FDB074D67130, 0x3FC305B8CABB98C7, 0xBF94FDB074D6712B, 0x3FDBF2FBFB3D35BA,
      0x3FDEBF3E51493D80, 0xBFD0E95F1F5409C3, 0xBFEB55D735A7A802, 0x3FBFB6796D059410}},
    {2.1, -0.7,
     {0xC0D40376589E19E9, 0x40E11C2AC9CF4184, 0x40DE19A4435F84EF},
     {0x3FEF7D1672EFCCDF, 0x3FF0AA5D0EEEC097, 0x40E8E33A9FBE76C9},
     {0xC0E8DC464570AB86, 0x0000000000000000, 0xC0B3F4758B5DA8BD},
     {0xC00921FB54442D18, 0xBFB9999999999999},
     {0x3FDBD82AE558B21D, 0x3C528556659386D4, 0xBFD4EAFF35BB4CDA, 0x3C528556659386D4, 0x3FD9BEE02E0D60EB,
      0xBC8712E731CA440B, 0x3FECA9F3F598D9C5, 0x3C9F9E3AE72C136D, 0x3FD01BD8FAE7007B}},
    {-1.2, 1.3,
     {0x4092228486FACD77, 0xC0A752A133CC6636, 0x40E8D6A2F8BBF7CC},
     {0x3FF831E0DDBA6A44, 0xBFD7BB208443E795, 0x40E8E33A9FBE76C9},
     {0x40BDC83D73AA6C5B, 0xC0E8A1CF6BF032CA, 0x40B3C587FE28D303},
     {0xBFF6BB94EDDDC6B2, 0x3FB9507DD9BB0466},
     {0x3FDEB8A757C3732D, 0x3F7C12C40D07C889, 0x3FB1E300DF17BD97, 0x3F7C12C40D07C88C, 0x3FDBE2A07631AA40,
      0xBFDD96594822AF98, 0xBFC125951C46FAAF, 0x3FEC5D04BD0157BE, 0x3FC23CE1C9CD8556}},
    {3.0, -1.5,
     {0xC0CD8A1D15C1CE20, 0x40A0D7D00793908A, 0xC0E7BE4F0AEF27AC},
     {0x4008C73DACE83021, 0x4006B86B7BAF9CB3, 0x40E8E33A9FBE76C5},
     {0x40CC6F359654765B, 0x40CC6F359654765C, 0x40E6FAED1C4196F5},
     {0x3FE921FB54442D19, 0x3FF288DC39921EED},
     {0x3FF8D85B4FB5DA5E, 0xBFEDC3832AEE7E77, 0x3FE269FB965DAE4D, 0xBFEDC3832AEE7E75, 0x3FF8D85B4FB5DA5E,
      0x3FE269FB965DAE4E, 0xBFF92A4756B99AA7, 0xBFF92A4756B99AA7, 0x3FF1499F0963118A}}};

}  // namespace

TEST_CASE("The missing-data stretch factor matches the Fortran") {
  CHECK(bits(degrees_to_radians * (-32768.0 * 32768.0)) == 0xC171DF46A2529D39);
  CHECK(bits(missing_data_stretch()) == 0x4011536E69281BE4);
}

#ifndef LFRIC_PLAIN_MATMUL
TEST_CASE("Coordinate transforms reproduce LFRic's Fortran bit for bit") {
  const r_def s = missing_data_stretch();
  for (int t = 1; t <= 4; ++t) {
    const Case& c = cases[t - 1];
    const r_def rad = 50969.832;
    const r_def p[3] = {rad * std::cos(c.lon) * std::cos(c.lat), rad * std::sin(c.lon) * std::cos(c.lat),
                        rad * std::sin(c.lat)};
    r_def n[3];
    inverse_schmidt_transform_xyz(p, s, n);
    for (int i = 0; i < 3; ++i) CHECK(bits(n[i]) == c.inv[i]);

    const int panel = t % 6 + 1;
    r_def a, b, r;
    xyz2alphabetar(n[0], n[1], n[2], panel, a, b, r);
    CHECK(bits(a) == c.abr[0]);
    CHECK(bits(b) == c.abr[1]);
    CHECK(bits(r) == c.abr[2]);

    a = 0.2 * t - 0.5;
    b = 0.3 - 0.15 * t;
    r = 50969.832 + 100.0 * t;
    r_def x, y, z;
    alphabetar2xyz(a, b, r, panel, x, y, z);
    CHECK(bits(x) == c.xyz[0]);
    CHECK(bits(y) == c.xyz[1]);
    CHECK(bits(z) == c.xyz[2]);

    r_def lon, lat;
    xyz2ll(x, y, z, lon, lat);
    CHECK(bits(lon) == c.ll[0]);
    CHECK(bits(lat) == c.ll[1]);

    r_def js[3][3];
    jacobian_stretched(lon, lat, r, s, js);
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) CHECK(bits(js[i][j]) == c.js[i * 3 + j]);
  }
}
#endif

TEST_CASE("Cubed-sphere coordinates round-trip on every panel") {
  for (int panel = 1; panel <= 6; ++panel) {
    const r_def alpha = 0.31, beta = -0.42, radius = 6.0e6;
    r_def x, y, z, a, b, r;
    alphabetar2xyz(alpha, beta, radius, panel, x, y, z);
    CHECK(std::sqrt(x * x + y * y + z * z) == Catch::Approx(radius));
    xyz2alphabetar(x, y, z, panel, a, b, r);
    CHECK(a == Catch::Approx(alpha));
    CHECK(b == Catch::Approx(beta));
    CHECK(r == Catch::Approx(radius));
    // The panel rotation and its inverse undo each other.
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) {
        r_def s = 0.0;
        for (int l = 0; l < 3; ++l) s += panel_rot(i, l, panel) * inverse_panel_rot(l, j, panel);
        CHECK(s == (i == j ? 1.0 : 0.0));
      }
  }
}

TEST_CASE("The (alpha, beta, radius) Jacobian matches finite differences") {
  const r_def alpha = 0.2, beta = -0.35, radius = 5.0e4, h = 1.0e-6;
  for (int panel = 1; panel <= 6; ++panel) {
    r_def jac[3][3];
    jacobian_abr2XYZ(alpha, beta, radius, panel, jac);
    const r_def base[3] = {alpha, beta, radius};
    for (int col = 0; col < 3; ++col) {
      r_def plus[3] = {base[0], base[1], base[2]}, minus[3] = {base[0], base[1], base[2]};
      const r_def step = col == 2 ? 1.0e-2 : h;
      plus[col] += step;
      minus[col] -= step;
      r_def xp[3], xm[3];
      alphabetar2xyz(plus[0], plus[1], plus[2], panel, xp[0], xp[1], xp[2]);
      alphabetar2xyz(minus[0], minus[1], minus[2], panel, xm[0], xm[1], xm[2]);
      for (int row = 0; row < 3; ++row)
        CHECK(jac[row][col] == Catch::Approx((xp[row] - xm[row]) / (2.0 * step)).epsilon(1e-6).margin(1e-6));
    }
  }
}

TEST_CASE("An unstretched mesh has stretch factor one and an identity stretch Jacobian") {
  CHECK(std::sqrt((1.0 - std::sin(0.0)) / (1.0 + std::sin(0.0))) == 1.0);
  r_def js[3][3];
  jacobian_stretched(0.7, 0.3, 5.0e4, 1.0, js);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) CHECK(js[i][j] == Catch::Approx(i == j ? 1.0 : 0.0).margin(1e-12));
}
