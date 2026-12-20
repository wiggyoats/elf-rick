// Coordinate transforms and Jacobians: ports of the parts of
// coord_transform_mod, sci_chi_transform_mod and sci_coordinate_jacobian_mod
// needed for Cartesian (xyz) and native cubed-sphere coordinates.
//
// Native coordinates are (alpha, beta, height): two equiangular angles on a
// panel of the cubed sphere and the height above the surface. A "stretched"
// mesh applies a Schmidt transform that moves resolution towards one pole.
// Rotated meshes are not ported.
//
// Everything here is callable from inside a Kokkos parallel loop. The
// arithmetic follows the Fortran operation for operation.
#pragma once

#include <Kokkos_Core.hpp>

#include <cmath>

#include <type_traits>

#include "infrastructure/constants.hpp"
#include "support/device_libm.hpp"

namespace lfric::coords {

inline constexpr r_def EPS = 2.220446049250313e-16;  // epsilon(1.0_r_def)

// How the coordinate fields map to physical space (LFRic's chi transforms).
struct ChiTransform {
  bool xyz = true;           // coordinate fields hold Cartesian x, y, z
  bool to_stretch = false;   // Schmidt-stretched mesh
  r_def stretch_factor = 1.0;
  r_def scaled_radius = 0.0;
  // A spherical mesh that is not periodic (a limited area) in native coordinates: chi holds longitude, latitude and
  // height in the mesh's own frame, rotated to the real one by rot when to_rotate (sci_chi_transform_mod).
  bool lonlat = false;
  bool to_rotate = false;
  r_def rot[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};  // chi2xyz_rot_mat (mesh_rotation_matrix of the north pole)
};

// PANEL_ROT_MATRIX(row, column, panel) and its inverse; panels are one-based.
KOKKOS_INLINE_FUNCTION r_def panel_rot(const int row, const int col, const int panel) {
  constexpr int m[6][3][3] = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}},  {{0, -1, 0}, {1, 0, 0}, {0, 0, 1}},
                              {{-1, 0, 0}, {0, 0, 1}, {0, 1, 0}}, {{0, 0, -1}, {-1, 0, 0}, {0, 1, 0}},
                              {{0, 0, -1}, {0, 1, 0}, {1, 0, 0}}, {{0, -1, 0}, {0, 0, 1}, {-1, 0, 0}}};
  return static_cast<r_def>(m[panel - 1][row][col]);
}
KOKKOS_INLINE_FUNCTION r_def inverse_panel_rot(const int row, const int col, const int panel) {
  constexpr int m[6][3][3] = {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}},  {{0, 1, 0}, {-1, 0, 0}, {0, 0, 1}},
                              {{-1, 0, 0}, {0, 0, 1}, {0, 1, 0}}, {{0, -1, 0}, {0, 0, 1}, {-1, 0, 0}},
                              {{0, 0, 1}, {0, 1, 0}, {-1, 0, 0}}, {{0, 0, -1}, {-1, 0, 0}, {0, 1, 0}}};
  return static_cast<r_def>(m[panel - 1][row][col]);
}

// One step of a Fortran MATMUL sum: sum + a*b.
//
// gfortran does not compile MATMUL inline at the optimisation levels LFRic's
// debug builds use; it calls its runtime library, which picks a routine for
// the CPU it is running on. On x86-64 CPUs with AVX2 and FMA that routine
// fuses each multiply and add into one rounding. To match the Fortran there,
// the port does the same. Define LFRIC_PLAIN_MATMUL to round the product and
// the sum separately instead (what the library does on CPUs without FMA).
template <class Real>
KOKKOS_INLINE_FUNCTION Real matmul_step(const Real sum, const Real a, const Real b) {
#ifdef LFRIC_PLAIN_MATMUL
  return sum + a * b;
#else
  return Kokkos::fma(a, b, sum);
#endif
}

// One element of MATMUL(TRANSPOSE(a), x): the sum over i < n of a(i) * b(i).
// For a transposed first argument gfortran's library takes a different loop,
// which the compiler vectorised when the library was built. On the machine
// the reference ran on (an AMD CPU, where the library picks its 128-bit AVX
// and FMA variant) that loop sums short vectors in order with fused
// multiply-adds, as matmul_step does, and longer ones in two lanes: even and
// odd terms are accumulated separately with ordinary products and sums, the
// lanes are added, and a last odd term is added with a fused multiply-add.
// "Longer" starts at 3 terms in double precision and 10 in single. This was
// measured (see JOURNAL.md, Finding 6), not taken from the library's source,
// for 1 to 17 terms.
template <class Real, class A, class B>
KOKKOS_INLINE_FUNCTION Real matmul_transposed_dot(const int n, const A& a, const B& b) {
#ifdef LFRIC_PLAIN_MATMUL
  Real s = 0;
  for (int i = 0; i < n; ++i) s = s + a(i) * b(i);
  return s;
#else
  const int two_lane_from = sizeof(Real) == 8 ? 3 : 10;
  if (n < two_lane_from) {
    Real s = 0;
    for (int i = 0; i < n; ++i) s = Kokkos::fma(static_cast<Real>(a(i)), static_cast<Real>(b(i)), s);
    return s;
  }
  Real lane[2] = {0, 0};
  const int paired = n - n % 2;
  for (int i = 0; i < paired; ++i) {
    const Real product = static_cast<Real>(a(i)) * static_cast<Real>(b(i));
    lane[i % 2] = lane[i % 2] + product;
  }
  Real s = lane[0] + lane[1];
  if (paired < n) s = Kokkos::fma(static_cast<Real>(a(n - 1)), static_cast<Real>(b(n - 1)), s);
  return s;
#endif
}

// c = a b, each element accumulated in index order from zero, as MATMUL does.
KOKKOS_INLINE_FUNCTION void matmul3(const r_def a[3][3], const r_def b[3][3], r_def c[3][3]) {
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      r_def s = 0.0;
      for (int l = 0; l < 3; ++l) s = matmul_step(s, a[i][l], b[l][j]);
      c[i][j] = s;
    }
}

// Port of xyz2alphabetar.
KOKKOS_INLINE_FUNCTION void xyz2alphabetar(const r_def x, const r_def y, const r_def z, const int panel, r_def& alpha,
                                           r_def& beta, r_def& radius) {
  const r_def global[3] = {x, y, z};
  radius = Kokkos::sqrt(x * x + y * y + z * z);
  r_def p[3];
  for (int i = 0; i < 3; ++i) {
    r_def s = 0.0;
    for (int j = 0; j < 3; ++j) s = matmul_step(s, inverse_panel_rot(i, j, panel), global[j]);
    p[i] = s;
  }
  alpha = lfric::dlibm::atan2(p[1], p[0]);
  beta = lfric::dlibm::atan2(p[2], p[0]);
}

// Port of alphabetar2xyz.
KOKKOS_INLINE_FUNCTION void alphabetar2xyz(const r_def alpha, const r_def beta, const r_def radius, const int panel,
                                           r_def& x, r_def& y, r_def& z) {
  const r_def tan_a = lfric::dlibm::tan(alpha), tan_b = lfric::dlibm::tan(beta);
  const r_def panel_rho = Kokkos::sqrt(1.0 + tan_a * tan_a + tan_b * tan_b);
  const r_def scale = radius / panel_rho;
  const r_def p[3] = {scale * 1.0, scale * tan_a, scale * tan_b};
  r_def g[3];
  for (int i = 0; i < 3; ++i) {
    r_def s = 0.0;
    for (int j = 0; j < 3; ++j) s = matmul_step(s, panel_rot(i, j, panel), p[j]);
    g[i] = s;
  }
  x = g[0];
  y = g[1];
  z = g[2];
}

// Port of xyz2ll.
KOKKOS_INLINE_FUNCTION void xyz2ll(const r_def x, const r_def y, const r_def z, r_def& longitude, r_def& latitude) {
  if (x == 0.0) {
    longitude = y >= 0.0 ? 0.5 * PI : -0.5 * PI;
  } else {
    longitude = lfric::dlibm::atan(y / x);
    if (x < 0.0) longitude = y > 0.0 ? longitude + PI : longitude - PI;
  }
  const r_def radius = Kokkos::sqrt(x * x + y * y);
  if (radius <= EPS) {
    latitude = z > 0.0 ? 0.5 * PI : -0.5 * PI;
    longitude = 0.0;
  } else {
    latitude = lfric::dlibm::atan(z / radius);
  }
}

// Port of llr2xyz.
KOKKOS_INLINE_FUNCTION void llr2xyz(const r_def longitude, const r_def latitude, const r_def radius, r_def& x, r_def& y,
                                    r_def& z) {
  const r_def sin_long = lfric::dlibm::sin(longitude), cos_long = lfric::dlibm::cos(longitude);
  const r_def sin_latitude = lfric::dlibm::sin(latitude), cos_latitude = lfric::dlibm::cos(latitude);
  x = radius * cos_long * cos_latitude;
  y = radius * sin_long * cos_latitude;
  z = radius * sin_latitude;
}

// MATMUL(a, v) for a 3 x 3 matrix and a vector, each element summed in index order.
KOKKOS_INLINE_FUNCTION void matvec3(const r_def a[3][3], const r_def v[3], r_def out[3]) {
  for (int i = 0; i < 3; ++i) {
    r_def s = 0.0;
    for (int l = 0; l < 3; ++l) s = matmul_step(s, a[i][l], v[l]);
    out[i] = s;
  }
}

// Port of mesh_rotation_matrix (coord_transform_mod): the rotation taking the mesh's frame to one whose north pole is
// at (lon_N, lat_N).
inline void mesh_rotation_matrix(const r_def lon_N, const r_def lat_N, r_def rotation_matrix[3][3]) {
  r_def rot_about_pole[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, rot_pole[3][3];
  if (std::fabs(lon_N) > 0.0001) {
    rot_about_pole[0][0] = -lfric::dlibm::cos(lon_N);
    rot_about_pole[0][1] = lfric::dlibm::sin(lon_N);
    rot_about_pole[1][0] = -lfric::dlibm::sin(lon_N);
    rot_about_pole[1][1] = -lfric::dlibm::cos(lon_N);
    rot_about_pole[2][2] = 1.0;
  } else {
    rot_about_pole[0][0] = 1.0;
    rot_about_pole[1][1] = 1.0;
    rot_about_pole[2][2] = 1.0;
  }
  const r_def sl = lfric::dlibm::sin(lon_N), cl = lfric::dlibm::cos(lon_N), sp = lfric::dlibm::sin(lat_N), cp = lfric::dlibm::cos(lat_N);
  rot_pole[0][0] = sp + (1.0 - sp) * (sl * sl);
  rot_pole[0][1] = -sl * cl * (1.0 - sp);
  rot_pole[0][2] = cl * cp;
  rot_pole[1][0] = -sl * cl * (1.0 - sp);
  rot_pole[1][1] = sp + (1.0 - sp) * (cl * cl);
  rot_pole[1][2] = sl * cp;
  rot_pole[2][0] = -cl * cp;
  rot_pole[2][1] = -sl * cp;
  rot_pole[2][2] = sp;
  matmul3(rot_pole, rot_about_pole, rotation_matrix);
}

// Port of inverse_schmidt_transform_xyz: physical position -> unstretched position.
KOKKOS_INLINE_FUNCTION void inverse_schmidt_transform_xyz(const r_def p[3], const r_def stretch, r_def native[3]) {
  const r_def one = 1.0, s2 = stretch * stretch;
  const r_def radius = Kokkos::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
  native[2] = radius * ((one + s2) * p[2] / radius - (one - s2)) / (one + s2 - (one - s2) * p[2] / radius);
  const r_def top = Kokkos::max(radius * radius - p[2] * p[2], r_def(EPS));
  const r_def bottom = Kokkos::max(radius * radius - native[2] * native[2], r_def(EPS));
  const r_def psi = Kokkos::sqrt(top / bottom);
  native[0] = p[0] / psi;
  native[1] = p[1] / psi;
}

// Port of jacobian_abr2XYZ: derivative of Cartesian position with respect to
// (alpha, beta, radius).
KOKKOS_INLINE_FUNCTION void jacobian_abr2XYZ(const r_def alpha, const r_def beta, const r_def radius, const int panel,
                                             r_def jac[3][3]) {
  const r_def ta = lfric::dlibm::tan(alpha), tb = lfric::dlibm::tan(beta);
  const r_def panel_rho = Kokkos::sqrt(1.0 + ta * ta + tb * tb);
  const r_def rho2 = panel_rho * panel_rho;
  r_def j[3][3];
  j[0][0] = -ta * (1.0 + ta * ta);
  j[1][0] = (1.0 + tb * tb) * (1.0 + ta * ta);
  j[2][0] = -ta * tb * (1.0 + ta * ta);
  j[0][1] = -tb * (1.0 + tb * tb);
  j[1][1] = -ta * tb * (1.0 + tb * tb);
  j[2][1] = (1.0 + ta * ta) * (1.0 + tb * tb);
  j[0][2] = rho2 / radius;
  j[1][2] = ta * rho2 / radius;
  j[2][2] = tb * rho2 / radius;
  const r_def factor = radius / (panel_rho * panel_rho * panel_rho);
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) j[r][c] = factor * j[r][c];
  r_def rot[3][3];
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) rot[r][c] = panel_rot(r, c, panel);
  matmul3(rot, j, jac);
}

// Ports of jacobian_llr2XYZ and jacobian_XYZ2llr.
KOKKOS_INLINE_FUNCTION void jacobian_llr2XYZ(const r_def longitude, const r_def latitude, const r_def radius,
                                             r_def jac[3][3]) {
  const r_def sin_lat = lfric::dlibm::sin(latitude), sin_lon = lfric::dlibm::sin(longitude);
  const r_def cos_lat = lfric::dlibm::cos(latitude), cos_lon = lfric::dlibm::cos(longitude);
  jac[0][0] = -radius * sin_lon * cos_lat;
  jac[1][0] = radius * cos_lon * cos_lat;
  jac[2][0] = 0.0;
  jac[0][1] = -radius * cos_lon * sin_lat;
  jac[1][1] = -radius * sin_lon * sin_lat;
  jac[2][1] = radius * cos_lat;
  jac[0][2] = cos_lon * cos_lat;
  jac[1][2] = sin_lon * cos_lat;
  jac[2][2] = sin_lat;
}
KOKKOS_INLINE_FUNCTION void jacobian_XYZ2llr(const r_def longitude, const r_def latitude, const r_def radius,
                                             r_def jac[3][3]) {
  const r_def tiny = 1.0e-15;
  const r_def sin_lat = lfric::dlibm::sin(latitude), sin_lon = lfric::dlibm::sin(longitude);
  const r_def cos_lat = lfric::dlibm::cos(latitude), cos_lon = lfric::dlibm::cos(longitude);
  const r_def safe_cos_lat = cos_lat + Kokkos::copysign(tiny, cos_lat);
  jac[0][0] = -sin_lon / (radius * safe_cos_lat);
  jac[0][1] = cos_lon / (radius * safe_cos_lat);
  jac[0][2] = 0.0;
  jac[1][0] = -cos_lon * sin_lat / radius;
  jac[1][1] = -sin_lon * sin_lat / radius;
  jac[1][2] = cos_lat / radius;
  jac[2][0] = cos_lon * cos_lat;
  jac[2][1] = sin_lon * cos_lat;
  jac[2][2] = sin_lat;
}

// Port of jacobian_stretched: the Jacobian of the Schmidt stretch at a point.
KOKKOS_INLINE_FUNCTION void jacobian_stretched(const r_def longitude, const r_def latitude, const r_def radius,
                                               const r_def stretch, r_def jac[3][3]) {
  const r_def one = 1.0, s2 = stretch * stretch;
  const r_def sin_lat = lfric::dlibm::sin(latitude);
  const r_def lat_stretched = lfric::dlibm::asin((one - s2 + (one + s2) * sin_lat) / (one + s2 + (one - s2) * sin_lat));
  const r_def psi = 2.0 * stretch / (one + s2 + (one - s2) * sin_lat);
  r_def to_llr[3][3], to_xyz[3][3];
  jacobian_XYZ2llr(longitude, latitude, radius, to_llr);
  for (int c = 0; c < 3; ++c) to_llr[1][c] = psi * to_llr[1][c];
  jacobian_llr2XYZ(longitude, lat_stretched, radius, to_xyz);
  matmul3(to_xyz, to_llr, jac);
}

// Port of pointwise_coordinate_jacobian: the Jacobian of the map from the
// reference cell to physical space at one evaluation point, and its
// determinant.
//   chi_*      - the cell's coordinate dofs
//   basis      - coordinate basis functions at the evaluation points,
//                indexed (component, df, point)
//   diff_basis - their derivatives, indexed (direction, df, point)
// Port of jacobian_abr2XYZ_vec: the same derivative as jacobian_abr2XYZ, with
// the factors grouped differently. LFRic uses this form inside loops over
// quadrature points; the two agree only to the last bit or two.
KOKKOS_INLINE_FUNCTION void jacobian_abr2XYZ_vec(const r_def alpha, const r_def beta, const r_def radius,
                                                 const int panel, r_def jac[3][3]) {
  const r_def ta = lfric::dlibm::tan(alpha), tb = lfric::dlibm::tan(beta);
  const r_def tan_ab = ta * tb;
  const r_def tan_aa_p1 = 1.0 + ta * ta, tan_bb_p1 = 1.0 + tb * tb;
  const r_def panel_rho = Kokkos::sqrt(1.0 + ta * ta + tb * tb);
  const r_def factor = radius / (panel_rho * panel_rho * panel_rho);
  const r_def oneoverrho = 1.0 / panel_rho;
  r_def j[3][3];
  j[0][0] = -ta * tan_aa_p1 * factor;
  j[1][0] = tan_bb_p1 * tan_aa_p1 * factor;
  j[2][0] = -tan_ab * tan_aa_p1 * factor;
  j[0][1] = -tb * tan_bb_p1 * factor;
  j[1][1] = -tan_ab * tan_bb_p1 * factor;
  j[2][1] = tan_aa_p1 * tan_bb_p1 * factor;
  j[0][2] = oneoverrho;
  j[1][2] = ta * oneoverrho;
  j[2][2] = tb * oneoverrho;
  r_def rot[3][3];
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) rot[r][c] = panel_rot(r, c, panel);
  matmul3(rot, j, jac);
}

template <class Basis>
KOKKOS_INLINE_FUNCTION void coordinate_jacobian_impl(const bool quadrature_form, const ChiTransform& t, const int ndf,
                                                     const r_def* chi_1, const r_def* chi_2, const r_def* chi_3,
                                                     const int panel, const Basis& basis, const Basis& diff_basis,
                                                     const int point, r_def jac[3][3], r_def& dj) {
  r_def ref[3][3];
  for (int r = 0; r < 3; ++r)
    for (int d = 0; d < 3; ++d) ref[r][d] = 0.0;
  for (int df = 0; df < ndf; ++df)
    for (int dir = 0; dir < 3; ++dir) {
      ref[0][dir] = ref[0][dir] + chi_1[df] * diff_basis(dir, df, point);
      ref[1][dir] = ref[1][dir] + chi_2[df] * diff_basis(dir, df, point);
      ref[2][dir] = ref[2][dir] + chi_3[df] * diff_basis(dir, df, point);
    }

  if (t.xyz) {
    for (int r = 0; r < 3; ++r)
      for (int d = 0; d < 3; ++d) jac[r][d] = ref[r][d];
  } else if (t.lonlat) {
    // native coordinates for a limited area domain on the sphere
    r_def longitude = 0.0, latitude = 0.0, radius = t.scaled_radius;
    for (int df = 0; df < ndf; ++df) {
      longitude = longitude + chi_1[df] * basis(0, df, point);
      latitude = latitude + chi_2[df] * basis(0, df, point);
      radius = radius + chi_3[df] * basis(0, df, point);
    }
    r_def sph[3][3];
    jacobian_llr2XYZ(longitude, latitude, radius, sph);
    matmul3(sph, ref, jac);
    if (t.to_rotate) {
      r_def tmp[3][3];
      matmul3(t.rot, jac, tmp);
      for (int r = 0; r < 3; ++r)
        for (int d = 0; d < 3; ++d) jac[r][d] = tmp[r][d];
    }
  } else {
    r_def alpha = 0.0, beta = 0.0, radius = t.scaled_radius;
    for (int df = 0; df < ndf; ++df) {
      alpha = alpha + chi_1[df] * basis(0, df, point);
      beta = beta + chi_2[df] * basis(0, df, point);
      radius = radius + chi_3[df] * basis(0, df, point);
    }
    r_def sph[3][3];
    if (quadrature_form)
      jacobian_abr2XYZ_vec(alpha, beta, radius, panel, sph);
    else
      jacobian_abr2XYZ(alpha, beta, radius, panel, sph);
    matmul3(sph, ref, jac);
    if (t.to_stretch) {
      r_def x, y, z, lon, lat, stretched[3][3], tmp[3][3];
      alphabetar2xyz(alpha, beta, radius, panel, x, y, z);
      xyz2ll(x, y, z, lon, lat);
      jacobian_stretched(lon, lat, radius, t.stretch_factor, stretched);
      matmul3(stretched, jac, tmp);
      for (int r = 0; r < 3; ++r)
        for (int d = 0; d < 3; ++d) jac[r][d] = tmp[r][d];
    }
  }
  dj = jac[0][0] * (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1]) -
       jac[0][1] * (jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0]) +
       jac[0][2] * (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]);
}

// Ports of chi2xyz (height above the surface in chi_3 on the sphere) and chir2xyz (radius in chi_3), for the
// transforms the port carries: Cartesian, cubed sphere (unstretched) and limited-area lon-lat (rotated).
KOKKOS_INLINE_FUNCTION void chir2xyz(const ChiTransform& t, const r_def chi_1, const r_def chi_2, const r_def chi_3,
                                     const int panel, r_def& x, r_def& y, r_def& z) {
  if (t.xyz) {
    x = chi_1;
    y = chi_2;
    z = chi_3;
  } else if (t.lonlat) {
    llr2xyz(chi_1, chi_2, chi_3, x, y, z);
    if (t.to_rotate) {
      const r_def v[3] = {x, y, z};
      r_def w[3];
      matvec3(t.rot, v, w);
      x = w[0];
      y = w[1];
      z = w[2];
    }
  } else {
    alphabetar2xyz(chi_1, chi_2, chi_3, panel, x, y, z);  // (callers refuse stretched meshes)
  }
}
KOKKOS_INLINE_FUNCTION void chi2xyz(const ChiTransform& t, const r_def chi_1, const r_def chi_2, const r_def chi_3,
                                    const int panel, r_def& x, r_def& y, r_def& z) {
  chir2xyz(t, chi_1, chi_2, t.xyz ? chi_3 : chi_3 + t.scaled_radius, panel, x, y, z);
}

// Port of pointwise_coordinate_jacobian (and the "evaluator" form): the
// Jacobian of the coordinate mapping at one point.
template <class Basis>
KOKKOS_INLINE_FUNCTION void pointwise_coordinate_jacobian(const ChiTransform& t, const int ndf, const r_def* chi_1,
                                                          const r_def* chi_2, const r_def* chi_3, const int panel,
                                                          const Basis& basis, const Basis& diff_basis, const int point,
                                                          r_def jac[3][3], r_def& dj) {
  coordinate_jacobian_impl(false, t, ndf, chi_1, chi_2, chi_3, panel, basis, diff_basis, point, jac, dj);
}

// Port of coordinate_jacobian's quadrature form, for one quadrature point.
template <class Basis>
KOKKOS_INLINE_FUNCTION void quadrature_coordinate_jacobian(const ChiTransform& t, const int ndf, const r_def* chi_1,
                                                           const r_def* chi_2, const r_def* chi_3, const int panel,
                                                           const Basis& basis, const Basis& diff_basis,
                                                           const int point, r_def jac[3][3], r_def& dj) {
  coordinate_jacobian_impl(true, t, ndf, chi_1, chi_2, chi_3, panel, basis, diff_basis, point, jac, dj);
}

// One element of a 3 x 3 MATMUL in single precision, as gfortran's library
// computes it on this machine (measured, JOURNAL.md): the first two products
// summed plainly, the third added with a fused multiply-add.
KOKKOS_INLINE_FUNCTION float matmul3_r32_element(const float a1, const float b1, const float a2, const float b2,
                                                 const float a3, const float b3) {
#ifdef LFRIC_PLAIN_MATMUL
  return a1 * b1 + a2 * b2 + a3 * b3;
#else
  return Kokkos::fma(a3, b3, a1 * b1 + a2 * b2);
#endif
}
KOKKOS_INLINE_FUNCTION void matmul3_r32(const float a[3][3], const float b[3][3], float c[3][3]) {
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) c[i][j] = matmul3_r32_element(a[i][0], b[0][j], a[i][1], b[1][j], a[i][2], b[2][j]);
}

// Port of jacobian_abr2XYZ_real32. Powers as gfortran -Og evaluates them
// (x**3 = x (x x)).
KOKKOS_INLINE_FUNCTION void jacobian_abr2XYZ_r32(const float alpha, const float beta, const float radius, const int panel,
                                                 float jac[3][3]) {
  const float ta = lfric::dlibm::tan(alpha), tb = lfric::dlibm::tan(beta);
  const float panel_rho = Kokkos::sqrt(1.0f + ta * ta + tb * tb);
  const float rho2 = panel_rho * panel_rho;
  float j[3][3];
  j[0][0] = -ta * (1.0f + ta * ta);
  j[1][0] = (1.0f + tb * tb) * (1.0f + ta * ta);
  j[2][0] = -ta * tb * (1.0f + ta * ta);
  j[0][1] = -tb * (1.0f + tb * tb);
  j[1][1] = -ta * tb * (1.0f + tb * tb);
  j[2][1] = (1.0f + ta * ta) * (1.0f + tb * tb);
  j[0][2] = rho2 / radius;
  j[1][2] = ta * rho2 / radius;
  j[2][2] = tb * rho2 / radius;
  const float factor = radius / (panel_rho * rho2);
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) j[r][c] = factor * j[r][c];
  float rot[3][3];
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) rot[r][c] = static_cast<float>(panel_rot(r, c, panel));
  matmul3_r32(rot, j, jac);
}

// Port of pointwise_coordinate_jacobian_real32 for native coordinates on
// the cubed sphere (unstretched, unrotated). basis and diff_basis are the
// single-precision coordinate basis at the evaluation points.
// It is a template on the solver precision: with a 64-bit solver
// (LFRIC_R_SOLVER_PRECISION_64) it runs in double precision, where only the
// Cartesian (planar) branch is ported so far.
template <class Real, class Basis>
KOKKOS_INLINE_FUNCTION void pointwise_coordinate_jacobian_r32(const Real scaled_radius, const int ndf, const Real* chi_1,
                                                              const Real* chi_2, const Real* chi_3, const int panel,
                                                              const Basis& basis, const Basis& diff_basis,
                                                              const int point, Real jac[3][3], Real& dj,
                                                              const bool planar = false) {
  Real ref[3][3];
  for (int r = 0; r < 3; ++r)
    for (int d = 0; d < 3; ++d) ref[r][d] = 0;
  for (int df = 0; df < ndf; ++df)
    for (int dir = 0; dir < 3; ++dir) {
      ref[0][dir] = ref[0][dir] + chi_1[df] * diff_basis(dir, df, point);
      ref[1][dir] = ref[1][dir] + chi_2[df] * diff_basis(dir, df, point);
      ref[2][dir] = ref[2][dir] + chi_3[df] * diff_basis(dir, df, point);
    }
  if (planar) {  // Cartesian coordinates (xyz or a planar mesh): jac is the reference Jacobian
    for (int r = 0; r < 3; ++r)
      for (int d = 0; d < 3; ++d) jac[r][d] = ref[r][d];
    dj = jac[0][0] * (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1]) -
         jac[0][1] * (jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0]) +
         jac[0][2] * (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]);
    return;
  }
  if constexpr (!std::is_same_v<Real, float>) {
    Kokkos::abort("pointwise_coordinate_jacobian: the 64-bit solver is ported on planar meshes only");
  } else {
    float alpha = 0.0f, beta = 0.0f, radius = scaled_radius;
    for (int df = 0; df < ndf; ++df) {
      alpha = alpha + chi_1[df] * basis(0, df, point);
      beta = beta + chi_2[df] * basis(0, df, point);
      radius = radius + chi_3[df] * basis(0, df, point);
    }
    float sph[3][3];
    jacobian_abr2XYZ_r32(alpha, beta, radius, panel, sph);
    matmul3_r32(sph, ref, jac);
  }
  dj = jac[0][0] * (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1]) -
       jac[0][1] * (jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0]) +
       jac[0][2] * (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]);
}

// Port of xyz2llr: Cartesian position to longitude, latitude and radius.
KOKKOS_INLINE_FUNCTION void xyz2llr(const r_def x, const r_def y, const r_def z, r_def& longitude, r_def& latitude,
                                    r_def& radius) {
  const r_def tol = 10.0e-8;
  if (x == 0.0) {
    longitude = y >= 0.0 ? 0.5 * PI : -0.5 * PI;
  } else {
    longitude = lfric::dlibm::atan(y / x);
    if (x < 0.0) longitude = y >= 0.0 ? longitude + PI : longitude - PI;
  }
  radius = Kokkos::sqrt(x * x + y * y);
  if (Kokkos::fabs(radius) < tol) {
    latitude = z > 0.0 ? 0.5 * PI : -0.5 * PI;
    longitude = 0.0;
  } else {
    latitude = lfric::dlibm::atan(z / radius);
  }
  radius = Kokkos::sqrt(x * x + y * y + z * z);
}

}  // namespace lfric::coords
