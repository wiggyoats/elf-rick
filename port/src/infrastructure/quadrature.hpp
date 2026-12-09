// Quadrature: ports of quadrature_rule_gaussian_mod and quadrature_xyoz_mod.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "infrastructure/constants.hpp"

namespace lfric {

// Gauss-Legendre points and weights on [0, 1]: points[i], weights[i].
// Port of quadrature_rule_gaussian_type%quadrature_rule (Newton iteration on
// the Legendre polynomial, same operations in the same order).
inline void gaussian_rule(const int nqp_1d, std::vector<r_def>& points, std::vector<r_def>& weights) {
  constexpr r_def eps = 2.220446049250313e-16;
  points.assign(nqp_1d, 0.0);
  weights.assign(nqp_1d, 0.0);
  r_def z1 = 0.0;
  const int m = (nqp_1d + 1) / 2;
  for (int i = 1; i <= m; ++i) {
    r_def z = std::cos(PI * (i - 0.25) / (nqp_1d + 0.5));
    r_def pp = 1.0;
    while (std::fabs(z - z1) > eps) {
      r_def p1 = 1.0, p2 = 0.0;
      for (int j = 1; j <= nqp_1d; ++j) {
        const r_def p3 = p2;
        p2 = p1;
        p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
      }
      pp = nqp_1d * (z * p1 - p2) / (z * z - 1.0);
      z1 = z;
      z = z1 - p1 / pp;
    }
    points[i - 1] = -z;
    points[nqp_1d - i] = +z;
    weights[i - 1] = 2.0 / ((1.0 - z * z) * pp * pp);
    weights[nqp_1d - i] = weights[i - 1];
  }
  for (int i = 0; i < nqp_1d; ++i) {
    points[i] = 0.5 * (points[i] + 1.0);
    weights[i] = 0.5 * weights[i];
  }
}

// Gauss-Lobatto points and weights on [0, 1] (the end points are included).
// Port of quadrature_rule_gauss_lobatto_type%quadrature_rule.
inline void gauss_lobatto_rule(const int nqp_1d, std::vector<r_def>& points, std::vector<r_def>& weights) {
  constexpr r_def eps = 2.220446049250313e-16;
  const int n = nqp_1d;
  std::vector<r_def> x(n), x_old(n, 2.0);
  std::vector<std::vector<r_def>> p(n, std::vector<r_def>(n, 0.0));  // p[j][i]
  for (int i = 1; i <= n; ++i) x[i - 1] = std::cos(PI * static_cast<r_def>(n - i) / static_cast<r_def>(n - 1));
  const auto max_change = [&] {
    r_def m = 0.0;
    for (int j = 0; j < n; ++j) m = std::max(m, std::fabs(x[j] - x_old[j]));
    return m;
  };
  while (max_change() > eps) {
    x_old = x;
    for (int j = 0; j < n; ++j) {
      p[j][0] = 1.0;
      p[j][1] = x[j];
    }
    for (int i = 2; i <= n - 1; ++i)
      for (int j = 0; j < n; ++j)
        p[j][i] = (static_cast<r_def>(2 * i - 1) * x[j] * p[j][i - 1] - static_cast<r_def>(i - 1) * p[j][i - 2]) /
                  static_cast<r_def>(i);
    for (int j = 0; j < n; ++j)
      x[j] = x_old[j] - (x[j] * p[j][n - 1] - p[j][n - 2]) / (static_cast<r_def>(n) * p[j][n - 1]);
  }
  points.resize(n);
  weights.resize(n);
  for (int j = 0; j < n; ++j) {
    points[j] = 0.5 * (x[j] + 1.0);
    weights[j] = 0.5 * (2.0 / (static_cast<r_def>((n - 1) * n) * (p[j][n - 1] * p[j][n - 1])));
  }
}

using QuadratureRule = void (*)(int, std::vector<r_def>&, std::vector<r_def>&);

// A quadrature rule that is a product of a horizontal (xy) rule and a
// vertical (z) rule. Port of quadrature_xyoz_type.
struct QuadratureXYoZ {
  int np_xy = 0, np_z = 0;
  std::vector<r_def> points_x, points_y;  // per horizontal point
  std::vector<r_def> weights_xy;
  std::vector<r_def> points_z, weights_z;

  QuadratureXYoZ() = default;
  QuadratureXYoZ(const int np_x, const int np_y, const int np_z_in, const QuadratureRule rule = gaussian_rule)
      : np_xy(np_x * np_y), np_z(np_z_in) {
    std::vector<r_def> px, wx, py, wy;
    rule(np_x, px, wx);
    rule(np_y, py, wy);
    rule(np_z, points_z, weights_z);
    for (int i = 0; i < np_x; ++i)
      for (int j = 0; j < np_y; ++j) {
        points_x.push_back(px[i]);
        points_y.push_back(py[j]);
        weights_xy.push_back(wx[i] * wy[j]);
      }
  }
  int npoints() const { return np_xy * np_z; }
};

// Quadrature on the four side ("horizontal") faces W, S, E, N of the reference
// cell. Port of quadrature_face_type for horizontal faces only.
struct QuadratureFace {
  int np = 0;                                        // points per face
  std::vector<std::vector<std::array<r_def, 3>>> points;  // [face][point]
  std::vector<std::vector<r_def>> weights;           // [face][point]

  QuadratureFace() = default;
  // Port of quadrature_edge_type(np_1, horizontal_edges = .true., vertical_edges = .false., ...): the eight
  // horizontal edges, the four bottom ones (W, S, E, N, z = 0) then the four top ones (z = 1), with the
  // Gaussian points and weights of np_1 points along each.
  static QuadratureFace horizontal_edges(const int np_1) {
    QuadratureFace q(np_1, 1);
    std::vector<r_def> p1, w1;
    gaussian_rule(np_1, p1, w1);
    for (int edge = 0; edge < 4; ++edge) {
      for (auto& point : q.points[edge]) point[2] = 0.0;
      q.weights[edge] = w1;
    }
    for (int edge = 0; edge < 4; ++edge) {
      q.points.push_back(q.points[edge]);
      for (auto& point : q.points.back()) point[2] = 1.0;
      q.weights.push_back(w1);
    }
    return q;
  }

  QuadratureFace(const int np_1, const int np_2) : np(np_1 * np_2), points(4), weights(4) {
    std::vector<r_def> p1, w1, p2, w2;
    gaussian_rule(np_1, p1, w1);
    gaussian_rule(np_2, p2, w2);
    // Which horizontal coordinate varies along each face, and the value of
    // the one that does not (from the reference cell's bottom edges).
    const r_def variable_x[4] = {0.0, 1.0, 0.0, 1.0};
    const r_def face_x[4] = {0.0, 0.0, 1.0, 1.0};
    for (int face = 0; face < 4; ++face)
      for (int i = 0; i < np_1; ++i)
        for (int j = 0; j < np_2; ++j) {
          points[face].push_back({p1[i] * variable_x[face] + (1.0 - variable_x[face]) * face_x[face],
                                  p1[i] * (1.0 - variable_x[face]) + variable_x[face] * face_x[face], p2[j]});
          weights[face].push_back(w1[i] * w2[j]);
        }
  }
};

}  // namespace lfric
