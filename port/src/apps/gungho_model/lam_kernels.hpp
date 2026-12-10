// The limited-area mask kernels (kernel/limited_area/create_*mask*_kernel_mod) and nodal_coordinates_kernel, as
// psy::invoke kernels. Each mask kernel reads chi on Wchi with its basis at the nodes of the mask's space, takes
// the point's (ns, ew) = (y, x) in the bottom layer and writes one value to the node in every layer. The Fortran
// kernels' scalar arguments (the boxes and the rim widths) are members of the rules; the rules hold the Fortran's
// tests in its order. Only planar boundaries are ported (lam_initialise refuses spherical meshes), so the kernels'
// spherical xyz branch (atan2 of the point) is not carried.
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/kernel.hpp"
#include "infrastructure/kernel_metadata.hpp"

namespace gungho_model::lam_masks {

using lfric::r_def;
namespace psy = lfric::psy;

// The south, north, east and west coordinates of a boundary.
struct Box {
  r_def s, n, e, w;
};

// max(a, b, c, d) as gfortran evaluates MAX.
KOKKOS_INLINE_FUNCTION r_def max4(const r_def a, const r_def b, const r_def c, const r_def d) {
  r_def m = a;
  if (b > m) m = b;
  if (c > m) m = c;
  if (d > m) m = d;
  return m;
}

// create_w3mask_kernel (create_limited_area_mask): 1 inside the boundary, 0 outside.
struct create_w3mask {
  static constexpr const char* name = "create_w3mask";
  static constexpr psy::SpaceId space = psy::W3;
  Box bound;
  KOKKOS_INLINE_FUNCTION r_def operator()(const r_def ns, const r_def ew) const {
    const bool innerbox = ns > bound.s && ns < bound.n && ew > bound.w && ew < bound.e;
    r_def v = 1.0;
    if (!innerbox) v = 0.0;
    return v;
  }
};
struct create_wthetamask : create_w3mask {
  static constexpr const char* name = "create_wthetamask";
  static constexpr psy::SpaceId space = psy::Wtheta;
};

// create_w2mask_kernel: 0 on and outside the boundary in each direction that has a rim.
struct create_w2mask {
  static constexpr const char* name = "create_w2mask";
  static constexpr psy::SpaceId space = psy::W2;
  static constexpr r_def tol = 1.0e-9;
  Box bound;
  bool ns_on, ew_on;  // rim_width_ns >= 0, rim_width_ew >= 0
  KOKKOS_INLINE_FUNCTION r_def operator()(const r_def ns, const r_def ew) const {
    const bool ns_innerbox = ns > (bound.s + tol) && ns < (bound.n - tol);
    const bool ew_innerbox = ew > (bound.w + tol) && ew < (bound.e - tol);
    r_def v = 1.0;
    if (ns_on && !ns_innerbox) v = 0.0;
    if (ew_on && !ew_innerbox) v = 0.0;
    return v;
  }
};

// create_w2bmask_kernel (create_boundary_mask): 1 on the boundary's edges.
struct create_w2bmask {
  static constexpr const char* name = "create_w2bmask";
  static constexpr psy::SpaceId space = psy::W2;
  static constexpr r_def tol = 1.0e-15;
  Box bound;
  bool ns_on, ew_on;
  KOKKOS_INLINE_FUNCTION r_def operator()(const r_def ns, const r_def ew) const {
    r_def v = 0.0;
    if (ns_on && ew > (bound.w - tol) && ew < (bound.e + tol) &&
        (Kokkos::fabs(ns - bound.s) < tol || Kokkos::fabs(ns - bound.n) < tol))
      v = 1.0;
    if (ew_on && ns > (bound.s - tol) && ns < (bound.n + tol) &&
        (Kokkos::fabs(ew - bound.e) < tol || Kokkos::fabs(ew - bound.w) < tol))
      v = 1.0;
    return v;
  }
};

// create_w3mask_lbc_kernel (create_lbc_mask): 1 between the outer box and the rim.
struct create_w3mask_lbc {
  static constexpr const char* name = "create_w3mask_lbc";
  static constexpr psy::SpaceId space = psy::W3;
  Box outer, rim;
  KOKKOS_INLINE_FUNCTION r_def operator()(const r_def ns, const r_def ew) const {
    const bool outerbox = ns > outer.s && ns < outer.n && ew > outer.w && ew < outer.e;
    const bool innerbox = ns > rim.s && ns < rim.n && ew > rim.w && ew < rim.e;
    r_def v = 1.0;
    if (!outerbox) v = 0.0;
    if (innerbox) v = 0.0;
    return v;
  }
};
struct create_wthetamask_lbc : create_w3mask_lbc {
  static constexpr const char* name = "create_wthetamask_lbc";
  static constexpr psy::SpaceId space = psy::Wtheta;
};

// create_w2mask_lbc_kernel.
struct create_w2mask_lbc {
  static constexpr const char* name = "create_w2mask_lbc";
  static constexpr psy::SpaceId space = psy::W2;
  static constexpr r_def tol = 1.0e-9;
  Box outer, rim;
  bool ns_on, ew_on;
  KOKKOS_INLINE_FUNCTION r_def operator()(const r_def ns, const r_def ew) const {
    const bool ns_outerbox = ns >= (outer.s - tol) && ns <= (outer.n + tol);
    const bool ew_outerbox = ew >= (outer.w - tol) && ew <= (outer.e + tol);
    const bool ns_innerbox = ns > (rim.s + tol) && ns < (rim.n - tol);
    const bool ew_innerbox = ew > (rim.w + tol) && ew < (rim.e - tol);
    r_def v = 0.0;
    if (ns_on && !ns_innerbox) v = 1.0;
    if (ew_on && !ew_innerbox) v = 1.0;
    if (ns_on && !ns_outerbox) v = 0.0;
    if (ew_on && !ew_outerbox) v = 0.0;
    return v;
  }
};

// create_w3mask_blend_kernel (create_blend_mask): the blending weight between the rim and the blend box.
struct create_w3mask_blend {
  static constexpr const char* name = "create_w3mask_blend";
  static constexpr psy::SpaceId space = psy::W3;
  Box outer, rim, blend;
  KOKKOS_INLINE_FUNCTION r_def operator()(const r_def ns, const r_def ew) const {
    const bool outerbox = ns > outer.s && ns < outer.n && ew > outer.w && ew < outer.e;
    const bool innerbox = ns > rim.s && ns < rim.n && ew > rim.w && ew < rim.e;
    const bool blendbox = ns > blend.s && ns < blend.n && ew > blend.w && ew < blend.e;
    r_def v = 1.0;
    if (blendbox) {
      r_def wn = 0.0, ws = 0.0, we = 0.0, ww = 0.0;
      if ((blend.n - rim.n) != 0.0) wn = (ns - rim.n) / (blend.n - rim.n);
      if ((blend.e - rim.e) != 0.0) we = (ew - rim.e) / (blend.e - rim.e);
      if ((rim.s - blend.s) != 0.0) ws = (rim.s - ns) / (rim.s - blend.s);
      if ((rim.w - blend.w) != 0.0) ww = (rim.w - ew) / (rim.w - blend.w);
      v = v * max4(wn, we, ws, ww);
    }
    if (!outerbox) v = 0.0;
    if (innerbox) v = 0.0;
    return v;
  }
};
struct create_wthetamask_blend : create_w3mask_blend {
  static constexpr const char* name = "create_wthetamask_blend";
  static constexpr psy::SpaceId space = psy::Wtheta;
};

// create_w2mask_blend_kernel.
struct create_w2mask_blend {
  static constexpr const char* name = "create_w2mask_blend";
  static constexpr psy::SpaceId space = psy::W2;
  static constexpr r_def tol = 1.0e-15;
  Box outer, rim, blend;
  bool ns_on, ew_on;
  KOKKOS_INLINE_FUNCTION r_def operator()(const r_def ns, const r_def ew) const {
    const bool ns_outerbox = ns >= (outer.s - tol) && ns <= (outer.n + tol);
    const bool ew_outerbox = ew >= (outer.w - tol) && ew <= (outer.e + tol);
    const bool ns_innerbox = ns > (rim.s + tol) && ns < (rim.n - tol);
    const bool ew_innerbox = ew > (rim.w + tol) && ew < (rim.e - tol);
    const bool ns_blendbox = ns > (blend.s + tol) && ns < (blend.n - tol);
    const bool ew_blendbox = ew > (blend.w + tol) && ew < (blend.e - tol);
    r_def v = 0.0;
    if (ns_on && !ns_innerbox) v = 1.0;
    if (ew_on && !ew_innerbox) v = 1.0;
    r_def wn = 0.0, ws = 0.0, we = 0.0, ww = 0.0;
    if (ns_on && ns_blendbox) {
      if ((blend.n - rim.n) != 0.0) wn = (ns - rim.n) / (blend.n - rim.n);
      if ((rim.s - blend.s) != 0.0) ws = (rim.s - ns) / (rim.s - blend.s);
    }
    if (ew_on && ew_blendbox) {
      if ((blend.e - rim.e) != 0.0) we = (ew - rim.e) / (blend.e - rim.e);
      if ((rim.w - blend.w) != 0.0) ww = (rim.w - ew) / (rim.w - blend.w);
    }
    if (ns_blendbox || ew_blendbox) v = v * max4(wn, we, ws, ww);
    if (ns_on && !ns_blendbox) v = 1.0;
    if (ew_on && !ew_blendbox) v = 1.0;
    if (ns_on && !ns_outerbox) v = 0.0;
    if (ew_on && !ew_outerbox) v = 0.0;
    return v;
  }
};

// The mask kernels' common metadata and body: (mask, chi) with chi on Wchi and its basis evaluated at the nodes of
// the mask's space; the point in the bottom layer (k = 0) decides the value written to all layers.
template <class Rule>
struct mask_kernel {
  static constexpr const char* name = Rule::name;
  static constexpr auto meta_args = psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, Rule::space),  // mask
                                              psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::Wchi));  // chi
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::Wchi, psy::GH_BASIS));
  static constexpr auto gh_shape = psy::GH_EVALUATOR;
  static constexpr auto operates_on = psy::CELL_COLUMN;
  Rule rule;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& mask, const psy::in_vector<3>& chi,
                               const psy::Basis& chi_basis) const {
    for (int df1 = 0; df1 < mask.ndf(); ++df1) {
      r_def x1 = 0.0, x2 = 0.0;
      for (int df2 = 0; df2 < chi.ndf(); ++df2) {
        x1 = x1 + chi(0, df2, 0) * chi_basis(0, df2, df1);
        x2 = x2 + chi(1, df2, 0) * chi_basis(0, df2, df1);
      }
      const r_def v = rule(x2, x1);  // (query_value_ns, query_value_ew) = (y, x)
      for (int k = 0; k < col.nlayers; ++k) mask(df1, k) = v;
    }
  }
};

// sci_nodal_coordinates_kernel: the coordinates chi (on any space) evaluated at the nodes of another space.
struct nodal_coordinates_kernel {
  static constexpr const char* name = "nodal_coordinates";
  static constexpr auto meta_args = psy::args(psy::field_vector<3>(psy::GH_REAL, psy::GH_INC, psy::ANY_SPACE(1)),
                                              psy::field_vector<3>(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(9)));
  static constexpr auto meta_funcs = psy::funcs(psy::func(psy::ANY_SPACE(9), psy::GH_BASIS));
  static constexpr auto gh_shape = psy::GH_EVALUATOR;
  static constexpr auto operates_on = psy::CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout_vector<3>& nodal,
                               const psy::in_vector<3>& chi, const psy::Basis& basis_chi) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df_x = 0; df_x < nodal.ndf(); ++df_x) {
        r_def xyz[3] = {0.0, 0.0, 0.0};
        for (int df_chi = 0; df_chi < chi.ndf(); ++df_chi)
          for (int i = 0; i < 3; ++i) xyz[i] = xyz[i] + chi(i, df_chi, k) * basis_chi(0, df_chi, df_x);
        for (int i = 0; i < 3; ++i) nodal(i, df_x, k) = xyz[i];
      }
  }
};

}  // namespace gungho_model::lam_masks
