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


// ---------------------------------------------------------------------------
// Onion layers (lbc_method = 'onion_layer'): the cells of the blending zone numbered by their distance from the
// mesh's edge, and the masks and weights made from them (create_onion_layers and the onion-layer branches of
// limited_area_masks_alg_mod). On a non-periodic mesh a cell on the edge has a truncated cross stencil.

// create_edge_mask_kernel: 1 in the cells whose cross stencil of depth stencil_depth is incomplete.
struct create_edge_mask_kernel {
  static constexpr const char* name = "create_edge_mask";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_DISCONTINUOUS_SPACE(1)),                       // edge_mask
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(1), psy::STENCIL(psy::CROSS)),  // mask
                psy::scalar(psy::GH_INTEGER, psy::GH_READ));                                                     // stencil_depth
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& edge_mask, const psy::in_stencil<>& mask,
                               const int stencil_depth) const {
    if (mask.size() < 4 * stencil_depth + 1)
      for (int k = 0; k < col.nlayers; ++k)
        for (int df = 0; df < edge_mask.ndf(); ++df) edge_mask.data(mask.index(0, df) + k) = 1.0;
  }
};

// propagate_onion_layers_kernel: a cell next to a numbered cell takes its own number plus one.
struct propagate_onion_layers_kernel {
  static constexpr const char* name = "propagate_onion_layers";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_DISCONTINUOUS_SPACE(1)),                          // propagated
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(1), psy::STENCIL(psy::CROSS)));  // onion_layers
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& propagated,
                               const psy::in_stencil<>& onion_layers) const {
    r_def max_of_surrounding_cells = 0.0;
    for (int i = 1; i < onion_layers.size(); ++i) {
      const r_def v = onion_layers(i, 0, 0);
      if (v > max_of_surrounding_cells) max_of_surrounding_cells = v;  // max(a, b) as gfortran evaluates it
    }
    if (max_of_surrounding_cells > 0)
      for (int k = 0; k < col.nlayers; ++k)
        for (int df = 0; df < propagated.ndf(); ++df)
          propagated.data(onion_layers.index(0, df) + k) = onion_layers(0, df, k) + 1.0;
  }
};

// create_threshold_mask_kernel: flag_value in every dof of the cells whose reference value exceeds threshold.
struct create_threshold_mask_kernel {
  static constexpr const char* name = "create_threshold_mask";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),                 // threshold_mask
                psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_DISCONTINUOUS_SPACE(1)),    // reference_field
                psy::scalar(psy::GH_REAL, psy::GH_READ),                                     // threshold
                psy::scalar(psy::GH_REAL, psy::GH_READ));                                    // flag_value
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& threshold_mask, const psy::in<>& reference,
                               const r_def threshold, const r_def flag_value) const {
    if (reference(0, 0) > threshold)
      for (int k = 0; k < col.nlayers; ++k)
        for (int df = 0; df < threshold_mask.ndf(); ++df) threshold_mask(df, k) = flag_value;
  }
};

// The blending weights of the boundaries namelist (blending_weights, blending_weights_w2v), at most 32 of each.
struct BlendingWeights {
  int n = 0;
  r_def w[32] = {}, w2v[32] = {};
};

// set_blending_weights_kernel: a W3 or Wtheta cell in onion layer l gets blending_weights(depth - l + 1), else 0.
struct set_blending_weights_kernel {
  static constexpr const char* name = "set_blending_weights";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_DISCONTINUOUS_SPACE(1)),  // weights_field
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W3),                             // onion_layers
                psy::scalar(psy::GH_INTEGER, psy::GH_READ));                                 // depth
  static constexpr auto operates_on = psy::CELL_COLUMN;
  BlendingWeights bw;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& weights, const psy::in<>& onion_layers,
                               const int depth) const {
    const int onion_layer = static_cast<int>(onion_layers(0, 0));
    const r_def v = onion_layer > 0 ? bw.w[depth - onion_layer] : 0.0;
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < weights.ndf(); ++df) weights(df, k) = v;
  }
};

// set_blending_weights_w2_kernel: in onion layer l, the vertical dofs get blending_weights_w2v(depth - l + 1) and
// each horizontal dof min(1, itself + blending_weights(..)/2), or 1 on the mesh's edge (a branch of one cell).
struct set_blending_weights_w2_kernel {
  static constexpr const char* name = "set_blending_weights_w2";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_INC, psy::W2),                                  // weights_field
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W3, psy::STENCIL(psy::CROSS2D)),     // onion_layers
                psy::scalar(psy::GH_INTEGER, psy::GH_READ));                                     // depth
  static constexpr auto operates_on = psy::CELL_COLUMN;
  BlendingWeights bw;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& weights,
                               const psy::in_stencil2d<>& onion_layers, const int depth) const {
    const int onion_layer = static_cast<int>(onion_layers(0, 0, 0, 0));
    if (onion_layer > 0) {
      const int index = depth - onion_layer;  // 0-based
      for (int k = 0; k < col.nlayers; ++k)
        for (int df = 4; df < 6; ++df) weights(df, k) = bw.w2v[index];
      for (int k = 0; k < col.nlayers; ++k)
        for (int df = 0; df < 4; ++df) {
          if (onion_layers.size(df) == 1) {
            weights(df, k) = 1.0;
          } else {
            const r_def v = weights(df, k) + 0.5 * bw.w[index];
            weights(df, k) = v < 1.0 ? v : 1.0;  // min(1, v)
          }
        }
    }
  }
};

// create_boundary_mask_kernel (onion layers): 1 on the faces between onion layer boundary_inner_layer and the next
// layer out.
struct create_boundary_mask_kernel {
  static constexpr const char* name = "create_boundary_mask";
  static constexpr auto meta_args =
      psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::W2),                               // mask
                psy::field(psy::GH_REAL, psy::GH_READ, psy::W3, psy::STENCIL(psy::CROSS)),      // onion_layers
                psy::scalar(psy::GH_REAL, psy::GH_READ));                                       // boundary_inner_layer
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& mask, const psy::in_stencil<>& onion_layers,
                               const r_def boundary_inner_layer) const {
    const int onion_layer = static_cast<int>(onion_layers(0, 0, 0));
    if (onion_layer > 0 && onion_layers.size() > 4)
      for (int dir = 0; dir < 4; ++dir) {
        const int cell_next_layer = static_cast<int>(onion_layers(dir + 1, 0, 0));
        if (cell_next_layer == boundary_inner_layer + 1 && onion_layer == boundary_inner_layer)
          for (int k = 0; k < col.nlayers; ++k) mask(dir, k) = 1.0;
      }
  }
};

// splice_fields_kernel: field_A takes field_B's values in the cells whose onion layer exceeds threshold (every dof of
// the cell, on any space).
template <class Real = r_def>
struct splice_fields_kernel {
  static constexpr const char* name = "splice_fields";
  static constexpr auto meta_args = psy::args(psy::field(psy::GH_REAL, psy::GH_WRITE, psy::ANY_SPACE(1)),  // field_A
                                              psy::field(psy::GH_REAL, psy::GH_READ, psy::ANY_SPACE(1)),   // field_B
                                              psy::field(psy::GH_REAL, psy::GH_READ, psy::W3),             // onion_layers
                                              psy::scalar(psy::GH_REAL, psy::GH_READ));                    // threshold
  static constexpr auto operates_on = psy::CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& field_A, const psy::in<Real>& field_B,
                               const psy::in<>& onion_layers, const r_def threshold) const {
    if (onion_layers(0, 0) > threshold)
      for (int k = 0; k < col.nlayers; ++k)
        for (int df = 0; df < field_A.ndf(); ++df) field_A(df, k) = field_B(df, k);
  }
};

}  // namespace gungho_model::lam_masks
