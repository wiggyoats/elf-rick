// split_w2_field_kernel_mod and combine_w2_field_kernel_mod (lfric_core
// inter_function_space): the horizontal and vertical parts of a W2 field and
// their inverse, shared by the FFSL transport, the consistent wind and the
// semi-implicit solver. Real is the precision of the fields (r_def, or the
// solver's r_solver).
#pragma once

#include <Kokkos_Core.hpp>

#include "applications/gungho_model/ffsl.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"

namespace gungho_model::sci_k {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::CELL_COLUMN;
using psy::GH_INTEGER;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::W2;
using psy::W2H;
using psy::W2V;
using psy::field;

// split_w2_field_kernel: the horizontal and vertical parts of a W2 field. At
// lowest order only the faces the selectors give this cell are copied (each
// shared face is written by one cell); above it every dof is.
template <class Real = r_def>
struct split_w2_field_kernel {
  static constexpr const char* name = "split_w2_field";
  static constexpr bool coloured = true;  // above lowest order a W2H dof is written by each cell that has it
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // uv
                                              field(GH_REAL, GH_WRITE, W2V),                          // w
                                              field(GH_REAL, GH_READ, W2),                            // uvw
                                              field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),  // selector_ew
                                              field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));  // selector_ns
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& uv, const psy::out<Real>& w,
                               const psy::in<Real>& uvw, const psy::in<int>& face_selector_ew,
                               const psy::in<int>& face_selector_ns) const {
    const int nlayers = col.nlayers;
    const int ndf_w2h = uv.ndf(), ndf_w2v = w.ndf();
    const bool lowest_order = uvw.ndf() == 6;
    const int ew = face_selector_ew(0, 0), ns = face_selector_ns(0, 0);
    const int hori_dofs_to_do = lowest_order ? psy::abs(ew) + psy::abs(ns) : ndf_w2h;
    for (int j = 1; j <= hori_dofs_to_do; ++j) {
      int df = face_from_face_selector(j, ew, ns);
      if (!lowest_order) df = j - 1;
      for (int k = 0; k < nlayers; ++k) uv(df, k) = uvw(df, k);
    }
    if (ndf_w2v == 2) {
      for (int k = 0; k <= nlayers; ++k) w(0, k) = uvw(4, k);
    } else {
      for (int df = 0; df < ndf_w2v; ++df)
        for (int k = 0; k < nlayers; ++k) w(df, k) = uvw(ndf_w2h + df, k);
    }
  }
};

// combine_w2_field_kernel: the inverse of split_w2_field_kernel.
template <class Real = r_def>
struct combine_w2_field_kernel {
  static constexpr const char* name = "combine_w2_field";
  static constexpr bool coloured = true;  // above lowest order a W2H dof is written by each cell that has it
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(2)),  // uvw
                                              field(GH_REAL, GH_READ, W2H),                           // uv
                                              field(GH_REAL, GH_READ, W2V),                           // w
                                              field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),  // selector_ew
                                              field(GH_INTEGER, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));  // selector_ns
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& uvw, const psy::in<Real>& uv,
                               const psy::in<Real>& w, const psy::in<int>& face_selector_ew,
                               const psy::in<int>& face_selector_ns) const {
    const int nlayers = col.nlayers;
    const int ndf_w2h = uv.ndf(), ndf_w2v = w.ndf();
    const bool lowest_order = uvw.ndf() == 6;
    const int ew = face_selector_ew(0, 0), ns = face_selector_ns(0, 0);
    const int hori_dofs_to_do = lowest_order ? psy::abs(ew) + psy::abs(ns) : ndf_w2h;
    for (int j = 1; j <= hori_dofs_to_do; ++j) {
      int df = face_from_face_selector(j, ew, ns);
      if (!lowest_order) df = j - 1;
      for (int k = 0; k < nlayers; ++k) uvw(df, k) = uv(df, k);
    }
    if (ndf_w2v == 2) {
      for (int k = 0; k <= nlayers; ++k) uvw(ndf_w2h, k) = w(0, k);
    } else {
      for (int df = 0; df < ndf_w2v; ++df)
        for (int k = 0; k < nlayers; ++k) uvw(ndf_w2h + df, k) = w(df, k);
    }
  }
};

}  // namespace gungho_model::sci_k
