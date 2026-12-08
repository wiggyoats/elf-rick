// Kernels of the semi-implicit solver's reference-state operators (the field-only
// ones; see si_operators.cpp): each a functor carrying the Fortran kernel's
// metadata, with an operator() for one column, run by psy::invoke. They are
// templated on the precision of the fields they work on, as the Fortran
// kernels are (the solver's are r_solver).
#pragma once

#include <Kokkos_Core.hpp>

#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "science/coordinates.hpp"
#include "science/kernels.hpp"

namespace gungho_model::siop {

using lfric::r_def;
namespace psy = lfric::psy;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::GH_BASIS;
using psy::GH_DIFF_BASIS;
using psy::GH_EVALUATOR;
using psy::GH_INC;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_READWRITE;
using psy::GH_WRITE;
using psy::W2;
using psy::W3;
using psy::Wtheta;
using psy::field;
using psy::field_vector;

// multiplicity_kernel: counts how many cells share each dof.
template <class Real>
struct multiplicity_kernel {
  static constexpr const char* name = "multiplicity";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, ANY_SPACE(1)));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& f) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < f.ndf(); ++df) f(df, k) = f(df, k) + Real(1);
  }
};

// w2_normalisation_kernel: adds to each W2 dof one over the physical length
// of its basis function at its own node, shared between the cells that
// contain the dof. `transform` stands in for the kernel's geometry, topology,
// coord_system and scaled_radius scalars.
struct w2_normalisation_kernel {
  static constexpr const char* name = "w2_normalisation";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),                                // normalisation
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),           // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),       // panel_id
                                              field(GH_REAL, GH_READ, W2));                              // w2_multiplicity
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, GH_BASIS), psy::func(ANY_SPACE(9), GH_BASIS, GH_DIFF_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& normalisation,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                               const psy::in<>& w2_multiplicity, const psy::Basis& basis,
                               const psy::Basis& chi_basis, const psy::Basis& chi_diff_basis) const {
    namespace coords = lfric::coords;
    const int ndf = normalisation.ndf(), ndf_chi = chi.ndf();
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[lfric::kernels::max_ndf_chi], chi2_e[lfric::kernels::max_ndf_chi], chi3_e[lfric::kernels::max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int df = 0; df < ndf; ++df) {
        r_def jac[3][3], dj;
        coords::pointwise_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                              chi_diff_basis, df, jac, dj);
        // JTJ = MATMUL(TRANSPOSE(J), J) and Jv = MATMUL(JTJ, v): both are
        // summed in order with fused multiply-adds (measured).
        r_def jtj[3][3], jv[3];
        for (int a = 0; a < 3; ++a)
          for (int b = 0; b < 3; ++b) {
            r_def s = 0.0;
            for (int l = 0; l < 3; ++l) s = coords::matmul_step(s, jac[l][a], jac[l][b]);
            jtj[a][b] = s;
          }
        for (int a = 0; a < 3; ++a) {
          r_def s = 0.0;
          for (int b = 0; b < 3; ++b) s = coords::matmul_step(s, jtj[a][b], basis(b, df, df));
          jv[a] = s;
        }
        r_def dot = 0.0;
        for (int a = 0; a < 3; ++a) dot = dot + jv[a] * basis(a, df, df);
        const r_def norm = psy::sqrt(dot) / w2_multiplicity(df, k);
        normalisation(df, k) = normalisation(df, k) + norm;
      }
    }
  }
};

// sort_ref_kernel: makes a column of the reference potential temperature
// increase with height (an insertion sort).
template <class Real>
struct sort_ref_kernel {
  static constexpr const char* name = "sort_ref";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READWRITE, Wtheta));
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& theta_ref) const {
    for (int k = 1; k <= col.nlayers; ++k) {
      const Real theta_k = theta_ref(0, k);
      int kcnt = k;
      while (theta_ref(0, kcnt - 1) > theta_k) {
        theta_ref(0, kcnt) = theta_ref(0, kcnt - 1);
        kcnt = kcnt - 1;
        if (kcnt == 0) break;
      }
      theta_ref(0, kcnt) = theta_k;
    }
  }
};

// mg_flux_kernel (used whenever l_multigrid is set): the reference density at
// each W2 node as half of each neighbouring cell's value, added.
template <class Real>
struct mg_flux_kernel {
  static constexpr const char* name = "mg_flux";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),            // flux
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)));  // q
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& flux, const psy::in<Real>& q,
                               const psy::Basis& basis_q) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < flux.ndf(); ++df) {
        Real q_at_node = 0;
        for (int df_q = 0; df_q < q.ndf(); ++df_q)
          q_at_node = q_at_node + q(df_q, k) * static_cast<Real>(basis_q(0, df_q, df));
        flux(df, k) = flux(df, k) + Real(0.5) * q_at_node;
      }
  }
};

// sample_flux_kernel: the flux of a field q at each W2 node, with the
// mean over the cells that share it (the reciprocal multiplicity).
template <class Real>
struct sample_flux_kernel {
  static constexpr const char* name = "sample_flux";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),             // flux
                                              field(GH_REAL, GH_READ, W2),            // u
                                              field(GH_REAL, GH_READ, W2),            // rmultiplicity
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)));  // q
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(1), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& flux, const psy::in<Real>& u,
                               const psy::in<Real>& rmultiplicity, const psy::in<Real>& q,
                               const psy::Basis& basis_q) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < flux.ndf(); ++df) {
        Real q_at_node = 0;
        for (int df_q = 0; df_q < q.ndf(); ++df_q)
          q_at_node = q_at_node + q(df_q, k) * static_cast<Real>(basis_q(0, df_q, df));
        flux(df, k) = flux(df, k) + u(df, k) * q_at_node * rmultiplicity(df, k);
      }
  }
};

// sample_w3_to_wtheta_kernel (solver precision): a W3 field at the Wtheta
// nodes by linear interpolation in height, in log space at the top when both
// values are positive. The weights are differences of the (r_def) heights
// rounded to the field's precision.
template <class Real>
struct sample_w3_to_wtheta_kernel {
  static constexpr const char* name = "sample_w3_to_wtheta";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),   // field_wt
                                              field(GH_REAL, GH_READ, W3),        // field_w3
                                              field(GH_REAL, GH_READ, Wtheta),    // height_wt
                                              field(GH_REAL, GH_READ, W3));       // height_w3
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<Real>& field_wt,
                               const psy::in<Real>& field_w3, const psy::in<>& height_wt,
                               const psy::in<>& height_w3) const {
    Real denom = static_cast<Real>(height_w3(0, 1) - height_w3(0, 0));
    Real upper = static_cast<Real>(height_wt(0, 0) - height_w3(0, 0));
    Real lower = static_cast<Real>(height_w3(0, 1) - height_wt(0, 0));
    field_wt(0, 0) = upper / denom * field_w3(0, 1) + lower / denom * field_w3(0, 0);
    for (int k = 1; k < col.nlayers; ++k) {
      denom = static_cast<Real>(height_w3(0, k) - height_w3(0, k - 1));
      upper = static_cast<Real>(height_wt(0, k) - height_w3(0, k - 1));
      lower = static_cast<Real>(height_w3(0, k) - height_wt(0, k));
      field_wt(0, k) = upper / denom * field_w3(0, k) + lower / denom * field_w3(0, k - 1);
    }
    const int k = col.nlayers;
    denom = static_cast<Real>(height_w3(0, k - 1) - height_w3(0, k - 2));
    upper = static_cast<Real>(height_wt(0, k) - height_w3(0, k - 2));
    lower = static_cast<Real>(height_w3(0, k - 1) - height_wt(0, k));
    Real top;
    if (field_w3(0, k - 1) > Real(0) && field_w3(0, k - 2) > Real(0)) {
      const Real log_top = upper / denom * Kokkos::log(field_w3(0, k - 1)) +
                           lower / denom * Kokkos::log(field_w3(0, k - 2));
      top = Kokkos::exp(log_top);
    } else {
      top = upper / denom * field_w3(0, k - 1) + lower / denom * field_w3(0, k - 2);
    }
    field_wt(0, k) = top;
  }
};

// sample_field_kernel: adds a W3 field, evaluated at each Wtheta node and
// weighted by the node's reciprocal multiplicity, to the Wtheta field.
template <class Real>
struct sample_field_kernel {
  static constexpr const char* name = "sample_field";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, ANY_SPACE(1)),    // field_1
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),   // rmultiplicity
                                              field(GH_REAL, GH_READ, ANY_SPACE(2)));  // field_2
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(2), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<Real>& f1,
                               const psy::in<Real>& rmultiplicity, const psy::in<Real>& f2,
                               const psy::Basis& basis_2) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < f1.ndf(); ++df) {
        Real f_at_node = 0;
        for (int d2 = 0; d2 < f2.ndf(); ++d2) f_at_node = f_at_node + f2(d2, k) * static_cast<Real>(basis_2(0, d2, df));
        f1(df, k) = f1(df, k) + f_at_node * rmultiplicity(df, k);
      }
  }
};

}  // namespace gungho_model::siop
