// Kernels of gungho_model's initial conditions (init_gungho_prognostics_alg and the
// algorithms it calls): each a functor carrying the Fortran kernel's metadata, with an
// operator() for one column (one dof for the DOF kernels), run by psy::invoke. Ports of
// the kernels named in each comment; see gungho_model.cpp for the algorithms that call them.
//
// What the Fortran kernels read from configuration modules (geometry, coord_system,
// test, scaled_radius, init_exner_bt, shallow, recip_epsilon, cloud) is a member of
// the functor, set by the algorithm; `transform` stands in for the kernels' geometry,
// topology, coord_system and scaled_radius, as in science/kernels.hpp.
//
// The analytic states (science/idealised.hpp) are plain host functions today, so a kernel
// that calls them is callable on the host only until they are marked LFRIC_KERNEL.
#pragma once

#include <Kokkos_Core.hpp>

#include <stdexcept>
#include <vector>

#include "apps/gungho_model/gungho_model.hpp"
#include "apps/gungho_model/height_continuous_kernel.hpp"
#include "apps/gungho_model/physics.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "science/builtins.hpp"
#include "science/coordinates.hpp"
#include "science/idealised.hpp"
#include "science/dynamics_kernels.hpp"
#include "science/fem_kernels.hpp"
#include "science/kernels.hpp"

namespace gungho_model::init {

using lfric::r_def;
namespace psy = lfric::psy;
using lfric::kernels::max_ndf_chi;
using psy::ANY_DISCONTINUOUS_SPACE;
using psy::ANY_SPACE;
using psy::CELL_COLUMN;
using psy::DOF;
using psy::GH_BASIS;
using psy::GH_EVALUATOR;
using psy::GH_INC;
using psy::GH_INTEGER;
using psy::GH_LOGICAL;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::W2;
using psy::W3;
using psy::Wtheta;
using psy::field;
using psy::field_vector;
using psy::scalar;

// chi2xyz: the coordinates of a point as Cartesian x, y, z.
LFRIC_KERNEL void chi2xyz(const lfric::coords::ChiTransform& t, const r_def coords[3], const int ipanel,
                                    r_def xyz[3]) {
  lfric::coords::chi2xyz(t, coords[0], coords[1], coords[2], ipanel, xyz[0], xyz[1], xyz[2]);
}

// height_discontinuous_kernel (core geometry): the height of each node above the planet's surface.
struct height_discontinuous_kernel {
  static constexpr const char* name = "height_discontinuous";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),  // height
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),       // chi
                                              scalar(GH_INTEGER, GH_READ),                           // geometry
                                              scalar(GH_INTEGER, GH_READ),                           // coord_system
                                              scalar(GH_REAL, GH_READ));                             // planet_radius
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& height, const psy::in_vector<3>& chi,
                               const int geometry, const int coord_system, const r_def planet_radius,
                               const psy::Basis& basis_chi) const {
    const bool is_spherical_xyz = geometry == geometry_spherical && coord_system == coord_system_xyz;
    for (int df_h = 0; df_h < height.ndf(); ++df_h)
      for (int k = 0; k < col.nlayers; ++k) {
        if (is_spherical_xyz) {
          r_def coord_1 = 0.0, coord_2 = 0.0, coord_3 = 0.0;
          for (int df_chi = 0; df_chi < chi.ndf(); ++df_chi) {
            const r_def basis_val = basis_chi(0, df_chi, df_h);
            coord_1 = coord_1 + chi(0, df_chi, k) * basis_val;
            coord_2 = coord_2 + chi(1, df_chi, k) * basis_val;
            coord_3 = coord_3 + chi(2, df_chi, k) * basis_val;
          }
          const r_def coord_radius = psy::sqrt(coord_1 * coord_1 + coord_2 * coord_2 + coord_3 * coord_3);
          height(df_h, k) = coord_radius - planet_radius;
        } else {
          height(df_h, k) = 0.0;
          for (int df_chi = 0; df_chi < chi.ndf(); ++df_chi) {
            const r_def basis_val = basis_chi(0, df_chi, df_h);
            height(df_h, k) = height(df_h, k) + chi(2, df_chi, k) * basis_val;
          }
        }
      }
  }
};

// initial_theta_kernel (gungho initialisation): the analytic potential temperature
// sampled at the Wtheta nodes.
struct initial_theta_kernel {
  static constexpr const char* name = "initial_theta";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),                       // theta
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),          // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));     // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;  // geometry, topology, coord_system, scaled_radius
  lfric::idealised::GravityWaveTest test;  // the idealised test (idealised_config)

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& theta, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const psy::Basis& chi_basis) const {
    const int ipanel = static_cast<int>(panel_id(0, 0));
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < theta.ndf(); ++df) {
        r_def coords[3] = {0.0, 0.0, 0.0}, xyz[3];
        for (int dfc = 0; dfc < chi.ndf(); ++dfc) {
          coords[0] = coords[0] + chi(0, dfc, k) * chi_basis(0, dfc, df);
          coords[1] = coords[1] + chi(1, dfc, k) * chi_basis(0, dfc, df);
          coords[2] = coords[2] + chi(2, dfc, k) * chi_basis(0, dfc, df);
        }
        chi2xyz(transform, coords, ipanel, xyz);
        theta(df, k) = lfric::idealised::analytic_temperature(test, xyz);
      }
    }
  }
};

// vert_balance_kernel (init_thermo_profile_alg): Newton iterations for the Exner pressure at each W3 level so the
// column is hydrostatic with the specified absolute temperature and/or relative humidity; theta and the vapour are
// set from the balanced Exner pressure, and Exner is written. The Fortran's automatic arrays (dz, g_local, wt,
// exner_itn) are rows of work views held by the kernel object, (cell, 0..nlayers). Where the Fortran logs an error
// (the iteration failing to converge), the kernel records the layer in `failed` (k + 1, the largest), for the
// algorithm to report. The settings of initial_temperature, planet, formulation and the idealised test the
// Fortran takes from modules are members.
struct vert_balance_kernel {
  static constexpr const char* name = "vert_balance";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),                        // theta
                                              field(GH_REAL, GH_WRITE, Wtheta),                        // mr_v
                                              field(GH_REAL, GH_WRITE, W3),                            // exner
                                              field(GH_REAL, GH_READ, Wtheta),                         // temp_specified
                                              field(GH_REAL, GH_READ, Wtheta),                         // vapour_specified
                                              field(GH_REAL, GH_READ, Wtheta),                         // height_wt
                                              field(GH_REAL, GH_READ, W3),                             // height_w3
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),         // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)));    // panel_id
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto gh_evaluator_targets = psy::spaces(Wtheta);
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  lfric::idealised::GravityWaveTest test;
  bool absolute, rh, shallow;  // temp_variable, vapour_variable, shallow
  r_def gravity, planet_radius, cp, p_zero, kappa, recip_epsilon;
  lfric::View<r_def**> dz, g_local, wt, exner_itn;  // (cell, 0..nlayers)
  lfric::View<int*> failed;                         // (0): the layer + 1 where the iteration failed, or 0

  LFRIC_KERNEL r_def calc_balance(const r_def exner_above, const r_def exner_below, r_def& theta, r_def& mr_v,
                                  const r_def temp_specified, const r_def vapour_specified, const r_def dzk,
                                  const r_def w, const r_def g) const {
    const r_def exner_theta = (1.0 - w) * exner_below + w * exner_above;
    r_def temp;
    if (!absolute) {
      theta = temp_specified;
      temp = theta * exner_theta;
    } else {
      temp = temp_specified;
      theta = temp / exner_theta;
    }
    if (!rh) {
      mr_v = vapour_specified;
    } else {
      const r_def p = p_zero * Kokkos::pow(exner_theta, 1.0 / kappa);
      mr_v = vapour_specified * qsaturation(temp, 0.01 * p);
    }
    const r_def theta_virtual = (1.0 + recip_epsilon * mr_v) * theta / (1.0 + mr_v);
    return g + cp * theta_virtual * (exner_above - exner_below) / dzk;
  }

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& theta, const psy::out<>& mr_v,
                               const psy::out<>& exner, const psy::in<>& temp_specified,
                               const psy::in<>& vapour_specified, const psy::in<>& height_wt,
                               const psy::in<>& height_w3, const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                               const psy::Basis& basis_chi_on_wt) const {
    const int nlayers = col.nlayers, c = col.cell;
    const r_def eps = 1.0e-5;
    const int nitns = 100;
    const r_def tol = 8.0 * Kokkos::Experimental::epsilon_v<r_def>;  // 8 * spacing(1.0)
    const int ipanel = static_cast<int>(panel_id(0, 0));
    const int wt_dof = 0;
    r_def coords[3] = {0.0, 0.0, 0.0}, xyz[3];
    for (int dfc = 0; dfc < chi.ndf(); ++dfc) {
      coords[0] = coords[0] + chi(0, dfc, 0) * basis_chi_on_wt(0, dfc, wt_dof);
      coords[1] = coords[1] + chi(1, dfc, 0) * basis_chi_on_wt(0, dfc, wt_dof);
      coords[2] = coords[2] + chi(2, dfc, 0) * basis_chi_on_wt(0, dfc, wt_dof);
    }
    chi2xyz(transform, coords, ipanel, xyz);
    exner_itn(c, 0) = lfric::idealised::analytic_pressure(test, xyz);
    for (int k = 0; k < nlayers; ++k) {
      if (shallow) {
        g_local(c, k) = gravity;
      } else {
        const r_def ratio = planet_radius / (planet_radius + height_wt(0, k));
        g_local(c, k) = gravity * (ratio * ratio);
      }
    }
    wt(c, 0) = 0.0;
    dz(c, 0) = height_w3(0, 0) - height_wt(0, 0);
    for (int k = 1; k < nlayers; ++k) {
      dz(c, k) = height_w3(0, k) - height_w3(0, k - 1);
      wt(c, k) = (height_wt(0, k) - height_w3(0, k - 1)) / dz(c, k);
    }
    {
      const int k = nlayers - 1;
      dz(c, k + 1) = height_wt(1, k) - height_w3(0, k);
      wt(c, k + 1) = (height_wt(1, k) - height_w3(0, k - 1)) / dz(c, k);
    }
    if (!absolute) {
      // theta(:) = temp_specified(:), for this column's dofs
      for (int df = 0; df < theta.ndf(); ++df)
        for (int k = 0; k < nlayers; ++k) theta(df, k) = temp_specified(df, k);
      for (int k = 0; k < nlayers; ++k)
        exner_itn(c, k + 1) = exner_itn(c, k) - g_local(c, k) * dz(c, k) / (cp * theta(0, k));
    } else {
      exner_itn(c, 0) = Kokkos::log(exner_itn(c, 0));
      for (int k = 0; k < nlayers; ++k)
        exner_itn(c, k + 1) = exner_itn(c, k) - g_local(c, k) * dz(c, k) / (cp * temp_specified(0, k));
      for (int k = 0; k <= nlayers; ++k) exner_itn(c, k) = Kokkos::exp(exner_itn(c, k));
    }
    for (int k = 0; k < nlayers; ++k) {
      r_def delta_exner = 0.0;
      const auto bal = [&](const r_def above) {
        return calc_balance(above, exner_itn(c, k), theta(0, k), mr_v(0, k), temp_specified(0, k),
                            vapour_specified(0, k), dz(c, k), wt(c, k), g_local(c, k));
      };
      for (int itn = 0; itn < nitns; ++itn) {
        const r_def balance_zero = bal(exner_itn(c, k + 1));
        const r_def balance_minus = bal((1.0 - eps) * exner_itn(c, k + 1));
        const r_def balance_plus = bal((1.0 + eps) * exner_itn(c, k + 1));
        const r_def dbalance_dexner = (balance_plus - balance_minus) / (2.0 * exner_itn(c, k + 1) * eps);
        delta_exner = -balance_zero / dbalance_dexner;
        exner_itn(c, k + 1) = exner_itn(c, k + 1) + delta_exner;
        if (Kokkos::abs(delta_exner) <= tol) break;
      }
      if (Kokkos::abs(delta_exner) > tol) Kokkos::atomic_max(&failed(0), k + 1);
      exner(0, k) = exner_itn(c, k + 1);
    }
    const r_def exner_top = Kokkos::exp((1.0 - wt(c, nlayers)) * Kokkos::log(exner_itn(c, nlayers - 1)) +
                                        wt(c, nlayers) * Kokkos::log(exner_itn(c, nlayers)));
    r_def t_abs_top;
    if (absolute) {
      t_abs_top = temp_specified(1, nlayers - 1);
      theta(1, nlayers - 1) = t_abs_top / exner_top;
    } else {
      t_abs_top = exner_top * theta(1, nlayers - 1);
    }
    if (rh) {
      const r_def p_top = p_zero * Kokkos::pow(exner_top, 1.0 / kappa);
      mr_v(1, nlayers - 1) = vapour_specified(1, nlayers - 1) * qsaturation(t_abs_top, 0.01 * p_top);
    }
    for (int k = 0; k < nlayers; ++k)
      calc_balance(exner_itn(c, k + 1), exner_itn(c, k), theta(0, k), mr_v(0, k), temp_specified(0, k),
                   vapour_specified(0, k), dz(c, k), wt(c, k), g_local(c, k));
  }
};

// hydrostatic_exner_kernel (gungho initialisation): integrates hydrostatic balance up (or down) each column
// from the analytic Exner pressure at its bottom Wtheta node (or its top one). The basis functions are those of
// chi at the nodes of Wtheta only (gh_evaluator_targets), though the kernel updates a W3 field.
// The module settings init_exner_bt, shallow, geometry, topology, coord_system, scaled_radius and the idealised
// test are held as members.
struct hydrostatic_exner_kernel {
  static constexpr const char* name = "hydrostatic_exner";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),                         // exner
                                              field(GH_REAL, GH_READ, Wtheta),                      // theta
                                              field_vector<3>(GH_REAL, GH_READ, Wtheta),            // moist_dyn_gas, tot, fac
                                              field(GH_REAL, GH_READ, Wtheta),                      // height_wt
                                              field(GH_REAL, GH_READ, W3),                          // height_w3
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),      // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),  // panel_id
                                              scalar(GH_REAL, GH_READ),                             // gravity
                                              scalar(GH_REAL, GH_READ),                             // p_zero
                                              scalar(GH_REAL, GH_READ),                             // rd
                                              scalar(GH_REAL, GH_READ),                             // cp
                                              scalar(GH_REAL, GH_READ));                            // radius
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto gh_evaluator_targets = psy::spaces(Wtheta);
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  lfric::idealised::GravityWaveTest test;
  bool init_exner_bt, shallow;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& exner, const psy::in<>& theta,
                               const psy::in_vector<3>& moist_dyn, const psy::in<>& height_wt,
                               const psy::in<>& height_w3, const psy::in_vector<3>& chi, const psy::in<>& panel_id,
                               const r_def gravity, const r_def /*p_zero*/, const r_def /*rd*/, const r_def cp,
                               const r_def radius, const psy::Basis& basis_chi_on_wt) const {
    const int nlayers = col.nlayers;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    const int layers_offset = init_exner_bt ? 0 : nlayers - 1;
    const int wt_dof = init_exner_bt ? 0 : 1;
    r_def coords[3] = {0.0, 0.0, 0.0}, xyz[3];
    for (int dfc = 0; dfc < chi.ndf(); ++dfc) {
      coords[0] = coords[0] + chi(0, dfc, layers_offset) * basis_chi_on_wt(0, dfc, wt_dof);
      coords[1] = coords[1] + chi(1, dfc, layers_offset) * basis_chi_on_wt(0, dfc, wt_dof);
      coords[2] = coords[2] + chi(2, dfc, layers_offset) * basis_chi_on_wt(0, dfc, wt_dof);
    }
    chi2xyz(transform, coords, ipanel, xyz);
    const r_def exner_start = lfric::idealised::analytic_pressure(test, xyz);

    // The Fortran's g_local(k), evaluated where it is used (it depends on layer k only).
    const auto g_local = [&](const int k) {
      if (shallow) return gravity;
      const r_def ratio = radius / (radius + height_wt(0, k));
      return gravity * (ratio * ratio);
    };
    const auto theta_moist = [&](const int k) { return moist_dyn(0, 0, k) * theta(0, k) / moist_dyn(1, 0, k); };
    if (init_exner_bt) {
      r_def dz = height_w3(0, 0) - height_wt(0, 0);
      exner(0, 0) = exner_start - g_local(0) * dz / (cp * theta_moist(0));
      for (int k = 1; k < nlayers; ++k) {
        dz = height_w3(0, k) - height_w3(0, k - 1);
        exner(0, k) = exner(0, k - 1) - g_local(k) * dz / (cp * theta_moist(k));
      }
    } else {
      r_def dz = height_wt(0, nlayers) - height_w3(0, nlayers - 1);
      exner(0, nlayers - 1) = exner_start + g_local(nlayers - 1) * dz / (cp * theta_moist(nlayers));
      for (int k = nlayers - 1; k >= 1; --k) {
        dz = height_w3(0, k) - height_w3(0, k - 1);
        exner(0, k - 1) = exner(0, k) + g_local(k - 1) * dz / (cp * theta_moist(k));
      }
    }
  }
};

// initial_exner_sample_kernel (gungho initialisation): the analytic Exner pressure
// sampled at the W3 nodes.
struct initial_exner_sample_kernel {
  static constexpr const char* name = "initial_exner_sample";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),                           // exner
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),          // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),      // panel_id
                                              scalar(GH_REAL, GH_READ));                                // current_time
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  lfric::idealised::GravityWaveTest test;

  // (current_time is read by no analytic pressure the port has.)
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& exner, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const r_def /*current_time*/,
                               const psy::Basis& basis_chi_on_w3) const {
    const int ipanel = static_cast<int>(panel_id(0, 0));
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < exner.ndf(); ++df) {
        r_def coords[3] = {0.0, 0.0, 0.0}, xyz[3];
        for (int df1 = 0; df1 < chi.ndf(); ++df1) {
          coords[0] = coords[0] + chi(0, df1, k) * basis_chi_on_w3(0, df1, df);
          coords[1] = coords[1] + chi(1, df1, k) * basis_chi_on_w3(0, df1, df);
          coords[2] = coords[2] + chi(2, df1, k) * basis_chi_on_w3(0, df1, df);
        }
        chi2xyz(transform, coords, ipanel, xyz);
        exner(df, k) = lfric::idealised::analytic_pressure(test, xyz);
      }
    }
  }
};

// sample_eos_rho_kernel (core dynamics): density from the equation of state, with the
// Exner pressure and the (virtual dry) potential temperature sampled at the W3 nodes.
struct sample_eos_rho_kernel {
  static constexpr const char* name = "sample_eos_rho";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),          // rho
                                              field(GH_REAL, GH_READ, W3),           // exner
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),  // theta
                                              field(GH_REAL, GH_READ, ANY_SPACE(1)),  // moist_dyn_gas
                                              field(GH_REAL, GH_READ, W3),           // w3_mask
                                              scalar(GH_REAL, GH_READ),              // kappa
                                              scalar(GH_REAL, GH_READ),              // rd
                                              scalar(GH_REAL, GH_READ));             // p_zero
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, GH_BASIS), psy::func(ANY_SPACE(1), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& rho, const psy::in<>& exner,
                               const psy::in<>& theta, const psy::in<>& moist_dyn_gas, const psy::in<>& w3_mask,
                               const r_def kappa, const r_def rd, const r_def p_zero, const psy::Basis& basis_3,
                               const psy::Basis& basis_t) const {
    if (w3_mask(0, 0) < 0.5) return;
    const int ndf_w3 = rho.ndf(), ndf_wt = theta.ndf();
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_w3; ++df) {
        r_def exner_cell = 0.0;
        for (int df3 = 0; df3 < ndf_w3; ++df3) exner_cell = exner_cell + exner(df3, k) * basis_3(0, df3, df);
        r_def theta_vd_cell = 0.0;
        for (int dft = 0; dft < ndf_wt; ++dft)
          theta_vd_cell = theta_vd_cell + (theta(dft, k) * moist_dyn_gas(dft, k)) * basis_t(0, dft, df);
        rho(df, k) = (p_zero * psy::pow(exner_cell, (1.0 - kappa) / kappa)) / (rd * theta_vd_cell);
      }
    }
  }
};

// project_eos_rho_kernel (core dynamics): the right-hand side of the projection of the equation of state's
// density onto W3, by quadrature.
struct project_eos_rho_kernel {
  static constexpr const char* name = "project_eos_rho";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, W3),                       // rhs_rho
                                              field(GH_REAL, GH_READ, W3),                        // exner
                                              field(GH_REAL, GH_READ, Wtheta),                    // theta
                                              field(GH_REAL, GH_READ, Wtheta),                    // moist_dyn_gas
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(2)),    // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),  // panel_id
                                              scalar(GH_REAL, GH_READ),                           // kappa
                                              scalar(GH_REAL, GH_READ),                           // rd
                                              scalar(GH_REAL, GH_READ));                          // p_zero
  static constexpr auto meta_funcs = psy::funcs(psy::func(W3, GH_BASIS), psy::func(Wtheta, GH_BASIS),
                                                psy::func(ANY_SPACE(2), GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& rhs_rho, const psy::in<>& exner,
                               const psy::in<>& theta, const psy::in<>& moist_dyn_gas, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const r_def kappa, const r_def rd, const r_def p_zero,
                               const psy::Basis& w3_basis, const psy::Basis& wt_basis, const psy::Basis& chi_basis,
                               const psy::Basis& chi_diff_basis, const psy::Quadrature& qr) const {
    const int ndf_w3 = rhs_rho.ndf(), ndf_wt = theta.ndf(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    r_def dj[lfric::kernels::max_nqp];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int p = 0; p < nqp_h * nqp_v; ++p) {
        r_def jac[3][3];
        lfric::coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                                      chi_diff_basis, p, jac, dj[p]);
      }
      r_def exner_e[lfric::kernels::max_ndf_local], theta_vd_e[lfric::kernels::max_ndf_local];
      for (int df3 = 0; df3 < ndf_w3; ++df3) exner_e[df3] = exner(df3, k);
      for (int dft = 0; dft < ndf_wt; ++dft) theta_vd_e[dft] = theta(dft, k) * moist_dyn_gas(dft, k);
      for (int df = 0; df < ndf_w3; ++df) {
        r_def rhs_e = 0.0;
        for (int qp2 = 0; qp2 < nqp_v; ++qp2)
          for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
            const int p = qp1 + qp2 * nqp_h;
            r_def exner_at_quad = 0.0;
            for (int df3 = 0; df3 < ndf_w3; ++df3) exner_at_quad = exner_at_quad + exner_e[df3] * w3_basis(0, df3, p);
            r_def theta_vd_at_quad = 0.0;
            for (int dft = 0; dft < ndf_wt; ++dft)
              theta_vd_at_quad = theta_vd_at_quad + theta_vd_e[dft] * wt_basis(0, dft, p);
            const r_def integrand = w3_basis(0, df, p) * (p_zero * psy::pow(exner_at_quad, (1.0 - kappa) / kappa)) /
                                    (rd * theta_vd_at_quad) * dj[p];
            rhs_e = rhs_e + qr.wqp_h(qp1) * qr.wqp_v(qp2) * integrand;
          }
        rhs_rho(df, k) = rhs_e;
      }
    }
  }
};

// initial_u_kernel (gungho initialisation): the projection of an analytic wind, right-hand side
// r_u = integral of (J b).u over each cell. The time and domain sizes the Fortran takes are only
// used by profiles the port does not have; the wind profile and the test are members here.
struct initial_u_kernel {
  static constexpr const char* name = "initial_u";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),                          // rhs
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),     // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),  // panel_id
                                              scalar(GH_REAL, GH_READ),                            // time
                                              scalar(GH_REAL, GH_READ),                            // domain_max_x
                                              scalar(GH_REAL, GH_READ));                           // domain_max_y
  static constexpr auto meta_funcs = psy::funcs(psy::func(W2, GH_BASIS),
                                                psy::func(ANY_SPACE(9), GH_BASIS, psy::GH_DIFF_BASIS));
  static constexpr auto gh_shape = psy::GH_QUADRATURE_XYoZ;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  r_def u_east = 0.0, u_north = 0.0;
  bool baroclinic = false, sbr_alt = false, dcmip301 = false, planar = false;
  lfric::idealised::GravityWaveTest gw;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& rhs, const psy::in_vector<3>& chi,
                               const psy::in<>& panel_id, const r_def, const r_def, const r_def,
                               const psy::Basis& basis, const psy::Basis& chi_basis, const psy::Basis& chi_diff_basis,
                               const psy::Quadrature& qr) const {
    const int ndf = rhs.ndf(), ndf_chi = chi.ndf(), nqp_h = qr.nqp_h, nqp_v = qr.nqp_v;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    r_def chi1_e[max_ndf_chi], chi2_e[max_ndf_chi], chi3_e[max_ndf_chi];
    for (int k = 0; k < col.nlayers; ++k) {
      for (int df = 0; df < ndf_chi; ++df) {
        chi1_e[df] = chi(0, df, k);
        chi2_e[df] = chi(1, df, k);
        chi3_e[df] = chi(2, df, k);
      }
      for (int qp2 = 0; qp2 < nqp_v; ++qp2)
        for (int qp1 = 0; qp1 < nqp_h; ++qp1) {
          const int p = qp1 + qp2 * nqp_h;
          r_def jac[3][3], dj;
          lfric::coords::quadrature_coordinate_jacobian(transform, ndf_chi, chi1_e, chi2_e, chi3_e, ipanel, chi_basis,
                                                        chi_diff_basis, p, jac, dj);
          r_def c[3] = {0.0, 0.0, 0.0};
          for (int df = 0; df < ndf_chi; ++df) {
            c[0] = c[0] + chi1_e[df] * chi_basis(0, df, p);
            c[1] = c[1] + chi2_e[df] * chi_basis(0, df, p);
            c[2] = c[2] + chi3_e[df] * chi_basis(0, df, p);
          }
          r_def lon, lat, r;
          lfric::kernels::chi2llr(transform, c[0], c[1], c[2], ipanel, lon, lat, r);
          // analytic_wind: 'constant_uv' or 'deep_baroclinic_steady'
          r_def u_spherical[3] = {u_east, u_north, 0.0};
          if (sbr_alt) lfric::idealised::sbr_alt_wind(gw, lon, lat, r, u_spherical[0], u_spherical[1]);
          if (dcmip301) lfric::idealised::sbr_alt_wind(gw, lon, lat, r, u_spherical[0], u_spherical[1], true);
          if (baroclinic) {
            const lfric::idealised::BaroclinicState b =
                lfric::idealised::deep_baroclinic_wave(gw, lon, lat, r - gw.scaled_radius);
            u_spherical[0] = b.u;
            u_spherical[1] = b.v;
            u_spherical[2] = b.w;
          }
          r_def u_physical[3];
          if (planar) {  // the wind is Cartesian already
            u_physical[0] = u_east;
            u_physical[1] = u_north;
            u_physical[2] = 0.0;
          } else {
            lfric::kernels::sphere2cart_vector(u_spherical, lon, lat, u_physical);
          }
          for (int df = 0; df < ndf; ++df) {
            r_def integrand = 0.0;
            for (int i = 0; i < 3; ++i) {
              r_def ju = 0.0;
              for (int j = 0; j < 3; ++j) ju = lfric::coords::matmul_step(ju, jac[i][j], basis(j, df, p));
              integrand = integrand + ju * u_physical[i];
            }
            rhs(df, k) = rhs(df, k) + qr.wqp_h(qp1) * qr.wqp_v(qp2) * integrand;
          }
        }
    }
  }
};

// moist_dyn_gas_kernel (core dynamics): the factor 1 + mr_v / epsilon of the gas law.
struct moist_dyn_gas_kernel {
  static constexpr const char* name = "moist_dyn_gas";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),   // moist_dyn_gas
                                              field(GH_REAL, GH_READ, Wtheta));   // mr_v
  static constexpr auto operates_on = CELL_COLUMN;
  r_def recip_epsilon;  // planet_config

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& moist_dyn_gas, const psy::in<>& mr_v) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < moist_dyn_gas.ndf(); ++df) {
        const r_def mr_v_at_dof = mr_v(df, k);
        moist_dyn_gas(df, k) = 1.0 + recip_epsilon * mr_v_at_dof;
      }
  }
};

// moist_dyn_mass_kernel (core dynamics): the factor 1 + all the mixing ratios of the total mass.
struct moist_dyn_mass_kernel {
  static constexpr const char* name = "moist_dyn_mass";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),              // moist_dyn_tot
                                              field_vector<6>(GH_REAL, GH_READ, Wtheta));    // mr
  static constexpr auto operates_on = CELL_COLUMN;

  // mr: vapour, cloud liquid, rain, snow, graupel, cloud ice (as the Fortran's argument list).
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& moist_dyn_tot,
                               const psy::in_vector<6>& mr) const {
    for (int k = 0; k < col.nlayers; ++k)
      for (int df = 0; df < moist_dyn_tot.ndf(); ++df) {
        const r_def mr_v_at_dof = mr(0, df, k), mr_cl_at_dof = mr(1, df, k), mr_r_at_dof = mr(2, df, k),
                    mr_s_at_dof = mr(3, df, k), mr_g_at_dof = mr(4, df, k), mr_ci_at_dof = mr(5, df, k);
        moist_dyn_tot(df, k) =
            1.0 + mr_v_at_dof + mr_cl_at_dof + mr_r_at_dof + mr_s_at_dof + mr_g_at_dof + mr_ci_at_dof;
      }
  }
};

// initial_mr_kernel (gungho initialisation), initial_pressure method 'balanced': the vapour
// mixing ratio at the top Wtheta node of each layer (the analytic profile of the deep
// baroclinic wave, or a fraction of saturation for the bubbles), no condensate, and the
// bottom value copied from the one above.
struct initial_mr_kernel {
  static constexpr const char* name = "initial_mr";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_READ, Wtheta),                      // theta
                                              field(GH_REAL, GH_READ, W3),                          // exner
                                              field(GH_REAL, GH_READ, W3),                          // rho
                                              field_vector<6>(GH_REAL, GH_WRITE, Wtheta),           // mr
                                              field_vector<3>(GH_REAL, GH_READ, ANY_SPACE(9)),      // chi
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(3)),  // panel_id
                                              scalar(GH_REAL, GH_READ),                             // p_zero
                                              scalar(GH_REAL, GH_READ),                             // rd
                                              scalar(GH_REAL, GH_READ));                            // kappa
  static constexpr auto meta_funcs = psy::funcs(psy::func(ANY_SPACE(9), GH_BASIS));
  static constexpr auto gh_shape = GH_EVALUATOR;
  static constexpr auto operates_on = CELL_COLUMN;
  lfric::coords::ChiTransform transform;
  lfric::idealised::GravityWaveTest test;
  bool cloud_um;  // section_choice_config: cloud == cloud_um

  // mr: the vapour first, then the five condensate mixing ratios, to which the kernel writes zero (the
  // Fortran lists them cloud liquid, rain, ice, snow, graupel; the port's field vector has its own order).
  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::in<>& theta, const psy::in<>& exner,
                               const psy::in<>& /*rho*/, const psy::ColumnFieldVector<r_def, 6>& mr,
                               const psy::in_vector<3>& chi, const psy::in<>& panel_id, const r_def p_zero,
                               const r_def rd, const r_def kappa, const psy::Basis& chi_basis) const {
    const r_def recip_epsilon = gas_constant_h2o / rd;
    const int ipanel = static_cast<int>(panel_id(0, 0));
    const int nlayers = col.nlayers;
    const int ndf_chi = chi.ndf();
    for (int k = 0; k < nlayers; ++k) {
      const int df = 1;
      r_def coords[3] = {0.0, 0.0, 0.0}, xyz[3];
      for (int dfc = 0; dfc < ndf_chi; ++dfc) {
        coords[0] = coords[0] + chi(0, dfc, k) * chi_basis(0, dfc, df);
        coords[1] = coords[1] + chi(1, dfc, k) * chi_basis(0, dfc, df);
        coords[2] = coords[2] + chi(2, dfc, k) * chi_basis(0, dfc, df);
      }
      chi2xyz(transform, coords, ipanel, xyz);
      for (int i = 1; i < 6; ++i) mr(i, df, k) = 0.0;
      if (test.deep_baroclinic) {
        mr(0, df, k) = lfric::idealised::analytic_moisture(test, xyz);
      } else {
        r_def exner_at_dof;
        if (k == nlayers - 1)
          exner_at_dof = exner(0, k) * psy::sqrt(exner(0, k) / exner(0, k - 1));
        else
          exner_at_dof = 0.5 * (exner(0, k) + exner(0, k + 1));
        const r_def theta_at_dof = theta(df, k);
        const r_def temperature_at_dof = theta_at_dof * exner_at_dof;
        const r_def pressure_at_dof = p_zero * lfric::idealised::fortran_real_pow(exner_at_dof, 1.0 / kappa);
        const r_def mr_sat = qsaturation(temperature_at_dof, 0.01 * pressure_at_dof);
        if (test.grabowski_clark)
          mr(0, df, k) = lfric::idealised::grabowski_clark_moisture(xyz, mr_sat, recip_epsilon);
        else
          mr(0, df, k) = 0.99 * mr_sat;  // just under saturation
      }
    }
    if (cloud_um && test.deep_baroclinic) {
      mr(0, 0, nlayers) = 1.0e-8;
      mr(0, 0, nlayers - 1) = 1.0e-8;
    }
    mr(0, 0, 0) = mr(0, 0, 1);
    for (int i = 1; i < 6; ++i) mr(i, 0, 0) = 0.0;
  }
};

// theta_e_kernel (gungho diagnostics): the wet equivalent potential temperature.
struct theta_e_kernel {
  static constexpr const char* name = "theta_e";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),  // theta_e
                                              field(GH_REAL, GH_READ, Wtheta),   // theta
                                              field(GH_REAL, GH_READ, Wtheta),   // exner_at_wt
                                              field(GH_REAL, GH_READ, Wtheta),   // mr_v
                                              field(GH_REAL, GH_READ, Wtheta),   // mr_cl
                                              scalar(GH_REAL, GH_READ),          // cpd
                                              scalar(GH_REAL, GH_READ),          // cpv
                                              scalar(GH_REAL, GH_READ),          // cl
                                              scalar(GH_REAL, GH_READ),          // rd
                                              scalar(GH_REAL, GH_READ),          // p_zero
                                              scalar(GH_REAL, GH_READ));         // recip_epsilon
  static constexpr auto operates_on = DOF;

  LFRIC_KERNEL void operator()(r_def& theta_e, const r_def& theta, const r_def& exner_at_wt, const r_def& mr_v,
                               const r_def& mr_cl, const r_def cpd, const r_def cpv, const r_def cl, const r_def rd,
                               const r_def p_zero, const r_def recip_epsilon) const {
    const r_def ref_temperature = 273.15, latent_heat_h2o_condensation = 2.501e6;
    const r_def temperature = theta * exner_at_wt;
    const r_def pressure = p_zero * lfric::idealised::fortran_real_pow(exner_at_wt, cpd / rd);
    const r_def dry_pressure = pressure / (1.0 + recip_epsilon * mr_v);
    const r_def lv = latent_heat_h2o_condensation - (cl - cpv) * (temperature - ref_temperature);
    const r_def kappa = rd / (cpd + cl * (mr_v + mr_cl));
    theta_e = temperature * lfric::idealised::fortran_real_pow(dry_pressure / p_zero, -kappa) *
              psy::exp((lv * mr_v) / (temperature * (cpd + cl * (mr_v + mr_cl))));
  }
};

// relative_humidity_kernel (gungho diagnostics).
struct relative_humidity_kernel {
  static constexpr const char* name = "relative_humidity";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, Wtheta),  // rel_hum
                                              field(GH_REAL, GH_READ, Wtheta),   // mr_v
                                              field(GH_REAL, GH_READ, Wtheta),   // theta
                                              field(GH_REAL, GH_READ, Wtheta),   // exner_at_wt
                                              scalar(GH_REAL, GH_READ),          // recip_epsilon
                                              scalar(GH_REAL, GH_READ),          // kappa
                                              scalar(GH_REAL, GH_READ));         // p_zero
  static constexpr auto operates_on = DOF;

  LFRIC_KERNEL void operator()(r_def& rel_hum, const r_def& mr_v, const r_def& theta, const r_def& exner_at_wt,
                               const r_def recip_epsilon, const r_def kappa, const r_def p_zero) const {
    const r_def temperature = theta * exner_at_wt;
    const r_def pressure = p_zero * lfric::idealised::fortran_real_pow(exner_at_wt, 1.0 / kappa);
    const r_def mr_sat = qsaturation(temperature, 0.01 * pressure);
    rel_hum = mr_v / mr_sat * (1.0 + mr_sat * recip_epsilon) / (1.0 + mr_v * recip_epsilon);
  }
};

// sample_initial_u_kernel (gungho initialisation): u0 dA on the x faces, -v0 dA on the y
// faces, nothing through the bottom and top. (Metadata says INC; the Fortran assigns.)
struct sample_initial_u_kernel {
  static constexpr const char* name = "sample_initial_u";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_INC, W2),   // wind
                                              field(GH_REAL, GH_READ, W2),  // dA
                                              scalar(GH_REAL, GH_READ),     // u0
                                              scalar(GH_REAL, GH_READ));    // v0
  static constexpr auto operates_on = CELL_COLUMN;

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::inout<>& wind, const psy::in<>& da, const r_def u0,
                               const r_def v0) const {
    for (int k = 0; k < col.nlayers; ++k) {
      wind(0, k) = u0 * da(0, k);
      wind(2, k) = u0 * da(2, k);
      wind(1, k) = -v0 * da(1, k);
      wind(3, k) = -v0 * da(3, k);
      wind(4, k) = 0.0;
      wind(5, k) = 0.0;
    }
  }
};

// profile_interp_kernel (shared): linear interpolation in height of a profile onto a field,
// beyond the ends of the profile the end values if profile_extrap. The Fortran keeps the
// profile in module variables (profile_data, profile_heights, profile_size) that the
// algorithm sets before the invoke; here the functor holds them (at most 100 points, as the Fortran).
struct profile_interp_kernel {
  static constexpr const char* name = "profile_interp";
  static constexpr auto meta_args = psy::args(field(GH_REAL, GH_WRITE, ANY_DISCONTINUOUS_SPACE(1)),  // field
                                              field(GH_REAL, GH_READ, ANY_DISCONTINUOUS_SPACE(1)),   // height
                                              scalar(GH_LOGICAL, GH_READ));                          // profile_extrap
  static constexpr auto operates_on = CELL_COLUMN;
  static constexpr int max_profile_size = 100;
  Kokkos::Array<r_def, max_profile_size> profile_data{}, profile_heights{};
  int profile_size = 0;

  profile_interp_kernel(const std::vector<r_def>& data, const std::vector<r_def>& heights) {
    if (data.size() > static_cast<std::size_t>(max_profile_size) || heights.size() != data.size())
      throw std::runtime_error("profile_interp: a profile has at most 100 points");
    profile_size = static_cast<int>(data.size());
    for (int i = 0; i < profile_size; ++i) {
      profile_data[i] = data[i];
      profile_heights[i] = heights[i];
    }
  }

  LFRIC_KERNEL void operator()(const psy::Column& col, const psy::out<>& field, const psy::in<>& height,
                               const bool profile_extrap) const {
    r_def coord_lowest, coord_highest, data_at_lowest, data_at_highest;
    if (profile_heights[profile_size - 1] < profile_heights[0]) {
      coord_lowest = profile_heights[profile_size - 1];
      data_at_lowest = profile_data[profile_size - 1];
      coord_highest = profile_heights[0];
      data_at_highest = profile_data[0];
    } else {
      coord_lowest = profile_heights[0];
      data_at_lowest = profile_data[0];
      coord_highest = profile_heights[profile_size - 1];
      data_at_highest = profile_data[profile_size - 1];
    }
    const int top_df = col.nlayers + field.ndf() - 2;
    if (top_df + 1 == profile_size) {
      for (int k = 0; k <= top_df; ++k) field(0, k) = profile_data[k];
    } else {
      for (int k = 0; k <= top_df; ++k) {
        if (height(0, k) <= coord_lowest) {
          if (profile_extrap) field(0, k) = data_at_lowest;
        } else if (height(0, k) >= coord_highest) {
          if (profile_extrap) field(0, k) = data_at_highest;
        } else {
          int input_pt = 0;
          for (; input_pt < profile_size - 1; ++input_pt) {
            const r_def cell_check = (profile_heights[input_pt + 1] - height(0, k)) * (height(0, k) - profile_heights[input_pt]);
            if (cell_check >= 0.0) break;
          }
          const r_def interp_weight = (height(0, k) - profile_heights[input_pt]) /
                                      (profile_heights[input_pt + 1] - profile_heights[input_pt]);
          field(0, k) = (1.0 - interp_weight) * profile_data[input_pt] + interp_weight * profile_data[input_pt + 1];
        }
      }
    }
  }
};

}  // namespace gungho_model::init
