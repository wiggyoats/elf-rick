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
#include "apps/gungho_model/physics.hpp"
#include "infrastructure/constants.hpp"
#include "infrastructure/kernel.hpp"
#include "science/builtins.hpp"
#include "science/coordinates.hpp"
#include "science/idealised.hpp"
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
using psy::GH_LOGICAL;
using psy::GH_READ;
using psy::GH_REAL;
using psy::GH_WRITE;
using psy::W2;
using psy::Wtheta;
using psy::field;
using psy::field_vector;
using psy::scalar;

// chi2xyz: the coordinates of a point as Cartesian x, y, z.
KOKKOS_INLINE_FUNCTION void chi2xyz(const lfric::coords::ChiTransform& t, const r_def coords[3], const int ipanel,
                                    r_def xyz[3]) {
  if (t.xyz) {
    xyz[0] = coords[0];
    xyz[1] = coords[1];
    xyz[2] = coords[2];
  } else {
    lfric::coords::alphabetar2xyz(coords[0], coords[1], coords[2] + t.scaled_radius, ipanel, xyz[0], xyz[1], xyz[2]);
  }
}

// initial_theta_kernel (gungho initialisation): the analytic potential temperature
// sampled at the Wtheta nodes.
struct initial_theta_kernel {
  static constexpr const char* name = "initial_theta";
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

// theta_e_kernel (gungho diagnostics): the wet equivalent potential temperature.
struct theta_e_kernel {
  static constexpr const char* name = "theta_e";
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
              Kokkos::exp((lv * mr_v) / (temperature * (cpd + cl * (mr_v + mr_cl))));
  }
};

// relative_humidity_kernel (gungho diagnostics).
struct relative_humidity_kernel {
  static constexpr const char* name = "relative_humidity";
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
