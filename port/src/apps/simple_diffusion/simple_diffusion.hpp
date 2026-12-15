// Port of the LFRic simple_diffusion mini-app: kernel, algorithms and driver.
#pragma once

#include <Kokkos_Core.hpp>

#include <memory>
#include <string>

#include "driver/coordinates.hpp"
#include "infrastructure/config.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/function_space.hpp"
#include "infrastructure/gfortran_random.hpp"
#include "infrastructure/kernel.hpp"
#include "science/kernels.hpp"

namespace simple_diffusion {

using lfric::r_def;

// Port of tracer_tutorial_diff_kernel: second difference of theta in the
// cell's local x direction, times a viscosity, for one column.
struct tracer_tutorial_diff_kernel {
  static constexpr const char* name = "tracer_tutorial_diff";
  static constexpr bool host_libm = true;  // calls libm: CUDA's differ from glibc's in the last bit, so a CUDA build runs it on the host
  static constexpr auto meta_args =
      lfric::psy::args(lfric::psy::field(lfric::psy::GH_REAL, lfric::psy::GH_WRITE, lfric::psy::Wtheta),  // theta_inc
                       lfric::psy::field(lfric::psy::GH_REAL, lfric::psy::GH_READ, lfric::psy::Wtheta,
                                         lfric::psy::STENCIL(lfric::psy::CROSS)),                           // theta_n
                       lfric::psy::field(lfric::psy::GH_REAL, lfric::psy::GH_READ, lfric::psy::Wtheta),    // visc_h
                       lfric::psy::field(lfric::psy::GH_REAL, lfric::psy::GH_READ, lfric::psy::W2));       // dx_at_w2
  static constexpr auto operates_on = lfric::psy::CELL_COLUMN;

  // theta_n's stencil cells are the cell itself, then its W, S, E, N neighbours.
  LFRIC_KERNEL void operator()(const lfric::psy::Column& col, const lfric::psy::out<>& theta_inc,
                               const lfric::psy::in_stencil<>& theta_n, const lfric::psy::in<>& visc_h,
                               const lfric::psy::in<>& dx_at_w2) const {
    using lfric::ref::E;
    using lfric::ref::W;
    const int nlayers = col.nlayers;
    if (theta_n.size() < 5) {
      for (int k = 0; k <= nlayers; ++k) theta_inc(0, k) = 0.0;
      return;
    }
    constexpr int centre = 0, west = 1, east = 3;
    theta_inc(0, 0) = 0.0;
    for (int k = 1; k < nlayers; ++k) {
      const r_def inv_dx = 2.0 / (dx_at_w2(W, k) + dx_at_w2(E, k));
      const r_def idx2 = inv_dx * inv_dx;
      const r_def d2dx = (theta_n(west, 0, k) - 2.0 * theta_n(centre, 0, k) + theta_n(east, 0, k)) * idx2;
      theta_inc(0, k) = visc_h(0, k) * d2dx;
    }
    theta_inc(0, nlayers) = 0.0;
  }
};

// Everything the model holds between time steps (LFRic's modeldb).
struct Model {
  lfric::Config config;
  lfric::FunctionSpaceCollection spaces;
  lfric::Meshes meshes;
  lfric::Coordinates coordinates;
  lfric::Field diffusion_field;  // the prognostic, on Wtheta
  lfric::Field dx_at_w2;         // horizontal grid spacing at W2 dofs
  lfric::GfortranRandom rng{123456789};
};

void initialise(const std::string& program_name, Model& model);
void step(const std::string& program_name, Model& model);
// Returns the checksum it writes.
r_def finalise(const std::string& program_name, Model& model);

}  // namespace simple_diffusion
