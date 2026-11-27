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
#include "science/kernels.hpp"

namespace simple_diffusion {

using lfric::r_def;

// Port of tracer_tutorial_diff_code: second difference of theta in the
// cell's local x direction, times a viscosity, for one column.
//   theta_inc      - Wtheta field written (only this column's dofs)
//   theta_n        - Wtheta field read through a depth-1 cross stencil
//   stencil        - (cell, stencil cell, df); entry 0 is the cell itself,
//                    then its W, S, E and N neighbours
KOKKOS_INLINE_FUNCTION void tracer_tutorial_diff_code(
    const int cell, const int nlayers, const lfric::kernels::Data& theta_inc, const lfric::kernels::ConstData& theta_n,
    const int stencil_size, const Kokkos::View<const int***>& stencil, const lfric::kernels::ConstData& visc_h,
    const lfric::kernels::ConstData& dx_at_w2, const lfric::kernels::Dofmap& map_wt,
    const lfric::kernels::Dofmap& map_w2) {
  const int wt = map_wt(cell, 0);
  if (stencil_size < 5) {
    for (int k = 0; k <= nlayers; ++k) theta_inc(wt + k) = 0.0;
    return;
  }
  const int w2_west = map_w2(cell, lfric::ref::W);
  const int w2_east = map_w2(cell, lfric::ref::E);
  const int centre = stencil(cell, 0, 0);
  const int west = stencil(cell, 1, 0);
  const int east = stencil(cell, 3, 0);

  theta_inc(wt) = 0.0;
  for (int k = 1; k < nlayers; ++k) {
    const r_def inv_dx = 2.0 / (dx_at_w2(w2_west + k) + dx_at_w2(w2_east + k));
    const r_def idx2 = inv_dx * inv_dx;
    const r_def d2dx = (theta_n(west + k) - 2.0 * theta_n(centre + k) + theta_n(east + k)) * idx2;
    theta_inc(wt + k) = visc_h(wt + k) * d2dx;
  }
  theta_inc(wt + nlayers) = 0.0;
}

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
