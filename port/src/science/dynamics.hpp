// Kernels of the nonlinear dynamical core: ports of gungho's core_dynamics
// kernels (pressure gradient, hydrostatic term, Coriolis, geopotential and the
// Exner pressure diagnosed from the equation of state) and the loops that run
// them. All in 64 bits.
#pragma once

#include <Kokkos_Core.hpp>

#include <array>
#include <stdexcept>
#include <vector>

#include "driver/coordinates.hpp"
#include "infrastructure/field.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/operator.hpp"
#include "infrastructure/psy.hpp"
#include "infrastructure/quadrature.hpp"
#include "science/coordinates.hpp"
#include "science/dynamics_kernels.hpp"
#include "science/fem_kernels.hpp"
#include "science/idealised.hpp"
#include "science/operators.hpp"

namespace lfric::kernels {

using FaceBasis = Kokkos::View<const r_def****>;  // (component, df, point, face)

}  // namespace lfric::kernels

namespace lfric::ops {

// A function space's basis at the points of a face quadrature rule.
inline kernels::FaceBasis face_basis(const FunctionSpace& fs, const QuadratureFace& q) {
  const kernels::Basis first = fs.basis_at(q.points[0], false);
  Kokkos::View<r_def****> out("basis_face", first.extent(0), first.extent(1), q.np, 4);
  const auto host = Kokkos::create_mirror_view(out);
  for (int face = 0; face < 4; ++face) {
    const auto b = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), fs.basis_at(q.points[face], false));
    for (std::size_t d = 0; d < b.extent(0); ++d)
      for (std::size_t df = 0; df < b.extent(1); ++df)
        for (int p = 0; p < q.np; ++p) host(d, df, p, face) = b(d, df, p);
  }
  Kokkos::deep_copy(out, host);
  return out;
}

// For each cell and side face, which face of the neighbouring cell it is (calc_face_id_in_adjacent_cell, zero-based).
// A kernel with meta_mesh adjacent_face gets this from psy::invoke; this is the same array for hand-written loops.
inline Kokkos::View<const int**> adjacent_face(const Mesh& mesh) { return psy::detail::adjacent_face_of(mesh); }

// phi = the geopotential at the W3 nodes. (An owned-cell loop over discontinuous fields: PSyclone makes no halo
// exchange, and neither does invoke.)
inline void compute_geopotential(const Field& phi, const Field& height_w3, const r_def gravity,
                                 const r_def planet_radius, const bool shallow) {
  psy::invoke(kernels::compute_geopotential_kernel{}, phi, height_w3, gravity, planet_radius, shallow);
}

// coriolis = the W2 operator for the Coriolis term on the sphere.
inline void compute_coriolis_matrix(const Operator& coriolis, const Coordinates& c, const r_def scaled_omega,
                                    const kernels::QuadratureViews& q) {
  check_coordinates(c);
  if (q.nqp_h * q.nqp_v > kernels::max_nqp) throw std::runtime_error("compute_coriolis_matrix: quadrature too large");
  psy::invoke(kernels::compute_coriolis_matrix_kernel{c.transform}, coriolis, c.chi, c.panel_id, scaled_omega,
              0.0 /* f_lat: f-plane only */, q);
}

// The fields a pressure-gradient calculation reads, brought up to date. moist_dyn_fac is the third moisture factor
// the Fortran hydrostatic kernel is given (it does not use it); callers that leave it out get moist_dyn_tot there.
struct ThermodynamicState {
  const Field &exner, &theta, &moist_dyn_gas, &moist_dyn_tot;
  const Field* moist_dyn_fac = nullptr;
};

// r_u += the volume part of the pressure gradient and geopotential terms.
inline void hydrostatic(const Field& r_u, const ThermodynamicState& s, const Field& phi, const r_def cp,
                        const kernels::QuadratureViews& q) {
  const std::array<Field, 3> moist_dyn{s.moist_dyn_gas, s.moist_dyn_tot,
                                       s.moist_dyn_fac ? *s.moist_dyn_fac : s.moist_dyn_tot};
  psy::invoke(kernels::hydrostatic_kernel{}, r_u, s.exner, s.theta, moist_dyn, phi, cp, q);
}

// r_u += the boundary part of the pressure gradient. exner is read through a depth-1 stencil by a loop to the depth-1
// halo, so it must have a halo of depth 2 (the Fortran's exner_big_halo).
inline void pressure_gradient_bd(const Field& r_u, const ThermodynamicState& s, const r_def cp,
                                 const QuadratureFace& qf) {
  const std::array<Field, 3> moist_dyn{s.moist_dyn_gas, s.moist_dyn_tot,
                                       s.moist_dyn_fac ? *s.moist_dyn_fac : s.moist_dyn_tot};
  psy::invoke(kernels::pressure_gradient_bd_kernel{}, r_u, psy::stencil(s.exner, 1), s.theta, moist_dyn, cp, qf);
}

// exner = the equation of state applied to rho and theta, projected into W3.
inline void project_eos_pressure(const Field& exner, const Field& rho, const Field& theta, const Field& moist_dyn_gas,
                                 const Coordinates& c, const Operator& m3_inv, const kernels::QuadratureViews& q,
                                 const r_def rd, const r_def p_zero, const r_def kappa) {
  check_coordinates(c);
  psy::invoke(kernels::project_eos_pressure_kernel{c.transform, rd, p_zero, kappa}, exner, rho, theta, moist_dyn_gas,
              c.chi, c.panel_id, m3_inv, q);
}

}  // namespace lfric::ops
