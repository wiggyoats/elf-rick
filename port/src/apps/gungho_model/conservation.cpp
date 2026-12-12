// Port of conservation_algorithm (conservation_algorithm_mod): the global
// mass, energy, axial angular momentum and entropy budgets LFRic logs with
// write_conservation_diag, from compute_energetics_kernel,
// compute_entropy_kernel and compute_total_aam_kernel (finite-element
// integrals with element order + 3 quadrature points, summed with sum_X).
#include "apps/gungho_model/physics.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <stdexcept>
#include <string>

#include "apps/gungho_model/conservation_kernels.hpp"
#include "apps/gungho_model/gungho_model.hpp"
#include "infrastructure/fortran_format.hpp"
#include "infrastructure/log.hpp"
#include "science/builtins.hpp"
#include "science/coordinates.hpp"
#include "science/fem_kernels.hpp"
#include "science/operators.hpp"

namespace gungho_model {

using namespace lfric;

namespace {

r_def sum_x(const Field& f) {
  const Field ones(f.fs_ptr(), "ones");
  builtins::setval_c(ones, 1.0);
  return builtins::X_innerproduct_Y(f, ones);
}

}  // namespace

void conservation_algorithm(Model& model) {
  const Settings& s = model.settings;
  const Coordinates& c = model.coordinates;
  if (c.transform.xyz || c.transform.to_stretch)
    throw std::runtime_error("gungho_model port: conservation diagnostics are ported for native coordinates only");
  if (s.moisture_formulation != "dry")
    throw std::runtime_error("gungho_model port: conservation diagnostics are ported for dry runs only");
  FemConstants& fc = *model.constants;
  const kernels::QuadratureViews& q = fc.quadrature();  // element order + 3 points
  const auto w3 = model.fs(FsKind::W3);
  const auto wt_ptr = model.theta.fs_ptr();

  // compute_total_mass_alg (finite-element method)
  const Field mass(w3, "mass");
  ops::dg_matrix_vector(mass, model.rho, fc.mass_matrix(FsKind::W3));
  const r_def total_mass = sum_x(mass);

  std::array<Field, 8> out;  // kinetic_uv, kinetic_w, potential, internal, moist_int, entropy_phys, entropy_dyn, aam
  for (Field& f : out) {
    f = Field(w3, "conservation");
    builtins::setval_c(f, 0.0);
  }
  const Field& geopotential = get_geopotential(model);
  // The moisture mixing ratios of a dry run: all zero.
  std::array<Field, nummr> mr;
  for (Field& f : mr) {
    f = Field(wt_ptr, "mr");
    builtins::setval_c(f, 0.0);
  }
  ops::check_coordinates(c);
  const r_def cv = s.cp - s.rd;
  const r_def omega = s.gw.scaled_omega;
  // The three kernels of the Fortran's conservation invokes (conservation_algorithm_mod_psy.f90): owned cells, no
  // halo exchanges; the outputs are marked dirty by invoke.
  psy::invoke(cons::compute_energetics_kernel{c.transform}, out[0], out[1], out[2], out[3], out[4], model.u, model.rho,
              model.exner, model.theta, mr, geopotential, c.chi, c.panel_id, cv, q);
  psy::invoke(cons::compute_entropy_kernel{c.transform}, out[5], out[6], model.rho, model.theta, c.chi, c.panel_id, q);
  if (c.transform.lonlat) throw std::runtime_error("gungho_model port: the axial angular momentum on lon-lat coordinates is not ported");
  psy::invoke(cons::compute_total_aam_kernel{c.transform}, out[7], model.u, model.rho, c.chi, c.panel_id, omega, q);
  r_def total[8];
  for (int i = 0; i < 8; ++i) total[i] = sum_x(out[i]);
  const r_def total_energy = total[0] + total[1] + total[2] + total[3];
  const auto line = [](const std::string& what, const r_def v) {
    log_event("Conservation: " + what + " " + fortran_e(v, 32, 24));
  };
  line("dry mass", total_mass);
  line("total energy", total_energy);
  line("horizontal kinetic energy", total[0]);
  line("vertical kinetic energy", total[1]);
  line("potential energy", total[2]);
  line("dry internal energy", total[3]);
  line("moist internal energy", total[4]);
  line("dry aam", total[7]);
  line("dry physical entropy", total[5]);
  line("dry dynamic entropy", total[6]);
}

}  // namespace gungho_model
