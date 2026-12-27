// pmsl_alg (interfaces/physics_schemes_interface pmsl_alg_mod.x90): the pressure at mean sea level under the lowest level, smoothed over high
// ground by a Poisson equation for the exner pressure whose right-hand side is the divergence of the geostrophic wind at the surface.
//
// The equation is solved by as many Jacobi sweeps as a panel has cells along a side. With pmsl_halo_calcs a sweep reaches into the halo, one row less
// each time, and the halo is exchanged when it is used up. The sweep that would reach no halo row smooths nothing: PSyclone 3.3.1 declares the invoke's
// last two arguments in the other order than it passes them, so the kernel gets the halo depth as the extent of its stencil, and at an extent of 0
// it copies (UPSTREAM_ISSUES N74). One sweep in max_halo_depth is lost so, and without pmsl_halo_calcs every one. Each cell is computed from the same numbers in the
// same order whichever process computes it, with one exception, which is the Fortran's too: dx_at_w2 on the faces two processes share. Each process divides
// by the face area of the cell it visited last (calc_dA_at_w2_kernel), so the two can differ in the last bit, until the first sweep exchanges
// dx_at_w2 and gives both the owner's value. The Fortran keeps one dx_at_w2 for the whole model, so from then on the 3D shear, the horizontal mixing and
// SKEB see the exchanged values as well. Hence the shared get_dx_at_w2 here and stph_dx_exchanged.
#include <algorithm>
#include <cmath>
#include <utility>

#include <Kokkos_Core.hpp>

#include "applications/gungho_model/atm_physics.hpp"
#include "applications/gungho_model/physics.hpp"
#include "applications/gungho_model/pmsl_kernels.hpp"
#include "applications/gungho_model/smagorinsky.hpp"
#include "components/science/builtins.hpp"
#include "infrastructure/psy.hpp"
#include "science/physics_schemes/um/modules/level_heights_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"

namespace gungho_model {

namespace {

// invoke_copy_field_halo (sci_psykal_builtin_light_mod), for a field whose halo is clean to clean_depth
void copy_field_halo(const lfric::Field& out, const lfric::Field& in, const int clean_depth) {
  const int n = clean_depth > 0 ? in.fs().last_dof_halo(clean_depth) : in.fs().last_dof_owned();
  const auto range = std::make_pair(0, n);
  Kokkos::deep_copy(Kokkos::subview(out.data(), range), Kokkos::subview(in.data(), range));
  out.set_dirty();
  if (clean_depth > 0) out.set_clean(clean_depth);
}

}  // namespace

void AtmPhysics::mean_sea_level_pressure() {
  namespace pc = lfric::physics::planet_constants_mod;
  namespace pk = pmsl_k;
  using lfric::Field;
  using lfric::psy::invoke;
  using lfric::psy::stencil;
  const bool pmsl_flag = diagnostic_requested("processed__pmsl"), unsmooth_flag = diagnostic_requested("processed__pmsl_unsmooth");
  if (!pmsl_flag && !unsmooth_flag) return;
  Model& m = model_;
  pc::init(nml_);
  const double lapse = 0.0065, power = pc::g / (pc::r * lapse);  // (planet_constants_mod)
  const Field& exner_wth = m.physics->exner_in_wth;
  const lfric::Mesh& mesh = *m.meshes.prime;

  // the first level above 2000 m, for the temperature
  const double domain_height = nml_.get_real("extrusion", "domain_height");
  const auto& eta = lfric::physics::level_heights_mod::eta_theta_levels;
  int levelupper = 1;
  for (int k = 1; k <= store.nlayers; ++k) {
    levelupper = k;
    if (domain_height * eta[static_cast<std::size_t>(k)] > 2000.0) break;
  }

  const auto fs = m.spaces.get_fs(m.meshes.twod, 0, 0, lfric::FsKind::W3);
  const Field pmsl_unsmooth(fs, "pmsl_unsmooth"), t_at_mean_sea_level(fs, "t_at_mean_sea_level");
  invoke(pk::pmsl_kernel{pc::p_zero, pc::recip_kappa, lapse, power}, m.exner, exner_wth, m.theta, m.height_w3, m.height_wth, levelupper, pmsl_unsmooth,
         t_at_mean_sea_level);
  if (unsmooth_flag) m.output->write("processed__pmsl_unsmooth", pmsl_unsmooth);
  if (!pmsl_flag) return;

  const int max_halo_depth = nml_.get_logical("physics", "pmsl_halo_calcs", false) ? std::max(1, m.meshes.twod->halo_depth()) : 1;
  const Field f_vg(fs, "f_vg"), f_ug(fs, "f_ug"), exner_m(fs, "exner_m"), f_func(fs, "f_func"), exner_sm(fs, "exner_sm");
  const Field& dx_at_w2 = get_dx_at_w2(m);
  invoke(pk::pmsl_fgeo_kernel{pc::p_zero, pc::kappa, pc::grcp}, stencil(exner_wth, 1), m.theta, stencil(m.height_wth, 1), pmsl_unsmooth,
         t_at_mean_sea_level, dx_at_w2, f_vg, f_ug, exner_m);
  invoke(pk::pmsl_ffunc_kernel{}, dx_at_w2, stencil(f_vg, 1), stencil(f_ug, 1), stencil(m.coordinates.panel_id, 1), f_func);

  // um_domain_init: n_iter_pmsl = cells_per_side
  const int cells_per_panel = mesh.local_mesh().ncells_global / mesh.local_mesh().npanels;
  const int n_iter_pmsl = static_cast<int>(std::lround(std::sqrt(static_cast<double>(cells_per_panel))));
  // The first sweep's exchange: with the two arguments swapped it runs to (and exchanges) one row more than it is meant to
  if (dx_at_w2.is_dirty(max_halo_depth)) {
    dx_at_w2.halo_exchange(max_halo_depth);
    stph_dx_exchanged(dx_at_w2);
  }
  int counter = 0;
  bool done = false;
  for (int n = 1; n <= n_iter_pmsl / max_halo_depth + 1 && !done; ++n)
    for (int depth = max_halo_depth - 1; depth >= 0; --depth) {
      // The Fortran's sweep has a stencil of `depth` cells, of which it reads the nearest, and runs to row depth + 1 of the halo. That row is
      // made from one that is out of date, and no later sweep reads it for a cell that counts, so this one stops at row `depth`.
      if (depth > 0) {
        invoke(pk::pmsl_solve_kernel{}, dx_at_w2, f_func, stencil(exner_m, 1), m.height_wth, exner_sm, lfric::psy::halo_depth(depth));
        copy_field_halo(exner_m, exner_sm, depth);
      }
      counter = counter + 1;
      if (counter == n_iter_pmsl) {
        done = true;
        break;
      }
    }

  const Field pmsl(fs, "pmsl");
  invoke(pk::inc_X_powreal_a_kernel{}, exner_m, pc::recip_kappa);
  lfric::builtins::a_times_X(pmsl, m.settings.p_zero, exner_m);
  m.output->write("processed__pmsl", pmsl);
}

}  // namespace gungho_model
