// column_solver (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/column_solver.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/spherical_solar_source.hpp"
#include "physics/socrates/solar_source.hpp"
#include "physics/socrates/solver_no_scat.hpp"
#include "physics/socrates/set_matrix_pentadiagonal.hpp"
#include "physics/socrates/band_solver.hpp"
#include "physics/socrates/solver_homogen_direct.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

// column_solver (column_solver.f90 lines 32-259)
void column_solver(int& ierr, strctrl& control, strbound& bound, strsphcommon& sph_common, strsphcomp& sph_comp, int n_profile, int n_layer, int i_scatter_method, int i_solver_clear, double* trans_p, double* reflect_p, double* trans_0_dir_p, double* trans_0_p, double* source_coeff_p, int isolir, double* flux_inc_direct_p, double* flux_inc_down_p, double* s_down_p, double* s_up_p, double* albedo_surface_diff_p, double* albedo_surface_dir_p, double* d_planck_flux_surface_p, lg l_scale_solar, double* adjust_solar_ke_p, double* flux_direct_p, double* flux_total_p, int nd_profile, int nd_layer, int nd_source_coeff) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_no_scatter_abs;
  using rad_pcf::ip_no_scatter_ext;
  using rad_pcf::ip_solver_pentadiagonal;
  using rad_pcf::ip_solver_homogen_direct;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 2> trans(trans_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> reflect(reflect_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> trans_0_dir(trans_0_dir_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> trans_0(trans_0_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 3> source_coeff(source_coeff_p, 1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  Fa<double, 1> flux_inc_direct(flux_inc_direct_p, 1, nd_profile);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 2> s_down(s_down_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> s_up(s_up_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> albedo_surface_diff(albedo_surface_diff_p, 1, nd_profile);
  Fa<double, 1> albedo_surface_dir(albedo_surface_dir_p, 1, nd_profile);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "COLUMN_SOLVER";
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int n_equation = uninit_value<int>();
  [[maybe_unused]] Fal<double, 1> source_ground; source_ground.allocate(1, nd_profile);
  [[maybe_unused]] Fal<double, 3> a5; a5.allocate(1, nd_profile, 1, 5, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] Fal<double, 2> b; b.allocate(1, nd_profile, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] Fal<double, 2> work_1; work_1.allocate(1, nd_profile, 1, ((2 * nd_layer) + 2));
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  if ((isolir == ip_solar)) {
    if (control.l_spherical_solar) {
      spherical_solar_source(bound, sph_common, sph_comp, n_profile, n_layer, trans_0.p, source_coeff.p, l_scale_solar, adjust_solar_ke.p, s_down.p, s_up.p, nd_profile, nd_layer, nd_source_coeff);
      { const int _e1 = n_profile;
      for (l = 1; l <= _e1; ++l) {
        source_ground(l) = (albedo_surface_dir(l) * sph_comp.flux_direct(l, (n_layer + 1)));
      } }
    } else {
      solar_source(control, bound, n_profile, n_layer, flux_inc_direct.p, trans_0_dir.p, trans_0.p, source_coeff.p, l_scale_solar, adjust_solar_ke.p, flux_direct.p, s_down.p, s_up.p, nd_profile, nd_layer, nd_source_coeff);
      { const int _e2 = n_profile;
      for (l = 1; l <= _e2; ++l) {
        source_ground(l) = (((albedo_surface_dir(l) - albedo_surface_diff(l))) * flux_direct(l, n_layer));
      } }
    }
  } else {
    { const int _e3 = n_profile;
    for (l = 1; l <= _e3; ++l) {
      source_ground(l) = (((1.0 - albedo_surface_diff(l))) * d_planck_flux_surface(l));
    } }
  }
  if ((((i_scatter_method == ip_no_scatter_abs)) || ((i_scatter_method == ip_no_scatter_ext)))) {
    solver_no_scat(n_profile, n_layer, trans.p, s_down.p, s_up.p, albedo_surface_diff.p, flux_inc_down.p, d_planck_flux_surface.p, flux_total.p, nd_profile, nd_layer);
  } else if ((i_solver_clear == ip_solver_pentadiagonal)) {
    set_matrix_pentadiagonal(n_profile, n_layer, trans.p, reflect.p, s_down.p, s_up.p, albedo_surface_diff.p, flux_inc_down.p, source_ground.p, a5.p, b.p, nd_profile, nd_layer);
    n_equation = ((2 * n_layer) + 2);
    band_solver(n_profile, n_equation, 2, 2, a5.p, b.p, flux_total.p, work_1.p, nd_profile, 5, ((2 * nd_layer) + 2));
  } else if ((i_solver_clear == ip_solver_homogen_direct)) {
    solver_homogen_direct(n_profile, n_layer, trans.p, reflect.p, s_down.p, s_up.p, albedo_surface_diff.p, flux_inc_down.p, source_ground.p, flux_total.p, nd_profile, nd_layer);
  } else {
    cmessage = "*** Error: The specified solver is not valid.";
    ierr = i_err_fatal;
    throw std::runtime_error("column_solver: error exit (ereport): " + ftrim(cmessage));
  }
}

}  // namespace lfric::physics
