// two_stream (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/two_stream.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/two_coeff.hpp"
#include "physics/socrates/two_coeff_fast_lw.hpp"
#include "physics/socrates/ir_source.hpp"
#include "physics/socrates/column_solver.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"

namespace lfric::physics {

// two_stream (two_stream.f90 lines 32-222)
void two_stream(int& ierr, strctrl& control, strbound& bound, int n_profile, int n_layer, int i_2stream, int i_solver, int i_scatter_method, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* flux_inc_down_p, double* flux_inc_direct_p, double* sec_0_p, double* diffuse_albedo_p, double* direct_albedo_p, double* d_planck_flux_surface_p, strsphgeo& sph, double* tau_dir_p, double* tau_p, double* omega_p, double* asymmetry_p, double* flux_direct_p, double* flux_total_p, int nd_profile, int nd_layer, int nd_source_coeff) {
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_no_scatter_abs;
  using rad_pcf::ip_no_scatter_ext;
  using rad_pcf::ip_scatter_approx;
  using rad_pcf::ip_scatter_full;
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck_2(diff_planck_2_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 1> flux_inc_direct(flux_inc_direct_p, 1, nd_profile);
  Fa<double, 1> sec_0(sec_0_p, 1, nd_profile);
  Fa<double, 1> diffuse_albedo(diffuse_albedo_p, 1, nd_profile);
  Fa<double, 1> direct_albedo(direct_albedo_p, 1, nd_profile);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<double, 2> tau_dir(tau_dir_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> tau(tau_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> omega(omega_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> asymmetry(asymmetry_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_profile, 1, ((2 * nd_layer) + 2));
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "TWO_STREAM";
  [[maybe_unused]] Fal<double, 2> trans; trans.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> reflect; reflect.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> trans_0; trans_0.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> trans_0_dir; trans_0_dir.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 3> source_coeff; source_coeff.allocate(1, nd_profile, 1, nd_layer, 1, nd_source_coeff);
  [[maybe_unused]] Fal<double, 2> s_down; s_down.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] Fal<double, 2> s_up; s_up.allocate(1, nd_profile, 1, nd_layer);
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if ((((i_scatter_method == ip_scatter_full)) || ((i_scatter_method == ip_scatter_approx)))) {
    two_coeff(ierr, control, n_profile, 1, n_layer, i_2stream, asymmetry.p, omega.p, tau_dir.p, tau.p, isolir, sec_0.p, sph.common.path_div.p, trans.p, reflect.p, trans_0_dir.p, trans_0.p, source_coeff.p, nd_profile, 1, nd_layer, 1, nd_layer, nd_source_coeff);
  } else if ((((i_scatter_method == ip_no_scatter_abs)) || ((i_scatter_method == ip_no_scatter_ext)))) {
    two_coeff_fast_lw(n_profile, 1, n_layer, l_ir_source_quad, tau.p, trans.p, source_coeff.p, nd_profile, nd_layer, 1, nd_layer, nd_source_coeff);
    {
      const auto _l8 = fview(reflect.sec<2>(RG(1, n_profile, 1), RG(1, n_layer, 1)));
      for (int _i2 = 1; _i2 <= _l8.ext[1]; ++_i2)
        for (int _i1 = 1; _i1 <= _l8.ext[0]; ++_i1)
          _l8.at(_i1, _i2) = 0.0e+00;
    }
  }
  if ((isolir == ip_infra_red)) {
    ir_source(n_profile, 1, n_layer, source_coeff.p, diff_planck.p, l_ir_source_quad, diff_planck_2.p, s_down.p, s_up.p, nd_profile, nd_layer, nd_source_coeff);
  }
  column_solver(ierr, control, bound, sph.common, sph.allsky, n_profile, n_layer, i_scatter_method, i_solver, trans.p, reflect.p, trans_0_dir.p, trans_0.p, source_coeff.p, isolir, flux_inc_direct.p, flux_inc_down.p, s_down.p, s_up.p, diffuse_albedo.p, direct_albedo.p, d_planck_flux_surface.p, l_scale_solar, adjust_solar_ke.p, flux_direct.p, flux_total.p, nd_profile, nd_layer, nd_source_coeff);
}

}  // namespace lfric::physics
