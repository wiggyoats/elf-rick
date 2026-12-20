// monochromatic_radiance_sph (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/monochromatic_radiance_sph.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/copy_clr_full.hpp"
#include "physics/socrates/copy_clr_sol.hpp"
#include "physics/socrates/sph_solver.hpp"
#include "physics/socrates/calc_radiance_ipa.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_ss_prop.hpp"

namespace lfric::physics {

// monochromatic_radiance_sph (monochromatic_radiance_sph.f90 lines 31-533)
void monochromatic_radiance_sph(int& ierr, strctrl& control, int n_profile, int n_layer, int n_order_phase, int ms_min, int ms_max, int i_truncation, int* ls_local_trunc_p, double accuracy_adaptive, double euler_factor, int i_sph_algorithm, int i_sph_mode, lg l_rescale, int* ia_sph_mm_p, double* cg_coeff_p, double* uplm_zero_p, double* uplm_sol_p, lg l_scale_solar, double* adjust_solar_ke_p, int isolir, double* diff_planck_p, lg l_ir_source_quad, double* diff_planck_2_p, double* zen_0_p, double* flux_inc_down_p, double* i_direct_p, double* d_planck_flux_surface_p, int ls_brdf_trunc, int n_brdf_basis_fnc, double* rho_alb_p, double* f_brdf_p, double* brdf_sol_p, double* brdf_hemi_p, str_ss_prop& ss_prop, int i_cloud, int n_cloud_top, int* n_column_slv_p, int* list_column_slv_p, int* i_clm_lyr_chn_p, int* i_clm_cld_typ_p, double* area_column_p, int n_viewing_level, int* i_rad_layer_p, double* frac_rad_layer_p, int n_direction, double* direction_p, double* flux_direct_p, double* flux_total_p, double* radiance_p, double* j_radiance_p, int nd_profile, int nd_layer, int nd_layer_clr, int id_ct, int nd_column, int nd_flux_profile, int nd_radiance_profile, int nd_j_profile, int nd_max_order, int nd_sph_coeff, int nd_brdf_basis_fnc, int nd_brdf_trunc, int nd_viewing_level, int nd_direction) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_cloud_clear;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_sph_direct;
  using rad_pcf::ip_sph_reduced_iter;
  using rad_pcf::ip_cloud_mix_max;
  using rad_pcf::ip_cloud_mix_random;
  using rad_pcf::ip_cloud_triple;
  using rad_pcf::ip_cloud_part_corr;
  using rad_pcf::ip_cloud_part_corr_cnv;
  using rad_pcf::ip_cloud_column_max;
  using errormessagelength_mod::errormessagelength;
  Fa<int, 1> ls_local_trunc(ls_local_trunc_p, 0, nd_max_order);
  Fa<int, 1> ia_sph_mm(ia_sph_mm_p, 0, nd_max_order);
  Fa<double, 1> cg_coeff(cg_coeff_p, 1, nd_sph_coeff);
  Fa<double, 1> uplm_zero(uplm_zero_p, 1, nd_sph_coeff);
  Fa<double, 2> uplm_sol(uplm_sol_p, 1, nd_profile, 1, nd_sph_coeff);
  Fa<double, 2> adjust_solar_ke(adjust_solar_ke_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck(diff_planck_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 2> diff_planck_2(diff_planck_2_p, 1, nd_profile, 1, nd_layer);
  Fa<double, 1> zen_0(zen_0_p, 1, nd_profile);
  Fa<double, 1> flux_inc_down(flux_inc_down_p, 1, nd_profile);
  Fa<double, 2> i_direct(i_direct_p, 1, nd_profile, 0, nd_layer);
  Fa<double, 1> d_planck_flux_surface(d_planck_flux_surface_p, 1, nd_profile);
  Fa<double, 2> rho_alb(rho_alb_p, 1, nd_profile, 1, nd_brdf_basis_fnc);
  Fa<double, 4> f_brdf(f_brdf_p, 1, nd_brdf_basis_fnc, 0, (nd_brdf_trunc / 2), 0, (nd_brdf_trunc / 2), 0, nd_brdf_trunc);
  Fa<double, 3> brdf_sol(brdf_sol_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<double, 3> brdf_hemi(brdf_hemi_p, 1, nd_profile, 1, nd_brdf_basis_fnc, 1, nd_direction);
  Fa<int, 1> n_column_slv(n_column_slv_p, 1, nd_profile);
  Fa<int, 2> list_column_slv(list_column_slv_p, 1, nd_profile, 1, nd_column);
  Fa<int, 2> i_clm_lyr_chn(i_clm_lyr_chn_p, 1, nd_profile, 1, nd_column);
  Fa<int, 2> i_clm_cld_typ(i_clm_cld_typ_p, 1, nd_profile, 1, nd_column);
  Fa<double, 2> area_column(area_column_p, 1, nd_profile, 1, nd_column);
  Fa<int, 1> i_rad_layer(i_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 1> frac_rad_layer(frac_rad_layer_p, 1, nd_viewing_level);
  Fa<double, 3> direction(direction_p, 1, nd_radiance_profile, 1, nd_direction, 1, 2);
  Fa<double, 2> flux_direct(flux_direct_p, 1, nd_flux_profile, 0, nd_layer);
  Fa<double, 2> flux_total(flux_total_p, 1, nd_flux_profile, 1, ((2 * nd_layer) + 2));
  Fa<double, 3> radiance(radiance_p, 1, nd_radiance_profile, 1, nd_viewing_level, 1, nd_direction);
  Fa<double, 2> j_radiance(j_radiance_p, 1, nd_j_profile, 1, nd_viewing_level);
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "MONOCHROMATIC_RADIANCE_SPH";
  [[maybe_unused]] int nd_red_eigensystem = uninit_value<int>();
  [[maybe_unused]] int nd_sph_equation = uninit_value<int>();
  [[maybe_unused]] int nd_sph_diagonal = uninit_value<int>();
  [[maybe_unused]] int nd_sph_cf_weight = uninit_value<int>();
  [[maybe_unused]] int nd_sph_u_range = uninit_value<int>();
  [[maybe_unused]] int nd_profile_column = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> tau_clr_f;
  [[maybe_unused]] Fal<double, 2> tau_clr_dir_f;
  [[maybe_unused]] Fal<double, 2> omega_clr_f;
  [[maybe_unused]] Fal<double, 3> phase_fnc_clr_f;
  [[maybe_unused]] Fal<double, 2> forward_scatter_clr_f;
  [[maybe_unused]] Fal<double, 3> phase_fnc_solar_clr_f;
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  std::string cmessage(errormessagelength, ' ');
  if ((i_cloud == ip_cloud_clear)) {
    nd_red_eigensystem = (((nd_max_order + 1)) / 2);
    nd_sph_equation = ((2 * nd_layer) * nd_red_eigensystem);
    nd_sph_diagonal = (6 * nd_red_eigensystem);
    if ((i_sph_algorithm == ip_sph_direct)) {
      nd_sph_cf_weight = (nd_max_order + 1);
      nd_sph_u_range = (2 * nd_red_eigensystem);
    } else if ((i_sph_algorithm == ip_sph_reduced_iter)) {
      nd_sph_cf_weight = nd_direction;
      nd_sph_u_range = nd_sph_equation;
    }
    tau_clr_f.allocate(1, nd_profile, 1, nd_layer);
    tau_clr_dir_f.allocate(1, nd_profile, 1, nd_layer);
    omega_clr_f.allocate(1, nd_profile, 1, nd_layer);
    phase_fnc_clr_f.allocate(1, nd_profile, 1, nd_layer, 1, nd_max_order);
    forward_scatter_clr_f.allocate(1, nd_profile, 1, nd_layer);
    phase_fnc_solar_clr_f.allocate(1, nd_radiance_profile, 1, nd_layer, 1, nd_direction);
    copy_clr_full(n_profile, n_layer, n_cloud_top, control, n_order_phase, ss_prop.tau_clr.p, ss_prop.tau_clr_dir.p, ss_prop.omega_clr.p, ss_prop.phase_fnc_clr.p, ss_prop.tau.p, ss_prop.tau_dir.p, ss_prop.omega.p, ss_prop.phase_fnc.p, tau_clr_f.p, tau_clr_dir_f.p, omega_clr_f.p, phase_fnc_clr_f.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_max_order);
    if ((((i_sph_algorithm == ip_sph_reduced_iter)) && ((isolir == ip_solar)))) {
      copy_clr_sol(n_profile, n_layer, n_cloud_top, n_direction, l_rescale, ss_prop.forward_scatter_clr.p, ss_prop.phase_fnc_solar_clr.p, ss_prop.forward_scatter.p, ss_prop.phase_fnc_solar.p, forward_scatter_clr_f.p, phase_fnc_solar_clr_f.p, nd_profile, nd_layer, nd_layer_clr, id_ct, nd_direction);
    }
    sph_solver(n_profile, n_layer, ms_min, ms_max, i_truncation, ls_local_trunc.p, cg_coeff.p, uplm_zero.p, ia_sph_mm.p, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, isolir, l_scale_solar, adjust_solar_ke.p, i_direct.p, zen_0.p, uplm_sol.p, diff_planck.p, flux_inc_down.p, l_ir_source_quad, diff_planck_2.p, tau_clr_f.p, omega_clr_f.p, phase_fnc_clr_f.p, phase_fnc_solar_clr_f.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, d_planck_flux_surface.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction.p, flux_direct.p, flux_total.p, radiance.p, j_radiance.p, nd_profile, nd_layer, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_red_eigensystem, nd_sph_equation, nd_sph_diagonal, nd_sph_cf_weight, nd_sph_u_range, nd_viewing_level, nd_direction);
    tau_clr_f.deallocate();
    tau_clr_dir_f.deallocate();
    omega_clr_f.deallocate();
    phase_fnc_clr_f.deallocate();
    forward_scatter_clr_f.deallocate();
    phase_fnc_solar_clr_f.deallocate();
  } else if (((((((i_cloud == ip_cloud_mix_max)) || ((i_cloud == ip_cloud_mix_random))) || ((i_cloud == ip_cloud_triple))) || ((i_cloud == ip_cloud_part_corr))) || ((i_cloud == ip_cloud_part_corr_cnv)))) {
    cmessage = (std::string("*** ERROR: Radiances cannot yet be computed using ") + std::string("coupled overlaps."));
    ierr = i_err_fatal;
    throw std::runtime_error("monochromatic_radiance_sph: error exit (ereport): " + ftrim(cmessage));
  } else if ((i_cloud == ip_cloud_column_max)) {
    nd_profile_column = std::max<int>(1, n_profile);
    { const int _e1 = n_profile;
    for (l = 1; l <= _e1; ++l) {
      nd_profile_column = std::max<int>(nd_profile_column, n_column_slv(l));
    } }
    nd_red_eigensystem = (((nd_max_order + 1)) / 2);
    nd_sph_equation = ((2 * nd_layer) * nd_red_eigensystem);
    nd_sph_diagonal = (6 * nd_red_eigensystem);
    if ((i_sph_algorithm == ip_sph_direct)) {
      nd_sph_cf_weight = (nd_max_order + 1);
      nd_sph_u_range = (2 * nd_red_eigensystem);
    } else if ((i_sph_algorithm == ip_sph_reduced_iter)) {
      nd_sph_cf_weight = nd_direction;
      nd_sph_u_range = nd_sph_equation;
    }
    calc_radiance_ipa(n_profile, n_layer, n_cloud_top, n_order_phase, ms_min, ms_max, ls_local_trunc.p, i_truncation, accuracy_adaptive, euler_factor, i_sph_algorithm, i_sph_mode, l_rescale, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, l_scale_solar, adjust_solar_ke.p, isolir, diff_planck.p, l_ir_source_quad, diff_planck_2.p, flux_inc_down.p, zen_0.p, d_planck_flux_surface.p, ls_brdf_trunc, n_brdf_basis_fnc, rho_alb.p, f_brdf.p, brdf_sol.p, brdf_hemi.p, ss_prop, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, n_viewing_level, i_rad_layer.p, frac_rad_layer.p, n_direction, direction.p, flux_direct.p, flux_total.p, i_direct.p, radiance.p, j_radiance.p, nd_profile, nd_layer, nd_column, nd_flux_profile, nd_radiance_profile, nd_j_profile, nd_max_order, nd_sph_coeff, nd_brdf_basis_fnc, nd_brdf_trunc, nd_red_eigensystem, nd_sph_equation, nd_sph_diagonal, nd_sph_cf_weight, nd_sph_u_range, nd_viewing_level, nd_direction, nd_profile_column);
  }
}

}  // namespace lfric::physics
