// radiance_calc (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/radiance_calc.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/gas_list_pcf.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/set_truncation.hpp"
#include "physics/socrates/sol_scat_cos.hpp"
#include "physics/socrates/calc_cg_coeff.hpp"
#include "physics/socrates/calc_uplm_zero.hpp"
#include "physics/socrates/calc_uplm_sol.hpp"
#include "physics/socrates/calc_brdf.hpp"
#include "physics/socrates/diff_albedo_basis.hpp"
#include "physics/socrates/set_rad_layer.hpp"
#include "physics/socrates/set_cloud_pointer.hpp"
#include "physics/socrates/set_cloud_geometry.hpp"
#include "physics/socrates/aggregate_cloud.hpp"
#include "physics/socrates/overlap_coupled.hpp"
#include "physics/socrates/cloud_maxcs_split.hpp"
#include "physics/socrates/inter_pt.hpp"
#include "physics/socrates/inter_pt_lookup.hpp"
#include "physics/socrates/inter_t_lookup.hpp"
#include "physics/socrates/def_qy.hpp"
#include "physics/socrates/check_phf_term.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/spherical_path.hpp"
#include "physics/socrates/ses_rescale_contm.hpp"
#include "physics/socrates/rescale_continuum.hpp"
#include "physics/socrates/def_ss_prop.hpp"
#include "physics/socrates/grey_opt_prop.hpp"
#include "physics/socrates/rescale_phase_fnc.hpp"
#include "physics/socrates/inter_k.hpp"
#include "physics/socrates/scale_absorb.hpp"
#include "physics/socrates/sum_k.hpp"
#include "physics/socrates/def_planck.hpp"
#include "physics/socrates/diff_planck_source_mod.hpp"
#include "physics/socrates/solve_band_without_gas.hpp"
#include "physics/socrates/solve_band_random_overlap.hpp"
#include "physics/socrates/solve_band_random_overlap_resort_rebin.hpp"
#include "physics/socrates/solve_band_k_eqv_scl.hpp"
#include "physics/socrates/solve_band_ses.hpp"
#include "physics/socrates/adjust_ir_radiance.hpp"
#include "physics/socrates/def_aer.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// radiance_calc (radiance_calc.f90 lines 27-2183)
void radiance_calc(strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, straer& aer, strbound& bound, strout& radout) {
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_two_stream;
  using rad_pcf::ip_sph_reduced_iter;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::ip_infra_red;
  using rad_pcf::i_normal;
  using rad_pcf::ip_aerosol_param_moist;
  using rad_pcf::ip_aerosol_param_phf_moist;
  using rad_pcf::ip_overlap_single;
  using rad_pcf::ip_overlap_random;
  using rad_pcf::ip_overlap_exact_major;
  using rad_pcf::ip_overlap_random_resort_rebin;
  using rad_pcf::ip_overlap_k_eqv_scl;
  using rad_pcf::ip_overlap_k_eqv;
  using rad_pcf::ip_overlap_mix_ses2;
  using rad_pcf::ip_cloud_column_max;
  using rad_pcf::ip_cloud_mcica;
  using rad_pcf::ip_cloud_mix_max;
  using rad_pcf::ip_cloud_mix_random;
  using rad_pcf::ip_cloud_part_corr;
  using rad_pcf::ip_cloud_part_corr_cnv;
  using rad_pcf::ip_cloud_triple;
  using rad_pcf::ip_overlap_hybrid;
  using rad_pcf::ip_overlap_k_eqv_mod;
  using rad_pcf::ip_region_clear;
  using rad_pcf::ip_region_strat;
  using rad_pcf::ip_region_conv;
  using rad_pcf::ip_scale_ses2;
  using rad_pcf::ip_scale_band;
  using rad_pcf::ip_scale_term;
  using rad_pcf::ip_scale_lookup;
  using rad_pcf::ip_scale_t_lookup;
  using rad_pcf::ip_scale_null;
  using gas_list_pcf::ip_h2o;
  using gas_list_pcf::ip_air;
  using gas_list_pcf::molar_weight;
  using rad_ccf::mol_weight_air;
  using errormessagelength_mod::errormessagelength;
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  const std::string routinename = "RADIANCE_CALC";
  [[maybe_unused]] int i_band = uninit_value<int>();
  [[maybe_unused]] int i_gas = uninit_value<int>();
  [[maybe_unused]] int n_gas = uninit_value<int>();
  [[maybe_unused]] int i_gas_band = uninit_value<int>();
  [[maybe_unused]] int i_gas_band_1 = uninit_value<int>();
  [[maybe_unused]] int i_gas_band_2 = uninit_value<int>();
  [[maybe_unused]] int i_cont_band = uninit_value<int>();
  [[maybe_unused]] int i_gas_band_sb = uninit_value<int>();
  [[maybe_unused]] int n_continuum = uninit_value<int>();
  [[maybe_unused]] int i_continuum = uninit_value<int>();
  [[maybe_unused]] int i_pointer_water = uninit_value<int>();
  [[maybe_unused]] int n_cont = uninit_value<int>();
  [[maybe_unused]] int i_abs = uninit_value<int>();
  [[maybe_unused]] int n_abs = uninit_value<int>();
  [[maybe_unused]] int i_gas_overlap = uninit_value<int>();
  [[maybe_unused]] int i_path = uninit_value<int>();
  [[maybe_unused]] int i_wl = uninit_value<int>();
  [[maybe_unused]] int nd_abs = uninit_value<int>();
  [[maybe_unused]] int nd_k_term = uninit_value<int>();
  [[maybe_unused]] lg l_solar_phf = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_rescale_solar_phf = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] int n_order_phase = uninit_value<int>();
  [[maybe_unused]] int n_cloud_top = uninit_value<int>();
  [[maybe_unused]] int n_region = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> n_cloud_profile; n_cloud_profile.allocate(dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<int, 2> i_cloud_profile; i_cloud_profile.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<lg, 1> l_cloud_cmp; l_cloud_cmp.allocate(1, dimen.nd_cloud_component);
  [[maybe_unused]] Fal<int, 1> i_phase_cmp; i_phase_cmp.allocate(1, dimen.nd_cloud_component);
  [[maybe_unused]] Fal<int, 1> i_cloud_type; i_cloud_type.allocate(1, dimen.nd_cloud_component);
  [[maybe_unused]] Fal<int, 1> type_region; type_region.allocate(1, dimen.nd_region);
  [[maybe_unused]] int k_clr = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> i_region_cloud; i_region_cloud.allocate(1, dimen.nd_cloud_type);
  [[maybe_unused]] Fal<double, 3> frac_region; frac_region.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, 1, dimen.nd_region);
  [[maybe_unused]] Fal<int, 2> i_humidity_pointer; i_humidity_pointer.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int j_cont = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] lg l_gas_band = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_cont_band = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_abs_band = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_moist_aerosol = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_clear_band = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_water = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_actinic = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] Fal<double, 1> solar_irrad_band; solar_irrad_band.allocate(1, dimen.nd_profile);
  [[maybe_unused]] Fal<double, 2> solar_irrad_band_ses; solar_irrad_band_ses.allocate(1, dimen.nd_profile, 1, spectrum.dim.nd_k_term);
  [[maybe_unused]] Fal<double, 3> gas_frac_rescaled; gas_frac_rescaled.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, spectrum.dim.nd_species);
  [[maybe_unused]] Fal<double, 2> gas_mix_amt; gas_mix_amt.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 3> amount_continuum; amount_continuum.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, spectrum.dim.nd_continuum);
  [[maybe_unused]] Fal<double, 1> k_continuum_mono; k_continuum_mono.allocate(1, spectrum.dim.nd_continuum);
  [[maybe_unused]] lg l_diff_alb = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] Fal<double, 3> brdf_sol; brdf_sol.allocate(1, dimen.nd_profile, 1, dimen.nd_brdf_basis_fnc, 1, dimen.nd_direction);
  [[maybe_unused]] Fal<double, 3> brdf_hemi; brdf_hemi.allocate(1, dimen.nd_profile, 1, dimen.nd_brdf_basis_fnc, 1, dimen.nd_direction);
  [[maybe_unused]] Fal<double, 1> diffuse_alb_basis; diffuse_alb_basis.allocate(1, dimen.nd_brdf_basis_fnc);
  [[maybe_unused]] double delta_humidity = uninit_value<double>();
  [[maybe_unused]] int nhumidity_common = uninit_value<int>();
  str_ss_prop ss_prop;
  strplanck planck;
  strsphgeo sph;
  [[maybe_unused]] Fal<strqy, 1> photol;
  [[maybe_unused]] Fal<double, 4> k_esft_layer; k_esft_layer.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, spectrum.dim.nd_k_term, 1, spectrum.dim.nd_species);
  [[maybe_unused]] Fal<double, 3> k_mix_gas_layer; k_mix_gas_layer.allocate(1, dimen.nd_profile, 1, spectrum.dim.nd_k_term, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 4> k_contm_layer; k_contm_layer.allocate(1, dimen.nd_profile, 1, spectrum.dim.nd_k_term, 1, dimen.nd_layer, 1, spectrum.dim.nd_continuum);
  [[maybe_unused]] Fal<double, 4> k_esft_cont_layer; k_esft_cont_layer.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, spectrum.dim.nd_k_term_cont, 1, spectrum.dim.nd_cont);
  [[maybe_unused]] Fal<double, 4> k_abs_layer;
  [[maybe_unused]] Fal<double, 3> k_cont_layer;
  [[maybe_unused]] Fal<double, 2> w_abs_esft;
  [[maybe_unused]] Fal<int, 1> index_abs;
  [[maybe_unused]] Fal<int, 1> n_abs_esft;
  [[maybe_unused]] Fal<int, 2> i_scatter_method_term;
  [[maybe_unused]] Fal<lg, 1> l_cont_added;
  [[maybe_unused]] int ls_max_order = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> ls_local_trunc; ls_local_trunc.allocate(0, dimen.nd_max_order);
  [[maybe_unused]] Fal<int, 1> ms_trunc; ms_trunc.allocate(0, dimen.nd_max_order);
  [[maybe_unused]] Fal<int, 1> ia_sph_mm; ia_sph_mm.allocate(0, dimen.nd_max_order);
  [[maybe_unused]] Fal<double, 1> cg_coeff; cg_coeff.allocate(1, dimen.nd_sph_coeff);
  [[maybe_unused]] Fal<double, 1> uplm_zero; uplm_zero.allocate(1, dimen.nd_sph_coeff);
  [[maybe_unused]] Fal<double, 2> uplm_sol; uplm_sol.allocate(1, dimen.nd_radiance_profile, 1, dimen.nd_sph_coeff);
  [[maybe_unused]] Fal<double, 2> cos_sol_view; cos_sol_view.allocate(1, dimen.nd_radiance_profile, 1, dimen.nd_direction);
  [[maybe_unused]] Fal<int, 1> i_rad_layer; i_rad_layer.allocate(1, dimen.nd_viewing_level);
  [[maybe_unused]] Fal<double, 1> frac_rad_layer; frac_rad_layer.allocate(1, dimen.nd_viewing_level);
  [[maybe_unused]] Fal<double, 2> i_direct; i_direct.allocate(1, dimen.nd_radiance_profile, 0, dimen.nd_layer);
  [[maybe_unused]] lg l_initial = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] Fal<lg, 1> l_initial_band; l_initial_band.allocate(1, spectrum.dim.nd_band);
  [[maybe_unused]] Fal<lg, 1> l_initial_channel; l_initial_channel.allocate(1, dimen.nd_channel);
  [[maybe_unused]] Fal<lg, 1> l_initial_channel_tile; l_initial_channel_tile.allocate(1, dimen.nd_channel);
  [[maybe_unused]] Fal<double, 3> cloud_overlap; cloud_overlap.allocate(1, dimen.nd_profile, (dimen.id_cloud_top - 1), dimen.nd_layer, 1, dimen.nd_overlap_coeff);
  [[maybe_unused]] Fal<double, 2> w_free; w_free.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<int, 1> n_column_cld; n_column_cld.allocate(1, dimen.nd_profile);
  [[maybe_unused]] Fal<int, 1> n_column_slv; n_column_slv.allocate(1, dimen.nd_profile);
  [[maybe_unused]] Fal<int, 2> list_column_slv; list_column_slv.allocate(1, dimen.nd_profile, 1, dimen.nd_column);
  [[maybe_unused]] Fal<int, 2> i_clm_lyr_chn; i_clm_lyr_chn.allocate(1, dimen.nd_profile, 1, dimen.nd_column);
  [[maybe_unused]] Fal<int, 2> i_clm_cld_typ; i_clm_cld_typ.allocate(1, dimen.nd_profile, 1, dimen.nd_column);
  [[maybe_unused]] Fal<double, 2> area_column; area_column.allocate(1, dimen.nd_profile, 1, dimen.nd_column);
  [[maybe_unused]] Fal<double, 2> cloud_absorptivity_band; cloud_absorptivity_band.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> cloud_extinction_band; cloud_extinction_band.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> ls_cloud_absorptivity_band; ls_cloud_absorptivity_band.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> ls_cloud_extinction_band; ls_cloud_extinction_band.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> cnv_cloud_absorptivity_band; cnv_cloud_absorptivity_band.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> cnv_cloud_extinction_band; cnv_cloud_extinction_band.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<int, 2> jp; jp.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] int jp1 = uninit_value<int>();
  [[maybe_unused]] Fal<int, 2> jph2oc; jph2oc.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<int, 2> jt; jt.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] int jt1 = uninit_value<int>();
  [[maybe_unused]] Fal<int, 2> jtt; jtt.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] int jtt1 = uninit_value<int>();
  [[maybe_unused]] Fal<int, 2> jto2c; jto2c.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<int, 2> jtswo3; jtswo3.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<int, 2> jt_ct; jt_ct.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<int, 3> jgf; jgf.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, spectrum.dim.nd_species_sb);
  [[maybe_unused]] Fal<int, 3> jgfp1; jgfp1.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, spectrum.dim.nd_species_sb);
  [[maybe_unused]] int jgf0 = uninit_value<int>();
  [[maybe_unused]] int jgf1 = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> fac00; fac00.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> fac01; fac01.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> fac10; fac10.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> fac11; fac11.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> fac00c; fac00c.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> fac01c; fac01c.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> fac10c; fac10c.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> fac11c; fac11c.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> facc00; facc00.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> facc01; facc01.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> wt_ct; wt_ct.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 3> fgf; fgf.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, spectrum.dim.nd_species_sb);
  [[maybe_unused]] int n_gas_lk = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> i_gas_lk; i_gas_lk.allocate(1, spectrum.dim.nd_species);
  [[maybe_unused]] Fal<int, 3> jt_gas;
  [[maybe_unused]] Fal<double, 3> wt_gas;
  [[maybe_unused]] int n_t_lookup = uninit_value<int>();
  [[maybe_unused]] Fal<int, 2> jt_qy;
  [[maybe_unused]] Fal<double, 2> wt_qy;
  [[maybe_unused]] lg l_grey_cont = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] Fal<lg, 1> l_photol_only;
  [[maybe_unused]] int nd_esft_max = uninit_value<int>();
  [[maybe_unused]] int major_abs = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  allocate_out(radout, control, dimen, spectrum);
  if ((control.i_angular_integration == ip_two_stream)) {
    n_order_phase = 1;
    l_solar_phf = false;
    l_rescale_solar_phf = false;
  } else if ((control.i_angular_integration == ip_spherical_harmonic)) {
    set_truncation(ierr, control.i_truncation, control.ls_global_trunc, ls_max_order, ls_local_trunc.p, control.ms_min, control.ms_max, ms_trunc.p, ia_sph_mm.p, n_order_phase, dimen.nd_max_order);
    l_solar_phf = (((control.isolir == ip_solar)) && ((control.i_sph_algorithm == ip_sph_reduced_iter)));
    l_rescale_solar_phf = (control.l_rescale && l_solar_phf);
    if (l_solar_phf) {
      sol_scat_cos(atm.n_profile, atm.n_direction, bound.zen_0.p, atm.direction.p, cos_sol_view.p, dimen.nd_profile, dimen.nd_direction);
    }
    calc_cg_coeff(ls_max_order, ia_sph_mm.p, control.ms_min, ms_trunc.p, cg_coeff.p, dimen.nd_max_order, dimen.nd_sph_coeff);
    calc_uplm_zero(control.ms_min, control.ms_max, ia_sph_mm.p, ls_local_trunc.p, uplm_zero.p, dimen.nd_max_order, dimen.nd_sph_coeff);
    if ((control.isolir == ip_solar)) {
      calc_uplm_sol(atm.n_profile, control.ms_min, control.ms_max, ia_sph_mm.p, ls_local_trunc.p, bound.zen_0.p, uplm_sol.p, dimen.nd_profile, dimen.nd_max_order, dimen.nd_sph_coeff);
    }
    if ((control.i_sph_algorithm == ip_sph_reduced_iter)) {
      calc_brdf(control.isolir, control.ms_min, control.ms_max, ia_sph_mm.p, uplm_sol.p, uplm_zero.p, bound.n_brdf_basis_fnc, control.ls_brdf_trunc, bound.f_brdf.p, atm.n_profile, atm.n_direction, atm.direction.p, brdf_sol.p, brdf_hemi.p, dimen.nd_profile, dimen.nd_radiance_profile, dimen.nd_direction, dimen.nd_max_order, dimen.nd_sph_coeff, dimen.nd_brdf_basis_fnc, dimen.nd_brdf_trunc);
    }
    l_diff_alb = false;
    { const int _e1 = spectrum.basic.n_band;
    for (i_band = 1; i_band <= _e1; ++i_band) {
      l_diff_alb = ((((l_diff_alb || ((control.i_gas_overlap_band(i_band) == ip_overlap_k_eqv))) || ((control.i_gas_overlap_band(i_band) == ip_overlap_k_eqv_scl))) || ((control.i_gas_overlap_band(i_band) == ip_overlap_k_eqv_mod))) || (((control.i_gas_overlap_band(i_band) == ip_overlap_hybrid) && (spectrum.gas.i_overlap(i_band) == ip_overlap_k_eqv_scl))));
    } }
    if ((((control.isolir == ip_infra_red)) && l_diff_alb)) {
      diff_albedo_basis(bound.n_brdf_basis_fnc, control.ls_brdf_trunc, bound.f_brdf.p, &uplm_zero(ia_sph_mm(0)), diffuse_alb_basis.p, dimen.nd_brdf_basis_fnc, dimen.nd_brdf_trunc, dimen.nd_sph_coeff);
    }
    set_rad_layer(ierr, atm.n_layer, atm.n_viewing_level, atm.viewing_level.p, i_rad_layer.p, frac_rad_layer.p, dimen.nd_viewing_level);
  }
  i_pointer_water = std::max<int>(spectrum.cont.index_water, 1);
  l_water = [&]() { const auto _v9 = fview(spectrum.gas.type_absorb.sec<1>(RG(1, spectrum.gas.n_absorb, 1))); bool _acc = false; for (int _i2 = 1; _i2 <= _v9.ext[0]; ++_i2) { if ((_v9.at(_i2) == ip_h2o)) _acc = true; } return _acc; }();
  if (control.l_aerosol) {
    l_moist_aerosol = false;
    { const int _e10 = spectrum.aerosol.n_aerosol;
    for (j = 1; j <= _e10; ++j) {
      { const auto _c11 = spectrum.aerosol.i_aerosol_parm(j);
      if (_c11 == ip_aerosol_param_moist || _c11 == ip_aerosol_param_phf_moist) {
        l_moist_aerosol = true;
        nhumidity_common = spectrum.aerosol.nhumidity(j);
      }
      }
    } }
    if (l_moist_aerosol) {
      delta_humidity = (1.0e+00 / ((static_cast<double>(nhumidity_common) - 1.0e+00)));
      { const int _e12 = atm.n_layer;
      for (i = 1; i <= _e12; ++i) {
        { const int _e13 = atm.n_profile;
        for (l = 1; l <= _e13; ++l) {
          i_humidity_pointer(l, i) = (1 + static_cast<int>((aer.mean_rel_humidity(l, i) * ((nhumidity_common - 1)))));
        } }
      } }
    }
  }
  if (control.l_cloud) {
    set_cloud_pointer(ierr, cld.n_condensed, cld.type_condensed.p, control.i_cloud_representation, control.l_drop, control.l_ice, i_phase_cmp.p, i_cloud_type.p, l_cloud_cmp.p, dimen.nd_cloud_component);
    set_cloud_geometry(atm.n_profile, atm.n_layer, control.l_global_cloud_top, cld.w_cloud.p, n_cloud_top, n_cloud_profile.p, i_cloud_profile.p, dimen.nd_profile, dimen.nd_layer, dimen.id_cloud_top);
    k_clr = 1;
    if ((((control.i_cloud == ip_cloud_triple)) || ((control.i_cloud == ip_cloud_part_corr_cnv)))) {
      n_region = 3;
      type_region(1) = ip_region_clear;
      type_region(2) = ip_region_strat;
      type_region(3) = ip_region_conv;
      aggregate_cloud(ierr, atm.n_profile, atm.n_layer, n_cloud_top, control.i_cloud, control.i_cloud_representation, cld.n_cloud_type, cld.frac_cloud.p, i_region_cloud.p, frac_region.p, dimen.nd_profile, dimen.nd_layer, dimen.nd_cloud_type, dimen.nd_region, dimen.id_cloud_top);
    } else if (((((control.i_cloud == ip_cloud_mix_max)) || ((control.i_cloud == ip_cloud_mix_random))) || ((control.i_cloud == ip_cloud_part_corr)))) {
      n_region = 2;
      type_region(1) = ip_region_clear;
      type_region(2) = ip_region_strat;
      { const int _e14 = atm.n_layer;
      for (i = n_cloud_top; i <= _e14; ++i) {
        { const int _e15 = atm.n_profile;
        for (l = 1; l <= _e15; ++l) {
          frac_region(l, i, 2) = 1.0e+00;
        } }
      } }
    }
    if (((((((control.i_cloud == ip_cloud_mix_max)) || ((control.i_cloud == ip_cloud_mix_random))) || ((control.i_cloud == ip_cloud_triple))) || ((control.i_cloud == ip_cloud_part_corr))) || ((control.i_cloud == ip_cloud_part_corr_cnv)))) {
      overlap_coupled(atm.n_profile, atm.n_layer, n_cloud_top, cld.w_cloud.p, w_free.p, n_region, type_region.p, frac_region.p, atm.p.p, control.i_cloud, cloud_overlap.p, dimen.nd_profile, dimen.nd_layer, dimen.nd_overlap_coeff, dimen.nd_region, dimen.id_cloud_top, cld.dp_corr_strat, cld.dp_corr_conv, radout.tot_cloud_cover.p);
    } else if ((control.i_cloud == ip_cloud_column_max)) {
      cloud_maxcs_split(ierr, atm.n_profile, atm.n_layer, n_cloud_top, cld.w_cloud.p, cld.frac_cloud.p, cld.n_cloud_type, n_column_cld.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, dimen.nd_profile, dimen.nd_layer, dimen.id_cloud_top, dimen.nd_column, dimen.nd_cloud_type);
    }
  } else {
    n_cloud_top = (atm.n_layer + 1);
  }
  if ([&]() { const auto _v23 = fview(spectrum.gas.i_scale_fnc.sec<1>(RG(control.first_band, control.last_band, 1), IX(1))); bool _acc = false; for (int _i16 = 1; _i16 <= _v23.ext[0]; ++_i16) { if ((_v23.at(_i16) == ip_scale_ses2)) _acc = true; } return _acc; }()) {
    inter_pt(dimen.nd_profile, dimen.nd_layer, atm.n_profile, atm.n_layer, &atm.gas_mix_ratio(1, 1, i_pointer_water), atm.p.p, atm.t.p, fac00.p, fac01.p, fac10.p, fac11.p, fac00c.p, fac01c.p, fac10c.p, fac11c.p, facc00.p, facc01.p, jp.p, jph2oc.p, jt.p, jtt.p, jto2c.p, jtswo3.p);
  } else if ([&]() { const auto _v31 = fview(spectrum.gas.i_scale_fnc.sec<2>(RG(control.first_band, control.last_band, 1), RG(spectrum.gas.i_scale_fnc.lbound(2), spectrum.gas.i_scale_fnc.ubound(2), 1))); bool _acc = false; for (int _i25 = 1; _i25 <= _v31.ext[1]; ++_i25) for (int _i24 = 1; _i24 <= _v31.ext[0]; ++_i24) { if ((_v31.at(_i24, _i25) == ip_scale_lookup)) _acc = true; } return _acc; }()) {
    inter_pt_lookup(dimen.nd_profile, dimen.nd_layer, spectrum.dim.nd_pre, spectrum.dim.nd_tmp, spectrum.dim.nd_gas_frac, spectrum.dim.nd_species, spectrum.dim.nd_species_sb, atm.n_profile, atm.n_layer, spectrum.gas.n_gas_frac, spectrum.gas.n_absorb, spectrum.gas.type_absorb.p, spectrum.gas.l_self_broadening.p, spectrum.gas.index_sb.p, l_water, control.l_mixing_ratio, i_pointer_water, atm.p.p, atm.t.p, atm.gas_mix_ratio.p, spectrum.gas.p_lookup.p, spectrum.gas.t_lookup.p, spectrum.gas.gf_lookup.p, fac00.p, fac01.p, fac10.p, fac11.p, jp.p, jt.p, jtt.p, fgf.p, jgf.p, jgfp1.p);
  }
  n_gas_lk = 0;
  {
    const auto _l39 = fview(i_gas_lk.sec<1>(RG(i_gas_lk.lbound(1), i_gas_lk.ubound(1), 1)));
    for (int _i32 = 1; _i32 <= _l39.ext[0]; ++_i32)
      _l39.at(_i32) = 0;
  }
  { const int _e40 = spectrum.gas.n_absorb;
  for (i_gas = 1; i_gas <= _e40; ++i_gas) {
    { const int _e41 = control.last_band;
    for (i_band = control.first_band; i_band <= _e41; ++i_band) {
      if ((spectrum.gas.i_scale_fnc(i_band, i_gas) == ip_scale_t_lookup)) {
        n_gas_lk = (n_gas_lk + 1);
        i_gas_lk(i_gas) = n_gas_lk;
        break;
      }
    } }
  } }
  jt_gas.allocate(1, atm.n_profile, 1, atm.n_layer, 1, n_gas_lk);
  wt_gas.allocate(1, atm.n_profile, 1, atm.n_layer, 1, n_gas_lk);
  { const int _e42 = spectrum.gas.n_absorb;
  for (i_gas = 1; i_gas <= _e42; ++i_gas) {
    ii = i_gas_lk(i_gas);
    if ((ii > 0)) {
      inter_t_lookup(atm.n_profile, atm.n_layer, spectrum.gas.n_t_lookup_gas(i_gas), atm.n_profile, atm.n_layer, atm.t.p, spectrum.gas.t_lookup_gas.sec<1>(RG(spectrum.gas.t_lookup_gas.lbound(1), spectrum.gas.t_lookup_gas.ubound(1), 1), IX(i_gas)).p, wt_gas.sec<2>(RG(wt_gas.lbound(1), wt_gas.ubound(1), 1), RG(wt_gas.lbound(2), wt_gas.ubound(2), 1), IX(ii)).p, jt_gas.sec<2>(RG(jt_gas.lbound(1), jt_gas.ubound(1), 1), RG(jt_gas.lbound(2), jt_gas.ubound(2), 1), IX(ii)).p);
    }
  } }
  if ([&]() { const auto _v50 = fview(spectrum.contgen.i_band_k_cont.sec<2>(RG(control.first_band, control.last_band, 1), RG(spectrum.contgen.i_band_k_cont.lbound(2), spectrum.contgen.i_band_k_cont.ubound(2), 1))); bool _acc = false; for (int _i44 = 1; _i44 <= _v50.ext[1]; ++_i44) for (int _i43 = 1; _i43 <= _v50.ext[0]; ++_i43) { if ((_v50.at(_i43, _i44) > 0)) _acc = true; } return _acc; }()) {
    inter_t_lookup(dimen.nd_profile, dimen.nd_layer, spectrum.dim.nd_t_lookup_cont, atm.n_profile, atm.n_layer, atm.t.p, spectrum.contgen.t_lookup_cont.p, wt_ct.p, jt_ct.p);
  }
  photol.allocate(1, spectrum.photol.n_pathway);
  { const int _e51 = spectrum.photol.n_pathway;
  for (i_path = 1; i_path <= _e51; ++i_path) {
    n_t_lookup = spectrum.photol.n_t_lookup_photol(i_path);
    if ((n_t_lookup > 1)) {
      allocate_qy(photol(i_path), atm.n_profile, atm.n_layer, spectrum.photol.n_wl_lookup_photol(i_path));
      jt_qy.allocate(1, atm.n_profile, 1, atm.n_layer);
      wt_qy.allocate(1, atm.n_profile, 1, atm.n_layer);
      inter_t_lookup(atm.n_profile, atm.n_layer, n_t_lookup, atm.n_profile, atm.n_layer, atm.t.p, spectrum.photol.t_lookup_photol.sec<1>(RG(1, n_t_lookup, 1), IX(i_path)).p, wt_qy.p, jt_qy.p);
      { const int _e52 = spectrum.photol.n_wl_lookup_photol(i_path);
      for (i_wl = 1; i_wl <= _e52; ++i_wl) {
        { const int _e53 = atm.n_layer;
        for (i = 1; i <= _e53; ++i) {
          { const int _e54 = atm.n_profile;
          for (l = 1; l <= _e54; ++l) {
            photol(i_path).qy(l, i, i_wl) = ((wt_qy(l, i) * spectrum.photol.quantum_yield(jt_qy(l, i), i_wl, i_path)) + (((1.0 - wt_qy(l, i))) * spectrum.photol.quantum_yield((jt_qy(l, i) + 1), i_wl, i_path)));
          } }
        } }
      } }
      wt_qy.deallocate();
      jt_qy.deallocate();
    }
  } }
  if (control.l_solar_tail_flux) {
    {
      const auto _l62 = fview(radout.solar_tail_flux);
      for (int _i55 = 1; _i55 <= _l62.ext[0]; ++_i55)
        _l62.at(_i55) = 0.0;
    }
  }
  if ((control.i_angular_integration == ip_spherical_harmonic)) {
    check_phf_term(ierr, control.l_aerosol, spectrum.aerosol.n_aerosol, spectrum.aerosol.i_aerosol_parm.p, spectrum.aerosol.n_aerosol_phf_term.p, aer.n_phase_term_prsc.p, control.l_cloud, cld.n_condensed, cld.i_condensed_param.p, i_phase_cmp.p, cld.condensed_n_phf.p, cld.n_phase_term_drop_prsc, cld.n_phase_term_ice_prsc, n_order_phase, control.l_henyey_greenstein_pf, control.l_rescale, control.n_order_forward, l_solar_phf, control.n_order_phase_solar, spectrum.dim.nd_aerosol_species, dimen.nd_cloud_component);
  }
  if (control.l_cloud_extinction) {
    {
      const auto _l70 = fview(radout.cloud_extinction);
      for (int _i64 = 1; _i64 <= _l70.ext[1]; ++_i64)
        for (int _i63 = 1; _i63 <= _l70.ext[0]; ++_i63)
          _l70.at(_i63, _i64) = 0.0;
    }
    {
      const auto _l78 = fview(radout.cloud_weight_extinction);
      for (int _i72 = 1; _i72 <= _l78.ext[1]; ++_i72)
        for (int _i71 = 1; _i71 <= _l78.ext[0]; ++_i71)
          _l78.at(_i71, _i72) = 0.0;
    }
  }
  if (control.l_ls_cloud_extinction) {
    {
      const auto _l86 = fview(radout.ls_cloud_extinction);
      for (int _i80 = 1; _i80 <= _l86.ext[1]; ++_i80)
        for (int _i79 = 1; _i79 <= _l86.ext[0]; ++_i79)
          _l86.at(_i79, _i80) = 0.0;
    }
    {
      const auto _l94 = fview(radout.ls_cloud_weight_extinction);
      for (int _i88 = 1; _i88 <= _l94.ext[1]; ++_i88)
        for (int _i87 = 1; _i87 <= _l94.ext[0]; ++_i87)
          _l94.at(_i87, _i88) = 0.0;
    }
  }
  if (control.l_cnv_cloud_extinction) {
    {
      const auto _l102 = fview(radout.cnv_cloud_extinction);
      for (int _i96 = 1; _i96 <= _l102.ext[1]; ++_i96)
        for (int _i95 = 1; _i95 <= _l102.ext[0]; ++_i95)
          _l102.at(_i95, _i96) = 0.0;
    }
    {
      const auto _l110 = fview(radout.cnv_cloud_weight_extinction);
      for (int _i104 = 1; _i104 <= _l110.ext[1]; ++_i104)
        for (int _i103 = 1; _i103 <= _l110.ext[0]; ++_i103)
          _l110.at(_i103, _i104) = 0.0;
    }
  }
  if (control.l_cloud_absorptivity) {
    {
      const auto _l118 = fview(radout.cloud_absorptivity);
      for (int _i112 = 1; _i112 <= _l118.ext[1]; ++_i112)
        for (int _i111 = 1; _i111 <= _l118.ext[0]; ++_i111)
          _l118.at(_i111, _i112) = 0.0;
    }
    {
      const auto _l126 = fview(radout.cloud_weight_absorptivity);
      for (int _i120 = 1; _i120 <= _l126.ext[1]; ++_i120)
        for (int _i119 = 1; _i119 <= _l126.ext[0]; ++_i119)
          _l126.at(_i119, _i120) = 0.0;
    }
  }
  if (control.l_ls_cloud_absorptivity) {
    {
      const auto _l134 = fview(radout.ls_cloud_absorptivity);
      for (int _i128 = 1; _i128 <= _l134.ext[1]; ++_i128)
        for (int _i127 = 1; _i127 <= _l134.ext[0]; ++_i127)
          _l134.at(_i127, _i128) = 0.0;
    }
    {
      const auto _l142 = fview(radout.ls_cloud_weight_absorptivity);
      for (int _i136 = 1; _i136 <= _l142.ext[1]; ++_i136)
        for (int _i135 = 1; _i135 <= _l142.ext[0]; ++_i135)
          _l142.at(_i135, _i136) = 0.0;
    }
  }
  if (control.l_cnv_cloud_absorptivity) {
    {
      const auto _l150 = fview(radout.cnv_cloud_absorptivity);
      for (int _i144 = 1; _i144 <= _l150.ext[1]; ++_i144)
        for (int _i143 = 1; _i143 <= _l150.ext[0]; ++_i143)
          _l150.at(_i143, _i144) = 0.0;
    }
    {
      const auto _l158 = fview(radout.cnv_cloud_weight_absorptivity);
      for (int _i152 = 1; _i152 <= _l158.ext[1]; ++_i152)
        for (int _i151 = 1; _i151 <= _l158.ext[0]; ++_i151)
          _l158.at(_i151, _i152) = 0.0;
    }
  }
  if (control.l_spherical_solar) {
    allocate_sph(sph, dimen);
    spherical_path(dimen, atm, bound, sph);
    if (control.l_spherical_path_diag) {
      {
        const auto _l167 = fview(radout.spherical_path);
        const auto _v166 = fview(sph.common.path);
        for (int _i161 = 1; _i161 <= _l167.ext[2]; ++_i161)
          for (int _i160 = 1; _i160 <= _l167.ext[1]; ++_i160)
            for (int _i159 = 1; _i159 <= _l167.ext[0]; ++_i159)
              _l167.at(_i159, _i160, _i161) = _v166.at(_i159, _i160, _i161);
      }
    }
    {
      const auto _l175 = fview(radout.flux_direct);
      for (int _i170 = 1; _i170 <= _l175.ext[2]; ++_i170)
        for (int _i169 = 1; _i169 <= _l175.ext[1]; ++_i169)
          for (int _i168 = 1; _i168 <= _l175.ext[0]; ++_i168)
            _l175.at(_i168, _i169, _i170) = 0.0;
    }
    {
      const auto _l183 = fview(radout.flux_direct_clear);
      for (int _i178 = 1; _i178 <= _l183.ext[2]; ++_i178)
        for (int _i177 = 1; _i177 <= _l183.ext[1]; ++_i177)
          for (int _i176 = 1; _i176 <= _l183.ext[0]; ++_i176)
            _l183.at(_i176, _i177, _i178) = 0.0;
    }
  } else {
    sph.common.path_div.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  }
  l_actinic = (((((spectrum.photol.n_pathway > 0) || control.l_actinic_flux) || control.l_actinic_flux_band) || control.l_actinic_flux_clear) || control.l_actinic_flux_clear_band);
  l_initial = true;
  {
    const auto _l191 = fview(l_initial_band.sec<1>(RG(l_initial_band.lbound(1), l_initial_band.ubound(1), 1)));
    for (int _i184 = 1; _i184 <= _l191.ext[0]; ++_i184)
      _l191.at(_i184) = true;
  }
  {
    const auto _l199 = fview(l_initial_channel.sec<1>(RG(l_initial_channel.lbound(1), l_initial_channel.ubound(1), 1)));
    for (int _i192 = 1; _i192 <= _l199.ext[0]; ++_i192)
      _l199.at(_i192) = true;
  }
  {
    const auto _l207 = fview(l_initial_channel_tile.sec<1>(RG(l_initial_channel_tile.lbound(1), l_initial_channel_tile.ubound(1), 1)));
    for (int _i200 = 1; _i200 <= _l207.ext[0]; ++_i200)
      _l207.at(_i200) = true;
  }
  { const int _e208 = control.last_band;
  for (i_band = control.first_band; i_band <= _e208; ++i_band) {
    l_clear_band = (control.l_clear || control.l_clear_band(i_band));
    if ((control.i_gas_overlap_band(i_band) == ip_overlap_hybrid)) {
      i_gas_overlap = spectrum.gas.i_overlap(i_band);
    } else {
      i_gas_overlap = control.i_gas_overlap_band(i_band);
    }
    l_grey_cont = false;
    if (control.l_continuum) {
      n_continuum = spectrum.cont.n_band_continuum(i_band);
      { const int _e209 = n_continuum;
      for (i = 1; i <= _e209; ++i) {
        i_continuum = spectrum.cont.index_continuum(i_band, i);
        if ((spectrum.cont.i_scale_fnc_cont(i_band, i) == ip_scale_ses2)) {
          k_continuum_mono(i) = 0.0;
          ses_rescale_contm(dimen.nd_profile, dimen.nd_layer, i_continuum, atm.n_profile, atm.n_layer, atm.p.p, atm.t.p, &atm.gas_mix_ratio(1, 1, i_pointer_water), &amount_continuum(1, 1, i));
        } else {
          l_grey_cont = true;
          k_continuum_mono(i) = spectrum.cont.k_cont(i_band, i);
          rescale_continuum(control, atm.n_profile, atm.n_layer, i_continuum, atm.p.p, atm.t.p, atm.density.p, &atm.gas_mix_ratio(1, 1, i_pointer_water), &amount_continuum(1, 1, i), spectrum.cont.i_scale_fnc_cont(i_band, i), spectrum.cont.p_ref_cont(i, i_band), spectrum.cont.t_ref_cont(i, i_band), &spectrum.cont.scale_cont(1, i_band, i), dimen.nd_profile, dimen.nd_layer, spectrum.dim.nd_scale_variable);
        }
      } }
    }
    allocate_ss_prop(ss_prop, dimen);
    grey_opt_prop(ierr, control, radout, i_band, atm.n_profile, atm.n_layer, atm.p.p, atm.t.p, atm.density.p, n_order_phase, l_solar_phf, atm.n_direction, cos_sol_view.p, spectrum.rayleigh.i_rayleigh_scheme, spectrum.rayleigh.n_gas_rayleigh, spectrum.rayleigh.index_rayleigh.p, spectrum.rayleigh.rayleigh_coeff(i_band), &spectrum.rayleigh.rayleigh_coeff_gas(1, i_band), atm.gas_mix_ratio.p, l_grey_cont, n_continuum, k_continuum_mono.p, amount_continuum.p, spectrum.aerosol.n_aerosol_mr, aer.mix_ratio.p, aer.mr_source.p, aer.mr_type_index.p, spectrum.aerosol.i_aerosol_parm.p, i_humidity_pointer.p, spectrum.aerosol.humidities.p, delta_humidity, aer.mean_rel_humidity.p, &spectrum.aerosol.abs_(1, 1, i_band), &spectrum.aerosol.scat(1, 1, i_band), &spectrum.aerosol.phf_fnc(1, 1, 1, i_band), aer.n_mode, aer.mode_mix_ratio.p, &aer.mode_absorption(1, 1, 1, i_band), &aer.mode_scattering(1, 1, 1, i_band), &aer.mode_asymmetry(1, 1, 1, i_band), aer.n_opt_level_prsc.p, aer.pressure_prsc.p, &aer.absorption_prsc(1, 1, 1, i_band), &aer.scattering_prsc(1, 1, 1, i_band), &aer.phase_fnc_prsc(1, 1, 1, 1, i_band), n_cloud_profile.p, i_cloud_profile.p, n_cloud_top, cld.n_condensed, l_cloud_cmp.p, i_phase_cmp.p, cld.i_condensed_param.p, &cld.condensed_param_list(1, 1, i_band), cld.condensed_mix_ratio.p, cld.condensed_dim_char.p, cld.condensed_rel_var_dens.p, cld.n_cloud_type, i_cloud_type.p, cld.n_opt_level_drop_prsc, cld.drop_pressure_prsc.p, &cld.drop_absorption_prsc(1, 1, i_band), &cld.drop_scattering_prsc(1, 1, i_band), &cld.drop_phase_fnc_prsc(1, 1, 1, i_band), cld.n_opt_level_ice_prsc, cld.ice_pressure_prsc.p, &cld.ice_absorption_prsc(1, 1, i_band), &cld.ice_scattering_prsc(1, 1, i_band), &cld.ice_phase_fnc_prsc(1, 1, 1, i_band), ss_prop, cld.frac_cloud.p, cloud_extinction_band.p, cloud_absorptivity_band.p, ls_cloud_extinction_band.p, ls_cloud_absorptivity_band.p, cnv_cloud_extinction_band.p, cnv_cloud_absorptivity_band.p, dimen.nd_profile, dimen.nd_radiance_profile, dimen.nd_layer, dimen.nd_layer_clr, dimen.id_cloud_top, spectrum.dim.nd_continuum, spectrum.dim.nd_species, spectrum.dim.nd_aerosol_species, spectrum.dim.nd_aerosol_mr, spectrum.dim.nd_humidity, spectrum.dim.nd_cloud_parameter, dimen.nd_cloud_component, dimen.nd_cloud_type, spectrum.dim.nd_phase_term, dimen.nd_phf_term_aerosol_prsc, dimen.nd_phf_term_cloud_prsc, dimen.nd_max_order, dimen.nd_direction, dimen.nd_aerosol_mode, dimen.nd_profile_aerosol_prsc, dimen.nd_profile_cloud_prsc, dimen.nd_opt_level_aerosol_prsc, dimen.nd_opt_level_cloud_prsc);
    if ((((control.i_angular_integration == ip_two_stream)) || ((control.i_angular_integration == ip_spherical_harmonic)))) {
      if (control.l_rescale) {
        rescale_phase_fnc(atm.n_profile, 1, (n_cloud_top - 1), atm.n_direction, cos_sol_view.p, n_order_phase, ss_prop.phase_fnc_clr.p, ss_prop.forward_scatter_clr.p, ss_prop.forward_solar_clr.p, l_rescale_solar_phf, control.n_order_phase_solar, ss_prop.phase_fnc_solar_clr.p, dimen.nd_profile, dimen.nd_radiance_profile, dimen.nd_layer_clr, 1, dimen.nd_direction, dimen.nd_max_order);
        rescale_phase_fnc(atm.n_profile, n_cloud_top, atm.n_layer, atm.n_direction, cos_sol_view.p, n_order_phase, ss_prop.phase_fnc.sec<3>(RG(ss_prop.phase_fnc.lbound(1), ss_prop.phase_fnc.ubound(1), 1), RG(ss_prop.phase_fnc.lbound(2), ss_prop.phase_fnc.ubound(2), 1), RG(ss_prop.phase_fnc.lbound(3), ss_prop.phase_fnc.ubound(3), 1), IX(0)).p, ss_prop.forward_scatter.sec<2>(RG(ss_prop.forward_scatter.lbound(1), ss_prop.forward_scatter.ubound(1), 1), RG(ss_prop.forward_scatter.lbound(2), ss_prop.forward_scatter.ubound(2), 1), IX(0)).p, ss_prop.forward_solar.sec<2>(RG(ss_prop.forward_solar.lbound(1), ss_prop.forward_solar.ubound(1), 1), RG(ss_prop.forward_solar.lbound(2), ss_prop.forward_solar.ubound(2), 1), IX(0)).p, l_rescale_solar_phf, control.n_order_phase_solar, ss_prop.phase_fnc_solar.sec<3>(RG(ss_prop.phase_fnc_solar.lbound(1), ss_prop.phase_fnc_solar.ubound(1), 1), RG(ss_prop.phase_fnc_solar.lbound(2), ss_prop.phase_fnc_solar.ubound(2), 1), RG(ss_prop.phase_fnc_solar.lbound(3), ss_prop.phase_fnc_solar.ubound(3), 1), IX(0)).p, dimen.nd_profile, dimen.nd_radiance_profile, dimen.nd_layer, dimen.id_cloud_top, dimen.nd_direction, dimen.nd_max_order);
        if ((control.l_cloud && (control.i_cloud != ip_cloud_mcica))) {
          { const int _e210 = cld.n_cloud_type;
          for (k = 1; k <= _e210; ++k) {
            rescale_phase_fnc(atm.n_profile, n_cloud_top, atm.n_layer, atm.n_direction, cos_sol_view.p, n_order_phase, ss_prop.phase_fnc.sec<3>(RG(ss_prop.phase_fnc.lbound(1), ss_prop.phase_fnc.ubound(1), 1), RG(ss_prop.phase_fnc.lbound(2), ss_prop.phase_fnc.ubound(2), 1), RG(ss_prop.phase_fnc.lbound(3), ss_prop.phase_fnc.ubound(3), 1), IX(k)).p, ss_prop.forward_scatter.sec<2>(RG(ss_prop.forward_scatter.lbound(1), ss_prop.forward_scatter.ubound(1), 1), RG(ss_prop.forward_scatter.lbound(2), ss_prop.forward_scatter.ubound(2), 1), IX(k)).p, ss_prop.forward_solar.sec<2>(RG(ss_prop.forward_solar.lbound(1), ss_prop.forward_solar.ubound(1), 1), RG(ss_prop.forward_solar.lbound(2), ss_prop.forward_solar.ubound(2), 1), IX(k)).p, l_rescale_solar_phf, control.n_order_phase_solar, ss_prop.phase_fnc_solar.sec<3>(RG(ss_prop.phase_fnc_solar.lbound(1), ss_prop.phase_fnc_solar.ubound(1), 1), RG(ss_prop.phase_fnc_solar.lbound(2), ss_prop.phase_fnc_solar.ubound(2), 1), RG(ss_prop.phase_fnc_solar.lbound(3), ss_prop.phase_fnc_solar.ubound(3), 1), IX(k)).p, dimen.nd_profile, dimen.nd_radiance_profile, dimen.nd_layer, dimen.id_cloud_top, dimen.nd_direction, dimen.nd_max_order);
          } }
        }
      }
    }
    if ((i_gas_overlap == ip_overlap_mix_ses2)) {
      inter_k(atm.n_profile, atm.n_layer, spectrum.gas.n_band_absorb.p, spectrum.gas.mix_gas_band.p, spectrum.gas.n_mix_gas(i_band), spectrum.gas.index_mix_gas.p, spectrum.gas.i_band_k_ses(i_band), i_band, n_continuum, spectrum.cont.k_cont_ses.p, control.l_continuum, spectrum.cont.index_continuum.p, &spectrum.cont.k_h2oc(1, 1, 1, i_band), fac00.p, fac01.p, fac10.p, fac11.p, fac00c.p, fac01c.p, fac10c.p, fac11c.p, facc00.p, facc01.p, jp.p, jph2oc.p, jt.p, jtt.p, jto2c.p, jtswo3.p, &spectrum.gas.k_lookup(1, 1, 1, 1, i_band), spectrum.gas.k_mix_gas.p, spectrum.gas.f_mix(i_band), atm.gas_mix_ratio.p, gas_mix_amt.p, k_esft_layer.p, k_mix_gas_layer.p, k_contm_layer.p, dimen.nd_profile, dimen.nd_layer, spectrum.dim.nd_band, spectrum.dim.nd_species, spectrum.dim.nd_continuum, spectrum.dim.nd_k_term, spectrum.dim.nd_mix, spectrum.dim.nd_tmp, spectrum.dim.nd_pre, spectrum.dim.nd_band_mix_gas);
      if ((((control.isolir == ip_solar)) || control.l_solar_tail_flux)) {
        { const int _e211 = spectrum.gas.i_band_k_ses(i_band);
        for (k = 1; k <= _e211; ++k) {
          { const int _e212 = atm.n_profile;
          for (l = 1; l <= _e212; ++l) {
            solar_irrad_band_ses(l, k) = (bound.solar_irrad(l) * spectrum.solar.solar_flux_band_ses(k, i_band));
          } }
        } }
      }
      if (control.l_solar_tail_flux) {
        { const int _e213 = spectrum.gas.i_band_k_ses(i_band);
        for (k = 1; k <= _e213; ++k) {
          { const int _e214 = atm.n_profile;
          for (l = 1; l <= _e214; ++l) {
            radout.solar_tail_flux(l) = (radout.solar_tail_flux(l) + (spectrum.gas.w_ses(k, i_band) * solar_irrad_band_ses(l, k)));
          } }
        } }
      }
    } else {
      { const int _e215 = spectrum.gas.n_band_absorb(i_band);
      for (j = 1; j <= _e215; ++j) {
        i_gas_band = spectrum.gas.index_absorb(j, i_band);
        if ((spectrum.gas.i_scale_fnc(i_band, i_gas_band) == ip_scale_lookup)) {
          if (spectrum.gas.l_self_broadening(i_gas_band)) {
            i_gas_band_sb = spectrum.gas.index_sb(i_gas_band);
            { const int _e216 = spectrum.gas.i_band_k(i_band, i_gas_band);
            for (k = 1; k <= _e216; ++k) {
              { const int _e217 = atm.n_layer;
              for (i = 1; i <= _e217; ++i) {
                { const int _e218 = atm.n_profile;
                for (l = 1; l <= _e218; ++l) {
                  jp1 = (jp(l, i) + 1);
                  jt1 = (jt(l, i) + 1);
                  jtt1 = (jtt(l, i) + 1);
                  jgf0 = jgf(l, i, i_gas_band_sb);
                  jgf1 = jgfp1(l, i, i_gas_band_sb);
                  k_esft_layer(l, i, k, i_gas_band) = fmax2(0.0, ((fgf(l, i, i_gas_band_sb) * (((((fac00(l, i) * spectrum.gas.k_lookup_sb(jt(l, i), jp(l, i), jgf0, k, i_gas_band_sb, i_band)) + (fac10(l, i) * spectrum.gas.k_lookup_sb(jtt(l, i), jp1, jgf0, k, i_gas_band_sb, i_band))) + (fac01(l, i) * spectrum.gas.k_lookup_sb(jt1, jp(l, i), jgf0, k, i_gas_band_sb, i_band))) + (fac11(l, i) * spectrum.gas.k_lookup_sb(jtt1, jp1, jgf0, k, i_gas_band_sb, i_band))))) + (((1.0 - fgf(l, i, i_gas_band_sb))) * (((((fac00(l, i) * spectrum.gas.k_lookup_sb(jt(l, i), jp(l, i), jgf1, k, i_gas_band_sb, i_band)) + (fac10(l, i) * spectrum.gas.k_lookup_sb(jtt(l, i), jp1, jgf1, k, i_gas_band_sb, i_band))) + (fac01(l, i) * spectrum.gas.k_lookup_sb(jt1, jp(l, i), jgf1, k, i_gas_band_sb, i_band))) + (fac11(l, i) * spectrum.gas.k_lookup_sb(jtt1, jp1, jgf1, k, i_gas_band_sb, i_band)))))));
                } }
              } }
            } }
          } else {
            { const int _e219 = spectrum.gas.i_band_k(i_band, i_gas_band);
            for (k = 1; k <= _e219; ++k) {
              { const int _e220 = atm.n_layer;
              for (i = 1; i <= _e220; ++i) {
                { const int _e221 = atm.n_profile;
                for (l = 1; l <= _e221; ++l) {
                  jp1 = (jp(l, i) + 1);
                  jt1 = (jt(l, i) + 1);
                  jtt1 = (jtt(l, i) + 1);
                  k_esft_layer(l, i, k, i_gas_band) = fmax2(0.0, ((((fac00(l, i) * spectrum.gas.k_lookup(jt(l, i), jp(l, i), k, i_gas_band, i_band)) + (fac10(l, i) * spectrum.gas.k_lookup(jtt(l, i), jp1, k, i_gas_band, i_band))) + (fac01(l, i) * spectrum.gas.k_lookup(jt1, jp(l, i), k, i_gas_band, i_band))) + (fac11(l, i) * spectrum.gas.k_lookup(jtt1, jp1, k, i_gas_band, i_band))));
                } }
              } }
            } }
          }
        } else if ((spectrum.gas.i_scale_fnc(i_band, i_gas_band) == ip_scale_t_lookup)) {
          ii = i_gas_lk(i_gas_band);
          { const int _e222 = spectrum.gas.i_band_k(i_band, i_gas_band);
          for (k = 1; k <= _e222; ++k) {
            { const int _e223 = atm.n_layer;
            for (i = 1; i <= _e223; ++i) {
              { const int _e224 = atm.n_profile;
              for (l = 1; l <= _e224; ++l) {
                k_esft_layer(l, i, k, i_gas_band) = fmax2(0.0, ((wt_gas(l, i, ii) * spectrum.gas.k_t_lookup_gas(jt_gas(l, i, ii), k, i_gas_band, i_band)) + (((1.0 - wt_gas(l, i, ii))) * spectrum.gas.k_t_lookup_gas((jt_gas(l, i, ii) + 1), k, i_gas_band, i_band))));
              } }
            } }
          } }
        }
      } }
      if ((control.isolir == ip_solar)) {
        if (control.l_spherical_solar) {
          { const int _e225 = atm.n_profile;
          for (l = 1; l <= _e225; ++l) {
            sph.common.flux_inc_direct(l, 0) = (((bound.solar_irrad(l) * bound.lit(l, 0)) * spectrum.solar.solar_flux_band(i_band)) * bound.cos_zen(l, 0));
          } }
          { const int _e226 = atm.n_layer;
          for (i = 1; i <= _e226; ++i) {
            { const int _e227 = atm.n_profile;
            for (l = 1; l <= _e227; ++l) {
              sph.common.flux_inc_direct(l, i) = (((bound.solar_irrad(l) * bound.lit(l, i)) * spectrum.solar.solar_flux_band(i_band)) / sph.common.path_div(l, i));
            } }
          } }
          i = (atm.n_layer + 1);
          { const int _e228 = atm.n_profile;
          for (l = 1; l <= _e228; ++l) {
            sph.common.flux_inc_direct(l, i) = (((bound.solar_irrad(l) * bound.lit(l, i)) * spectrum.solar.solar_flux_band(i_band)) * bound.cos_zen(l, i));
            solar_irrad_band(l) = 0.0;
          } }
        } else {
          { const int _e229 = atm.n_profile;
          for (l = 1; l <= _e229; ++l) {
            solar_irrad_band(l) = (bound.solar_irrad(l) * spectrum.solar.solar_flux_band(i_band));
          } }
        }
      }
    }
    { const int _e230 = spectrum.contgen.n_band_cont(i_band);
    for (j = 1; j <= _e230; ++j) {
      i_cont_band = spectrum.contgen.index_cont(j, i_band);
      { const int _e231 = spectrum.contgen.i_band_k_cont(i_band, i_cont_band);
      for (k = 1; k <= _e231; ++k) {
        { const int _e232 = atm.n_layer;
        for (i = 1; i <= _e232; ++i) {
          { const int _e233 = atm.n_profile;
          for (l = 1; l <= _e233; ++l) {
            k_esft_cont_layer(l, i, k, i_cont_band) = fmax2(0.0, ((wt_ct(l, i) * spectrum.contgen.k_lookup_cont(jt_ct(l, i), k, i_cont_band, i_band)) + (((1.0 - wt_ct(l, i))) * spectrum.contgen.k_lookup_cont((jt_ct(l, i) + 1), k, i_cont_band, i_band))));
          } }
        } }
      } }
    } }
    { const int _e234 = spectrum.contgen.n_band_cont(i_band);
    for (j = 1; j <= _e234; ++j) {
      i_cont_band = spectrum.contgen.index_cont(j, i_band);
      i_gas_band = spectrum.contgen.index_cont_gas_1(i_cont_band);
      if ((spectrum.gas.type_absorb(i_gas_band) == ip_air)) {
        { const int _e235 = spectrum.contgen.i_band_k_cont(i_band, i_cont_band);
        for (k = 1; k <= _e235; ++k) {
          { const int _e236 = atm.n_layer;
          for (i = 1; i <= _e236; ++i) {
            { const int _e237 = atm.n_profile;
            for (l = 1; l <= _e237; ++l) {
              k_esft_cont_layer(l, i, k, i_cont_band) = (((k_esft_cont_layer(l, i, k, i_cont_band) * molar_weight(ip_air)) * 1.0e-03) / mol_weight_air);
            } }
          } }
        } }
      }
      i_gas_band = spectrum.contgen.index_cont_gas_2(i_cont_band);
      if ((spectrum.gas.type_absorb(i_gas_band) == ip_air)) {
        { const int _e238 = spectrum.contgen.i_band_k_cont(i_band, i_cont_band);
        for (k = 1; k <= _e238; ++k) {
          { const int _e239 = atm.n_layer;
          for (i = 1; i <= _e239; ++i) {
            { const int _e240 = atm.n_profile;
            for (l = 1; l <= _e240; ++l) {
              k_esft_cont_layer(l, i, k, i_cont_band) = (((k_esft_cont_layer(l, i, k, i_cont_band) * molar_weight(ip_air)) * 1.0e-03) / mol_weight_air);
            } }
          } }
        } }
      }
    } }
    if (((control.l_gas) && ((spectrum.gas.n_band_absorb(i_band) > 0)))) {
      n_gas = spectrum.gas.n_band_absorb(i_band);
      l_gas_band = true;
    } else {
      n_gas = 0;
      l_gas_band = false;
    }
    if ((control.l_cont_gen && (spectrum.contgen.n_band_cont(i_band) > 0))) {
      n_cont = spectrum.contgen.n_band_cont(i_band);
      if ((n_cont > 0)) {
        l_cont_band = true;
        if ((i_gas_overlap == ip_overlap_mix_ses2)) {
          cmessage = "*** Error: The selected gaseous overlap method is invalid.";
          ierr = i_err_fatal;
          /* F2C-UNSUPPORTED (line 1294): statement kind goto */
          throw std::runtime_error("radiance_calc: line 1294 not ported (statement kind goto)");
        }
      } else {
        l_cont_band = false;
      }
    } else {
      n_cont = 0;
      l_cont_band = false;
    }
    l_abs_band = (l_gas_band || l_cont_band);
    n_abs = (n_gas + n_cont);
    if (l_cont_band) {
      { const int _e241 = n_gas;
      for (j = 1; j <= _e241; ++j) {
        i_gas_band = spectrum.gas.index_absorb(j, i_band);
        { const int _e242 = n_cont;
        for (j_cont = 1; j_cont <= _e242; ++j_cont) {
          i_cont_band = spectrum.contgen.index_cont(j_cont, i_band);
          if ((spectrum.contgen.i_cont_overlap_band(i_band, i_cont_band) == i_gas_band)) {
            n_abs = (n_abs - 1);
          }
        } }
      } }
    }
    nd_abs = n_abs;
    nd_k_term = std::max<int>(spectrum.dim.nd_k_term, spectrum.dim.nd_k_term_cont);
    k_abs_layer.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, nd_k_term, 1, nd_abs);
    k_cont_layer.allocate(1, dimen.nd_profile, 1, dimen.nd_layer, 1, spectrum.dim.nd_k_term_cont);
    w_abs_esft.allocate(1, nd_k_term, 1, nd_abs);
    index_abs.allocate(1, nd_abs);
    n_abs_esft.allocate(1, nd_abs);
    i_scatter_method_term.allocate(1, nd_k_term, 1, nd_abs);
    l_cont_added.allocate(1, spectrum.dim.nd_cont);
    l_photol_only.allocate(1, nd_abs);
    {
      const auto _l250 = fview(l_cont_added);
      for (int _i243 = 1; _i243 <= _l250.ext[0]; ++_i243)
        _l250.at(_i243) = false;
    }
    {
      const auto _l258 = fview(l_photol_only);
      for (int _i251 = 1; _i251 <= _l258.ext[0]; ++_i251)
        _l258.at(_i251) = false;
    }
    if (l_gas_band) {
      { const int _e259 = n_gas;
      for (j = 1; j <= _e259; ++j) {
        i_gas_band = spectrum.gas.index_absorb(j, i_band);
        index_abs(j) = j;
        n_abs_esft(j) = spectrum.gas.i_band_k(i_band, i_gas_band);
        { const int _e260 = n_abs_esft(j);
        for (k = 1; k <= _e260; ++k) {
          i_scatter_method_term(k, j) = spectrum.gas.i_scat(k, i_band, i_gas_band);
          w_abs_esft(k, j) = spectrum.gas.w(k, i_band, i_gas_band);
        } }
        l_photol_only(j) = control.l_photol_only(spectrum.gas.type_absorb(i_gas_band));
        if ((((!l_photol_only(j)) && (i_gas_overlap == ip_overlap_single)) && (spectrum.gas.type_absorb(i_gas_band) != control.i_gas))) {
          { const int _e261 = n_abs_esft(j);
          for (k = 1; k <= _e261; ++k) {
            { const int _e262 = atm.n_layer;
            for (i = 1; i <= _e262; ++i) {
              { const int _e263 = atm.n_profile;
              for (l = 1; l <= _e263; ++l) {
                k_abs_layer(l, i, k, j) = 0.0;
              } }
            } }
          } }
        } else if ((spectrum.gas.i_scale_k(i_band, i_gas_band) == ip_scale_band)) {
          scale_absorb(ierr, atm.n_profile, atm.n_layer, atm.p.p, atm.t.p, &gas_frac_rescaled(1, 1, i_gas_band), spectrum.gas.i_scale_fnc(i_band, i_gas_band), spectrum.gas.p_ref(i_gas_band, i_band), spectrum.gas.t_ref(i_gas_band, i_band), &spectrum.gas.scale(1, 1, i_band, i_gas_band), 1, i_band, spectrum.gas.l_doppler(i_gas_band), spectrum.gas.doppler_cor(i_gas_band), dimen.nd_profile, dimen.nd_layer, spectrum.dim.nd_scale_variable);
          if (l_photol_only(j)) {
            { const int _e264 = atm.n_layer;
            for (i = 1; i <= _e264; ++i) {
              { const int _e265 = atm.n_profile;
              for (l = 1; l <= _e265; ++l) {
                gas_frac_rescaled(l, i, i_gas_band) = fmax2(0.0, gas_frac_rescaled(l, i, i_gas_band));
              } }
            } }
          } else {
            { const int _e266 = atm.n_layer;
            for (i = 1; i <= _e266; ++i) {
              { const int _e267 = atm.n_profile;
              for (l = 1; l <= _e267; ++l) {
                gas_frac_rescaled(l, i, i_gas_band) = fmax2(0.0, (gas_frac_rescaled(l, i, i_gas_band) * atm.gas_mix_ratio(l, i, i_gas_band)));
              } }
            } }
          }
          { const int _e268 = n_abs_esft(j);
          for (k = 1; k <= _e268; ++k) {
            { const int _e269 = atm.n_layer;
            for (i = 1; i <= _e269; ++i) {
              { const int _e270 = atm.n_profile;
              for (l = 1; l <= _e270; ++l) {
                k_abs_layer(l, i, k, j) = (spectrum.gas.k(k, i_band, i_gas_band) * gas_frac_rescaled(l, i, i_gas_band));
              } }
            } }
          } }
        } else if ((spectrum.gas.i_scale_k(i_band, i_gas_band) == ip_scale_null)) {
          if (l_photol_only(j)) {
            { const int _e271 = n_abs_esft(j);
            for (k = 1; k <= _e271; ++k) {
              { const int _e272 = atm.n_layer;
              for (i = 1; i <= _e272; ++i) {
                { const int _e273 = atm.n_profile;
                for (l = 1; l <= _e273; ++l) {
                  k_abs_layer(l, i, k, j) = spectrum.gas.k(k, i_band, i_gas_band);
                } }
              } }
            } }
          } else {
            { const int _e274 = n_abs_esft(j);
            for (k = 1; k <= _e274; ++k) {
              { const int _e275 = atm.n_layer;
              for (i = 1; i <= _e275; ++i) {
                { const int _e276 = atm.n_profile;
                for (l = 1; l <= _e276; ++l) {
                  k_abs_layer(l, i, k, j) = (spectrum.gas.k(k, i_band, i_gas_band) * atm.gas_mix_ratio(l, i, i_gas_band));
                } }
              } }
            } }
          }
        } else if ((spectrum.gas.i_scale_k(i_band, i_gas_band) == ip_scale_term)) {
          if (((spectrum.gas.i_scale_fnc(i_band, i_gas_band) == ip_scale_lookup) || (spectrum.gas.i_scale_fnc(i_band, i_gas_band) == ip_scale_t_lookup))) {
            if (l_photol_only(j)) {
              { const int _e277 = n_abs_esft(j);
              for (k = 1; k <= _e277; ++k) {
                { const int _e278 = atm.n_layer;
                for (i = 1; i <= _e278; ++i) {
                  { const int _e279 = atm.n_profile;
                  for (l = 1; l <= _e279; ++l) {
                    k_abs_layer(l, i, k, j) = k_esft_layer(l, i, k, i_gas_band);
                  } }
                } }
              } }
            } else {
              { const int _e280 = n_abs_esft(j);
              for (k = 1; k <= _e280; ++k) {
                { const int _e281 = atm.n_layer;
                for (i = 1; i <= _e281; ++i) {
                  { const int _e282 = atm.n_profile;
                  for (l = 1; l <= _e282; ++l) {
                    k_abs_layer(l, i, k, j) = fmax2(0.0, (k_esft_layer(l, i, k, i_gas_band) * atm.gas_mix_ratio(l, i, i_gas_band)));
                  } }
                } }
              } }
            }
          } else {
            { const int _e283 = n_abs_esft(j);
            for (k = 1; k <= _e283; ++k) {
              scale_absorb(ierr, atm.n_profile, atm.n_layer, atm.p.p, atm.t.p, &gas_frac_rescaled(1, 1, i_gas_band), spectrum.gas.i_scale_fnc(i_band, i_gas_band), spectrum.gas.p_ref(i_gas_band, i_band), spectrum.gas.t_ref(i_gas_band, i_band), &spectrum.gas.scale(1, k, i_band, i_gas_band), k, i_band, spectrum.gas.l_doppler(i_gas_band), spectrum.gas.doppler_cor(i_gas_band), dimen.nd_profile, dimen.nd_layer, spectrum.dim.nd_scale_variable);
              if (l_photol_only(j)) {
                { const int _e284 = atm.n_layer;
                for (i = 1; i <= _e284; ++i) {
                  { const int _e285 = atm.n_profile;
                  for (l = 1; l <= _e285; ++l) {
                    k_abs_layer(l, i, k, j) = (spectrum.gas.k(k, i_band, i_gas_band) * fmax2(0.0, gas_frac_rescaled(l, i, i_gas_band)));
                  } }
                } }
              } else {
                { const int _e286 = atm.n_layer;
                for (i = 1; i <= _e286; ++i) {
                  { const int _e287 = atm.n_profile;
                  for (l = 1; l <= _e287; ++l) {
                    k_abs_layer(l, i, k, j) = (spectrum.gas.k(k, i_band, i_gas_band) * fmax2(0.0, (gas_frac_rescaled(l, i, i_gas_band) * atm.gas_mix_ratio(l, i, i_gas_band))));
                  } }
                } }
              }
            } }
          }
        }
        if (l_cont_band) {
          { const int _e288 = n_cont;
          for (j_cont = 1; j_cont <= _e288; ++j_cont) {
            i_cont_band = spectrum.contgen.index_cont(j_cont, i_band);
            if ((spectrum.contgen.i_cont_overlap_band(i_band, i_cont_band) == i_gas_band)) {
              l_cont_added(i_cont_band) = true;
              i_gas_band_1 = spectrum.contgen.index_cont_gas_1(i_cont_band);
              i_gas_band_2 = spectrum.contgen.index_cont_gas_2(i_cont_band);
              { const int _e289 = spectrum.contgen.i_band_k_cont(i_band, i_cont_band);
              for (k = 1; k <= _e289; ++k) {
                { const int _e290 = atm.n_layer;
                for (i = 1; i <= _e290; ++i) {
                  { const int _e291 = atm.n_profile;
                  for (l = 1; l <= _e291; ++l) {
                    k_cont_layer(l, i, k) = (((k_esft_cont_layer(l, i, k, i_cont_band) * atm.density(l, i)) * atm.gas_mix_ratio(l, i, i_gas_band_1)) * atm.gas_mix_ratio(l, i, i_gas_band_2));
                  } }
                } }
              } }
              sum_k(ierr, atm.n_profile, atm.n_layer, n_abs_esft(j), &k_abs_layer(1, 1, 1, j), &w_abs_esft(1, j), spectrum.contgen.i_band_k_cont(i_band, i_cont_band), k_cont_layer.p, &spectrum.contgen.w_cont(1, i_band, i_cont_band), dimen.nd_profile, dimen.nd_layer, nd_k_term, spectrum.dim.nd_k_term_cont);
            }
          } }
        }
      } }
    }
    if (l_cont_band) {
      i_abs = n_gas;
      { const int _e292 = n_cont;
      for (j = 1; j <= _e292; ++j) {
        i_cont_band = spectrum.contgen.index_cont(j, i_band);
        if ((!l_cont_added(i_cont_band))) {
          i_abs = (i_abs + 1);
          index_abs(i_abs) = i_abs;
          n_abs_esft(i_abs) = spectrum.contgen.i_band_k_cont(i_band, i_cont_band);
          {
            const auto _l301 = fview(i_scatter_method_term.sec<1>(RG(1, n_abs_esft(i_abs), 1), IX(i_abs)));
            const auto _v300 = fview(spectrum.contgen.i_scat_cont.sec<1>(RG(1, n_abs_esft(i_abs), 1), IX(i_band), IX(i_cont_band)));
            for (int _i293 = 1; _i293 <= _l301.ext[0]; ++_i293)
              _l301.at(_i293) = _v300.at(_i293);
          }
          {
            const auto _l310 = fview(w_abs_esft.sec<1>(RG(1, n_abs_esft(i_abs), 1), IX(i_abs)));
            const auto _v309 = fview(spectrum.contgen.w_cont.sec<1>(RG(1, n_abs_esft(i_abs), 1), IX(i_band), IX(i_cont_band)));
            for (int _i302 = 1; _i302 <= _l310.ext[0]; ++_i302)
              _l310.at(_i302) = _v309.at(_i302);
          }
          i_gas_band_1 = spectrum.contgen.index_cont_gas_1(i_cont_band);
          i_gas_band_2 = spectrum.contgen.index_cont_gas_2(i_cont_band);
          { const int _e311 = n_abs_esft(i_abs);
          for (k = 1; k <= _e311; ++k) {
            { const int _e312 = atm.n_layer;
            for (i = 1; i <= _e312; ++i) {
              { const int _e313 = atm.n_profile;
              for (l = 1; l <= _e313; ++l) {
                k_abs_layer(l, i, k, i_abs) = (((k_esft_cont_layer(l, i, k, i_cont_band) * atm.density(l, i)) * atm.gas_mix_ratio(l, i, i_gas_band_1)) * atm.gas_mix_ratio(l, i, i_gas_band_2));
              } }
            } }
          } }
          if (((j == 1) && spectrum.contgen.l_cont_major(i_band))) {
            major_abs = index_abs(i_abs);
            index_abs(i_abs) = index_abs(1);
            index_abs(1) = major_abs;
          }
        }
      } }
    }
    if ((i_gas_overlap == ip_overlap_single)) {
      n_gas = 0;
      { const int _e314 = n_abs;
      for (i_abs = 1; i_abs <= _e314; ++i_abs) {
        i = index_abs(i_abs);
        i_gas_band = spectrum.gas.index_absorb(i, i_band);
        if ((i <= spectrum.gas.n_band_absorb(i_band))) {
          if (((i == 1) || (spectrum.gas.type_absorb(i_gas_band) == control.i_gas))) {
            n_gas = (n_gas + 1);
            index_abs(n_gas) = i;
          }
        }
      } }
      n_abs = n_gas;
      l_abs_band = ((n_abs > 0));
    }
    allocate_planck(planck, dimen);
    if ((control.isolir == ip_infra_red)) {
      diff_planck_source(control, dimen, spectrum, atm, bound, i_band, i_rad_layer.p, frac_rad_layer.p, planck);
    }
    if ((!l_abs_band)) {
      solve_band_without_gas(ierr, control, dimen, spectrum, atm, cld, bound, radout, i_band, atm.n_profile, atm.n_layer, atm.mass.p, control.i_angular_integration, control.i_2stream, n_order_phase, control.l_rescale, control.n_order_gauss, control.ms_min, control.ms_max, control.i_truncation, ls_local_trunc.p, control.accuracy_adaptive, control.euler_factor, control.i_sph_algorithm, control.i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, control.i_scatter_method_band(i_band), control.i_solver, control.isolir, bound.zen_0.p, solar_irrad_band.p, sph, planck, control.ls_brdf_trunc, bound.n_brdf_basis_fnc, &bound.rho_alb(1, 1, i_band), bound.f_brdf.p, brdf_sol.p, brdf_hemi.p, control.l_tile, bound.n_point_tile, bound.n_tile, bound.list_tile.p, &bound.rho_alb_tile(1, 1, 1, i_band), ss_prop, photol.p, control.l_cloud, control.i_cloud, n_cloud_top, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, atm.n_viewing_level, i_rad_layer.p, frac_rad_layer.p, atm.n_direction, atm.direction.p, i_direct.p, l_initial, l_initial_band.p, l_initial_channel.p, l_initial_channel_tile.p, l_actinic, l_clear_band, control.i_solver_clear, dimen.nd_profile, dimen.nd_layer, dimen.nd_layer_clr, dimen.id_cloud_top, dimen.nd_column, dimen.nd_flux_profile, dimen.nd_radiance_profile, dimen.nd_j_profile, dimen.nd_cloud_type, dimen.nd_region, dimen.nd_overlap_coeff, dimen.nd_max_order, dimen.nd_sph_coeff, dimen.nd_brdf_basis_fnc, dimen.nd_brdf_trunc, dimen.nd_viewing_level, dimen.nd_direction, dimen.nd_source_coeff, dimen.nd_point_tile, dimen.nd_tile);
    } else if (l_abs_band) {
      { const auto _c315 = i_gas_overlap;
      if (_c315 == ip_overlap_random || _c315 == ip_overlap_exact_major || _c315 == ip_overlap_single) {
        solve_band_random_overlap(ierr, control, dimen, spectrum, atm, cld, bound, radout, i_band, atm.n_profile, atm.n_layer, atm.mass.p, control.i_angular_integration, control.i_2stream, n_order_phase, control.l_rescale, control.n_order_gauss, control.ms_min, control.ms_max, control.i_truncation, ls_local_trunc.p, control.accuracy_adaptive, control.euler_factor, control.i_sph_algorithm, control.i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, control.i_scatter_method_band(i_band), control.i_solver, i_gas_overlap, n_abs, index_abs.p, n_abs_esft.p, k_abs_layer.p, w_abs_esft.p, control.isolir, bound.zen_0.p, solar_irrad_band.p, sph, planck, control.ls_brdf_trunc, bound.n_brdf_basis_fnc, &bound.rho_alb(1, 1, i_band), bound.f_brdf.p, brdf_sol.p, brdf_hemi.p, control.l_tile, bound.n_point_tile, bound.n_tile, bound.list_tile.p, &bound.rho_alb_tile(1, 1, 1, i_band), ss_prop, photol.p, l_photol_only.p, control.l_cloud, control.i_cloud, n_cloud_top, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, l_cloud_cmp.p, n_cloud_profile.p, i_cloud_profile.p, i_cloud_type.p, dimen.nd_cloud_component, control.i_cloud_representation, atm.n_viewing_level, i_rad_layer.p, frac_rad_layer.p, atm.n_direction, atm.direction.p, i_direct.p, l_initial, l_initial_band.p, l_initial_channel.p, l_initial_channel_tile.p, l_actinic, l_clear_band, control.i_solver_clear, dimen.nd_profile, dimen.nd_layer, dimen.nd_layer_clr, dimen.id_cloud_top, dimen.nd_column, dimen.nd_flux_profile, dimen.nd_radiance_profile, dimen.nd_j_profile, nd_abs, nd_k_term, dimen.nd_k_term_inner, dimen.nd_cloud_type, dimen.nd_region, dimen.nd_overlap_coeff, dimen.nd_max_order, dimen.nd_sph_coeff, dimen.nd_brdf_basis_fnc, dimen.nd_brdf_trunc, dimen.nd_viewing_level, dimen.nd_direction, dimen.nd_source_coeff, dimen.nd_point_tile, dimen.nd_tile);
      }
      else if (_c315 == ip_overlap_random_resort_rebin) {
        nd_esft_max = std::max<int>(control.n_esft_red, nd_k_term);
        solve_band_random_overlap_resort_rebin(ierr, control, dimen, spectrum, atm, cld, bound, radout, i_band, atm.n_profile, atm.n_layer, atm.mass.p, control.i_angular_integration, control.i_2stream, n_order_phase, control.l_rescale, control.n_order_gauss, control.ms_min, control.ms_max, control.i_truncation, ls_local_trunc.p, control.accuracy_adaptive, control.euler_factor, control.i_sph_algorithm, control.i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, control.i_scatter_method_band(i_band), control.i_solver, control.n_esft_red, control.gpnt_split, n_abs, index_abs.p, n_abs_esft.p, k_abs_layer.p, w_abs_esft.p, control.isolir, bound.zen_0.p, solar_irrad_band.p, sph, planck, control.ls_brdf_trunc, bound.n_brdf_basis_fnc, &bound.rho_alb(1, 1, i_band), bound.f_brdf.p, brdf_sol.p, brdf_hemi.p, control.l_tile, bound.n_point_tile, bound.n_tile, bound.list_tile.p, &bound.rho_alb_tile(1, 1, 1, i_band), ss_prop, photol.p, control.l_cloud, control.i_cloud, n_cloud_top, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, atm.n_viewing_level, i_rad_layer.p, frac_rad_layer.p, atm.n_direction, atm.direction.p, i_direct.p, l_initial, l_initial_band.p, l_initial_channel.p, l_initial_channel_tile.p, l_actinic, l_clear_band, control.i_solver_clear, dimen.nd_profile, dimen.nd_layer, dimen.nd_layer_clr, dimen.id_cloud_top, dimen.nd_column, dimen.nd_flux_profile, dimen.nd_radiance_profile, dimen.nd_j_profile, nd_abs, nd_k_term, nd_esft_max, dimen.nd_cloud_type, dimen.nd_region, dimen.nd_overlap_coeff, dimen.nd_max_order, dimen.nd_sph_coeff, dimen.nd_brdf_basis_fnc, dimen.nd_brdf_trunc, dimen.nd_viewing_level, dimen.nd_direction, dimen.nd_source_coeff, dimen.nd_point_tile, dimen.nd_tile);
      }
      else if (_c315 == ip_overlap_k_eqv_scl || _c315 == ip_overlap_k_eqv || _c315 == ip_overlap_k_eqv_mod) {
        solve_band_k_eqv_scl(ierr, control, dimen, spectrum, atm, cld, bound, radout, atm.n_profile, atm.n_layer, atm.mass.p, control.i_angular_integration, control.i_2stream, n_order_phase, control.l_rescale, control.n_order_gauss, control.ms_min, control.ms_max, control.i_truncation, ls_local_trunc.p, control.accuracy_adaptive, control.euler_factor, control.i_sph_algorithm, control.i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, control.i_scatter_method_band(i_band), i_scatter_method_term.p, control.i_solver, i_band, n_abs, index_abs.p, n_abs_esft.p, k_abs_layer.p, w_abs_esft.p, control.isolir, bound.zen_0.p, solar_irrad_band.p, sph, planck, control.ls_brdf_trunc, bound.n_brdf_basis_fnc, &bound.rho_alb(1, 1, i_band), bound.f_brdf.p, brdf_sol.p, brdf_hemi.p, diffuse_alb_basis.p, control.l_tile, bound.n_point_tile, bound.n_tile, bound.list_tile.p, &bound.rho_alb_tile(1, 1, 1, i_band), ss_prop, photol.p, l_photol_only.p, control.l_cloud, control.i_cloud, n_cloud_top, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, l_cloud_cmp.p, n_cloud_profile.p, i_cloud_profile.p, i_cloud_type.p, dimen.nd_cloud_component, control.i_cloud_representation, atm.n_viewing_level, i_rad_layer.p, frac_rad_layer.p, atm.n_direction, atm.direction.p, i_direct.p, l_initial, l_initial_band.p, l_initial_channel.p, l_initial_channel_tile.p, l_actinic, l_clear_band, control.i_solver_clear, dimen.nd_profile, dimen.nd_layer, dimen.nd_layer_clr, dimen.id_cloud_top, dimen.nd_column, dimen.nd_flux_profile, dimen.nd_radiance_profile, dimen.nd_j_profile, nd_abs, nd_k_term, dimen.nd_cloud_type, dimen.nd_region, dimen.nd_overlap_coeff, dimen.nd_max_order, dimen.nd_sph_coeff, dimen.nd_brdf_basis_fnc, dimen.nd_brdf_trunc, dimen.nd_viewing_level, dimen.nd_direction, dimen.nd_source_coeff, dimen.nd_point_tile, dimen.nd_tile);
      }
      else if (_c315 == ip_overlap_mix_ses2) {
        solve_band_ses(ierr, control, dimen, spectrum, atm, cld, bound, radout, atm.n_profile, atm.n_layer, atm.mass.p, control.i_angular_integration, control.i_2stream, n_order_phase, control.l_rescale, control.n_order_gauss, control.ms_min, control.ms_max, control.i_truncation, ls_local_trunc.p, control.accuracy_adaptive, control.euler_factor, control.i_sph_algorithm, control.i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, control.i_scatter_method_band(i_band), control.i_solver, i_band, n_gas, spectrum.gas.index_absorb.p, spectrum.gas.i_band_k_ses.p, k_esft_layer.p, spectrum.gas.w_ses.p, k_mix_gas_layer.p, spectrum.gas.n_mix_gas(i_band), atm.gas_mix_ratio.p, gas_mix_amt.p, k_contm_layer.p, control.l_continuum, n_continuum, amount_continuum.p, control.isolir, bound.zen_0.p, solar_irrad_band_ses.p, control.l_solar_tail_flux, sph, planck, control.ls_brdf_trunc, bound.n_brdf_basis_fnc, &bound.rho_alb(1, 1, i_band), bound.f_brdf.p, brdf_sol.p, brdf_hemi.p, control.l_tile, bound.n_point_tile, bound.n_tile, bound.list_tile.p, &bound.rho_alb_tile(1, 1, 1, i_band), ss_prop, photol.p, control.l_cloud, control.i_cloud, n_cloud_top, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, l_cloud_cmp.p, n_cloud_profile.p, i_cloud_profile.p, i_cloud_type.p, dimen.nd_cloud_component, control.i_cloud_representation, atm.n_viewing_level, i_rad_layer.p, frac_rad_layer.p, atm.n_direction, atm.direction.p, i_direct.p, l_initial, l_initial_band.p, l_initial_channel.p, l_initial_channel_tile.p, l_actinic, l_clear_band, control.i_solver_clear, dimen.nd_profile, dimen.nd_layer, dimen.nd_layer_clr, dimen.id_cloud_top, dimen.nd_column, dimen.nd_flux_profile, dimen.nd_radiance_profile, dimen.nd_j_profile, spectrum.dim.nd_band, spectrum.dim.nd_species, spectrum.dim.nd_k_term, spectrum.dim.nd_continuum, dimen.nd_cloud_type, dimen.nd_region, dimen.nd_overlap_coeff, dimen.nd_max_order, dimen.nd_sph_coeff, dimen.nd_brdf_basis_fnc, dimen.nd_brdf_trunc, dimen.nd_viewing_level, dimen.nd_direction, dimen.nd_source_coeff, dimen.nd_point_tile, dimen.nd_tile);
      }
      else {
        cmessage = (std::string((std::string("*** Error: An appropriate gaseous overlap ") + std::string("has not been specified, even though gaseous "))) + std::string("absorption is to be included."));
        ierr = i_err_fatal;
        /* F2C-UNSUPPORTED (line 1970): statement kind goto */
        throw std::runtime_error("radiance_calc: line 1970 not ported (statement kind goto)");
      }
      }
    }
    if (control.l_cloud_extinction) {
      if (control.l_spherical_solar) {
        { const int _e316 = atm.n_layer;
        for (i = n_cloud_top; i <= _e316; ++i) {
          { const int _e317 = n_cloud_profile(i);
          for (ll = 1; ll <= _e317; ++ll) {
            l = i_cloud_profile(ll, i);
            radout.cloud_weight_extinction(l, i) = (radout.cloud_weight_extinction(l, i) + (cld.w_cloud(l, i) * radout.flux_direct_clear_sph_band(l, i, i_band)));
            radout.cloud_extinction(l, i) = (radout.cloud_extinction(l, i) + ((cld.w_cloud(l, i) * radout.flux_direct_clear_sph_band(l, i, i_band)) * cloud_extinction_band(l, i)));
          } }
        } }
      } else {
        { const int _e318 = atm.n_layer;
        for (i = n_cloud_top; i <= _e318; ++i) {
          { const int _e319 = n_cloud_profile(i);
          for (ll = 1; ll <= _e319; ++ll) {
            l = i_cloud_profile(ll, i);
            radout.cloud_weight_extinction(l, i) = (radout.cloud_weight_extinction(l, i) + (cld.w_cloud(l, i) * radout.flux_direct_clear_band(l, (i - 1), i_band)));
            radout.cloud_extinction(l, i) = (radout.cloud_extinction(l, i) + ((cld.w_cloud(l, i) * radout.flux_direct_clear_band(l, (i - 1), i_band)) * cloud_extinction_band(l, i)));
          } }
        } }
      }
    }
    if (control.l_cloud_absorptivity) {
      { const int _e320 = atm.n_layer;
      for (i = n_cloud_top; i <= _e320; ++i) {
        { const int _e321 = n_cloud_profile(i);
        for (ll = 1; ll <= _e321; ++ll) {
          l = i_cloud_profile(ll, i);
          radout.cloud_weight_absorptivity(l, i) = (radout.cloud_weight_absorptivity(l, i) + (cld.w_cloud(l, i) * std::abs(radout.flux_up_clear_band(l, (i - 1), i_band))));
          radout.cloud_absorptivity(l, i) = (radout.cloud_absorptivity(l, i) + ((cld.w_cloud(l, i) * std::abs(radout.flux_up_clear_band(l, (i - 1), i_band))) * cloud_absorptivity_band(l, i)));
        } }
      } }
    }
    if (control.l_ls_cloud_extinction) {
      if (control.l_spherical_solar) {
        { const int _e322 = atm.n_layer;
        for (i = n_cloud_top; i <= _e322; ++i) {
          { const int _e323 = n_cloud_profile(i);
          for (ll = 1; ll <= _e323; ++ll) {
            l = i_cloud_profile(ll, i);
            radout.ls_cloud_weight_extinction(l, i) = (radout.ls_cloud_weight_extinction(l, i) + ((cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, 1) + cld.frac_cloud(l, i, 2)))) * radout.flux_direct_clear_sph_band(l, i, i_band)));
            radout.ls_cloud_extinction(l, i) = (radout.ls_cloud_extinction(l, i) + (((cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, 1) + cld.frac_cloud(l, i, 2)))) * radout.flux_direct_clear_sph_band(l, i, i_band)) * ls_cloud_extinction_band(l, i)));
          } }
        } }
      } else {
        { const int _e324 = atm.n_layer;
        for (i = n_cloud_top; i <= _e324; ++i) {
          { const int _e325 = n_cloud_profile(i);
          for (ll = 1; ll <= _e325; ++ll) {
            l = i_cloud_profile(ll, i);
            radout.ls_cloud_weight_extinction(l, i) = (radout.ls_cloud_weight_extinction(l, i) + ((cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, 1) + cld.frac_cloud(l, i, 2)))) * radout.flux_direct_clear_band(l, (i - 1), i_band)));
            radout.ls_cloud_extinction(l, i) = (radout.ls_cloud_extinction(l, i) + (((cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, 1) + cld.frac_cloud(l, i, 2)))) * radout.flux_direct_clear_band(l, (i - 1), i_band)) * ls_cloud_extinction_band(l, i)));
          } }
        } }
      }
    }
    if (control.l_ls_cloud_absorptivity) {
      { const int _e326 = atm.n_layer;
      for (i = n_cloud_top; i <= _e326; ++i) {
        { const int _e327 = n_cloud_profile(i);
        for (ll = 1; ll <= _e327; ++ll) {
          l = i_cloud_profile(ll, i);
          radout.ls_cloud_weight_absorptivity(l, i) = (radout.ls_cloud_weight_absorptivity(l, i) + ((cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, 1) + cld.frac_cloud(l, i, 2)))) * std::abs(radout.flux_up_clear_band(l, (i - 1), i_band))));
          radout.ls_cloud_absorptivity(l, i) = (radout.ls_cloud_absorptivity(l, i) + (((cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, 1) + cld.frac_cloud(l, i, 2)))) * std::abs(radout.flux_up_clear_band(l, (i - 1), i_band))) * ls_cloud_absorptivity_band(l, i)));
        } }
      } }
    }
    if (control.l_cnv_cloud_extinction) {
      if (control.l_spherical_solar) {
        { const int _e328 = atm.n_layer;
        for (i = n_cloud_top; i <= _e328; ++i) {
          { const int _e329 = n_cloud_profile(i);
          for (ll = 1; ll <= _e329; ++ll) {
            l = i_cloud_profile(ll, i);
            radout.cnv_cloud_weight_extinction(l, i) = (radout.cnv_cloud_weight_extinction(l, i) + ((cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, 3) + cld.frac_cloud(l, i, 4)))) * radout.flux_direct_clear_sph_band(l, i, i_band)));
            radout.cnv_cloud_extinction(l, i) = (radout.cnv_cloud_extinction(l, i) + (((cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, 3) + cld.frac_cloud(l, i, 4)))) * radout.flux_direct_clear_sph_band(l, i, i_band)) * cnv_cloud_extinction_band(l, i)));
          } }
        } }
      } else {
        { const int _e330 = atm.n_layer;
        for (i = n_cloud_top; i <= _e330; ++i) {
          { const int _e331 = n_cloud_profile(i);
          for (ll = 1; ll <= _e331; ++ll) {
            l = i_cloud_profile(ll, i);
            radout.cnv_cloud_weight_extinction(l, i) = (radout.cnv_cloud_weight_extinction(l, i) + ((cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, 3) + cld.frac_cloud(l, i, 4)))) * radout.flux_direct_clear_band(l, (i - 1), i_band)));
            radout.cnv_cloud_extinction(l, i) = (radout.cnv_cloud_extinction(l, i) + (((cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, 3) + cld.frac_cloud(l, i, 4)))) * radout.flux_direct_clear_band(l, (i - 1), i_band)) * cnv_cloud_extinction_band(l, i)));
          } }
        } }
      }
    }
    if (control.l_cnv_cloud_absorptivity) {
      { const int _e332 = atm.n_layer;
      for (i = n_cloud_top; i <= _e332; ++i) {
        { const int _e333 = n_cloud_profile(i);
        for (ll = 1; ll <= _e333; ++ll) {
          l = i_cloud_profile(ll, i);
          radout.cnv_cloud_weight_absorptivity(l, i) = (radout.cnv_cloud_weight_absorptivity(l, i) + ((cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, 3) + cld.frac_cloud(l, i, 4)))) * std::abs(radout.flux_up_clear_band(l, (i - 1), i_band))));
          radout.cnv_cloud_absorptivity(l, i) = (radout.cnv_cloud_absorptivity(l, i) + (((cld.w_cloud(l, i) * ((cld.frac_cloud(l, i, 3) + cld.frac_cloud(l, i, 4)))) * std::abs(radout.flux_up_clear_band(l, (i - 1), i_band))) * cnv_cloud_absorptivity_band(l, i)));
        } }
      } }
    }
    deallocate_ss_prop(ss_prop);
    l_photol_only.deallocate();
    l_cont_added.deallocate();
    i_scatter_method_term.deallocate();
    n_abs_esft.deallocate();
    index_abs.deallocate();
    w_abs_esft.deallocate();
    k_cont_layer.deallocate();
    k_abs_layer.deallocate();
    if ((control.isolir == ip_infra_red)) {
      adjust_ir_radiance(control, spectrum, atm, radout, planck, i_band, l_clear_band);
    }
    deallocate_planck(planck);
  } }
  deallocate_sph(sph);
  photol.deallocate();
  wt_gas.deallocate();
  jt_gas.deallocate();
  if ((ierr != i_normal)) {
    throw std::runtime_error("radiance_calc: error exit (ereport): " + ftrim(cmessage));
  }
}

}  // namespace lfric::physics
