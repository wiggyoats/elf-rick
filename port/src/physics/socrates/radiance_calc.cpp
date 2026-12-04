// radiance_calc (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/radiance_calc.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/gas_list_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/inter_pt_lookup.hpp"
#include "physics/socrates/rescale_continuum.hpp"
#include "physics/socrates/def_ss_prop.hpp"
#include "physics/socrates/grey_opt_prop.hpp"
#include "physics/socrates/rescale_phase_fnc.hpp"
#include "physics/socrates/scale_absorb.hpp"
#include "physics/socrates/def_planck.hpp"
#include "physics/socrates/diff_planck_source_mod.hpp"
#include "physics/socrates/solve_band_k_eqv_scl.hpp"
#include "physics/socrates/adjust_ir_radiance.hpp"
#include "physics/socrates/def_spherical_geometry.hpp"
#include "physics/socrates/def_aer.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_qy.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// radiance_calc (radiance_calc.f90 lines 27-2183)
void radiance_calc(strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, straer& aer, strbound& bound, strout& radout) {
  using rad_pcf::ip_solar;
  using rad_pcf::ip_two_stream;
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
  using rad_pcf::ip_cloud_mcica;
  using rad_pcf::ip_overlap_hybrid;
  using rad_pcf::ip_overlap_k_eqv_mod;
  using rad_pcf::ip_scale_ses2;
  using rad_pcf::ip_scale_band;
  using rad_pcf::ip_scale_term;
  using rad_pcf::ip_scale_lookup;
  using rad_pcf::ip_scale_t_lookup;
  using rad_pcf::ip_scale_null;
  using gas_list_pcf::ip_h2o;
  using gas_list_pcf::ip_air;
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
    throw std::runtime_error("radiance_calc: lines 522-600 not ported (not run in the reference cases)");
  }
  i_pointer_water = std::max<int>(spectrum.cont.index_water, 1);
  l_water = [&]() { const auto _v8 = fview(spectrum.gas.type_absorb.sec<1>(RG(1, spectrum.gas.n_absorb, 1))); bool _acc = false; for (int _i1 = 1; _i1 <= _v8.ext[0]; ++_i1) { if ((_v8.at(_i1) == ip_h2o)) _acc = true; } return _acc; }();
  if (control.l_aerosol) {
    l_moist_aerosol = false;
    { const int _e9 = spectrum.aerosol.n_aerosol;
    for (j = 1; j <= _e9; ++j) {
      { const auto _c10 = spectrum.aerosol.i_aerosol_parm(j);
      if (_c10 == ip_aerosol_param_moist || _c10 == ip_aerosol_param_phf_moist) {
        l_moist_aerosol = true;
        nhumidity_common = spectrum.aerosol.nhumidity(j);
      }
      }
    } }
    if (l_moist_aerosol) {
      delta_humidity = (1.0e+00 / ((static_cast<double>(nhumidity_common) - 1.0e+00)));
      { const int _e11 = atm.n_layer;
      for (i = 1; i <= _e11; ++i) {
        { const int _e12 = atm.n_profile;
        for (l = 1; l <= _e12; ++l) {
          i_humidity_pointer(l, i) = (1 + static_cast<int>((aer.mean_rel_humidity(l, i) * ((nhumidity_common - 1)))));
        } }
      } }
    }
  }
  if (control.l_cloud) {
    throw std::runtime_error("radiance_calc: lines 645-720 not ported (not run in the reference cases)");
  } else {
    n_cloud_top = (atm.n_layer + 1);
  }
  if ([&]() { const auto _v20 = fview(spectrum.gas.i_scale_fnc.sec<1>(RG(control.first_band, control.last_band, 1), IX(1))); bool _acc = false; for (int _i13 = 1; _i13 <= _v20.ext[0]; ++_i13) { if ((_v20.at(_i13) == ip_scale_ses2)) _acc = true; } return _acc; }()) {
    throw std::runtime_error("radiance_calc: lines 732-736 not ported (not run in the reference cases)");
  } else if ([&]() { const auto _v28 = fview(spectrum.gas.i_scale_fnc.sec<2>(RG(control.first_band, control.last_band, 1), RG(spectrum.gas.i_scale_fnc.lbound(2), spectrum.gas.i_scale_fnc.ubound(2), 1))); bool _acc = false; for (int _i22 = 1; _i22 <= _v28.ext[1]; ++_i22) for (int _i21 = 1; _i21 <= _v28.ext[0]; ++_i21) { if ((_v28.at(_i21, _i22) == ip_scale_lookup)) _acc = true; } return _acc; }()) {
    inter_pt_lookup(dimen.nd_profile, dimen.nd_layer, spectrum.dim.nd_pre, spectrum.dim.nd_tmp, spectrum.dim.nd_gas_frac, spectrum.dim.nd_species, spectrum.dim.nd_species_sb, atm.n_profile, atm.n_layer, spectrum.gas.n_gas_frac, spectrum.gas.n_absorb, spectrum.gas.type_absorb.p, spectrum.gas.l_self_broadening.p, spectrum.gas.index_sb.p, l_water, control.l_mixing_ratio, i_pointer_water, atm.p.p, atm.t.p, atm.gas_mix_ratio.p, spectrum.gas.p_lookup.p, spectrum.gas.t_lookup.p, spectrum.gas.gf_lookup.p, fac00.p, fac01.p, fac10.p, fac11.p, jp.p, jt.p, jtt.p, fgf.p, jgf.p, jgfp1.p);
  }
  n_gas_lk = 0;
  {
    const auto _l36 = fview(i_gas_lk.sec<1>(RG(i_gas_lk.lbound(1), i_gas_lk.ubound(1), 1)));
    for (int _i29 = 1; _i29 <= _l36.ext[0]; ++_i29)
      _l36.at(_i29) = 0;
  }
  { const int _e37 = spectrum.gas.n_absorb;
  for (i_gas = 1; i_gas <= _e37; ++i_gas) {
    { const int _e38 = control.last_band;
    for (i_band = control.first_band; i_band <= _e38; ++i_band) {
      if ((spectrum.gas.i_scale_fnc(i_band, i_gas) == ip_scale_t_lookup)) {
        throw std::runtime_error("radiance_calc: lines 756-758 not ported (not run in the reference cases)");
      }
    } }
  } }
  jt_gas.allocate(1, atm.n_profile, 1, atm.n_layer, 1, n_gas_lk);
  wt_gas.allocate(1, atm.n_profile, 1, atm.n_layer, 1, n_gas_lk);
  { const int _e39 = spectrum.gas.n_absorb;
  for (i_gas = 1; i_gas <= _e39; ++i_gas) {
    ii = i_gas_lk(i_gas);
    if ((ii > 0)) {
      throw std::runtime_error("radiance_calc: lines 767-770 not ported (not run in the reference cases)");
    }
  } }
  if ([&]() { const auto _v47 = fview(spectrum.contgen.i_band_k_cont.sec<2>(RG(control.first_band, control.last_band, 1), RG(spectrum.contgen.i_band_k_cont.lbound(2), spectrum.contgen.i_band_k_cont.ubound(2), 1))); bool _acc = false; for (int _i41 = 1; _i41 <= _v47.ext[1]; ++_i41) for (int _i40 = 1; _i40 <= _v47.ext[0]; ++_i40) { if ((_v47.at(_i40, _i41) > 0)) _acc = true; } return _acc; }()) {
    throw std::runtime_error("radiance_calc: lines 777-780 not ported (not run in the reference cases)");
  }
  photol.allocate(1, spectrum.photol.n_pathway);
  { const int _e48 = spectrum.photol.n_pathway;
  for (i_path = 1; i_path <= _e48; ++i_path) {
    n_t_lookup = spectrum.photol.n_t_lookup_photol(i_path);
    if ((n_t_lookup > 1)) {
      throw std::runtime_error("radiance_calc: lines 788-807 not ported (not run in the reference cases)");
    }
  } }
  if (control.l_solar_tail_flux) {
    {
      const auto _l56 = fview(radout.solar_tail_flux);
      for (int _i49 = 1; _i49 <= _l56.ext[0]; ++_i49)
        _l56.at(_i49) = 0.0;
    }
  }
  if ((control.i_angular_integration == ip_spherical_harmonic)) {
    throw std::runtime_error("radiance_calc: lines 819-830 not ported (not run in the reference cases)");
  }
  if (control.l_cloud_extinction) {
    throw std::runtime_error("radiance_calc: lines 836-837 not ported (not run in the reference cases)");
  }
  if (control.l_ls_cloud_extinction) {
    throw std::runtime_error("radiance_calc: lines 841-842 not ported (not run in the reference cases)");
  }
  if (control.l_cnv_cloud_extinction) {
    throw std::runtime_error("radiance_calc: lines 846-847 not ported (not run in the reference cases)");
  }
  if (control.l_cloud_absorptivity) {
    throw std::runtime_error("radiance_calc: lines 851-852 not ported (not run in the reference cases)");
  }
  if (control.l_ls_cloud_absorptivity) {
    throw std::runtime_error("radiance_calc: lines 856-857 not ported (not run in the reference cases)");
  }
  if (control.l_cnv_cloud_absorptivity) {
    throw std::runtime_error("radiance_calc: lines 861-862 not ported (not run in the reference cases)");
  }
  if (control.l_spherical_solar) {
    throw std::runtime_error("radiance_calc: lines 868-874 not ported (not run in the reference cases)");
  } else {
    sph.common.path_div.allocate(1, dimen.nd_profile, 1, dimen.nd_layer);
  }
  l_actinic = (((((spectrum.photol.n_pathway > 0) || control.l_actinic_flux) || control.l_actinic_flux_band) || control.l_actinic_flux_clear) || control.l_actinic_flux_clear_band);
  l_initial = true;
  {
    const auto _l64 = fview(l_initial_band.sec<1>(RG(l_initial_band.lbound(1), l_initial_band.ubound(1), 1)));
    for (int _i57 = 1; _i57 <= _l64.ext[0]; ++_i57)
      _l64.at(_i57) = true;
  }
  {
    const auto _l72 = fview(l_initial_channel.sec<1>(RG(l_initial_channel.lbound(1), l_initial_channel.ubound(1), 1)));
    for (int _i65 = 1; _i65 <= _l72.ext[0]; ++_i65)
      _l72.at(_i65) = true;
  }
  {
    const auto _l80 = fview(l_initial_channel_tile.sec<1>(RG(l_initial_channel_tile.lbound(1), l_initial_channel_tile.ubound(1), 1)));
    for (int _i73 = 1; _i73 <= _l80.ext[0]; ++_i73)
      _l80.at(_i73) = true;
  }
  { const int _e81 = control.last_band;
  for (i_band = control.first_band; i_band <= _e81; ++i_band) {
    l_clear_band = (control.l_clear || control.l_clear_band(i_band));
    if ((control.i_gas_overlap_band(i_band) == ip_overlap_hybrid)) {
      throw std::runtime_error("radiance_calc: lines 901-901 not ported (not run in the reference cases)");
    } else {
      i_gas_overlap = control.i_gas_overlap_band(i_band);
    }
    l_grey_cont = false;
    if (control.l_continuum) {
      n_continuum = spectrum.cont.n_band_continuum(i_band);
      { const int _e82 = n_continuum;
      for (i = 1; i <= _e82; ++i) {
        i_continuum = spectrum.cont.index_continuum(i_band, i);
        if ((spectrum.cont.i_scale_fnc_cont(i_band, i) == ip_scale_ses2)) {
          throw std::runtime_error("radiance_calc: lines 913-918 not ported (not run in the reference cases)");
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
          throw std::runtime_error("radiance_calc: lines 1040-1052 not ported (not run in the reference cases)");
        }
      }
    }
    if ((i_gas_overlap == ip_overlap_mix_ses2)) {
      throw std::runtime_error("radiance_calc: lines 1065-1105 not ported (not run in the reference cases)");
    } else {
      { const int _e83 = spectrum.gas.n_band_absorb(i_band);
      for (j = 1; j <= _e83; ++j) {
        i_gas_band = spectrum.gas.index_absorb(j, i_band);
        if ((spectrum.gas.i_scale_fnc(i_band, i_gas_band) == ip_scale_lookup)) {
          if (spectrum.gas.l_self_broadening(i_gas_band)) {
            throw std::runtime_error("radiance_calc: lines 1114-1144 not ported (not run in the reference cases)");
          } else {
            { const int _e84 = spectrum.gas.i_band_k(i_band, i_gas_band);
            for (k = 1; k <= _e84; ++k) {
              { const int _e85 = atm.n_layer;
              for (i = 1; i <= _e85; ++i) {
                { const int _e86 = atm.n_profile;
                for (l = 1; l <= _e86; ++l) {
                  jp1 = (jp(l, i) + 1);
                  jt1 = (jt(l, i) + 1);
                  jtt1 = (jtt(l, i) + 1);
                  k_esft_layer(l, i, k, i_gas_band) = fmax2(0.0, ((((fac00(l, i) * spectrum.gas.k_lookup(jt(l, i), jp(l, i), k, i_gas_band, i_band)) + (fac10(l, i) * spectrum.gas.k_lookup(jtt(l, i), jp1, k, i_gas_band, i_band))) + (fac01(l, i) * spectrum.gas.k_lookup(jt1, jp(l, i), k, i_gas_band, i_band))) + (fac11(l, i) * spectrum.gas.k_lookup(jtt1, jp1, k, i_gas_band, i_band))));
                } }
              } }
            } }
          }
        } else if ((spectrum.gas.i_scale_fnc(i_band, i_gas_band) == ip_scale_t_lookup)) {
          throw std::runtime_error("radiance_calc: lines 1167-1178 not ported (not run in the reference cases)");
        }
      } }
      if ((control.isolir == ip_solar)) {
        if (control.l_spherical_solar) {
          throw std::runtime_error("radiance_calc: lines 1185-1208 not ported (not run in the reference cases)");
        } else {
          { const int _e87 = atm.n_profile;
          for (l = 1; l <= _e87; ++l) {
            solar_irrad_band(l) = (bound.solar_irrad(l) * spectrum.solar.solar_flux_band(i_band));
          } }
        }
      }
    }
    { const int _e88 = spectrum.contgen.n_band_cont(i_band);
    for (j = 1; j <= _e88; ++j) {
      i_cont_band = spectrum.contgen.index_cont(j, i_band);
      { const int _e89 = spectrum.contgen.i_band_k_cont(i_band, i_cont_band);
      for (k = 1; k <= _e89; ++k) {
        throw std::runtime_error("radiance_calc: lines 1225-1233 not ported (not run in the reference cases)");
      } }
    } }
    { const int _e90 = spectrum.contgen.n_band_cont(i_band);
    for (j = 1; j <= _e90; ++j) {
      i_cont_band = spectrum.contgen.index_cont(j, i_band);
      i_gas_band = spectrum.contgen.index_cont_gas_1(i_cont_band);
      if ((spectrum.gas.type_absorb(i_gas_band) == ip_air)) {
        throw std::runtime_error("radiance_calc: lines 1247-1255 not ported (not run in the reference cases)");
      }
      i_gas_band = spectrum.contgen.index_cont_gas_2(i_cont_band);
      if ((spectrum.gas.type_absorb(i_gas_band) == ip_air)) {
        throw std::runtime_error("radiance_calc: lines 1259-1267 not ported (not run in the reference cases)");
      }
    } }
    if (((control.l_gas) && ((spectrum.gas.n_band_absorb(i_band) > 0)))) {
      n_gas = spectrum.gas.n_band_absorb(i_band);
      l_gas_band = true;
    } else {
      throw std::runtime_error("radiance_calc: lines 1276-1277 not ported (not run in the reference cases)");
    }
    if ((control.l_cont_gen && (spectrum.contgen.n_band_cont(i_band) > 0))) {
      throw std::runtime_error("radiance_calc: lines 1283-1299 not ported (not run in the reference cases)");
    } else {
      n_cont = 0;
      l_cont_band = false;
    }
    l_abs_band = (l_gas_band || l_cont_band);
    n_abs = (n_gas + n_cont);
    if (l_cont_band) {
      throw std::runtime_error("radiance_calc: lines 1312-1321 not ported (not run in the reference cases)");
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
      const auto _l98 = fview(l_cont_added);
      for (int _i91 = 1; _i91 <= _l98.ext[0]; ++_i91)
        _l98.at(_i91) = false;
    }
    {
      const auto _l106 = fview(l_photol_only);
      for (int _i99 = 1; _i99 <= _l106.ext[0]; ++_i99)
        _l106.at(_i99) = false;
    }
    if (l_gas_band) {
      { const int _e107 = n_gas;
      for (j = 1; j <= _e107; ++j) {
        i_gas_band = spectrum.gas.index_absorb(j, i_band);
        index_abs(j) = j;
        n_abs_esft(j) = spectrum.gas.i_band_k(i_band, i_gas_band);
        { const int _e108 = n_abs_esft(j);
        for (k = 1; k <= _e108; ++k) {
          i_scatter_method_term(k, j) = spectrum.gas.i_scat(k, i_band, i_gas_band);
          w_abs_esft(k, j) = spectrum.gas.w(k, i_band, i_gas_band);
        } }
        l_photol_only(j) = control.l_photol_only(spectrum.gas.type_absorb(i_gas_band));
        if ((((!l_photol_only(j)) && (i_gas_overlap == ip_overlap_single)) && (spectrum.gas.type_absorb(i_gas_band) != control.i_gas))) {
          throw std::runtime_error("radiance_calc: lines 1361-1367 not ported (not run in the reference cases)");
        } else if ((spectrum.gas.i_scale_k(i_band, i_gas_band) == ip_scale_band)) {
          throw std::runtime_error("radiance_calc: lines 1371-1406 not ported (not run in the reference cases)");
        } else if ((spectrum.gas.i_scale_k(i_band, i_gas_band) == ip_scale_null)) {
          throw std::runtime_error("radiance_calc: lines 1411-1430 not ported (not run in the reference cases)");
        } else if ((spectrum.gas.i_scale_k(i_band, i_gas_band) == ip_scale_term)) {
          if (((spectrum.gas.i_scale_fnc(i_band, i_gas_band) == ip_scale_lookup) || (spectrum.gas.i_scale_fnc(i_band, i_gas_band) == ip_scale_t_lookup))) {
            if (l_photol_only(j)) {
              throw std::runtime_error("radiance_calc: lines 1439-1445 not ported (not run in the reference cases)");
            } else {
              { const int _e109 = n_abs_esft(j);
              for (k = 1; k <= _e109; ++k) {
                { const int _e110 = atm.n_layer;
                for (i = 1; i <= _e110; ++i) {
                  { const int _e111 = atm.n_profile;
                  for (l = 1; l <= _e111; ++l) {
                    k_abs_layer(l, i, k, j) = fmax2(0.0, (k_esft_layer(l, i, k, i_gas_band) * atm.gas_mix_ratio(l, i, i_gas_band)));
                  } }
                } }
              } }
            }
          } else {
            { const int _e112 = n_abs_esft(j);
            for (k = 1; k <= _e112; ++k) {
              scale_absorb(ierr, atm.n_profile, atm.n_layer, atm.p.p, atm.t.p, &gas_frac_rescaled(1, 1, i_gas_band), spectrum.gas.i_scale_fnc(i_band, i_gas_band), spectrum.gas.p_ref(i_gas_band, i_band), spectrum.gas.t_ref(i_gas_band, i_band), &spectrum.gas.scale(1, k, i_band, i_gas_band), k, i_band, spectrum.gas.l_doppler(i_gas_band), spectrum.gas.doppler_cor(i_gas_band), dimen.nd_profile, dimen.nd_layer, spectrum.dim.nd_scale_variable);
              if (l_photol_only(j)) {
                throw std::runtime_error("radiance_calc: lines 1471-1477 not ported (not run in the reference cases)");
              } else {
                { const int _e113 = atm.n_layer;
                for (i = 1; i <= _e113; ++i) {
                  { const int _e114 = atm.n_profile;
                  for (l = 1; l <= _e114; ++l) {
                    k_abs_layer(l, i, k, j) = (spectrum.gas.k(k, i_band, i_gas_band) * fmax2(0.0, (gas_frac_rescaled(l, i, i_gas_band) * atm.gas_mix_ratio(l, i, i_gas_band))));
                  } }
                } }
              }
            } }
          }
        }
        if (l_cont_band) {
          throw std::runtime_error("radiance_calc: lines 1495-1520 not ported (not run in the reference cases)");
        }
      } }
    }
    if (l_cont_band) {
      throw std::runtime_error("radiance_calc: lines 1528-1562 not ported (not run in the reference cases)");
    }
    if ((i_gas_overlap == ip_overlap_single)) {
      throw std::runtime_error("radiance_calc: lines 1568-1581 not ported (not run in the reference cases)");
    }
    allocate_planck(planck, dimen);
    if ((control.isolir == ip_infra_red)) {
      diff_planck_source(control, dimen, spectrum, atm, bound, i_band, i_rad_layer.p, frac_rad_layer.p, planck);
    }
    if ((!l_abs_band)) {
      throw std::runtime_error("radiance_calc: lines 1602-1662 not ported (not run in the reference cases)");
    } else if (l_abs_band) {
      { const auto _c115 = i_gas_overlap;
      if (_c115 == ip_overlap_random || _c115 == ip_overlap_exact_major || _c115 == ip_overlap_single) {
        throw std::runtime_error("radiance_calc: lines 1673-1742 not ported (not run in the reference cases)");
      }
      else if (_c115 == ip_overlap_random_resort_rebin) {
        throw std::runtime_error("radiance_calc: lines 1746-1813 not ported (not run in the reference cases)");
      }
      else if (_c115 == ip_overlap_k_eqv_scl || _c115 == ip_overlap_k_eqv || _c115 == ip_overlap_k_eqv_mod) {
        solve_band_k_eqv_scl(ierr, control, dimen, spectrum, atm, cld, bound, radout, atm.n_profile, atm.n_layer, atm.mass.p, control.i_angular_integration, control.i_2stream, n_order_phase, control.l_rescale, control.n_order_gauss, control.ms_min, control.ms_max, control.i_truncation, ls_local_trunc.p, control.accuracy_adaptive, control.euler_factor, control.i_sph_algorithm, control.i_sph_mode, ia_sph_mm.p, cg_coeff.p, uplm_zero.p, uplm_sol.p, control.i_scatter_method_band(i_band), i_scatter_method_term.p, control.i_solver, i_band, n_abs, index_abs.p, n_abs_esft.p, k_abs_layer.p, w_abs_esft.p, control.isolir, bound.zen_0.p, solar_irrad_band.p, sph, planck, control.ls_brdf_trunc, bound.n_brdf_basis_fnc, &bound.rho_alb(1, 1, i_band), bound.f_brdf.p, brdf_sol.p, brdf_hemi.p, diffuse_alb_basis.p, control.l_tile, bound.n_point_tile, bound.n_tile, bound.list_tile.p, &bound.rho_alb_tile(1, 1, 1, i_band), ss_prop, photol.p, l_photol_only.p, control.l_cloud, control.i_cloud, n_cloud_top, n_region, k_clr, i_region_cloud.p, frac_region.p, w_free.p, cloud_overlap.p, n_column_slv.p, list_column_slv.p, i_clm_lyr_chn.p, i_clm_cld_typ.p, area_column.p, l_cloud_cmp.p, n_cloud_profile.p, i_cloud_profile.p, i_cloud_type.p, dimen.nd_cloud_component, control.i_cloud_representation, atm.n_viewing_level, i_rad_layer.p, frac_rad_layer.p, atm.n_direction, atm.direction.p, i_direct.p, l_initial, l_initial_band.p, l_initial_channel.p, l_initial_channel_tile.p, l_actinic, l_clear_band, control.i_solver_clear, dimen.nd_profile, dimen.nd_layer, dimen.nd_layer_clr, dimen.id_cloud_top, dimen.nd_column, dimen.nd_flux_profile, dimen.nd_radiance_profile, dimen.nd_j_profile, nd_abs, nd_k_term, dimen.nd_cloud_type, dimen.nd_region, dimen.nd_overlap_coeff, dimen.nd_max_order, dimen.nd_sph_coeff, dimen.nd_brdf_basis_fnc, dimen.nd_brdf_trunc, dimen.nd_viewing_level, dimen.nd_direction, dimen.nd_source_coeff, dimen.nd_point_tile, dimen.nd_tile);
      }
      else if (_c115 == ip_overlap_mix_ses2) {
        throw std::runtime_error("radiance_calc: lines 1888-1963 not ported (not run in the reference cases)");
      }
      else {
        throw std::runtime_error("radiance_calc: lines 1966-1970 not ported (not run in the reference cases)");
      }
      }
    }
    if (control.l_cloud_extinction) {
      throw std::runtime_error("radiance_calc: lines 1989-2017 not ported (not run in the reference cases)");
    }
    if (control.l_cloud_absorptivity) {
      throw std::runtime_error("radiance_calc: lines 2021-2033 not ported (not run in the reference cases)");
    }
    if (control.l_ls_cloud_extinction) {
      throw std::runtime_error("radiance_calc: lines 2037-2069 not ported (not run in the reference cases)");
    }
    if (control.l_ls_cloud_absorptivity) {
      throw std::runtime_error("radiance_calc: lines 2073-2087 not ported (not run in the reference cases)");
    }
    if (control.l_cnv_cloud_extinction) {
      throw std::runtime_error("radiance_calc: lines 2091-2123 not ported (not run in the reference cases)");
    }
    if (control.l_cnv_cloud_absorptivity) {
      throw std::runtime_error("radiance_calc: lines 2127-2141 not ported (not run in the reference cases)");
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
    throw std::runtime_error("radiance_calc: lines 2178-2178 not ported (not run in the reference cases)");
  }
}

}  // namespace lfric::physics
