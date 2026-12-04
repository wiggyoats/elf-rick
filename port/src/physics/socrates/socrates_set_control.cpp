// socrates_set_control (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_control.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/modules/missing_data_mod.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/def_mcica.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/socrates_set_spectrum.hpp"
#include "physics/socrates/socrates_def_diag.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// set_control (socrates_set_control.f90 lines 26-475)
void set_control(strctrl& control, strdiag& diag, strspecdata* spectrum_p, lg* l_set_defaults_p, lg* l_rayleigh_p, lg* l_gas_p, lg* l_continuum_p, lg* l_cont_gen_p, lg* l_orog_p, lg* l_solvar_p, lg* l_rescale_p, lg* l_ir_source_quad_p, lg* l_mixing_ratio_p, lg* l_aerosol_p, lg* l_aerosol_mode_p, lg* l_aerosol_ccn_p, lg* l_tile_p, lg* l_flux_ground_p, Fa<lg, 1> l_flux_tile_a, int* n_tile_p, int* n_cloud_layer_p, int* n_aer_mode_p, int* isolir_p, int* i_scatter_method_p, int* i_gas_overlap_p, int* i_cloud_representation_p, int* i_overlap_p, int* i_inhom_p, int* i_cloud_entrapment_p, int* i_mcica_sampling_p, int* i_st_water_p, int* i_cnv_water_p, int* i_st_ice_p, int* i_cnv_ice_p, int* i_drop_re_p) {
  using errormessagelength_mod::errormessagelength;
  using missing_data_mod::imdi;
  using rad_pcf::ip_solar;
  using rad_pcf::ip_pifm80;
  using rad_pcf::ip_scatter_full;
  using rad_pcf::ip_infra_red;
  using rad_pcf::ip_elsasser;
  using rad_pcf::ip_two_stream;
  using rad_pcf::ip_ir_gauss;
  using rad_pcf::ip_spherical_harmonic;
  using rad_pcf::ip_overlap_k_eqv_scl;
  using rad_pcf::ip_cloud_off;
  using rad_pcf::ip_cloud_homogen;
  using rad_pcf::ip_cloud_ice_water;
  using rad_pcf::ip_cloud_conv_strat;
  using rad_pcf::ip_cloud_csiw;
  using rad_pcf::ip_cloud_combine_homogen;
  using rad_pcf::ip_cloud_combine_ice_water;
  using rad_pcf::ip_cloud_split_homogen;
  using rad_pcf::ip_cloud_split_ice_water;
  using rad_pcf::ip_max_rand;
  using rad_pcf::ip_homogeneous;
  using rad_pcf::ip_zero_entrapment;
  using rad_pcf::ip_no_scatter_abs;
  using rad_pcf::ip_no_scatter_ext;
  using rad_pcf::ip_solver_homogen_direct;
  using rad_pcf::ip_cloud_clear;
  using rad_pcf::ip_scale_ses2;
  using rad_pcf::ip_re_external;
  using rad_pcf::i_normal;
  using rad_pcf::i_err_fatal;
  using def_mcica::ip_mcica_optimal_sampling;
  Fa<lg, 1> l_flux_tile = l_flux_tile_a.rebase(1);
  const std::string routinename = "SET_CONTROL_DEFAULTS";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  auto set_int_default = [&](int& i_option, int i_default) -> void {
    if ((i_option == imdi)) {
      i_option = i_default;
    }
  };
  if ((l_rayleigh_p != nullptr)) control.l_rayleigh = (*l_rayleigh_p);
  if ((l_gas_p != nullptr)) control.l_gas = (*l_gas_p);
  if ((l_continuum_p != nullptr)) control.l_continuum = (*l_continuum_p);
  if ((l_cont_gen_p != nullptr)) control.l_cont_gen = (*l_cont_gen_p);
  if ((l_orog_p != nullptr)) {
    control.l_orog = (*l_orog_p);
    control.l_orog_fix = (*l_orog_p);
    if ((*l_orog_p)) control.l_flux_div = true;
  }
  if ((l_solvar_p != nullptr)) control.l_solvar = (*l_solvar_p);
  if ((l_rescale_p != nullptr)) control.l_rescale = (*l_rescale_p);
  if ((l_ir_source_quad_p != nullptr)) control.l_ir_source_quad = (*l_ir_source_quad_p);
  if ((l_mixing_ratio_p != nullptr)) control.l_mixing_ratio = (*l_mixing_ratio_p);
  if ((l_aerosol_p != nullptr)) control.l_aerosol = (*l_aerosol_p);
  if ((l_aerosol_mode_p != nullptr)) control.l_aerosol_mode = (*l_aerosol_mode_p);
  if ((l_aerosol_ccn_p != nullptr)) control.l_aerosol_ccn = (*l_aerosol_ccn_p);
  if ((l_tile_p != nullptr)) {
    throw std::runtime_error("set_control: lines 113-114 not ported (not run in the reference cases)");
  }
  if ((l_flux_ground_p != nullptr)) control.l_flux_ground = (*l_flux_ground_p);
  if ((isolir_p != nullptr)) control.isolir = (*isolir_p);
  if ((i_scatter_method_p != nullptr)) control.i_scatter_method = (*i_scatter_method_p);
  if ((i_gas_overlap_p != nullptr)) control.i_gas_overlap = (*i_gas_overlap_p);
  if ((i_cloud_representation_p != nullptr)) control.i_cloud_representation = (*i_cloud_representation_p);
  if ((i_overlap_p != nullptr)) control.i_overlap = (*i_overlap_p);
  if ((i_inhom_p != nullptr)) control.i_inhom = (*i_inhom_p);
  if ((i_cloud_entrapment_p != nullptr)) control.i_cloud_entrapment = (*i_cloud_entrapment_p);
  if ((i_mcica_sampling_p != nullptr)) control.i_mcica_sampling = (*i_mcica_sampling_p);
  if ((i_st_water_p != nullptr)) control.i_st_water = (*i_st_water_p);
  if ((i_cnv_water_p != nullptr)) control.i_cnv_water = (*i_cnv_water_p);
  if ((i_st_ice_p != nullptr)) control.i_st_ice = (*i_st_ice_p);
  if ((i_cnv_ice_p != nullptr)) control.i_cnv_ice = (*i_cnv_ice_p);
  if ((i_drop_re_p != nullptr)) control.i_drop_re = (*i_drop_re_p);
  control.l_flux_direct_band = (diag.flux_direct_band.p != nullptr);
  control.l_flux_down_band = (diag.flux_down_band.p != nullptr);
  control.l_flux_up_band = (diag.flux_up_band.p != nullptr);
  control.l_flux_direct_clear_band = (diag.flux_direct_clear_band.p != nullptr);
  control.l_flux_down_clear_band = (diag.flux_down_clear_band.p != nullptr);
  control.l_flux_up_clear_band = (diag.flux_up_clear_band.p != nullptr);
  control.l_photolysis_rate = (diag.photolysis_rate.p != nullptr);
  { const int _e1 = (*spectrum_p).photol.n_pathway;
  for (k = 1; k <= _e1; ++k) {
    if ((diag.photolysis(k).rate.p != nullptr)) control.l_photolysis_rate = true;
    if ((diag.photolysis(k).rate_clear.p != nullptr)) control.l_photolysis_rate_clear = true;
    if ((diag.photolysis(k).rate_clean.p != nullptr)) control.l_photolysis_rate_clean = true;
    if ((diag.photolysis(k).rate_clear_clean.p != nullptr)) control.l_photolysis_rate_clear_clean = true;
  } }
  if ((((((((((((((diag.flux_direct_clear.p != nullptr) || (diag.flux_down_clear.p != nullptr)) || (diag.flux_up_clear.p != nullptr)) || (diag.flux_direct_clear_surf.p != nullptr)) || (diag.flux_down_clear_surf.p != nullptr)) || (diag.flux_up_clear_surf.p != nullptr)) || (diag.flux_direct_clear_toa.p != nullptr)) || (diag.flux_down_clear_toa.p != nullptr)) || (diag.flux_up_clear_toa.p != nullptr)) || control.l_flux_direct_clear_band) || control.l_flux_down_clear_band) || control.l_flux_up_clear_band) || control.l_photolysis_rate_clear)) {
    control.l_clear = true;
  }
  if ((((((((((((((diag.flux_direct_clean.p != nullptr) || (diag.flux_down_clean.p != nullptr)) || (diag.flux_up_clean.p != nullptr)) || (diag.flux_direct_clean_surf.p != nullptr)) || (diag.flux_down_clean_surf.p != nullptr)) || (diag.flux_up_clean_surf.p != nullptr)) || (diag.flux_direct_clean_toa.p != nullptr)) || (diag.flux_down_clean_toa.p != nullptr)) || (diag.flux_up_clean_toa.p != nullptr)) || (diag.flux_direct_clean_band.p != nullptr)) || (diag.flux_down_clean_band.p != nullptr)) || (diag.flux_up_clean_band.p != nullptr)) || control.l_photolysis_rate_clean)) {
    throw std::runtime_error("set_control: lines 186-186 not ported (not run in the reference cases)");
  }
  if ((((((((((((((diag.flux_direct_clear_clean.p != nullptr) || (diag.flux_down_clear_clean.p != nullptr)) || (diag.flux_up_clear_clean.p != nullptr)) || (diag.flux_direct_clear_clean_surf.p != nullptr)) || (diag.flux_down_clear_clean_surf.p != nullptr)) || (diag.flux_up_clear_clean_surf.p != nullptr)) || (diag.flux_direct_clear_clean_toa.p != nullptr)) || (diag.flux_down_clear_clean_toa.p != nullptr)) || (diag.flux_up_clear_clean_toa.p != nullptr)) || (diag.flux_direct_clear_clean_band.p != nullptr)) || (diag.flux_down_clear_clean_band.p != nullptr)) || (diag.flux_up_clear_clean_band.p != nullptr)) || control.l_photolysis_rate_clear_clean)) {
    throw std::runtime_error("set_control: lines 202-202 not ported (not run in the reference cases)");
  }
  if ((((diag.flux_up_blue_tile.p != nullptr) || (diag.flux_direct_blue_surf.p != nullptr)) || (diag.flux_down_blue_surf.p != nullptr))) {
    control.l_blue_flux_surf = true;
  }
  if ((diag.flux_direct_uv_surf.p != nullptr)) control.l_flux_direct_band = true;
  if ((diag.flux_down_uv_surf.p != nullptr)) control.l_flux_down_band = true;
  if ((diag.flux_up_uv_surf.p != nullptr)) control.l_flux_up_band = true;
  if ((diag.flux_direct_uv_clear_surf.p != nullptr)) control.l_flux_direct_clear_band = true;
  if ((diag.flux_down_uv_clear_surf.p != nullptr)) control.l_flux_down_clear_band = true;
  if ((diag.flux_up_uv_clear_surf.p != nullptr)) control.l_flux_up_clear_band = true;
  if ((diag.aerosol_optical_depth.p != nullptr)) {
    throw std::runtime_error("set_control: lines 225-226 not ported (not run in the reference cases)");
  }
  if ((diag.aerosol_scat_optical_depth.p != nullptr)) {
    throw std::runtime_error("set_control: lines 229-229 not ported (not run in the reference cases)");
  }
  if ((diag.aerosol_asymmetry_scat.p != nullptr)) {
    throw std::runtime_error("set_control: lines 232-232 not ported (not run in the reference cases)");
  }
  if (((diag.cloud_absorptivity.p != nullptr) || (diag.cloud_weight_absorptivity.p != nullptr))) {
    throw std::runtime_error("set_control: lines 237-237 not ported (not run in the reference cases)");
  }
  if (((diag.cloud_extinction.p != nullptr) || (diag.cloud_weight_extinction.p != nullptr))) {
    throw std::runtime_error("set_control: lines 241-241 not ported (not run in the reference cases)");
  }
  if ((l_set_defaults_p != nullptr)) {
    if ((*l_set_defaults_p)) {
      set_int_default(control.i_angular_integration, ip_two_stream);
      { const auto _c2 = control.i_angular_integration;
      if (_c2 == ip_two_stream) {
        { const auto _c3 = control.isolir;
        if (_c3 == ip_solar) {
          set_int_default(control.i_2stream, ip_pifm80);
          set_int_default(control.i_scatter_method, ip_scatter_full);
        }
        else if (_c3 == ip_infra_red) {
          set_int_default(control.i_2stream, ip_elsasser);
          set_int_default(control.i_scatter_method, ip_scatter_full);
          if ((!(l_ir_source_quad_p != nullptr))) control.l_ir_source_quad = true;
        }
        else {
          cmessage = "Radiative source option unrecognised.";
          ierr = i_err_fatal;
          throw std::runtime_error("set_control: error exit (ereport): " + ftrim(cmessage));
        }
        }
        if ((!(l_rescale_p != nullptr))) control.l_rescale = true;
        if ((!(l_gas_p != nullptr))) control.l_gas = true;
        if ((!(l_continuum_p != nullptr))) control.l_continuum = true;
        if ((!(l_cont_gen_p != nullptr))) control.l_cont_gen = true;
        if ((!(l_aerosol_p != nullptr))) control.l_aerosol = true;
        set_int_default(control.first_band, 1);
        if ((spectrum_p != nullptr)) {
          set_int_default(control.last_band, (*spectrum_p).basic.n_band);
        }
        set_int_default(control.n_channel, 1);
        set_int_default(control.n_order_forward, 2);
        set_int_default(control.i_gas_overlap, ip_overlap_k_eqv_scl);
        if ((control.i_scatter_method != ip_scatter_full)) {
          control.l_grey_single = true;
        }
        if ((!(l_tile_p != nullptr))) {
          control.l_tile = true;
        }
        if ((n_tile_p != nullptr)) {
          if (((*n_tile_p) < 1)) control.l_tile = false;
        } else {
          throw std::runtime_error("set_control: lines 299-299 not ported (not run in the reference cases)");
        }
        set_int_default(control.i_cloud_representation, ip_cloud_off);
        set_int_default(control.i_overlap, ip_max_rand);
        set_int_default(control.i_inhom, ip_homogeneous);
        set_int_default(control.i_cloud_entrapment, ip_zero_entrapment);
        set_int_default(control.i_mcica_sampling, ip_mcica_optimal_sampling);
        set_int_default(control.i_drop_re, ip_re_external);
        if ((n_cloud_layer_p != nullptr)) {
          control.l_global_cloud_top = true;
          if (((*n_cloud_layer_p) < 1)) control.i_cloud_representation = ip_cloud_off;
        }
        { const auto _c4 = control.i_cloud_representation;
        if (_c4 == ip_cloud_homogen || _c4 == ip_cloud_ice_water || _c4 == ip_cloud_combine_homogen || _c4 == ip_cloud_combine_ice_water) {
          throw std::runtime_error("set_control: lines 316-347 not ported (not run in the reference cases)");
        }
        else if (_c4 == ip_cloud_conv_strat || _c4 == ip_cloud_csiw || _c4 == ip_cloud_split_homogen || _c4 == ip_cloud_split_ice_water) {
          throw std::runtime_error("set_control: lines 351-371 not ported (not run in the reference cases)");
        }
        else if (_c4 == ip_cloud_off) {
          control.l_cloud = false;
          control.l_drop = false;
          control.l_ice = false;
          control.l_microphysics = false;
          control.i_cloud = ip_cloud_clear;
          if ((((control.i_scatter_method == ip_no_scatter_abs)) || ((control.i_scatter_method == ip_no_scatter_ext)))) {
            throw std::runtime_error("set_control: lines 381-382 not ported (not run in the reference cases)");
          } else {
            control.i_solver = ip_solver_homogen_direct;
            control.i_solver_clear = ip_solver_homogen_direct;
          }
        }
        }
        if ((!(l_aerosol_mode_p != nullptr))) control.l_aerosol_mode = true;
        if ((n_aer_mode_p != nullptr)) {
          if (((*n_aer_mode_p) < 1)) control.l_aerosol_mode = false;
        } else {
          throw std::runtime_error("set_control: lines 394-394 not ported (not run in the reference cases)");
        }
      }
      else if (_c2 == ip_ir_gauss || _c2 == ip_spherical_harmonic) {
      }
      else {
        cmessage = "Method of angular integration unrecognised.";
        ierr = i_err_fatal;
        throw std::runtime_error("set_control: error exit (ereport): " + ftrim(cmessage));
      }
      }
    }
  }
  if ((spectrum_p != nullptr)) {
    allocate_control(control, spectrum_p, nullptr);
    if ((control.n_channel == ((control.last_band - control.first_band) + 1))) {
      throw std::runtime_error("set_control: lines 419-421 not ported (not run in the reference cases)");
    } else {
      { const int _e5 = (*spectrum_p).basic.n_band;
      for (i = 1; i <= _e5; ++i) {
        control.map_channel(i) = 1;
      } }
    }
    { const int _e6 = (*spectrum_p).basic.n_band;
    for (i = 1; i <= _e6; ++i) {
      control.weight_band(i) = 1.0;
      control.weight_diag(i) = 0.0;
      control.i_scatter_method_band(i) = control.i_scatter_method;
      control.i_gas_overlap_band(i) = control.i_gas_overlap;
      if ([&]() { const auto _v14 = fview((*spectrum_p).gas.i_scale_fnc.sec<1>(IX(i), RG((*spectrum_p).gas.i_scale_fnc.lbound(2), (*spectrum_p).gas.i_scale_fnc.ubound(2), 1))); bool _acc = false; for (int _i7 = 1; _i7 <= _v14.ext[0]; ++_i7) { if ((_v14.at(_i7) == ip_scale_ses2)) _acc = true; } return _acc; }()) {
        throw std::runtime_error("set_control: lines 434-434 not ported (not run in the reference cases)");
      }
    } }
    if ((control.isolir == ip_solar)) {
      if (((((((diag.flux_direct_uv_surf.p != nullptr) || (diag.flux_down_uv_surf.p != nullptr)) || (diag.flux_up_uv_surf.p != nullptr)) || (diag.flux_direct_uv_clear_surf.p != nullptr)) || (diag.flux_down_uv_clear_surf.p != nullptr)) || (diag.flux_up_uv_clear_surf.p != nullptr))) {
        set_weight_blue((*spectrum_p), control.weight_diag, &diag.wavelength_uv);
      }
      if ((((diag.flux_direct_uv_clear_surf.p != nullptr) || (diag.flux_down_uv_clear_surf.p != nullptr)) || (diag.flux_up_uv_clear_surf.p != nullptr))) {
        throw std::runtime_error("set_control: lines 451-453 not ported (not run in the reference cases)");
      }
    }
  }
  if ((n_tile_p != nullptr)) {
    allocate_control(control, nullptr, n_tile_p);
    if ((l_flux_tile.p != nullptr)) {
      {
        const auto _l23 = fview(control.l_flux_tile);
        const auto _v22 = fview(l_flux_tile);
        for (int _i15 = 1; _i15 <= _l23.ext[0]; ++_i15)
          _l23.at(_i15) = _v22.at(_i15);
      }
    }
  }
}

}  // namespace lfric::physics
