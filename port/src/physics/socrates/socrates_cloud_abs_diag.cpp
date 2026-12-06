// socrates_cloud_abs_diag (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_cloud_abs_diag.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/set_cloud_geometry.hpp"
#include "physics/socrates/planck_flux_band_mod.hpp"
#include "physics/socrates/opt_prop_pade_2_mod.hpp"
#include "physics/socrates/opt_prop_fu_phf_mod.hpp"
#include "physics/socrates/opt_prop_baran_mod.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// cloud_abs_diag (socrates_cloud_abs_diag.f90 lines 27-266)
void cloud_abs_diag(Fa<double, 2> cloud_thermal_absorptivity_a, double cloud_absorptivity_wavelength, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, Fa<int, 1> list_a, int layer_offset, lg l_last) {
  using rad_pcf::i_normal;
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_cloud_off;
  using rad_pcf::ip_clcmp_st_water;
  using rad_pcf::ip_clcmp_cnv_water;
  using rad_pcf::ip_clcmp_st_ice;
  using rad_pcf::ip_clcmp_cnv_ice;
  using rad_pcf::ip_drop_pade_2;
  using rad_pcf::ip_ice_pade_2_phf;
  using rad_pcf::ip_ice_fu_phf;
  using rad_pcf::ip_ice_baran;
  using errormessagelength_mod::errormessagelength;
  Fa<double, 2> cloud_thermal_absorptivity = cloud_thermal_absorptivity_a;
  Fa<int, 1> list = list_a.rebase(1);
  constexpr double notzero = std::numeric_limits<double>::min();
  const std::string routinename = "CLOUD_ABS_DIAG";
  [[maybe_unused]] int i_band = uninit_value<int>();
  [[maybe_unused]] int i_band_exclude = uninit_value<int>();
  [[maybe_unused]] int index_exclude = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int n_cloud_top = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> n_cloud_profile; n_cloud_profile.allocate(dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<int, 2> i_cloud_profile; i_cloud_profile.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> planck_sum; planck_sum.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 3> planck_fraction; planck_fraction.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer, control.first_band, control.last_band);
  [[maybe_unused]] Fal<double, 2> k_ext_tot_cloud_comp; k_ext_tot_cloud_comp.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> k_ext_scat_cloud_comp; k_ext_scat_cloud_comp.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] lg l_found_band = 1;  // uninitialised logicals are .true. in the reference build
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  if (((control.i_cloud_representation != ip_cloud_off) && ((spectrum.basic.l_present(6) || (cloud_absorptivity_wavelength > 0.0))))) {
    set_cloud_geometry(atm.n_profile, atm.n_layer, false, cld.w_cloud.p, n_cloud_top, n_cloud_profile.p, i_cloud_profile.p, dimen.nd_profile, dimen.nd_layer, dimen.id_cloud_top);
    if ((cloud_absorptivity_wavelength > 0.0)) {
      l_found_band = false;
    } else {
      { const int _e1 = atm.n_layer;
      for (i = n_cloud_top; i <= _e1; ++i) {
        { const int _e2 = n_cloud_profile(i);
        for (ll = 1; ll <= _e2; ++ll) {
          l = i_cloud_profile(ll, i);
          planck_fraction(l, i, control.first_band) = planck_flux_band(spectrum, control.first_band, atm.t(l, i));
          planck_sum(l, i) = planck_fraction(l, i, control.first_band);
        } }
      } }
      { const int _e3 = control.last_band;
      for (i_band = (control.first_band + 1); i_band <= _e3; ++i_band) {
        { const int _e4 = atm.n_layer;
        for (i = n_cloud_top; i <= _e4; ++i) {
          { const int _e5 = n_cloud_profile(i);
          for (ll = 1; ll <= _e5; ++ll) {
            l = i_cloud_profile(ll, i);
            planck_fraction(l, i, i_band) = planck_flux_band(spectrum, i_band, atm.t(l, i));
            planck_sum(l, i) = (planck_sum(l, i) + planck_fraction(l, i, i_band));
          } }
        } }
      } }
    }
    { const int _e6 = control.last_band;
    for (i_band = control.first_band; i_band <= _e6; ++i_band) {
      if ((cloud_absorptivity_wavelength > 0.0)) {
        if ((spectrum.basic.wavelength_short(i_band) > cloud_absorptivity_wavelength)) goto outer_cycle;
        if ((spectrum.basic.wavelength_long(i_band) <= cloud_absorptivity_wavelength)) goto outer_cycle;
        { const int _e7 = spectrum.basic.n_band_exclude(i_band);
        for (i_band_exclude = 1; i_band_exclude <= _e7; ++i_band_exclude) {
          index_exclude = spectrum.basic.index_exclude(i_band_exclude, i_band);
          if (((spectrum.basic.wavelength_short(index_exclude) <= cloud_absorptivity_wavelength) && (spectrum.basic.wavelength_long(index_exclude) > cloud_absorptivity_wavelength))) goto outer_cycle;
        } }
        if (l_found_band) {
          cmessage = (std::string(" Error locating band") + std::string(" for cloud_thermal_absorptivity diagnostic."));
          ierr = i_err_fatal;
          throw std::runtime_error("cloud_abs_diag: error exit (ereport): " + ftrim(cmessage));
        }
        l_found_band = true;
        { const int _e8 = atm.n_layer;
        for (i = n_cloud_top; i <= _e8; ++i) {
          { const int _e9 = n_cloud_profile(i);
          for (ll = 1; ll <= _e9; ++ll) {
            l = i_cloud_profile(ll, i);
            planck_fraction(l, i, i_band) = 1.0;
          } }
        } }
      } else {
        { const int _e10 = atm.n_layer;
        for (i = n_cloud_top; i <= _e10; ++i) {
          { const int _e11 = n_cloud_profile(i);
          for (ll = 1; ll <= _e11; ++ll) {
            l = i_cloud_profile(ll, i);
            planck_fraction(l, i, i_band) = (planck_fraction(l, i, i_band) / fmax2(planck_sum(l, i), notzero));
          } }
        } }
      }
      { const int _e12 = cld.n_condensed;
      for (k = 1; k <= _e12; ++k) {
        { const auto _c13 = cld.type_condensed(k);
        if (_c13 == ip_clcmp_st_water || _c13 == ip_clcmp_cnv_water) {
          { const auto _c14 = cld.i_condensed_param(k);
          if (_c14 == ip_drop_pade_2) {
            opt_prop_pade_2(dimen.id_cloud_top, n_cloud_top, atm.n_layer, n_cloud_profile, i_cloud_profile, cld.condensed_param_list.sec<1>(RG(cld.condensed_param_list.lbound(1), cld.condensed_param_list.ubound(1), 1), IX(k), IX(i_band)), cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), k_ext_tot_cloud_comp, k_ext_scat_cloud_comp, Fa<double, 2>(), Fa<double, 3>(), Fa<double, 2>());
          }
          else {
            cmessage = (std::string(" Droplet parametrisation not implemented") + std::string(" for cloud_thermal_absorptivity diagnostic."));
            ierr = i_err_fatal;
            throw std::runtime_error("cloud_abs_diag: error exit (ereport): " + ftrim(cmessage));
          }
          }
        }
        else if (_c13 == ip_clcmp_st_ice || _c13 == ip_clcmp_cnv_ice) {
          { const auto _c15 = cld.i_condensed_param(k);
          if (_c15 == ip_ice_pade_2_phf) {
            opt_prop_pade_2(dimen.id_cloud_top, n_cloud_top, atm.n_layer, n_cloud_profile, i_cloud_profile, cld.condensed_param_list.sec<1>(RG(cld.condensed_param_list.lbound(1), cld.condensed_param_list.ubound(1), 1), IX(k), IX(i_band)), cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), k_ext_tot_cloud_comp, k_ext_scat_cloud_comp, Fa<double, 2>(), Fa<double, 3>(), Fa<double, 2>());
          }
          else if (_c15 == ip_ice_fu_phf) {
            opt_prop_fu_phf(dimen.id_cloud_top, n_cloud_top, atm.n_layer, n_cloud_profile, i_cloud_profile, cld.condensed_param_list.sec<1>(RG(cld.condensed_param_list.lbound(1), cld.condensed_param_list.ubound(1), 1), IX(k), IX(i_band)), cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), k_ext_tot_cloud_comp, k_ext_scat_cloud_comp, Fa<double, 2>(), Fa<double, 3>(), Fa<double, 2>());
          }
          else if (_c15 == ip_ice_baran) {
            opt_prop_baran(dimen.id_cloud_top, n_cloud_top, atm.n_layer, n_cloud_profile, i_cloud_profile, cld.condensed_param_list.sec<1>(RG(cld.condensed_param_list.lbound(1), cld.condensed_param_list.ubound(1), 1), IX(k), IX(i_band)), cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), atm.t, k_ext_tot_cloud_comp, k_ext_scat_cloud_comp, Fa<double, 2>(), Fa<double, 3>(), Fa<double, 2>());
          }
          else {
            cmessage = (std::string(" Ice-crystal parametrisation not implemented") + std::string(" for cloud_thermal_absorptivity diagnostic."));
            ierr = i_err_fatal;
            throw std::runtime_error("cloud_abs_diag: error exit (ereport): " + ftrim(cmessage));
          }
          }
        }
        }
        if (l_last) {
          { const int _e16 = atm.n_layer;
          for (i = n_cloud_top; i <= _e16; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e17 = n_cloud_profile(i);
            for (ll = 1; ll <= _e17; ++ll) {
              l = i_cloud_profile(ll, i);
              cloud_thermal_absorptivity(ii, list(l)) = (cloud_thermal_absorptivity(ii, list(l)) + static_cast<double>(((((k_ext_tot_cloud_comp(l, i) - k_ext_scat_cloud_comp(l, i))) * cld.frac_cloud(l, i, cld.i_cloud_type(k))) * planck_fraction(l, i, i_band))));
            } }
          } }
        } else {
          { const int _e18 = atm.n_layer;
          for (i = n_cloud_top; i <= _e18; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e19 = n_cloud_profile(i);
            for (ll = 1; ll <= _e19; ++ll) {
              l = i_cloud_profile(ll, i);
              cloud_thermal_absorptivity(list(l), ii) = (cloud_thermal_absorptivity(list(l), ii) + static_cast<double>(((((k_ext_tot_cloud_comp(l, i) - k_ext_scat_cloud_comp(l, i))) * cld.frac_cloud(l, i, cld.i_cloud_type(k))) * planck_fraction(l, i, i_band))));
            } }
          } }
        }
      } }
      outer_cycle:;
    } }
    if (((cloud_absorptivity_wavelength > 0.0) && (!l_found_band))) {
      cmessage = (std::string(" Wavelength outside spectral file range") + std::string(" for cloud_thermal_absorptivity diagnostic."));
      ierr = i_err_fatal;
      throw std::runtime_error("cloud_abs_diag: error exit (ereport): " + ftrim(cmessage));
    }
  }
}

}  // namespace lfric::physics
