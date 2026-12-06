// socrates_cloud_ext_diag (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_cloud_ext_diag.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/set_cloud_geometry.hpp"
#include "physics/socrates/opt_prop_pade_2_mod.hpp"
#include "physics/socrates/opt_prop_fu_phf_mod.hpp"
#include "physics/socrates/opt_prop_baran_mod.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// cloud_ext_diag (socrates_cloud_ext_diag.f90 lines 26-183)
void cloud_ext_diag(Fa<double, 2> cloud_solar_extinction_a, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, Fa<int, 1> list_a, int layer_offset, lg l_last) {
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
  Fa<double, 2> cloud_solar_extinction = cloud_solar_extinction_a;
  Fa<int, 1> list = list_a.rebase(1);
  const std::string routinename = "CLOUD_EXT_DIAG";
  [[maybe_unused]] int i_band = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int n_cloud_top = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> n_cloud_profile; n_cloud_profile.allocate(dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<int, 2> i_cloud_profile; i_cloud_profile.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] double solar_fraction = uninit_value<double>();
  [[maybe_unused]] Fal<double, 2> k_ext_tot_cloud_comp; k_ext_tot_cloud_comp.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  if (((control.i_cloud_representation != ip_cloud_off) && spectrum.basic.l_present(2))) {
    set_cloud_geometry(atm.n_profile, atm.n_layer, false, cld.w_cloud.p, n_cloud_top, n_cloud_profile.p, i_cloud_profile.p, dimen.nd_profile, dimen.nd_layer, dimen.id_cloud_top);
    { const int _e1 = control.last_band;
    for (i_band = control.first_band; i_band <= _e1; ++i_band) {
      solar_fraction = (spectrum.solar.solar_flux_band(i_band) / [&]() { const auto _v9 = fview(spectrum.solar.solar_flux_band.sec<1>(RG(control.first_band, control.last_band, 1))); double _acc = double(0); for (int _i2 = 1; _i2 <= _v9.ext[0]; ++_i2) { _acc = _acc + (_v9.at(_i2)); } return _acc; }());
      { const int _e10 = cld.n_condensed;
      for (k = 1; k <= _e10; ++k) {
        { const auto _c11 = cld.type_condensed(k);
        if (_c11 == ip_clcmp_st_water || _c11 == ip_clcmp_cnv_water) {
          { const auto _c12 = cld.i_condensed_param(k);
          if (_c12 == ip_drop_pade_2) {
            opt_prop_pade_2(dimen.id_cloud_top, n_cloud_top, atm.n_layer, n_cloud_profile, i_cloud_profile, cld.condensed_param_list.sec<1>(RG(cld.condensed_param_list.lbound(1), cld.condensed_param_list.ubound(1), 1), IX(k), IX(i_band)), cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), k_ext_tot_cloud_comp, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 3>(), Fa<double, 2>());
          }
          else {
            cmessage = (std::string(" Droplet parametrisation not implemented") + std::string(" for cloud_solar_extinction diagnostic."));
            ierr = i_err_fatal;
            throw std::runtime_error("cloud_ext_diag: error exit (ereport): " + ftrim(cmessage));
          }
          }
        }
        else if (_c11 == ip_clcmp_st_ice || _c11 == ip_clcmp_cnv_ice) {
          { const auto _c13 = cld.i_condensed_param(k);
          if (_c13 == ip_ice_pade_2_phf) {
            opt_prop_pade_2(dimen.id_cloud_top, n_cloud_top, atm.n_layer, n_cloud_profile, i_cloud_profile, cld.condensed_param_list.sec<1>(RG(cld.condensed_param_list.lbound(1), cld.condensed_param_list.ubound(1), 1), IX(k), IX(i_band)), cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), k_ext_tot_cloud_comp, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 3>(), Fa<double, 2>());
          }
          else if (_c13 == ip_ice_fu_phf) {
            opt_prop_fu_phf(dimen.id_cloud_top, n_cloud_top, atm.n_layer, n_cloud_profile, i_cloud_profile, cld.condensed_param_list.sec<1>(RG(cld.condensed_param_list.lbound(1), cld.condensed_param_list.ubound(1), 1), IX(k), IX(i_band)), cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), k_ext_tot_cloud_comp, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 3>(), Fa<double, 2>());
          }
          else if (_c13 == ip_ice_baran) {
            opt_prop_baran(dimen.id_cloud_top, n_cloud_top, atm.n_layer, n_cloud_profile, i_cloud_profile, cld.condensed_param_list.sec<1>(RG(cld.condensed_param_list.lbound(1), cld.condensed_param_list.ubound(1), 1), IX(k), IX(i_band)), cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), atm.t, k_ext_tot_cloud_comp, Fa<double, 2>(), Fa<double, 2>(), Fa<double, 3>(), Fa<double, 2>());
          }
          else {
            cmessage = (std::string(" Ice-crystal parametrisation not implemented") + std::string(" for cloud_solar_extinction diagnostic."));
            ierr = i_err_fatal;
            throw std::runtime_error("cloud_ext_diag: error exit (ereport): " + ftrim(cmessage));
          }
          }
        }
        }
        if (l_last) {
          { const int _e14 = atm.n_layer;
          for (i = n_cloud_top; i <= _e14; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e15 = n_cloud_profile(i);
            for (ll = 1; ll <= _e15; ++ll) {
              l = i_cloud_profile(ll, i);
              cloud_solar_extinction(ii, list(l)) = (cloud_solar_extinction(ii, list(l)) + static_cast<double>(((k_ext_tot_cloud_comp(l, i) * cld.frac_cloud(l, i, cld.i_cloud_type(k))) * solar_fraction)));
            } }
          } }
        } else {
          { const int _e16 = atm.n_layer;
          for (i = n_cloud_top; i <= _e16; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e17 = n_cloud_profile(i);
            for (ll = 1; ll <= _e17; ++ll) {
              l = i_cloud_profile(ll, i);
              cloud_solar_extinction(list(l), ii) = (cloud_solar_extinction(list(l), ii) + static_cast<double>(((k_ext_tot_cloud_comp(l, i) * cld.frac_cloud(l, i, cld.i_cloud_type(k))) * solar_fraction)));
            } }
          } }
        }
      } }
    } }
  }
}

}  // namespace lfric::physics
