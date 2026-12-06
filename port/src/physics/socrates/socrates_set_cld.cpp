// socrates_set_cld (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_cld.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/set_n_cloud_parameter.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// set_cld (socrates_set_cld.f90 lines 26-956)
void set_cld(strcld& cld, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, Fa<int, 1> profile_list_a, int* n_layer_stride_p, Fa<double, 2> cloud_frac_a, Fa<double, 2> conv_frac_a, Fa<double, 2> liq_frac_a, Fa<double, 2> ice_frac_a, Fa<double, 2> liq_conv_frac_a, Fa<double, 2> ice_conv_frac_a, Fa<double, 2> liq_mmr_a, Fa<double, 2> ice_mmr_a, Fa<double, 2> liq_conv_mmr_a, Fa<double, 2> ice_conv_mmr_a, Fa<double, 2> liq_rsd_a, Fa<double, 2> ice_rsd_a, Fa<double, 2> liq_conv_rsd_a, Fa<double, 2> ice_conv_rsd_a, Fa<double, 1> cloud_frac_1d_a, Fa<double, 1> conv_frac_1d_a, Fa<double, 1> liq_frac_1d_a, Fa<double, 1> ice_frac_1d_a, Fa<double, 1> liq_conv_frac_1d_a, Fa<double, 1> ice_conv_frac_1d_a, Fa<double, 1> liq_mmr_1d_a, Fa<double, 1> ice_mmr_1d_a, Fa<double, 1> liq_conv_mmr_1d_a, Fa<double, 1> ice_conv_mmr_1d_a, Fa<double, 1> liq_rsd_1d_a, Fa<double, 1> ice_rsd_1d_a, Fa<double, 1> liq_conv_rsd_1d_a, Fa<double, 1> ice_conv_rsd_1d_a, double* cloud_vertical_decorr_p, double* conv_vertical_decorr_p, double* cloud_horizontal_rsd_p, lg* l_invert_p, lg* l_profile_last_p, lg* l_debug_p, int* i_profile_debug_p) {
  using rad_pcf::ip_cloud_homogen;
  using rad_pcf::ip_cloud_ice_water;
  using rad_pcf::ip_cloud_conv_strat;
  using rad_pcf::ip_cloud_csiw;
  using rad_pcf::ip_cloud_combine_homogen;
  using rad_pcf::ip_cloud_combine_ice_water;
  using rad_pcf::ip_cloud_split_homogen;
  using rad_pcf::ip_cloud_split_ice_water;
  using rad_pcf::ip_clcmp_st_water;
  using rad_pcf::ip_clcmp_st_ice;
  using rad_pcf::ip_clcmp_cnv_water;
  using rad_pcf::ip_clcmp_cnv_ice;
  using rad_pcf::ip_phase_water;
  using rad_pcf::ip_phase_ice;
  using rad_pcf::ip_cloud_type_homogen;
  using rad_pcf::ip_cloud_type_water;
  using rad_pcf::ip_cloud_type_ice;
  using rad_pcf::ip_cloud_type_strat;
  using rad_pcf::ip_cloud_type_conv;
  using rad_pcf::ip_cloud_type_sw;
  using rad_pcf::ip_cloud_type_si;
  using rad_pcf::ip_cloud_type_cw;
  using rad_pcf::ip_cloud_type_ci;
  using rad_pcf::ip_drop_unparametrized;
  using rad_pcf::ip_ice_unparametrized;
  using rad_pcf::ip_scaling;
  using rad_pcf::ip_cairns;
  using rad_pcf::ip_mcica;
  using rad_pcf::ip_tripleclouds_2019;
  using rad_pcf::i_normal;
  using rad_pcf::i_err_fatal;
  using errormessagelength_mod::errormessagelength;
  Fa<int, 1> profile_list = profile_list_a.rebase(1);
  Fa<double, 2> cloud_frac = cloud_frac_a.rebase(1, 1);
  Fa<double, 2> conv_frac = conv_frac_a.rebase(1, 1);
  Fa<double, 2> liq_frac = liq_frac_a.rebase(1, 1);
  Fa<double, 2> ice_frac = ice_frac_a.rebase(1, 1);
  Fa<double, 2> liq_conv_frac = liq_conv_frac_a.rebase(1, 1);
  Fa<double, 2> ice_conv_frac = ice_conv_frac_a.rebase(1, 1);
  Fa<double, 2> liq_mmr = liq_mmr_a.rebase(1, 1);
  Fa<double, 2> ice_mmr = ice_mmr_a.rebase(1, 1);
  Fa<double, 2> liq_conv_mmr = liq_conv_mmr_a.rebase(1, 1);
  Fa<double, 2> ice_conv_mmr = ice_conv_mmr_a.rebase(1, 1);
  Fa<double, 2> liq_rsd = liq_rsd_a.rebase(1, 1);
  Fa<double, 2> ice_rsd = ice_rsd_a.rebase(1, 1);
  Fa<double, 2> liq_conv_rsd = liq_conv_rsd_a.rebase(1, 1);
  Fa<double, 2> ice_conv_rsd = ice_conv_rsd_a.rebase(1, 1);
  Fa<double, 1> cloud_frac_1d = cloud_frac_1d_a.rebase(1);
  Fa<double, 1> conv_frac_1d = conv_frac_1d_a.rebase(1);
  Fa<double, 1> liq_frac_1d = liq_frac_1d_a.rebase(1);
  Fa<double, 1> ice_frac_1d = ice_frac_1d_a.rebase(1);
  Fa<double, 1> liq_conv_frac_1d = liq_conv_frac_1d_a.rebase(1);
  Fa<double, 1> ice_conv_frac_1d = ice_conv_frac_1d_a.rebase(1);
  Fa<double, 1> liq_mmr_1d = liq_mmr_1d_a.rebase(1);
  Fa<double, 1> ice_mmr_1d = ice_mmr_1d_a.rebase(1);
  Fa<double, 1> liq_conv_mmr_1d = liq_conv_mmr_1d_a.rebase(1);
  Fa<double, 1> ice_conv_mmr_1d = ice_conv_mmr_1d_a.rebase(1);
  Fa<double, 1> liq_rsd_1d = liq_rsd_1d_a.rebase(1);
  Fa<double, 1> ice_rsd_1d = ice_rsd_1d_a.rebase(1);
  Fa<double, 1> liq_conv_rsd_1d = liq_conv_rsd_1d_a.rebase(1);
  Fa<double, 1> ice_conv_rsd_1d = ice_conv_rsd_1d_a.rebase(1);
  const std::string routinename = "SET_CLD";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int kk = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list; list.allocate(1, dimen.nd_profile);
  [[maybe_unused]] int i_phase = uninit_value<int>();
  [[maybe_unused]] int i_param_type = uninit_value<int>();
  [[maybe_unused]] int n_cloud_parameter = uninit_value<int>();
  [[maybe_unused]] int i_thin = uninit_value<int>();
  [[maybe_unused]] int i_thick = uninit_value<int>();
  [[maybe_unused]] int layer_offset = uninit_value<int>();
  [[maybe_unused]] int stride_layer = uninit_value<int>();
  [[maybe_unused]] Fal<double, 2> cond_mmr; cond_mmr.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> cond_rsd; cond_rsd.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> frac; frac.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> frac_liq; frac_liq.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> frac_ice; frac_ice.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> frac_thin; frac_thin.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> ratio_thin; ratio_thin.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] lg l_last = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_combine = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_split = 1;  // uninitialised logicals are .true. in the reference build
  static double eps = std::numeric_limits<double>::epsilon();
  static double min_cloud_fraction = 0.001;
  [[maybe_unused]] double frac_c = uninit_value<double>();
  [[maybe_unused]] double frac_m = uninit_value<double>();
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  auto set_cld_field = [&](Fa<double, 2> out_field_a, Fa<double, 2> full_field_a, Fa<double, 1> oned_field_a) -> void {
    Fa<double, 2> out_field = out_field_a.rebase(1, dimen.id_cloud_top);
    Fa<double, 2> full_field = full_field_a.rebase(1, 1);
    Fa<double, 1> oned_field = oned_field_a.rebase(1);
    if ((full_field.p != nullptr)) {
      if (l_last) {
        { const int _e1 = atm.n_layer;
        for (k = dimen.id_cloud_top; k <= _e1; ++k) {
          kk = std::abs((layer_offset - k));
          { const int _e2 = atm.n_profile;
          for (l = 1; l <= _e2; ++l) {
            out_field(l, k) = fmax2(static_cast<double>(full_field(kk, list(l))), 0.0);
          } }
        } }
      } else {
        { const int _e3 = atm.n_layer;
        for (k = dimen.id_cloud_top; k <= _e3; ++k) {
          kk = std::abs((layer_offset - k));
          { const int _e4 = atm.n_profile;
          for (l = 1; l <= _e4; ++l) {
            out_field(l, k) = fmax2(static_cast<double>(full_field(list(l), kk)), 0.0);
          } }
        } }
      }
    } else if ((oned_field.p != nullptr)) {
      if (l_last) {
        { const int _e5 = atm.n_layer;
        for (k = dimen.id_cloud_top; k <= _e5; ++k) {
          kk = std::abs((layer_offset - k));
          { const int _e6 = atm.n_profile;
          for (l = 1; l <= _e6; ++l) {
            ll = ((stride_layer * ((list(l) - 1))) + kk);
            out_field(l, k) = fmax2(static_cast<double>(oned_field(ll)), 0.0);
          } }
        } }
      } else {
        { const int _e7 = atm.n_layer;
        for (k = dimen.id_cloud_top; k <= _e7; ++k) {
          kk = std::abs((layer_offset - k));
          { const int _e8 = atm.n_profile;
          for (l = 1; l <= _e8; ++l) {
            ll = ((atm.n_profile * ((kk - 1))) + list(l));
            out_field(l, k) = fmax2(static_cast<double>(oned_field(ll)), 0.0);
          } }
        } }
      }
    } else {
      cmessage = "The required cloud fields have not been provided.";
      ierr = i_err_fatal;
      throw std::runtime_error("set_cld_field: error exit (ereport): " + ftrim(cmessage));
    }
  };
  auto split_mix_phase = [&](int i_cloud_type_water, int i_cloud_type_ice) -> void {
    [[maybe_unused]] double frac_mix = uninit_value<double>();
    [[maybe_unused]] double liq_mix_mmr = uninit_value<double>();
    [[maybe_unused]] double ice_mix_mmr = uninit_value<double>();
    frac_mix = ((frac_liq(l, k) + frac_ice(l, k)) - frac(l, k));
    if ((((frac_mix > eps) && (frac_liq(l, k) > eps)) && (frac_ice(l, k) > eps))) {
      liq_mix_mmr = 0.0;
      ice_mix_mmr = 0.0;
      { const int _e9 = cld.n_condensed;
      for (i = 1; i <= _e9; ++i) {
        if ((cld.i_cloud_type(i) == i_cloud_type_water)) {
          liq_mix_mmr = (liq_mix_mmr + (cld.condensed_mix_ratio(l, k, i) / frac_liq(l, k)));
        } else if ((cld.i_cloud_type(i) == i_cloud_type_ice)) {
          ice_mix_mmr = (ice_mix_mmr + (cld.condensed_mix_ratio(l, k, i) / frac_ice(l, k)));
        }
      } }
      if (((liq_mix_mmr + ice_mix_mmr) > eps)) {
        frac_liq(l, k) = fmax2((frac_liq(l, k) - ((frac_mix * ice_mix_mmr) / ((liq_mix_mmr + ice_mix_mmr)))), 0.0);
        frac_ice(l, k) = fmax2((frac_ice(l, k) - ((frac_mix * liq_mix_mmr) / ((liq_mix_mmr + ice_mix_mmr)))), 0.0);
      }
    }
  };
  allocate_cld(cld, dimen, spectrum);
  allocate_cld_prsc(cld, dimen, spectrum);
  if ((!control.l_cloud)) {
    return;
  }
  if ((profile_list.p != nullptr)) {
    {
      const auto _l18 = fview(list.sec<1>(RG(1, atm.n_profile, 1)));
      const auto _v17 = fview(profile_list.sec<1>(RG(1, atm.n_profile, 1)));
      for (int _i10 = 1; _i10 <= _l18.ext[0]; ++_i10)
        _l18.at(_i10) = _v17.at(_i10);
    }
  } else {
    { const int _e19 = atm.n_profile;
    for (l = 1; l <= _e19; ++l) {
      list(l) = l;
    } }
  }
  layer_offset = 0;
  if ((l_invert_p != nullptr)) {
    if ((*l_invert_p)) {
      layer_offset = (atm.n_layer + 1);
    }
  }
  if ((l_profile_last_p != nullptr)) {
    l_last = (*l_profile_last_p);
  } else {
    l_last = false;
  }
  if ((n_layer_stride_p != nullptr)) {
    stride_layer = (*n_layer_stride_p);
  } else {
    stride_layer = atm.n_layer;
  }
  if ((control.l_ice && control.l_drop)) {
    { const auto _c20 = control.i_cloud_representation;
    if (_c20 == ip_cloud_homogen || _c20 == ip_cloud_ice_water || _c20 == ip_cloud_combine_homogen || _c20 == ip_cloud_combine_ice_water) {
      cld.n_condensed = 2;
      cld.type_condensed(1) = ip_clcmp_st_water;
      cld.type_condensed(2) = ip_clcmp_st_ice;
    }
    else if (_c20 == ip_cloud_conv_strat || _c20 == ip_cloud_csiw || _c20 == ip_cloud_split_homogen || _c20 == ip_cloud_split_ice_water) {
      cld.n_condensed = 4;
      cld.type_condensed(1) = ip_clcmp_st_water;
      cld.type_condensed(2) = ip_clcmp_st_ice;
      cld.type_condensed(3) = ip_clcmp_cnv_water;
      cld.type_condensed(4) = ip_clcmp_cnv_ice;
    }
    }
  } else if ((control.l_ice && (!control.l_drop))) {
    { const auto _c21 = control.i_cloud_representation;
    if (_c21 == ip_cloud_homogen || _c21 == ip_cloud_ice_water || _c21 == ip_cloud_combine_homogen || _c21 == ip_cloud_combine_ice_water) {
      cld.n_condensed = 1;
      cld.type_condensed(1) = ip_clcmp_st_ice;
    }
    else if (_c21 == ip_cloud_conv_strat || _c21 == ip_cloud_csiw || _c21 == ip_cloud_split_homogen || _c21 == ip_cloud_split_ice_water) {
      cld.n_condensed = 2;
      cld.type_condensed(1) = ip_clcmp_st_ice;
      cld.type_condensed(2) = ip_clcmp_cnv_ice;
    }
    }
  } else if (((!control.l_ice) && control.l_drop)) {
    { const auto _c22 = control.i_cloud_representation;
    if (_c22 == ip_cloud_homogen || _c22 == ip_cloud_ice_water || _c22 == ip_cloud_combine_homogen || _c22 == ip_cloud_combine_ice_water) {
      cld.n_condensed = 1;
      cld.type_condensed(1) = ip_clcmp_st_water;
    }
    else if (_c22 == ip_cloud_conv_strat || _c22 == ip_cloud_csiw || _c22 == ip_cloud_split_homogen || _c22 == ip_cloud_split_ice_water) {
      cld.n_condensed = 2;
      cld.type_condensed(1) = ip_clcmp_st_water;
      cld.type_condensed(2) = ip_clcmp_cnv_water;
    }
    }
  } else {
    cmessage = "Cloud on, but no condensed components included.";
    ierr = i_err_fatal;
    throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
  }
  { const auto _c23 = control.i_cloud_representation;
  if (_c23 == ip_cloud_combine_homogen || _c23 == ip_cloud_combine_ice_water) {
    l_combine = true;
    l_split = false;
  }
  else if (_c23 == ip_cloud_split_homogen || _c23 == ip_cloud_split_ice_water) {
    l_combine = true;
    l_split = true;
  }
  else {
    l_combine = false;
    l_split = false;
  }
  }
  {
    const auto _l31 = fview(cld.c_cloud);
    for (int _i25 = 1; _i25 <= _l31.ext[1]; ++_i25)
      for (int _i24 = 1; _i24 <= _l31.ext[0]; ++_i24)
        _l31.at(_i24, _i25) = 0.0;
  }
  {
    const auto _l39 = fview(cld.c_ratio);
    for (int _i33 = 1; _i33 <= _l39.ext[1]; ++_i33)
      for (int _i32 = 1; _i32 <= _l39.ext[0]; ++_i32)
        _l39.at(_i32, _i33) = 0.0;
  }
  { const int _e40 = cld.n_condensed;
  for (i = 1; i <= _e40; ++i) {
    { const auto _c41 = cld.type_condensed(i);
    if (_c41 == ip_clcmp_st_water) {
      i_phase = ip_phase_water;
      i_param_type = control.i_st_water;
    }
    else if (_c41 == ip_clcmp_st_ice) {
      i_phase = ip_phase_ice;
      i_param_type = control.i_st_ice;
    }
    else if (_c41 == ip_clcmp_cnv_water) {
      i_phase = ip_phase_water;
      i_param_type = control.i_cnv_water;
    }
    else if (_c41 == ip_clcmp_cnv_ice) {
      i_phase = ip_phase_ice;
      i_param_type = control.i_cnv_ice;
    }
    }
    { const auto _c42 = i_phase;
    if (_c42 == ip_phase_water) {
      if ((i_param_type <= 0)) {
        cld.i_condensed_param(i) = ip_drop_unparametrized;
        cmessage = "Prescribed liquid cloud not yet implemented.";
        ierr = i_err_fatal;
        throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
      } else if ((i_param_type > spectrum.dim.nd_drop_type)) {
        cmessage = "Liquid cloud type outside allowed range.";
        ierr = i_err_fatal;
        throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
      } else if (spectrum.drop.l_drop_type(i_param_type)) {
        cld.i_condensed_param(i) = spectrum.drop.i_drop_parm(i_param_type);
        cld.condensed_n_phf(i) = spectrum.drop.n_phf(i_param_type);
        n_cloud_parameter = set_n_cloud_parameter(cld.i_condensed_param(i), cld.type_condensed(i), cld.condensed_n_phf(i));
        { const int _e43 = spectrum.basic.n_band;
        for (j = 1; j <= _e43; ++j) {
          { const int _e44 = n_cloud_parameter;
          for (k = 1; k <= _e44; ++k) {
            cld.condensed_param_list(k, i, j) = spectrum.drop.parm_list(k, j, i_param_type);
          } }
        } }
        { const auto _c45 = cld.type_condensed(i);
        if (_c45 == ip_clcmp_st_water) {
          if (((liq_mmr.p != nullptr) || (liq_mmr_1d.p != nullptr))) {
            set_cld_field(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)), liq_mmr, liq_mmr_1d);
            if ((l_combine && (((liq_conv_mmr.p != nullptr) || (liq_conv_mmr_1d.p != nullptr))))) {
              set_cld_field(cond_mmr, liq_conv_mmr, liq_conv_mmr_1d);
              {
                const auto _l55 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
                const auto _v53 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
                const auto _v54 = fview(cond_mmr);
                for (int _i47 = 1; _i47 <= _l55.ext[1]; ++_i47)
                  for (int _i46 = 1; _i46 <= _l55.ext[0]; ++_i46)
                    _l55.at(_i46, _i47) = (_v53.at(_i46, _i47) + _v54.at(_i46, _i47));
              }
              {
                const auto _l65 = fview(cld.c_ratio);
                const auto _v63 = fview(cld.c_ratio);
                const auto _v64 = fview(cond_mmr);
                for (int _i57 = 1; _i57 <= _l65.ext[1]; ++_i57)
                  for (int _i56 = 1; _i56 <= _l65.ext[0]; ++_i56)
                    _l65.at(_i56, _i57) = (_v63.at(_i56, _i57) + _v64.at(_i56, _i57));
              }
            }
          } else {
            cmessage = "Liquid MMR not provided.";
            ierr = i_err_fatal;
            throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
          }
          if (((liq_rsd.p != nullptr) || (liq_rsd_1d.p != nullptr))) {
            set_cld_field(cond_rsd, liq_rsd, liq_rsd_1d);
          } else if ((cloud_horizontal_rsd_p != nullptr)) {
            {
              const auto _l73 = fview(cond_rsd);
              for (int _i67 = 1; _i67 <= _l73.ext[1]; ++_i67)
                for (int _i66 = 1; _i66 <= _l73.ext[0]; ++_i66)
                  _l73.at(_i66, _i67) = static_cast<double>((*cloud_horizontal_rsd_p));
            }
          } else {
            {
              const auto _l81 = fview(cond_rsd);
              for (int _i75 = 1; _i75 <= _l81.ext[1]; ++_i75)
                for (int _i74 = 1; _i74 <= _l81.ext[0]; ++_i74)
                  _l81.at(_i74, _i75) = 0.0;
            }
          }
        }
        else if (_c45 == ip_clcmp_cnv_water) {
          if (((liq_conv_mmr.p != nullptr) || (liq_conv_mmr_1d.p != nullptr))) {
            set_cld_field(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)), liq_conv_mmr, liq_conv_mmr_1d);
          } else if (l_split) {
            {
              const auto _l89 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
              for (int _i83 = 1; _i83 <= _l89.ext[1]; ++_i83)
                for (int _i82 = 1; _i82 <= _l89.ext[0]; ++_i82)
                  _l89.at(_i82, _i83) = 0.0;
            }
          } else {
            cmessage = "Convective liquid MMR not provided.";
            ierr = i_err_fatal;
            throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
          }
          if ((l_combine && (((liq_mmr.p != nullptr) || (liq_mmr_1d.p != nullptr))))) {
            set_cld_field(cond_mmr, liq_mmr, liq_mmr_1d);
            {
              const auto _l99 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
              const auto _v97 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
              const auto _v98 = fview(cond_mmr);
              for (int _i91 = 1; _i91 <= _l99.ext[1]; ++_i91)
                for (int _i90 = 1; _i90 <= _l99.ext[0]; ++_i90)
                  _l99.at(_i90, _i91) = (_v97.at(_i90, _i91) + _v98.at(_i90, _i91));
            }
          }
          if (((liq_conv_rsd.p != nullptr) || (liq_conv_rsd_1d.p != nullptr))) {
            set_cld_field(cond_rsd, liq_conv_rsd, liq_conv_rsd_1d);
          } else if ((cloud_horizontal_rsd_p != nullptr)) {
            {
              const auto _l107 = fview(cond_rsd);
              for (int _i101 = 1; _i101 <= _l107.ext[1]; ++_i101)
                for (int _i100 = 1; _i100 <= _l107.ext[0]; ++_i100)
                  _l107.at(_i100, _i101) = static_cast<double>((*cloud_horizontal_rsd_p));
            }
          } else {
            {
              const auto _l115 = fview(cond_rsd);
              for (int _i109 = 1; _i109 <= _l115.ext[1]; ++_i109)
                for (int _i108 = 1; _i108 <= _l115.ext[0]; ++_i108)
                  _l115.at(_i108, _i109) = 0.0;
            }
          }
        }
        }
      } else {
        cmessage = "Liquid cloud type not in spectral file.";
        ierr = i_err_fatal;
        throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
      }
    }
    else if (_c42 == ip_phase_ice) {
      if ((i_param_type <= 0)) {
        cld.i_condensed_param(i) = ip_ice_unparametrized;
        cmessage = "Prescribed ice cloud not yet implemented.";
        ierr = i_err_fatal;
        throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
      } else if ((i_param_type > spectrum.dim.nd_ice_type)) {
        cmessage = "Ice cloud type outside allowed range.";
        ierr = i_err_fatal;
        throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
      } else if (spectrum.ice.l_ice_type(i_param_type)) {
        cld.i_condensed_param(i) = spectrum.ice.i_ice_parm(i_param_type);
        cld.condensed_n_phf(i) = spectrum.ice.n_phf(i_param_type);
        n_cloud_parameter = set_n_cloud_parameter(cld.i_condensed_param(i), cld.type_condensed(i), cld.condensed_n_phf(i));
        { const int _e116 = spectrum.basic.n_band;
        for (j = 1; j <= _e116; ++j) {
          { const int _e117 = n_cloud_parameter;
          for (k = 1; k <= _e117; ++k) {
            cld.condensed_param_list(k, i, j) = spectrum.ice.parm_list(k, j, i_param_type);
          } }
        } }
        { const auto _c118 = cld.type_condensed(i);
        if (_c118 == ip_clcmp_st_ice) {
          if (((ice_mmr.p != nullptr) || (ice_mmr_1d.p != nullptr))) {
            set_cld_field(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)), ice_mmr, ice_mmr_1d);
            if ((l_combine && (((ice_conv_mmr.p != nullptr) || (ice_conv_mmr_1d.p != nullptr))))) {
              set_cld_field(cond_mmr, ice_conv_mmr, ice_conv_mmr_1d);
              {
                const auto _l128 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
                const auto _v126 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
                const auto _v127 = fview(cond_mmr);
                for (int _i120 = 1; _i120 <= _l128.ext[1]; ++_i120)
                  for (int _i119 = 1; _i119 <= _l128.ext[0]; ++_i119)
                    _l128.at(_i119, _i120) = (_v126.at(_i119, _i120) + _v127.at(_i119, _i120));
              }
              {
                const auto _l138 = fview(cld.c_ratio);
                const auto _v136 = fview(cld.c_ratio);
                const auto _v137 = fview(cond_mmr);
                for (int _i130 = 1; _i130 <= _l138.ext[1]; ++_i130)
                  for (int _i129 = 1; _i129 <= _l138.ext[0]; ++_i129)
                    _l138.at(_i129, _i130) = (_v136.at(_i129, _i130) + _v137.at(_i129, _i130));
              }
            }
          } else {
            cmessage = "Ice MMR not provided.";
            ierr = i_err_fatal;
            throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
          }
          if (((ice_rsd.p != nullptr) || (ice_rsd_1d.p != nullptr))) {
            set_cld_field(cond_rsd, ice_rsd, ice_rsd_1d);
          } else if ((cloud_horizontal_rsd_p != nullptr)) {
            {
              const auto _l146 = fview(cond_rsd);
              for (int _i140 = 1; _i140 <= _l146.ext[1]; ++_i140)
                for (int _i139 = 1; _i139 <= _l146.ext[0]; ++_i139)
                  _l146.at(_i139, _i140) = static_cast<double>((*cloud_horizontal_rsd_p));
            }
          } else {
            {
              const auto _l154 = fview(cond_rsd);
              for (int _i148 = 1; _i148 <= _l154.ext[1]; ++_i148)
                for (int _i147 = 1; _i147 <= _l154.ext[0]; ++_i147)
                  _l154.at(_i147, _i148) = 0.0;
            }
          }
        }
        else if (_c118 == ip_clcmp_cnv_ice) {
          if (((ice_conv_mmr.p != nullptr) || (ice_conv_mmr_1d.p != nullptr))) {
            set_cld_field(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)), ice_conv_mmr, ice_conv_mmr_1d);
          } else if (l_split) {
            {
              const auto _l162 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
              for (int _i156 = 1; _i156 <= _l162.ext[1]; ++_i156)
                for (int _i155 = 1; _i155 <= _l162.ext[0]; ++_i155)
                  _l162.at(_i155, _i156) = 0.0;
            }
          } else {
            cmessage = "Convective ice MMR not provided.";
            ierr = i_err_fatal;
            throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
          }
          if ((l_combine && (((ice_mmr.p != nullptr) || (ice_mmr_1d.p != nullptr))))) {
            set_cld_field(cond_mmr, ice_mmr, ice_mmr_1d);
            {
              const auto _l172 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
              const auto _v170 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
              const auto _v171 = fview(cond_mmr);
              for (int _i164 = 1; _i164 <= _l172.ext[1]; ++_i164)
                for (int _i163 = 1; _i163 <= _l172.ext[0]; ++_i163)
                  _l172.at(_i163, _i164) = (_v170.at(_i163, _i164) + _v171.at(_i163, _i164));
            }
          }
          if (((ice_conv_rsd.p != nullptr) || (ice_conv_rsd_1d.p != nullptr))) {
            set_cld_field(cond_rsd, ice_conv_rsd, ice_conv_rsd_1d);
          } else if ((cloud_horizontal_rsd_p != nullptr)) {
            {
              const auto _l180 = fview(cond_rsd);
              for (int _i174 = 1; _i174 <= _l180.ext[1]; ++_i174)
                for (int _i173 = 1; _i173 <= _l180.ext[0]; ++_i173)
                  _l180.at(_i173, _i174) = static_cast<double>((*cloud_horizontal_rsd_p));
            }
          } else {
            {
              const auto _l188 = fview(cond_rsd);
              for (int _i182 = 1; _i182 <= _l188.ext[1]; ++_i182)
                for (int _i181 = 1; _i181 <= _l188.ext[0]; ++_i181)
                  _l188.at(_i181, _i182) = 0.0;
            }
          }
        }
        }
      } else {
        cmessage = "Ice cloud type not in spectral file.";
        ierr = i_err_fatal;
        throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
      }
    }
    }
    { const auto _c189 = control.i_inhom;
    if (_c189 == ip_scaling) {
      {
        const auto _l199 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
        const auto _v197 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
        const auto _v198 = fview(cond_rsd);
        for (int _i191 = 1; _i191 <= _l199.ext[1]; ++_i191)
          for (int _i190 = 1; _i190 <= _l199.ext[0]; ++_i190)
            _l199.at(_i190, _i191) = (_v197.at(_i190, _i191) / ((1.0 + fipow(_v198.at(_i190, _i191), 2))));
      }
    }
    else if (_c189 == ip_cairns) {
      {
        const auto _l208 = fview(cld.condensed_rel_var_dens.sec<2>(RG(cld.condensed_rel_var_dens.lbound(1), cld.condensed_rel_var_dens.ubound(1), 1), RG(cld.condensed_rel_var_dens.lbound(2), cld.condensed_rel_var_dens.ubound(2), 1), IX(i)));
        const auto _v207 = fview(cond_rsd);
        for (int _i201 = 1; _i201 <= _l208.ext[1]; ++_i201)
          for (int _i200 = 1; _i200 <= _l208.ext[0]; ++_i200)
            _l208.at(_i200, _i201) = fipow(_v207.at(_i200, _i201), 2);
      }
    }
    else if (_c189 == ip_mcica || _c189 == ip_tripleclouds_2019) {
      {
        const auto _l217 = fview(cld.condensed_rel_var_dens.sec<2>(RG(cld.condensed_rel_var_dens.lbound(1), cld.condensed_rel_var_dens.ubound(1), 1), RG(cld.condensed_rel_var_dens.lbound(2), cld.condensed_rel_var_dens.ubound(2), 1), IX(i)));
        const auto _v216 = fview(cond_rsd);
        for (int _i210 = 1; _i210 <= _l217.ext[1]; ++_i210)
          for (int _i209 = 1; _i209 <= _l217.ext[0]; ++_i209)
            _l217.at(_i209, _i210) = _v216.at(_i209, _i210);
      }
    }
    }
  } }
  if ((cloud_vertical_decorr_p != nullptr)) {
    cld.dp_corr_strat = static_cast<double>((*cloud_vertical_decorr_p));
  } else {
    cld.dp_corr_strat = 0.0;
  }
  if ((conv_vertical_decorr_p != nullptr)) {
    cld.dp_corr_conv = static_cast<double>((*conv_vertical_decorr_p));
  } else {
    cld.dp_corr_conv = 0.0;
  }
  { const auto _c218 = control.i_cloud_representation;
  if (_c218 == ip_cloud_homogen || _c218 == ip_cloud_combine_homogen) {
    cld.n_cloud_type = 1;
    { const int _e219 = cld.n_condensed;
    for (i = 1; i <= _e219; ++i) {
      cld.i_cloud_type(i) = ip_cloud_type_homogen;
    } }
    if (((cloud_frac.p != nullptr) || (cloud_frac_1d.p != nullptr))) {
      set_cld_field(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_homogen)), cloud_frac, cloud_frac_1d);
    } else {
      cmessage = "Cloud fraction not provided.";
      ierr = i_err_fatal;
      throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
    }
    if ((l_combine && (((conv_frac.p != nullptr) || (conv_frac_1d.p != nullptr))))) {
      set_cld_field(cld.c_cloud, conv_frac, conv_frac_1d);
      {
        const auto _l229 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_homogen)));
        const auto _v227 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_homogen)));
        const auto _v228 = fview(cld.c_cloud);
        for (int _i221 = 1; _i221 <= _l229.ext[1]; ++_i221)
          for (int _i220 = 1; _i220 <= _l229.ext[0]; ++_i220)
            _l229.at(_i220, _i221) = (_v227.at(_i220, _i221) + _v228.at(_i220, _i221));
      }
    }
  }
  else if (_c218 == ip_cloud_ice_water || _c218 == ip_cloud_combine_ice_water) {
    cld.n_cloud_type = 2;
    { const int _e230 = cld.n_condensed;
    for (i = 1; i <= _e230; ++i) {
      { const auto _c231 = cld.type_condensed(i);
      if (_c231 == ip_clcmp_st_water) {
        cld.i_cloud_type(i) = ip_cloud_type_water;
      }
      else if (_c231 == ip_clcmp_st_ice) {
        cld.i_cloud_type(i) = ip_cloud_type_ice;
      }
      }
    } }
    if ((((((liq_frac.p != nullptr) || (liq_frac_1d.p != nullptr))) && (((ice_frac.p != nullptr) || (ice_frac_1d.p != nullptr)))) && (((cloud_frac.p != nullptr) || (cloud_frac_1d.p != nullptr))))) {
      set_cld_field(frac_liq, liq_frac, liq_frac_1d);
      set_cld_field(frac_ice, ice_frac, ice_frac_1d);
      set_cld_field(frac, cloud_frac, cloud_frac_1d);
      { const int _e232 = atm.n_layer;
      for (k = dimen.id_cloud_top; k <= _e232; ++k) {
        { const int _e233 = atm.n_profile;
        for (l = 1; l <= _e233; ++l) {
          if (((frac_liq(l, k) + frac_ice(l, k)) > eps)) {
            split_mix_phase(ip_cloud_type_water, ip_cloud_type_ice);
            cld.frac_cloud(l, k, ip_cloud_type_water) = ((frac(l, k) * frac_liq(l, k)) / ((frac_liq(l, k) + frac_ice(l, k))));
            cld.frac_cloud(l, k, ip_cloud_type_ice) = ((frac(l, k) * frac_ice(l, k)) / ((frac_liq(l, k) + frac_ice(l, k))));
          } else {
            cld.frac_cloud(l, k, ip_cloud_type_water) = 0.0;
            cld.frac_cloud(l, k, ip_cloud_type_ice) = 0.0;
          }
        } }
      } }
    } else if (((((liq_frac.p != nullptr) || (liq_frac_1d.p != nullptr))) && (((ice_frac.p != nullptr) || (ice_frac_1d.p != nullptr))))) {
      set_cld_field(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_water)), liq_frac, liq_frac_1d);
      set_cld_field(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_ice)), ice_frac, ice_frac_1d);
    } else {
      cmessage = "Liquid and ice cloud fractions not provided.";
      ierr = i_err_fatal;
      throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
    }
    if (((l_combine && (((liq_conv_frac.p != nullptr) || (liq_conv_frac_1d.p != nullptr)))) && (((ice_conv_frac.p != nullptr) || (ice_conv_frac_1d.p != nullptr))))) {
      set_cld_field(frac_liq, liq_conv_frac, liq_conv_frac_1d);
      set_cld_field(frac_ice, ice_conv_frac, ice_conv_frac_1d);
      if (((conv_frac.p != nullptr) || (conv_frac_1d.p != nullptr))) {
        set_cld_field(frac, conv_frac, conv_frac_1d);
        { const int _e234 = atm.n_layer;
        for (k = dimen.id_cloud_top; k <= _e234; ++k) {
          { const int _e235 = atm.n_profile;
          for (l = 1; l <= _e235; ++l) {
            if (((frac_liq(l, k) + frac_ice(l, k)) > eps)) {
              split_mix_phase(ip_cloud_type_water, ip_cloud_type_ice);
              frac_liq(l, k) = ((frac(l, k) * frac_liq(l, k)) / ((frac_liq(l, k) + frac_ice(l, k))));
              frac_ice(l, k) = ((frac(l, k) * frac_ice(l, k)) / ((frac_liq(l, k) + frac_ice(l, k))));
            }
          } }
        } }
      }
      {
        const auto _l245 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_water)));
        const auto _v243 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_water)));
        const auto _v244 = fview(frac_liq);
        for (int _i237 = 1; _i237 <= _l245.ext[1]; ++_i237)
          for (int _i236 = 1; _i236 <= _l245.ext[0]; ++_i236)
            _l245.at(_i236, _i237) = (_v243.at(_i236, _i237) + _v244.at(_i236, _i237));
      }
      {
        const auto _l255 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_ice)));
        const auto _v253 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_ice)));
        const auto _v254 = fview(frac_ice);
        for (int _i247 = 1; _i247 <= _l255.ext[1]; ++_i247)
          for (int _i246 = 1; _i246 <= _l255.ext[0]; ++_i246)
            _l255.at(_i246, _i247) = (_v253.at(_i246, _i247) + _v254.at(_i246, _i247));
      }
      {
        const auto _l265 = fview(cld.c_cloud);
        const auto _v263 = fview(frac_liq);
        const auto _v264 = fview(frac_ice);
        for (int _i257 = 1; _i257 <= _l265.ext[1]; ++_i257)
          for (int _i256 = 1; _i256 <= _l265.ext[0]; ++_i256)
            _l265.at(_i256, _i257) = (_v263.at(_i256, _i257) + _v264.at(_i256, _i257));
      }
    }
  }
  else if (_c218 == ip_cloud_conv_strat || _c218 == ip_cloud_split_homogen) {
    cld.n_cloud_type = 2;
    { const int _e266 = cld.n_condensed;
    for (i = 1; i <= _e266; ++i) {
      { const auto _c267 = cld.type_condensed(i);
      if (_c267 == ip_clcmp_st_water) {
        cld.i_cloud_type(i) = ip_cloud_type_strat;
      }
      else if (_c267 == ip_clcmp_st_ice) {
        cld.i_cloud_type(i) = ip_cloud_type_strat;
      }
      else if (_c267 == ip_clcmp_cnv_water) {
        cld.i_cloud_type(i) = ip_cloud_type_conv;
      }
      else if (_c267 == ip_clcmp_cnv_ice) {
        cld.i_cloud_type(i) = ip_cloud_type_conv;
      }
      }
    } }
    if (((((cloud_frac.p != nullptr) || (cloud_frac_1d.p != nullptr))) && (((conv_frac.p != nullptr) || (conv_frac_1d.p != nullptr))))) {
      set_cld_field(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_strat)), cloud_frac, cloud_frac_1d);
      set_cld_field(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_conv)), conv_frac, conv_frac_1d);
    } else if ((l_split && (((cloud_frac.p != nullptr) || (cloud_frac_1d.p != nullptr))))) {
      set_cld_field(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_strat)), cloud_frac, cloud_frac_1d);
      {
        const auto _l275 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_conv)));
        for (int _i269 = 1; _i269 <= _l275.ext[1]; ++_i269)
          for (int _i268 = 1; _i268 <= _l275.ext[0]; ++_i268)
            _l275.at(_i268, _i269) = 0.0;
      }
    } else {
      cmessage = "Cloud fractions not provided.";
      ierr = i_err_fatal;
      throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
    }
    if (l_split) {
      {
        const auto _l285 = fview(frac);
        const auto _v283 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_strat)));
        const auto _v284 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_conv)));
        for (int _i277 = 1; _i277 <= _l285.ext[1]; ++_i277)
          for (int _i276 = 1; _i276 <= _l285.ext[0]; ++_i276)
            _l285.at(_i276, _i277) = (_v283.at(_i276, _i277) + _v284.at(_i276, _i277));
      }
      { const auto _c286 = control.i_inhom;
      if (_c286 == ip_tripleclouds_2019) {
        {
          const auto _l294 = fview(cond_rsd);
          for (int _i288 = 1; _i288 <= _l294.ext[1]; ++_i288)
            for (int _i287 = 1; _i287 <= _l294.ext[0]; ++_i287)
              _l294.at(_i287, _i288) = 0.0;
        }
        {
          const auto _l302 = fview(cond_mmr);
          for (int _i296 = 1; _i296 <= _l302.ext[1]; ++_i296)
            for (int _i295 = 1; _i295 <= _l302.ext[0]; ++_i295)
              _l302.at(_i295, _i296) = 0.0;
        }
        { const int _e303 = cld.n_condensed;
        for (i = 1; i <= _e303; ++i) {
          if ((cld.i_cloud_type(i) == ip_cloud_type_strat)) {
            {
              const auto _l314 = fview(cond_rsd);
              const auto _v311 = fview(cond_rsd);
              const auto _v312 = fview(cld.condensed_rel_var_dens.sec<2>(RG(cld.condensed_rel_var_dens.lbound(1), cld.condensed_rel_var_dens.ubound(1), 1), RG(cld.condensed_rel_var_dens.lbound(2), cld.condensed_rel_var_dens.ubound(2), 1), IX(i)));
              const auto _v313 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
              for (int _i305 = 1; _i305 <= _l314.ext[1]; ++_i305)
                for (int _i304 = 1; _i304 <= _l314.ext[0]; ++_i304)
                  _l314.at(_i304, _i305) = (_v311.at(_i304, _i305) + (_v312.at(_i304, _i305) * _v313.at(_i304, _i305)));
            }
            {
              const auto _l324 = fview(cond_mmr);
              const auto _v322 = fview(cond_mmr);
              const auto _v323 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
              for (int _i316 = 1; _i316 <= _l324.ext[1]; ++_i316)
                for (int _i315 = 1; _i315 <= _l324.ext[0]; ++_i315)
                  _l324.at(_i315, _i316) = (_v322.at(_i315, _i316) + _v323.at(_i315, _i316));
            }
          }
        } }
        {
          const auto _l334 = fview(cond_rsd);
          const auto _v332 = fview(cond_rsd);
          const auto _v333 = fview(cond_mmr);
          for (int _i326 = 1; _i326 <= _l334.ext[1]; ++_i326)
            for (int _i325 = 1; _i325 <= _l334.ext[0]; ++_i325)
              _l334.at(_i325, _i326) = (_v332.at(_i325, _i326) / fmax2(_v333.at(_i325, _i326), std::numeric_limits<double>::epsilon()));
        }
        frac_m = (0.4 / 2.25);
        frac_c = (0.525 / 2.25);
        {
          const auto _l343 = fview(frac_thin);
          const auto _v342 = fview(cond_rsd);
          for (int _i336 = 1; _i336 <= _l343.ext[1]; ++_i336)
            for (int _i335 = 1; _i335 <= _l343.ext[0]; ++_i335)
              _l343.at(_i335, _i336) = fmax2(0.5, fmin2(0.9, ((_v342.at(_i335, _i336) * frac_m) + frac_c)));
        }
        {
          const auto _l353 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_strat)));
          const auto _v351 = fview(frac);
          const auto _v352 = fview(frac_thin);
          for (int _i345 = 1; _i345 <= _l353.ext[1]; ++_i345)
            for (int _i344 = 1; _i344 <= _l353.ext[0]; ++_i344)
              _l353.at(_i344, _i345) = (_v351.at(_i344, _i345) * _v352.at(_i344, _i345));
        }
        {
          const auto _l363 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_conv)));
          const auto _v361 = fview(frac);
          const auto _v362 = fview(frac_thin);
          for (int _i355 = 1; _i355 <= _l363.ext[1]; ++_i355)
            for (int _i354 = 1; _i354 <= _l363.ext[0]; ++_i354)
              _l363.at(_i354, _i355) = (_v361.at(_i354, _i355) * ((1.0 - _v362.at(_i354, _i355))));
        }
        {
          const auto _l374 = fview(ratio_thin);
          const auto _v371 = fview(cond_rsd);
          const auto _v372 = fview(cond_rsd);
          const auto _v373 = fview(cond_rsd);
          for (int _i365 = 1; _i365 <= _l374.ext[1]; ++_i365)
            for (int _i364 = 1; _i364 <= _l374.ext[0]; ++_i364)
              _l374.at(_i364, _i365) = (0.025 + (0.975 * std::exp((((-_v371.at(_i364, _i365)) - (fipow(_v372.at(_i364, _i365), 2) / 2.0)) - (fipow(_v373.at(_i364, _i365), 3) / 4.0)))));
        }
        { const int _e375 = cld.n_condensed;
        for (i = 1; i <= _e375; ++i) {
          { const auto _c376 = cld.i_cloud_type(i);
          if (_c376 == ip_cloud_type_strat) {
            {
              const auto _l387 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
              const auto _v384 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
              const auto _v385 = fview(ratio_thin);
              const auto _v386 = fview(frac_thin);
              for (int _i378 = 1; _i378 <= _l387.ext[1]; ++_i378)
                for (int _i377 = 1; _i377 <= _l387.ext[0]; ++_i377)
                  _l387.at(_i377, _i378) = ((_v384.at(_i377, _i378) * _v385.at(_i377, _i378)) * _v386.at(_i377, _i378));
            }
          }
          else if (_c376 == ip_cloud_type_conv) {
            {
              const auto _l398 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
              const auto _v395 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
              const auto _v396 = fview(ratio_thin);
              const auto _v397 = fview(frac_thin);
              for (int _i389 = 1; _i389 <= _l398.ext[1]; ++_i389)
                for (int _i388 = 1; _i388 <= _l398.ext[0]; ++_i388)
                  _l398.at(_i388, _i389) = (_v395.at(_i388, _i389) * ((1.0 - (_v396.at(_i388, _i389) * _v397.at(_i388, _i389)))));
            }
          }
          }
        } }
      }
      else {
        {
          const auto _l407 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_strat)));
          const auto _v406 = fview(frac);
          for (int _i400 = 1; _i400 <= _l407.ext[1]; ++_i400)
            for (int _i399 = 1; _i399 <= _l407.ext[0]; ++_i399)
              _l407.at(_i399, _i400) = (0.5 * _v406.at(_i399, _i400));
        }
        {
          const auto _l416 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_conv)));
          const auto _v415 = fview(frac);
          for (int _i409 = 1; _i409 <= _l416.ext[1]; ++_i409)
            for (int _i408 = 1; _i408 <= _l416.ext[0]; ++_i408)
              _l416.at(_i408, _i409) = (0.5 * _v415.at(_i408, _i409));
        }
        {
          const auto _l425 = fview(cld.condensed_mix_ratio.sec<3>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), RG(1, cld.n_condensed, 1)));
          const auto _v424 = fview(cld.condensed_mix_ratio.sec<3>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), RG(1, cld.n_condensed, 1)));
          for (int _i419 = 1; _i419 <= _l425.ext[2]; ++_i419)
            for (int _i418 = 1; _i418 <= _l425.ext[1]; ++_i418)
              for (int _i417 = 1; _i417 <= _l425.ext[0]; ++_i417)
                _l425.at(_i417, _i418, _i419) = (0.5 * _v424.at(_i417, _i418, _i419));
        }
      }
      }
    }
  }
  else if (_c218 == ip_cloud_csiw || _c218 == ip_cloud_split_ice_water) {
    cld.n_cloud_type = 4;
    { const int _e426 = cld.n_condensed;
    for (i = 1; i <= _e426; ++i) {
      { const auto _c427 = cld.type_condensed(i);
      if (_c427 == ip_clcmp_st_water) {
        cld.i_cloud_type(i) = ip_cloud_type_sw;
      }
      else if (_c427 == ip_clcmp_st_ice) {
        cld.i_cloud_type(i) = ip_cloud_type_si;
      }
      else if (_c427 == ip_clcmp_cnv_water) {
        cld.i_cloud_type(i) = ip_cloud_type_cw;
      }
      else if (_c427 == ip_clcmp_cnv_ice) {
        cld.i_cloud_type(i) = ip_cloud_type_ci;
      }
      }
    } }
    if ((((((liq_frac.p != nullptr) || (liq_frac_1d.p != nullptr))) && (((ice_frac.p != nullptr) || (ice_frac_1d.p != nullptr)))) && (((cloud_frac.p != nullptr) || (cloud_frac_1d.p != nullptr))))) {
      set_cld_field(frac_liq, liq_frac, liq_frac_1d);
      set_cld_field(frac_ice, ice_frac, ice_frac_1d);
      set_cld_field(frac, cloud_frac, cloud_frac_1d);
      { const int _e428 = atm.n_layer;
      for (k = dimen.id_cloud_top; k <= _e428; ++k) {
        { const int _e429 = atm.n_profile;
        for (l = 1; l <= _e429; ++l) {
          if (((frac_liq(l, k) + frac_ice(l, k)) > eps)) {
            split_mix_phase(ip_cloud_type_sw, ip_cloud_type_si);
            cld.frac_cloud(l, k, ip_cloud_type_sw) = ((frac(l, k) * frac_liq(l, k)) / ((frac_liq(l, k) + frac_ice(l, k))));
            cld.frac_cloud(l, k, ip_cloud_type_si) = ((frac(l, k) * frac_ice(l, k)) / ((frac_liq(l, k) + frac_ice(l, k))));
          } else {
            cld.frac_cloud(l, k, ip_cloud_type_sw) = 0.0;
            cld.frac_cloud(l, k, ip_cloud_type_si) = 0.0;
          }
        } }
      } }
    } else if (((((liq_frac.p != nullptr) || (liq_frac_1d.p != nullptr))) && (((ice_frac.p != nullptr) || (ice_frac_1d.p != nullptr))))) {
      set_cld_field(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_sw)), liq_frac, liq_frac_1d);
      set_cld_field(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_si)), ice_frac, ice_frac_1d);
    } else {
      cmessage = "Liquid and ice cloud fractions not provided.";
      ierr = i_err_fatal;
      throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
    }
    if ((((((liq_conv_frac.p != nullptr) || (liq_conv_frac_1d.p != nullptr))) && (((ice_conv_frac.p != nullptr) || (ice_conv_frac_1d.p != nullptr)))) && (((conv_frac.p != nullptr) || (conv_frac_1d.p != nullptr))))) {
      set_cld_field(frac_liq, liq_conv_frac, liq_conv_frac_1d);
      set_cld_field(frac_ice, ice_conv_frac, ice_conv_frac_1d);
      set_cld_field(frac, conv_frac, conv_frac_1d);
      { const int _e430 = atm.n_layer;
      for (k = dimen.id_cloud_top; k <= _e430; ++k) {
        { const int _e431 = atm.n_profile;
        for (l = 1; l <= _e431; ++l) {
          if (((frac_liq(l, k) + frac_ice(l, k)) > eps)) {
            split_mix_phase(ip_cloud_type_cw, ip_cloud_type_ci);
            cld.frac_cloud(l, k, ip_cloud_type_cw) = ((frac(l, k) * frac_liq(l, k)) / ((frac_liq(l, k) + frac_ice(l, k))));
            cld.frac_cloud(l, k, ip_cloud_type_ci) = ((frac(l, k) * frac_ice(l, k)) / ((frac_liq(l, k) + frac_ice(l, k))));
          } else {
            cld.frac_cloud(l, k, ip_cloud_type_cw) = 0.0;
            cld.frac_cloud(l, k, ip_cloud_type_ci) = 0.0;
          }
        } }
      } }
    } else if (((((liq_conv_frac.p != nullptr) || (liq_conv_frac_1d.p != nullptr))) && (((ice_conv_frac.p != nullptr) || (ice_conv_frac_1d.p != nullptr))))) {
      set_cld_field(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_cw)), liq_conv_frac, liq_conv_frac_1d);
      set_cld_field(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_ci)), ice_conv_frac, ice_conv_frac_1d);
    } else if (l_split) {
      {
        const auto _l439 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_cw)));
        for (int _i433 = 1; _i433 <= _l439.ext[1]; ++_i433)
          for (int _i432 = 1; _i432 <= _l439.ext[0]; ++_i432)
            _l439.at(_i432, _i433) = 0.0;
      }
      {
        const auto _l447 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_ci)));
        for (int _i441 = 1; _i441 <= _l447.ext[1]; ++_i441)
          for (int _i440 = 1; _i440 <= _l447.ext[0]; ++_i440)
            _l447.at(_i440, _i441) = 0.0;
      }
    } else {
      cmessage = "Liquid and ice convective cloud fractions not provided.";
      ierr = i_err_fatal;
      throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
    }
    if (l_split) {
      { const auto _c448 = control.i_inhom;
      if (_c448 == ip_tripleclouds_2019) {
        { const int _e449 = 2;
        for (i_phase = 1; i_phase <= _e449; ++i_phase) {
          { const auto _c450 = i_phase;
          if (_c450 == ip_phase_water) {
            i_thin = ip_cloud_type_sw;
            i_thick = ip_cloud_type_cw;
          }
          else if (_c450 == ip_phase_ice) {
            i_thin = ip_cloud_type_si;
            i_thick = ip_cloud_type_ci;
          }
          }
          {
            const auto _l458 = fview(cond_rsd);
            for (int _i452 = 1; _i452 <= _l458.ext[1]; ++_i452)
              for (int _i451 = 1; _i451 <= _l458.ext[0]; ++_i451)
                _l458.at(_i451, _i452) = 0.0;
          }
          { const int _e459 = cld.n_condensed;
          for (i = 1; i <= _e459; ++i) {
            if ((cld.i_cloud_type(i) == i_thin)) {
              {
                const auto _l468 = fview(cond_rsd);
                const auto _v467 = fview(cld.condensed_rel_var_dens.sec<2>(RG(cld.condensed_rel_var_dens.lbound(1), cld.condensed_rel_var_dens.ubound(1), 1), RG(cld.condensed_rel_var_dens.lbound(2), cld.condensed_rel_var_dens.ubound(2), 1), IX(i)));
                for (int _i461 = 1; _i461 <= _l468.ext[1]; ++_i461)
                  for (int _i460 = 1; _i460 <= _l468.ext[0]; ++_i460)
                    _l468.at(_i460, _i461) = _v467.at(_i460, _i461);
              }
            }
          } }
          {
            const auto _l478 = fview(frac);
            const auto _v476 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(i_thin)));
            const auto _v477 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(i_thick)));
            for (int _i470 = 1; _i470 <= _l478.ext[1]; ++_i470)
              for (int _i469 = 1; _i469 <= _l478.ext[0]; ++_i469)
                _l478.at(_i469, _i470) = (_v476.at(_i469, _i470) + _v477.at(_i469, _i470));
          }
          frac_m = (0.4 / 2.25);
          frac_c = (0.525 / 2.25);
          {
            const auto _l487 = fview(frac_thin);
            const auto _v486 = fview(cond_rsd);
            for (int _i480 = 1; _i480 <= _l487.ext[1]; ++_i480)
              for (int _i479 = 1; _i479 <= _l487.ext[0]; ++_i479)
                _l487.at(_i479, _i480) = fmax2(0.5, fmin2(0.9, ((_v486.at(_i479, _i480) * frac_m) + frac_c)));
          }
          {
            const auto _l497 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(i_thin)));
            const auto _v495 = fview(frac);
            const auto _v496 = fview(frac_thin);
            for (int _i489 = 1; _i489 <= _l497.ext[1]; ++_i489)
              for (int _i488 = 1; _i488 <= _l497.ext[0]; ++_i488)
                _l497.at(_i488, _i489) = (_v495.at(_i488, _i489) * _v496.at(_i488, _i489));
          }
          {
            const auto _l507 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(i_thick)));
            const auto _v505 = fview(frac);
            const auto _v506 = fview(frac_thin);
            for (int _i499 = 1; _i499 <= _l507.ext[1]; ++_i499)
              for (int _i498 = 1; _i498 <= _l507.ext[0]; ++_i498)
                _l507.at(_i498, _i499) = (_v505.at(_i498, _i499) * ((1.0 - _v506.at(_i498, _i499))));
          }
          {
            const auto _l518 = fview(ratio_thin);
            const auto _v515 = fview(cond_rsd);
            const auto _v516 = fview(cond_rsd);
            const auto _v517 = fview(cond_rsd);
            for (int _i509 = 1; _i509 <= _l518.ext[1]; ++_i509)
              for (int _i508 = 1; _i508 <= _l518.ext[0]; ++_i508)
                _l518.at(_i508, _i509) = (0.025 + (0.975 * std::exp((((-_v515.at(_i508, _i509)) - (fipow(_v516.at(_i508, _i509), 2) / 2.0)) - (fipow(_v517.at(_i508, _i509), 3) / 4.0)))));
          }
          { const int _e519 = cld.n_condensed;
          for (i = 1; i <= _e519; ++i) {
            if ((cld.i_cloud_type(i) == i_thin)) {
              {
                const auto _l530 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
                const auto _v527 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
                const auto _v528 = fview(ratio_thin);
                const auto _v529 = fview(frac_thin);
                for (int _i521 = 1; _i521 <= _l530.ext[1]; ++_i521)
                  for (int _i520 = 1; _i520 <= _l530.ext[0]; ++_i520)
                    _l530.at(_i520, _i521) = ((_v527.at(_i520, _i521) * _v528.at(_i520, _i521)) * _v529.at(_i520, _i521));
              }
            } else if ((cld.i_cloud_type(i) == i_thick)) {
              {
                const auto _l541 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
                const auto _v538 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
                const auto _v539 = fview(ratio_thin);
                const auto _v540 = fview(frac_thin);
                for (int _i532 = 1; _i532 <= _l541.ext[1]; ++_i532)
                  for (int _i531 = 1; _i531 <= _l541.ext[0]; ++_i531)
                    _l541.at(_i531, _i532) = (_v538.at(_i531, _i532) * ((1.0 - (_v539.at(_i531, _i532) * _v540.at(_i531, _i532)))));
              }
            }
          } }
        } }
      }
      else {
        {
          const auto _l551 = fview(frac_liq);
          const auto _v549 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_sw)));
          const auto _v550 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_cw)));
          for (int _i543 = 1; _i543 <= _l551.ext[1]; ++_i543)
            for (int _i542 = 1; _i542 <= _l551.ext[0]; ++_i542)
              _l551.at(_i542, _i543) = (_v549.at(_i542, _i543) + _v550.at(_i542, _i543));
        }
        {
          const auto _l561 = fview(frac_ice);
          const auto _v559 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_si)));
          const auto _v560 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_ci)));
          for (int _i553 = 1; _i553 <= _l561.ext[1]; ++_i553)
            for (int _i552 = 1; _i552 <= _l561.ext[0]; ++_i552)
              _l561.at(_i552, _i553) = (_v559.at(_i552, _i553) + _v560.at(_i552, _i553));
        }
        {
          const auto _l570 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_sw)));
          const auto _v569 = fview(frac_liq);
          for (int _i563 = 1; _i563 <= _l570.ext[1]; ++_i563)
            for (int _i562 = 1; _i562 <= _l570.ext[0]; ++_i562)
              _l570.at(_i562, _i563) = (0.5 * _v569.at(_i562, _i563));
        }
        {
          const auto _l579 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_cw)));
          const auto _v578 = fview(frac_liq);
          for (int _i572 = 1; _i572 <= _l579.ext[1]; ++_i572)
            for (int _i571 = 1; _i571 <= _l579.ext[0]; ++_i571)
              _l579.at(_i571, _i572) = (0.5 * _v578.at(_i571, _i572));
        }
        {
          const auto _l588 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_si)));
          const auto _v587 = fview(frac_ice);
          for (int _i581 = 1; _i581 <= _l588.ext[1]; ++_i581)
            for (int _i580 = 1; _i580 <= _l588.ext[0]; ++_i580)
              _l588.at(_i580, _i581) = (0.5 * _v587.at(_i580, _i581));
        }
        {
          const auto _l597 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(ip_cloud_type_ci)));
          const auto _v596 = fview(frac_ice);
          for (int _i590 = 1; _i590 <= _l597.ext[1]; ++_i590)
            for (int _i589 = 1; _i589 <= _l597.ext[0]; ++_i589)
              _l597.at(_i589, _i590) = (0.5 * _v596.at(_i589, _i590));
        }
        {
          const auto _l606 = fview(cld.condensed_mix_ratio.sec<3>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), RG(1, cld.n_condensed, 1)));
          const auto _v605 = fview(cld.condensed_mix_ratio.sec<3>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), RG(1, cld.n_condensed, 1)));
          for (int _i600 = 1; _i600 <= _l606.ext[2]; ++_i600)
            for (int _i599 = 1; _i599 <= _l606.ext[1]; ++_i599)
              for (int _i598 = 1; _i598 <= _l606.ext[0]; ++_i598)
                _l606.at(_i598, _i599, _i600) = (0.5 * _v605.at(_i598, _i599, _i600));
        }
      }
      }
    }
  }
  }
  if (l_combine) {
    { const int _e607 = atm.n_layer;
    for (k = dimen.id_cloud_top; k <= _e607; ++k) {
      { const int _e608 = atm.n_profile;
      for (l = 1; l <= _e608; ++l) {
        cld.c_ratio(l, k) = (cld.c_ratio(l, k) / fmax2(cld.c_cloud(l, k), eps));
      } }
    } }
    {
      const auto _l616 = fview(cond_mmr);
      for (int _i610 = 1; _i610 <= _l616.ext[1]; ++_i610)
        for (int _i609 = 1; _i609 <= _l616.ext[0]; ++_i609)
          _l616.at(_i609, _i610) = 0.0;
    }
    { const int _e617 = cld.n_condensed;
    for (i = 1; i <= _e617; ++i) {
      { const int _e618 = atm.n_layer;
      for (k = dimen.id_cloud_top; k <= _e618; ++k) {
        { const int _e619 = atm.n_profile;
        for (l = 1; l <= _e619; ++l) {
          cond_mmr(l, k) = (cond_mmr(l, k) + cld.condensed_mix_ratio(l, k, i));
        } }
      } }
    } }
  }
  { const int _e620 = cld.n_condensed;
  for (i = 1; i <= _e620; ++i) {
    { const int _e621 = atm.n_layer;
    for (k = dimen.id_cloud_top; k <= _e621; ++k) {
      { const int _e622 = atm.n_profile;
      for (l = 1; l <= _e622; ++l) {
        if ((cld.frac_cloud(l, k, cld.i_cloud_type(i)) > eps)) {
          cld.condensed_mix_ratio(l, k, i) = (cld.condensed_mix_ratio(l, k, i) / cld.frac_cloud(l, k, cld.i_cloud_type(i)));
        } else {
          cld.condensed_mix_ratio(l, k, i) = 0.0;
        }
      } }
    } }
  } }
  { const int _e623 = atm.n_layer;
  for (k = dimen.id_cloud_top; k <= _e623; ++k) {
    { const int _e624 = atm.n_profile;
    for (l = 1; l <= _e624; ++l) {
      cld.w_cloud(l, k) = [&]() { const auto _v632 = fview(cld.frac_cloud.sec<1>(IX(l), IX(k), RG(1, cld.n_cloud_type, 1))); double _acc = double(0); for (int _i625 = 1; _i625 <= _v632.ext[0]; ++_i625) { _acc = _acc + (_v632.at(_i625)); } return _acc; }();
      if ((cld.w_cloud(l, k) > min_cloud_fraction)) {
        { const int _e633 = cld.n_cloud_type;
        for (j = 1; j <= _e633; ++j) {
          cld.frac_cloud(l, k, j) = (cld.frac_cloud(l, k, j) / cld.w_cloud(l, k));
        } }
        if (l_combine) {
          cld.c_ratio(l, k) = ((cld.c_ratio(l, k) * cld.w_cloud(l, k)) / fmax2(cond_mmr(l, k), eps));
        }
      } else {
        cld.w_cloud(l, k) = 0.0;
        {
          const auto _l641 = fview(cld.frac_cloud.sec<1>(IX(l), IX(k), RG(1, cld.n_cloud_type, 1)));
          for (int _i634 = 1; _i634 <= _l641.ext[0]; ++_i634)
            _l641.at(_i634) = 0.0;
        }
        if (l_combine) {
          cld.c_cloud(l, k) = 0.0;
          cld.c_ratio(l, k) = 0.0;
        }
      }
      if ((cld.w_cloud(l, k) > (1.0 + min_cloud_fraction))) {
        cmessage = "Cloud fraction greater than 1.";
        ierr = i_err_fatal;
        throw std::runtime_error("set_cld: error exit (ereport): " + ftrim(cmessage));
      } else if ((cld.w_cloud(l, k) > 1.0)) {
        cld.w_cloud(l, k) = 1.0;
      }
    } }
  } }
}

}  // namespace lfric::physics
