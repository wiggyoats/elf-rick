// socrates_set_cld_dim (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_cld_dim.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/modules/rad_ccf.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// set_cld_dim (socrates_set_cld_dim.f90 lines 26-489)
void set_cld_dim(strcld& cld, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, Fa<int, 1> profile_list_a, int* n_layer_stride_p, Fa<double, 2> liq_nc_a, Fa<double, 2> ice_nc_a, Fa<double, 2> liq_conv_nc_a, Fa<double, 2> ice_conv_nc_a, Fa<double, 2> liq_dim_a, Fa<double, 2> ice_dim_a, Fa<double, 2> liq_conv_dim_a, Fa<double, 2> ice_conv_dim_a, Fa<double, 1> liq_nc_1d_a, Fa<double, 1> ice_nc_1d_a, Fa<double, 1> liq_conv_nc_1d_a, Fa<double, 1> ice_conv_nc_1d_a, Fa<double, 1> liq_dim_1d_a, Fa<double, 1> ice_dim_1d_a, Fa<double, 1> liq_conv_dim_1d_a, Fa<double, 1> ice_conv_dim_1d_a, double* liq_dim_constant_p, double* liq_conv_dim_constant_p, double* liq_dim_aparam_p, double* liq_dim_bparam_p, lg* l_invert_p, lg* l_profile_last_p, lg* l_debug_p, int* i_profile_debug_p) {
  using rad_pcf::ip_cloud_combine_homogen;
  using rad_pcf::ip_cloud_combine_ice_water;
  using rad_pcf::ip_cloud_split_homogen;
  using rad_pcf::ip_cloud_split_ice_water;
  using rad_pcf::ip_clcmp_st_water;
  using rad_pcf::ip_clcmp_st_ice;
  using rad_pcf::ip_clcmp_cnv_water;
  using rad_pcf::ip_clcmp_cnv_ice;
  using rad_pcf::ip_re_external;
  using rad_pcf::ip_re_constant;
  using rad_pcf::i_normal;
  using rad_pcf::i_err_fatal;
  using rad_pcf::ip_re_liu;
  using rad_pcf::ip_ice_adt;
  using rad_pcf::ip_ice_agg_de;
  using rad_pcf::ip_ice_agg_de_sun;
  using rad_pcf::ip_ice_baran;
  using rad_pcf::ip_ice_pade_2_phf;
  using errormessagelength_mod::errormessagelength;
  using rad_ccf::pi;
  using rad_ccf::rho_water;
  Fa<int, 1> profile_list = profile_list_a.rebase(1);
  Fa<double, 2> liq_nc = liq_nc_a.rebase(1, 1);
  Fa<double, 2> ice_nc = ice_nc_a.rebase(1, 1);
  Fa<double, 2> liq_conv_nc = liq_conv_nc_a.rebase(1, 1);
  Fa<double, 2> ice_conv_nc = ice_conv_nc_a.rebase(1, 1);
  Fa<double, 2> liq_dim = liq_dim_a.rebase(1, 1);
  Fa<double, 2> ice_dim = ice_dim_a.rebase(1, 1);
  Fa<double, 2> liq_conv_dim = liq_conv_dim_a.rebase(1, 1);
  Fa<double, 2> ice_conv_dim = ice_conv_dim_a.rebase(1, 1);
  Fa<double, 1> liq_nc_1d = liq_nc_1d_a.rebase(1);
  Fa<double, 1> ice_nc_1d = ice_nc_1d_a.rebase(1);
  Fa<double, 1> liq_conv_nc_1d = liq_conv_nc_1d_a.rebase(1);
  Fa<double, 1> ice_conv_nc_1d = ice_conv_nc_1d_a.rebase(1);
  Fa<double, 1> liq_dim_1d = liq_dim_1d_a.rebase(1);
  Fa<double, 1> ice_dim_1d = ice_dim_1d_a.rebase(1);
  Fa<double, 1> liq_conv_dim_1d = liq_conv_dim_1d_a.rebase(1);
  Fa<double, 1> ice_conv_dim_1d = ice_conv_dim_1d_a.rebase(1);
  const std::string routinename = "SET_CLD_DIM";
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int kk = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list; list.allocate(1, dimen.nd_profile);
  [[maybe_unused]] int i_param_type = uninit_value<int>();
  [[maybe_unused]] int layer_offset = uninit_value<int>();
  [[maybe_unused]] int stride_layer = uninit_value<int>();
  [[maybe_unused]] lg l_last = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_combine = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] lg l_split = 1;  // uninitialised logicals are .true. in the reference build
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
            out_field(l, k) = static_cast<double>(full_field(kk, list(l)));
          } }
        } }
      } else {
        { const int _e3 = atm.n_layer;
        for (k = dimen.id_cloud_top; k <= _e3; ++k) {
          kk = std::abs((layer_offset - k));
          { const int _e4 = atm.n_profile;
          for (l = 1; l <= _e4; ++l) {
            out_field(l, k) = static_cast<double>(full_field(list(l), kk));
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
            out_field(l, k) = static_cast<double>(oned_field(ll));
          } }
        } }
      } else {
        { const int _e7 = atm.n_layer;
        for (k = dimen.id_cloud_top; k <= _e7; ++k) {
          kk = std::abs((layer_offset - k));
          { const int _e8 = atm.n_profile;
          for (l = 1; l <= _e8; ++l) {
            ll = ((atm.n_profile * ((kk - 1))) + list(l));
            out_field(l, k) = static_cast<double>(oned_field(ll));
          } }
        } }
      }
    } else {
      cmessage = "The required cloud fields have not been provided.";
      ierr = i_err_fatal;
      throw std::runtime_error("set_cld_field: error exit (ereport): " + ftrim(cmessage));
    }
  };
  auto set_liq_dim = [&](Fa<double, 2> full_nc_a, Fa<double, 1> oned_nc_a) -> void {
    Fa<double, 2> full_nc = full_nc_a.rebase(1, 1);
    Fa<double, 1> oned_nc = oned_nc_a.rebase(1);
    constexpr double eps = std::numeric_limits<double>::epsilon();
    [[maybe_unused]] Fal<double, 2> cdnc; cdnc.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
    [[maybe_unused]] double aparam = uninit_value<double>();
    [[maybe_unused]] double bparam = uninit_value<double>();
    [[maybe_unused]] double beta = uninit_value<double>();
    if ((liq_dim_aparam_p != nullptr)) {
      aparam = static_cast<double>((*liq_dim_aparam_p));
    } else {
      aparam = 0.07;
    }
    if ((liq_dim_bparam_p != nullptr)) {
      bparam = static_cast<double>((*liq_dim_bparam_p));
    } else {
      bparam = (-0.14);
    }
    { const auto _c9 = control.i_drop_re;
    if (_c9 == ip_re_liu) {
      set_cld_field(cdnc, full_nc, oned_nc);
      { const int _e10 = atm.n_layer;
      for (k = dimen.id_cloud_top; k <= _e10; ++k) {
        { const int _e11 = atm.n_profile;
        for (l = 1; l <= _e11; ++l) {
          beta = (aparam * (frpow(((((fmax2(eps, cld.condensed_mix_ratio(l, k, i)) * atm.density(l, k)) * 1.0e-3) / ((cdnc(l, k) * 1e-06)))), (bparam))));
          cld.condensed_dim_char(l, k, i) = frpow(fmax2(0.0, (((3.0 * cld.condensed_mix_ratio(l, k, i)) * atm.density(l, k)) / (((((4.0 * pi) * rho_water) * (fipow(beta, ((-3))))) * cdnc(l, k))))), ((1.0 / 3.0)));
        } }
      } }
    }
    else {
      {
        const auto _l19 = fview(cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(i)));
        for (int _i13 = 1; _i13 <= _l19.ext[1]; ++_i13)
          for (int _i12 = 1; _i12 <= _l19.ext[0]; ++_i12)
            _l19.at(_i12, _i13) = 7.0e-6;
      }
    }
    }
  };
  auto set_ice_dim = [&](Fa<double, 2> full_nc_a, Fa<double, 1> oned_nc_a, Fa<double, 2> full_conv_nc_a, Fa<double, 1> oned_conv_nc_a) -> void {
    Fa<double, 2> full_nc = full_nc_a.rebase(1, 1);
    Fa<double, 1> oned_nc = oned_nc_a.rebase(1);
    Fa<double, 2> full_conv_nc = full_conv_nc_a.rebase(1, 1);
    Fa<double, 1> oned_conv_nc = oned_conv_nc_a.rebase(1);
    constexpr double eps = std::numeric_limits<double>::epsilon();
    constexpr double min_cinc = std::numeric_limits<double>::min();
    constexpr double a0_agg_cold = 7.5094588e-04;
    constexpr double b0_agg_cold = 5.0830326e-07;
    constexpr double a0_agg_warm = 1.3505403e-04;
    constexpr double b0_agg_warm = 2.6517429e-05;
    constexpr double t_switch = 216.208;
    constexpr double t0_agg = 279.5;
    constexpr double s0_agg = 0.05;
    constexpr double dge2de = (((3.0 / 2.0)) * ((3.0 / ((2.0 * 1.7320508075688772 /* sqrt(3.0) */)))));
    constexpr double m_ice_baran = 1.868e-6;
    constexpr double n_ice_baran = 353.613e-6;
    constexpr double rho_ice = 9.17e+02;
    [[maybe_unused]] Fal<double, 2> cinc; cinc.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
    [[maybe_unused]] Fal<double, 2> cinc_conv; cinc_conv.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
    [[maybe_unused]] double cinc_incloud = uninit_value<double>();
    { const auto _c20 = cld.i_condensed_param(i);
    if (_c20 == ip_ice_adt) {
      { const int _e21 = atm.n_layer;
      for (k = dimen.id_cloud_top; k <= _e21; ++k) {
        { const int _e22 = atm.n_profile;
        for (l = 1; l <= _e22; ++l) {
          cld.condensed_dim_char(l, k, i) = fmin2(7.198755e-04, (std::exp((5.522e-02 * ((atm.t(l, k) - 2.7965e+02)))) / 9.702e+02));
        } }
      } }
    }
    else if (_c20 == ip_ice_agg_de || _c20 == ip_ice_agg_de_sun) {
      { const int _e23 = atm.n_layer;
      for (k = dimen.id_cloud_top; k <= _e23; ++k) {
        { const int _e24 = atm.n_profile;
        for (l = 1; l <= _e24; ++l) {
          if ((atm.t(l, k) < t_switch)) {
            cld.condensed_dim_char(l, k, i) = ((a0_agg_cold * std::exp((s0_agg * ((atm.t(l, k) - t0_agg))))) + b0_agg_cold);
          } else {
            cld.condensed_dim_char(l, k, i) = ((a0_agg_warm * std::exp((s0_agg * ((atm.t(l, k) - t0_agg))))) + b0_agg_warm);
          }
          cld.condensed_dim_char(l, k, i) = (dge2de * fmin2(1.24e-04, fmax2(8.0e-06, cld.condensed_dim_char(l, k, i))));
        } }
      } }
    }
    else if (_c20 == ip_ice_baran) {
      { const int _e25 = atm.n_layer;
      for (k = dimen.id_cloud_top; k <= _e25; ++k) {
        { const int _e26 = atm.n_profile;
        for (l = 1; l <= _e26; ++l) {
          cld.condensed_dim_char(l, k, i) = ((m_ice_baran * atm.t(l, k)) - n_ice_baran);
        } }
      } }
    }
    else if (_c20 == ip_ice_pade_2_phf) {
      set_cld_field(cinc, full_nc, oned_nc);
      if (((full_conv_nc.p != nullptr) || (oned_conv_nc.p != nullptr))) {
        set_cld_field(cinc_conv, full_conv_nc, oned_conv_nc);
        { const int _e27 = atm.n_layer;
        for (k = dimen.id_cloud_top; k <= _e27; ++k) {
          { const int _e28 = atm.n_profile;
          for (l = 1; l <= _e28; ++l) {
            cinc(l, k) = (cinc(l, k) + cinc_conv(l, k));
          } }
        } }
      }
      { const int _e29 = atm.n_layer;
      for (k = dimen.id_cloud_top; k <= _e29; ++k) {
        { const int _e30 = atm.n_profile;
        for (l = 1; l <= _e30; ++l) {
          cinc_incloud = fmax2(min_cinc, (cinc(l, k) / fmax2(eps, (cld.w_cloud(l, k) * cld.frac_cloud(l, k, cld.i_cloud_type(i))))));
          cld.condensed_dim_char(l, k, i) = frpow(fmax2(0.0, (((3.0 * cld.condensed_mix_ratio(l, k, i)) * atm.density(l, k)) / ((((4.0 * pi) * rho_ice) * cinc_incloud)))), ((1.0 / 3.0)));
        } }
      } }
    }
    else {
      {
        const auto _l38 = fview(cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(i)));
        for (int _i32 = 1; _i32 <= _l38.ext[1]; ++_i32)
          for (int _i31 = 1; _i31 <= _l38.ext[0]; ++_i31)
            _l38.at(_i31, _i32) = 30.0e-6;
      }
    }
    }
  };
  if ((!control.l_cloud)) {
    return;
  }
  if ((profile_list.p != nullptr)) {
    {
      const auto _l47 = fview(list.sec<1>(RG(1, atm.n_profile, 1)));
      const auto _v46 = fview(profile_list.sec<1>(RG(1, atm.n_profile, 1)));
      for (int _i39 = 1; _i39 <= _l47.ext[0]; ++_i39)
        _l47.at(_i39) = _v46.at(_i39);
    }
  } else {
    { const int _e48 = atm.n_profile;
    for (l = 1; l <= _e48; ++l) {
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
  { const auto _c49 = control.i_cloud_representation;
  if (_c49 == ip_cloud_combine_homogen || _c49 == ip_cloud_combine_ice_water) {
    l_combine = true;
    l_split = false;
  }
  else if (_c49 == ip_cloud_split_homogen || _c49 == ip_cloud_split_ice_water) {
    l_combine = true;
    l_split = true;
  }
  else {
    l_combine = false;
    l_split = false;
  }
  }
  { const int _e50 = cld.n_condensed;
  for (i = 1; i <= _e50; ++i) {
    if (((cld.type_condensed(i) == ip_clcmp_st_water) || (((cld.type_condensed(i) == ip_clcmp_cnv_water) && l_split)))) {
      if (((control.i_drop_re == ip_re_external) && (((liq_dim.p != nullptr) || (liq_dim_1d.p != nullptr))))) {
        set_cld_field(cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(i)), liq_dim, liq_dim_1d);
      } else if (((control.i_drop_re == ip_re_constant) && (liq_dim_constant_p != nullptr))) {
        {
          const auto _l58 = fview(cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(i)));
          for (int _i52 = 1; _i52 <= _l58.ext[1]; ++_i52)
            for (int _i51 = 1; _i51 <= _l58.ext[0]; ++_i51)
              _l58.at(_i51, _i52) = static_cast<double>((*liq_dim_constant_p));
        }
      } else {
        set_liq_dim(liq_nc, liq_nc_1d);
      }
      i_param_type = control.i_st_water;
    } else if ((cld.type_condensed(i) == ip_clcmp_cnv_water)) {
      if (((control.i_drop_re == ip_re_external) && (((liq_conv_dim.p != nullptr) || (liq_conv_dim_1d.p != nullptr))))) {
        set_cld_field(cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(i)), liq_conv_dim, liq_conv_dim_1d);
      } else if (((control.i_drop_re == ip_re_constant) && (liq_conv_dim_constant_p != nullptr))) {
        {
          const auto _l66 = fview(cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(i)));
          for (int _i60 = 1; _i60 <= _l66.ext[1]; ++_i60)
            for (int _i59 = 1; _i59 <= _l66.ext[0]; ++_i59)
              _l66.at(_i59, _i60) = static_cast<double>((*liq_conv_dim_constant_p));
        }
      } else {
        set_liq_dim(liq_conv_nc, liq_conv_nc_1d);
      }
      i_param_type = control.i_cnv_water;
    } else if (((cld.type_condensed(i) == ip_clcmp_st_ice) || (((cld.type_condensed(i) == ip_clcmp_cnv_ice) && l_split)))) {
      if (((ice_dim.p != nullptr) || (ice_dim_1d.p != nullptr))) {
        set_cld_field(cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(i)), ice_dim, ice_dim_1d);
      } else if (l_combine) {
        set_ice_dim(ice_nc, ice_nc_1d, ice_conv_nc, ice_conv_nc_1d);
      } else {
        set_ice_dim(ice_nc, ice_nc_1d, Fa<double, 2>(), Fa<double, 1>());
      }
      i_param_type = control.i_st_ice;
    } else if ((cld.type_condensed(i) == ip_clcmp_cnv_ice)) {
      if (((ice_conv_dim.p != nullptr) || (ice_conv_dim_1d.p != nullptr))) {
        set_cld_field(cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(i)), ice_conv_dim, ice_conv_dim_1d);
      } else {
        set_ice_dim(ice_conv_nc, ice_conv_nc_1d, Fa<double, 2>(), Fa<double, 1>());
      }
      i_param_type = control.i_cnv_ice;
    }
    { const auto _c67 = cld.type_condensed(i);
    if (_c67 == ip_clcmp_st_water || _c67 == ip_clcmp_cnv_water) {
      { const int _e68 = atm.n_layer;
      for (k = dimen.id_cloud_top; k <= _e68; ++k) {
        { const int _e69 = atm.n_profile;
        for (l = 1; l <= _e69; ++l) {
          cld.condensed_dim_char(l, k, i) = fmin2(fmax2(cld.condensed_dim_char(l, k, i), spectrum.drop.parm_min_dim(i_param_type)), spectrum.drop.parm_max_dim(i_param_type));
        } }
      } }
    }
    else if (_c67 == ip_clcmp_st_ice || _c67 == ip_clcmp_cnv_ice) {
      { const int _e70 = atm.n_layer;
      for (k = dimen.id_cloud_top; k <= _e70; ++k) {
        { const int _e71 = atm.n_profile;
        for (l = 1; l <= _e71; ++l) {
          cld.condensed_dim_char(l, k, i) = fmin2(fmax2(cld.condensed_dim_char(l, k, i), spectrum.ice.parm_min_dim(i_param_type)), spectrum.ice.parm_max_dim(i_param_type));
        } }
      } }
    }
    }
  } }
}

}  // namespace lfric::physics
