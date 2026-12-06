// socrates_set_cld_mcica (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_cld_mcica.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/def_mcica.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/modules/errormessagelength_mod.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/socrates_cloud_gen.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_mcica.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// set_cld_mcica (socrates_set_cld_mcica.f90 lines 26-239)
void set_cld_mcica(strcld& cld, strmcica& mcica_data, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, Fa<int, 1> profile_list_a, Fa<int, 1> rand_seed_a) {
  using def_mcica::ip_mcica_full_sampling;
  using def_mcica::ip_mcica_single_sampling;
  using def_mcica::ip_mcica_optimal_sampling;
  using rad_pcf::ip_cloud_off;
  using rad_pcf::ip_cloud_mcica;
  using rad_pcf::ip_solar;
  using rad_pcf::i_normal;
  using rad_pcf::i_err_fatal;
  using errormessagelength_mod::errormessagelength;
  Fa<int, 1> profile_list = profile_list_a.rebase(1);
  Fa<int, 1> rand_seed = rand_seed_a.rebase(1);
  const std::string routinename = "SET_CLD_MCICA";
  [[maybe_unused]] Fal<double, 2> dp_corr_cloud; dp_corr_cloud.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> dp_corr_cond; dp_corr_cond.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> cond_rsd; cond_rsd.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> sum_weight; sum_weight.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<double, 2> weight; weight.allocate(1, dimen.nd_profile, dimen.id_cloud_top, dimen.nd_layer);
  [[maybe_unused]] Fal<int, 1> rnd_seed; rnd_seed.allocate(1, dimen.nd_profile);
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list; list.allocate(1, dimen.nd_profile);
  [[maybe_unused]] int i_k = uninit_value<int>();
  [[maybe_unused]] int i_band = uninit_value<int>();
  [[maybe_unused]] int n_k = uninit_value<int>();
  [[maybe_unused]] int n_subcol_fill = uninit_value<int>();
  static int ierr = i_normal;
  std::string cmessage(errormessagelength, ' ');
  if (((control.i_cloud_representation != ip_cloud_off) && (control.i_cloud == ip_cloud_mcica))) {
    allocate_cld_mcica(cld, dimen, spectrum);
    if ((profile_list.p != nullptr)) {
      {
        const auto _l9 = fview(list.sec<1>(RG(1, atm.n_profile, 1)));
        const auto _v8 = fview(profile_list.sec<1>(RG(1, atm.n_profile, 1)));
        for (int _i1 = 1; _i1 <= _l9.ext[0]; ++_i1)
          _l9.at(_i1) = _v8.at(_i1);
      }
    } else {
      { const int _e10 = atm.n_profile;
      for (i = 1; i <= _e10; ++i) {
        list(i) = i;
      } }
    }
    { const auto _c11 = control.i_mcica_sampling;
    if (_c11 == ip_mcica_full_sampling) {
      {
        const auto _l19 = fview(cld.subcol_k);
        for (int _i13 = 1; _i13 <= _l19.ext[1]; ++_i13)
          for (int _i12 = 1; _i12 <= _l19.ext[0]; ++_i12)
            _l19.at(_i12, _i13) = dimen.nd_subcol_gen;
      }
    }
    else if (_c11 == ip_mcica_single_sampling) {
      {
        const auto _l27 = fview(cld.subcol_k);
        for (int _i21 = 1; _i21 <= _l27.ext[1]; ++_i21)
          for (int _i20 = 1; _i20 <= _l27.ext[0]; ++_i20)
            _l27.at(_i20, _i21) = 1;
      }
    }
    else if (_c11 == ip_mcica_optimal_sampling) {
      if ((control.isolir == ip_solar)) {
        { const int _e28 = spectrum.dim.nd_k_term;
        for (i_k = 1; i_k <= _e28; ++i_k) {
          { const int _e29 = spectrum.basic.n_band;
          for (i_band = 1; i_band <= _e29; ++i_band) {
            cld.subcol_k(i_band, i_k) = mcica_data.sw_subcol_k(i_band, i_k);
          } }
        } }
      } else {
        { const int _e30 = spectrum.dim.nd_k_term;
        for (i_k = 1; i_k <= _e30; ++i_k) {
          { const int _e31 = spectrum.basic.n_band;
          for (i_band = 1; i_band <= _e31; ++i_band) {
            cld.subcol_k(i_band, i_k) = mcica_data.lw_subcol_k(i_band, i_k);
          } }
        } }
      }
    }
    else {
      cmessage = "The value of i_mcica_sampling is not valid.";
      ierr = i_err_fatal;
      throw std::runtime_error("set_cld_mcica: error exit (ereport): " + ftrim(cmessage));
    }
    }
    cld.first_subcol_k(control.first_band, 1) = 1;
    { const int _e32 = control.last_band;
    for (i_band = control.first_band; i_band <= _e32; ++i_band) {
      n_k = spectrum.gas.i_band_k(i_band, spectrum.gas.index_absorb(1, i_band));
      { const int _e33 = n_k;
      for (i_k = 1; i_k <= _e33; ++i_k) {
        cld.first_subcol_k(i_band, (i_k + 1)) = (cld.first_subcol_k(i_band, i_k) + cld.subcol_k(i_band, i_k));
      } }
      if ((i_band < control.last_band)) cld.first_subcol_k((i_band + 1), 1) = cld.first_subcol_k(i_band, (n_k + 1));
    } }
    if ((control.isolir == ip_solar)) {
      { const int _e34 = dimen.nd_subcol_req;
      for (l = 1; l <= _e34; ++l) {
        cld.subcol_reorder(l) = (l % dimen.nd_subcol_gen);
      } }
    } else {
      { const auto _c35 = control.i_mcica_sampling;
      if (_c35 == ip_mcica_full_sampling) {
        { const int _e36 = dimen.nd_subcol_req;
        for (l = 1; l <= _e36; ++l) {
          cld.subcol_reorder(l) = l;
        } }
      }
      else if (_c35 == ip_mcica_single_sampling) {
        { const int _e37 = dimen.nd_subcol_req;
        for (l = 1; l <= _e37; ++l) {
          cld.subcol_reorder(l) = (mcica_data.lw_subcol_reorder_single(l) % dimen.nd_subcol_gen);
        } }
      }
      else if (_c35 == ip_mcica_optimal_sampling) {
        { const int _e38 = dimen.nd_subcol_req;
        for (l = 1; l <= _e38; ++l) {
          cld.subcol_reorder(l) = (mcica_data.lw_subcol_reorder_optimal(l) % dimen.nd_subcol_gen);
        } }
      }
      }
    }
    {
      const auto _l47 = fview(cld.subcol_reorder);
      const auto _v46 = fview(cld.subcol_reorder);
      for (int _i39 = 1; _i39 <= _l47.ext[0]; ++_i39)
        if (((_v46.at(_i39) == 0))) _l47.at(_i39) = dimen.nd_subcol_gen;
    }
    if ((rand_seed.p != nullptr)) {
      { const int _e48 = atm.n_profile;
      for (i = 1; i <= _e48; ++i) {
        rnd_seed(i) = rand_seed(list(i));
      } }
    } else {
      { const int _e49 = atm.n_profile;
      for (i = 1; i <= _e49; ++i) {
        rnd_seed(i) = (10 + i);
      } }
    }
    {
      const auto _l57 = fview(cond_rsd);
      for (int _i51 = 1; _i51 <= _l57.ext[1]; ++_i51)
        for (int _i50 = 1; _i50 <= _l57.ext[0]; ++_i50)
          _l57.at(_i50, _i51) = 0.0;
    }
    {
      const auto _l65 = fview(sum_weight);
      for (int _i59 = 1; _i59 <= _l65.ext[1]; ++_i59)
        for (int _i58 = 1; _i58 <= _l65.ext[0]; ++_i58)
          _l65.at(_i58, _i59) = 0.0;
    }
    { const int _e66 = cld.n_condensed;
    for (i = 1; i <= _e66; ++i) {
      {
        const auto _l76 = fview(weight);
        const auto _v74 = fview(cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(i)));
        const auto _v75 = fview(cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(i))));
        for (int _i68 = 1; _i68 <= _l76.ext[1]; ++_i68)
          for (int _i67 = 1; _i67 <= _l76.ext[0]; ++_i67)
            _l76.at(_i67, _i68) = fmax2(std::numeric_limits<double>::epsilon(), (_v74.at(_i67, _i68) * _v75.at(_i67, _i68)));
      }
      {
        const auto _l87 = fview(cond_rsd);
        const auto _v84 = fview(cond_rsd);
        const auto _v85 = fview(cld.condensed_rel_var_dens.sec<2>(RG(cld.condensed_rel_var_dens.lbound(1), cld.condensed_rel_var_dens.ubound(1), 1), RG(cld.condensed_rel_var_dens.lbound(2), cld.condensed_rel_var_dens.ubound(2), 1), IX(i)));
        const auto _v86 = fview(weight);
        for (int _i78 = 1; _i78 <= _l87.ext[1]; ++_i78)
          for (int _i77 = 1; _i77 <= _l87.ext[0]; ++_i77)
            _l87.at(_i77, _i78) = (_v84.at(_i77, _i78) + (_v85.at(_i77, _i78) * _v86.at(_i77, _i78)));
      }
      {
        const auto _l97 = fview(sum_weight);
        const auto _v95 = fview(sum_weight);
        const auto _v96 = fview(weight);
        for (int _i89 = 1; _i89 <= _l97.ext[1]; ++_i89)
          for (int _i88 = 1; _i88 <= _l97.ext[0]; ++_i88)
            _l97.at(_i88, _i89) = (_v95.at(_i88, _i89) + _v96.at(_i88, _i89));
      }
    } }
    {
      const auto _l107 = fview(cond_rsd);
      const auto _v105 = fview(cond_rsd);
      const auto _v106 = fview(sum_weight);
      for (int _i99 = 1; _i99 <= _l107.ext[1]; ++_i99)
        for (int _i98 = 1; _i98 <= _l107.ext[0]; ++_i98)
          _l107.at(_i98, _i99) = (_v105.at(_i98, _i99) / _v106.at(_i98, _i99));
    }
    {
      const auto _l115 = fview(dp_corr_cloud.sec<2>(RG(dp_corr_cloud.lbound(1), dp_corr_cloud.ubound(1), 1), RG(dp_corr_cloud.lbound(2), dp_corr_cloud.ubound(2), 1)));
      for (int _i109 = 1; _i109 <= _l115.ext[1]; ++_i109)
        for (int _i108 = 1; _i108 <= _l115.ext[0]; ++_i108)
          _l115.at(_i108, _i109) = cld.dp_corr_strat;
    }
    {
      const auto _l124 = fview(dp_corr_cond.sec<2>(RG(dp_corr_cond.lbound(1), dp_corr_cond.ubound(1), 1), RG(dp_corr_cond.lbound(2), dp_corr_cond.ubound(2), 1)));
      const auto _v123 = fview(dp_corr_cloud.sec<2>(RG(dp_corr_cloud.lbound(1), dp_corr_cloud.ubound(1), 1), RG(dp_corr_cloud.lbound(2), dp_corr_cloud.ubound(2), 1)));
      for (int _i117 = 1; _i117 <= _l124.ext[1]; ++_i117)
        for (int _i116 = 1; _i116 <= _l124.ext[0]; ++_i116)
          _l124.at(_i116, _i117) = (_v123.at(_i116, _i117) * 0.5);
    }
    cloud_gen(dimen.nd_layer, dimen.id_cloud_top, atm.n_layer, dimen.nd_profile, 1, atm.n_profile, dimen.nd_subcol_gen, mcica_data.n1, mcica_data.n2, mcica_data.ipph, control.i_overlap, rnd_seed.p, dp_corr_cloud.p, dp_corr_cond.p, cond_rsd.p, cld.w_cloud.p, cld.c_cloud.p, cld.c_ratio.p, atm.p.p, mcica_data.xcw.p, cld.n_subcol_cld.p, cld.c_sub.sec<3>(RG(cld.c_sub.lbound(1), cld.c_sub.ubound(1), 1), RG(cld.c_sub.lbound(2), cld.c_sub.ubound(2), 1), RG(cld.c_sub.lbound(3), cld.c_sub.ubound(3), 1), IX(1)).p);
    { const int _e125 = cld.n_cloud_type;
    for (i = 2; i <= _e125; ++i) {
      {
        const auto _l134 = fview(cld.c_sub.sec<3>(RG(cld.c_sub.lbound(1), cld.c_sub.ubound(1), 1), RG(cld.c_sub.lbound(2), cld.c_sub.ubound(2), 1), RG(cld.c_sub.lbound(3), cld.c_sub.ubound(3), 1), IX(i)));
        const auto _v133 = fview(cld.c_sub.sec<3>(RG(cld.c_sub.lbound(1), cld.c_sub.ubound(1), 1), RG(cld.c_sub.lbound(2), cld.c_sub.ubound(2), 1), RG(cld.c_sub.lbound(3), cld.c_sub.ubound(3), 1), IX(1)));
        std::vector<double> _tmp135(_l134.size());
        long _pos = 0;
        for (int _i128 = 1; _i128 <= _l134.ext[2]; ++_i128)
          for (int _i127 = 1; _i127 <= _l134.ext[1]; ++_i127)
            for (int _i126 = 1; _i126 <= _l134.ext[0]; ++_i126)
              _tmp135[_pos++] = _v133.at(_i126, _i127, _i128);
        _pos = 0;
        for (int _i128 = 1; _i128 <= _l134.ext[2]; ++_i128)
          for (int _i127 = 1; _i127 <= _l134.ext[1]; ++_i127)
            for (int _i126 = 1; _i126 <= _l134.ext[0]; ++_i126)
              _l134.at(_i126, _i127, _i128) = _tmp135[_pos++];
      }
    } }
    { const auto _c136 = control.i_mcica_sampling;
    if (_c136 == ip_mcica_full_sampling) {
      {
        const auto _l144 = fview(cld.frac_cloudy);
        for (int _i137 = 1; _i137 <= _l144.ext[0]; ++_i137)
          _l144.at(_i137) = 1.0;
      }
    }
    else {
      n_subcol_fill = std::min<int>(dimen.nd_subcol_req, dimen.nd_subcol_gen);
      { const int _e145 = atm.n_profile;
      for (i = 1; i <= _e145; ++i) {
        if (((cld.n_subcol_cld(i) < n_subcol_fill) && (cld.n_subcol_cld(i) > 0))) {
          { const int _e146 = n_subcol_fill;
          for (j = (cld.n_subcol_cld(i) + 1); j <= _e146; ++j) {
            { const int _e147 = atm.n_layer;
            for (k = dimen.id_cloud_top; k <= _e147; ++k) {
              l = (j - cld.n_subcol_cld(i));
              {
                const auto _l155 = fview(cld.c_sub.sec<1>(IX(i), IX(k), IX(j), RG(cld.c_sub.lbound(4), cld.c_sub.ubound(4), 1)));
                for (int _i148 = 1; _i148 <= _l155.ext[0]; ++_i148)
                  _l155.at(_i148) = cld.c_sub(i, k, l, 1);
              }
            } }
          } }
        }
      } }
      {
        const auto _l164 = fview(cld.frac_cloudy);
        const auto _v163 = fview(cld.n_subcol_cld);
        for (int _i156 = 1; _i156 <= _l164.ext[0]; ++_i156)
          _l164.at(_i156) = (static_cast<double>(_v163.at(_i156)) / static_cast<double>(dimen.nd_subcol_gen));
      }
    }
    }
  }
}

}  // namespace lfric::physics
