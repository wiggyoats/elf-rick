// socrates_set_diag (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_diag.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/socrates_cloud_ext_diag.hpp"
#include "physics/socrates/socrates_cloud_abs_diag.hpp"
#include "physics/socrates/socrates_def_diag.hpp"
#include "physics/socrates/def_aer.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_bound.hpp"
#include "physics/socrates/def_cld.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_mcica.hpp"
#include "physics/socrates/def_out.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// set_diag (socrates_set_diag.f90 lines 26-1292)
void set_diag(strdiag& diag, strctrl& control, strdim& dimen, strspecdata& spectrum, stratm& atm, strcld& cld, strmcica& mcica_data, straer& aer, strbound& bound, strout& radout, strout& radout_clean, int n_profile, int n_layer, Fa<int, 1> profile_list_a, int* n_layer_stride_p, int* n_tile_p, Fa<double, 2> layer_heat_capacity_a, Fa<double, 1> layer_heat_capacity_1d_a, lg* l_invert_p, lg* l_profile_last_p) {
  using rad_pcf::ip_cloud_off;
  Fa<int, 1> profile_list = profile_list_a.rebase(1);
  Fa<double, 2> layer_heat_capacity = layer_heat_capacity_a.rebase(1, 1);
  Fa<double, 1> layer_heat_capacity_1d = layer_heat_capacity_1d_a.rebase(1);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list; list.allocate(1, n_profile);
  [[maybe_unused]] int layer_offset = uninit_value<int>();
  [[maybe_unused]] int level_offset = uninit_value<int>();
  [[maybe_unused]] int stride_layer = uninit_value<int>();
  [[maybe_unused]] lg l_last = 1;  // uninitialised logicals are .true. in the reference build
  [[maybe_unused]] Fal<double, 2> flux_divergence; flux_divergence.allocate(1, n_profile, 1, n_layer);
  auto sum_flux_channels = [&](Fa<double, 2> field_a, Fa<double, 3> field_channels_a, Fa<double, 1> surf_a, Fa<double, 1> toa_a) -> void {
    Fa<double, 2> field = field_a;
    Fa<double, 3> field_channels = field_channels_a;
    Fa<double, 1> surf = surf_a;
    Fa<double, 1> toa = toa_a;
    if ((field.p != nullptr)) {
      throw std::runtime_error("sum_flux_channels: lines 570-614 not ported (not run in the reference cases)");
    } else {
      if ((surf.p != nullptr)) {
        if ((surf.p != nullptr)) {
          { const int _e1 = n_profile;
          for (l = 1; l <= _e1; ++l) {
            surf(list(l)) = static_cast<double>([&]() { const auto _v9 = fview(field_channels.sec<1>(IX(l), IX(n_layer), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i2 = 1; _i2 <= _v9.ext[0]; ++_i2) { _acc = _acc + (_v9.at(_i2)); } return _acc; }());
          } }
        }
      }
      if ((toa.p != nullptr)) {
        if ((toa.p != nullptr)) {
          { const int _e10 = n_profile;
          for (l = 1; l <= _e10; ++l) {
            toa(list(l)) = static_cast<double>([&]() { const auto _v18 = fview(field_channels.sec<1>(IX(l), IX(0), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i11 = 1; _i11 <= _v18.ext[0]; ++_i11) { _acc = _acc + (_v18.at(_i11)); } return _acc; }());
          } }
        }
      }
    }
  };
  auto sum_tile_channels = [&](Fa<double, 2> field_a, Fa<double, 3> field_channels_a) -> void {
    Fa<double, 2> field = field_a;
    Fa<double, 3> field_channels = field_channels_a;
    [[maybe_unused]] int j = uninit_value<int>();
    if (((field.p != nullptr) && (n_tile_p != nullptr))) {
      if (l_last) {
        { const int _e19 = n_profile;
        for (l = 1; l <= _e19; ++l) {
          { const int _e20 = (*n_tile_p);
          for (i = 1; i <= _e20; ++i) {
            field(i, list(l)) = 0.0;
          } }
        } }
      } else {
        throw std::runtime_error("sum_tile_channels: lines 655-659 not ported (not run in the reference cases)");
      }
      if (control.l_tile) {
        if (l_last) {
          { const int _e21 = (*n_tile_p);
          for (i = 1; i <= _e21; ++i) {
            { const int _e22 = bound.n_point_tile;
            for (j = 1; j <= _e22; ++j) {
              l = bound.list_tile(j);
              field(i, list(l)) = static_cast<double>([&]() { const auto _v30 = fview(field_channels.sec<1>(IX(j), IX(i), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i23 = 1; _i23 <= _v30.ext[0]; ++_i23) { _acc = _acc + (_v30.at(_i23)); } return _acc; }());
            } }
          } }
        } else {
          throw std::runtime_error("sum_tile_channels: lines 671-677 not ported (not run in the reference cases)");
        }
      }
    }
  };
  auto set_flux_bands = [&](Fa<double, 3> field_a, Fa<double, 3> field_bands_a) -> void {
    Fa<double, 3> field = field_a;
    Fa<double, 3> field_bands = field_bands_a;
    [[maybe_unused]] int k_lower = uninit_value<int>();
    [[maybe_unused]] int k_upper = uninit_value<int>();
    [[maybe_unused]] int k_dim = uninit_value<int>();
    [[maybe_unused]] int i_lower = uninit_value<int>();
    [[maybe_unused]] int i_upper = uninit_value<int>();
    [[maybe_unused]] int i_dim = uninit_value<int>();
    if ((field.p != nullptr)) {
      throw std::runtime_error("set_flux_bands: lines 696-751 not ported (not run in the reference cases)");
    }
  };
  auto sum_surf_weight_bands = [&](Fa<double, 1> field_a, Fa<double, 3> field_bands_a) -> void {
    Fa<double, 1> field = field_a;
    Fa<double, 3> field_bands = field_bands_a;
    if ((field.p != nullptr)) {
      throw std::runtime_error("sum_surf_weight_bands: lines 766-776 not ported (not run in the reference cases)");
    }
  };
  auto set_cloud_prop = [&](Fa<double, 2> field_a, Fa<double, 2> cld_field1_a, Fa<double, 2> cld_field2_a, Fa<double, 2> cld_field3_a) -> void {
    Fa<double, 2> field = field_a;
    Fa<double, 2> cld_field1 = cld_field1_a.rebase(1, dimen.id_cloud_top);
    Fa<double, 2> cld_field2 = cld_field2_a.rebase(1, dimen.id_cloud_top);
    Fa<double, 2> cld_field3 = cld_field3_a.rebase(1, dimen.id_cloud_top);
    [[maybe_unused]] int i_lower = uninit_value<int>();
    [[maybe_unused]] int i_upper = uninit_value<int>();
    [[maybe_unused]] int i_dim = uninit_value<int>();
    throw std::runtime_error("set_cloud_prop: lines 850-918 not ported (not run in the reference cases)");
  };
  auto set_cloud_path = [&](Fa<double, 1> field_a, Fa<double, 2> d_mass_a, Fa<double, 2> cld_field1_a, Fa<double, 2> cld_field2_a, Fa<double, 2> cld_field3_a) -> void {
    Fa<double, 1> field = field_a;
    Fa<double, 2> d_mass = d_mass_a.rebase(1, 1);
    Fa<double, 2> cld_field1 = cld_field1_a.rebase(1, dimen.id_cloud_top);
    Fa<double, 2> cld_field2 = cld_field2_a.rebase(1, dimen.id_cloud_top);
    Fa<double, 2> cld_field3 = cld_field3_a.rebase(1, dimen.id_cloud_top);
    throw std::runtime_error("set_cloud_path: lines 934-941 not ported (not run in the reference cases)");
  };
  auto set_cloud_subcol = [&](Fa<double, 3> field_a, Fa<double, 3> cld_field_a) -> void {
    Fa<double, 3> field = field_a;
    Fa<double, 3> cld_field = cld_field_a.rebase(1, dimen.id_cloud_top, 1);
    [[maybe_unused]] int j_lower = uninit_value<int>();
    [[maybe_unused]] int j_upper = uninit_value<int>();
    [[maybe_unused]] int j_dim = uninit_value<int>();
    [[maybe_unused]] int j = uninit_value<int>();
    [[maybe_unused]] int i_lower = uninit_value<int>();
    [[maybe_unused]] int i_upper = uninit_value<int>();
    [[maybe_unused]] int i_dim = uninit_value<int>();
    throw std::runtime_error("set_cloud_subcol: lines 956-994 not ported (not run in the reference cases)");
  };
  auto set_layer_prop = [&](Fa<double, 2> field_a, Fa<double, 2> field_in_a) -> void {
    Fa<double, 2> field = field_a;
    Fa<double, 2> field_in = field_in_a;
    [[maybe_unused]] int i_lower = uninit_value<int>();
    [[maybe_unused]] int i_upper = uninit_value<int>();
    [[maybe_unused]] int i_dim = uninit_value<int>();
    throw std::runtime_error("set_layer_prop: lines 1008-1048 not ported (not run in the reference cases)");
  };
  auto set_3d_prop = [&](Fa<double, 3> field_a, Fa<double, 3> field_in_a) -> void {
    Fa<double, 3> field = field_a;
    Fa<double, 3> field_in = field_in_a;
    [[maybe_unused]] int k_lower = uninit_value<int>();
    [[maybe_unused]] int k_upper = uninit_value<int>();
    [[maybe_unused]] int k_dim = uninit_value<int>();
    [[maybe_unused]] int i_lower = uninit_value<int>();
    [[maybe_unused]] int i_upper = uninit_value<int>();
    [[maybe_unused]] int i_dim = uninit_value<int>();
    throw std::runtime_error("set_3d_prop: lines 1063-1111 not ported (not run in the reference cases)");
  };
  auto set_list_scalar = [&](Fa<double, 1> field_a, double scalar) -> void {
    Fa<double, 1> field = field_a;
    if ((field.p != nullptr)) {
      throw std::runtime_error("set_list_scalar: lines 1125-1127 not ported (not run in the reference cases)");
    }
  };
  auto set_layer_scalar = [&](Fa<double, 2> field_a, double scalar) -> void {
    Fa<double, 2> field = field_a;
    if ((field.p != nullptr)) {
      throw std::runtime_error("set_layer_scalar: lines 1143-1155 not ported (not run in the reference cases)");
    }
  };
  auto set_3d_scalar = [&](Fa<double, 3> field_a, double scalar) -> void {
    Fa<double, 3> field = field_a;
    [[maybe_unused]] int j = uninit_value<int>();
    if ((field.p != nullptr)) {
      throw std::runtime_error("set_3d_scalar: lines 1172-1188 not ported (not run in the reference cases)");
    }
  };
  auto set_aerosol_prop = [&](Fa<double, 3> field_a, Fa<double, 3> aer_field1_a, Fa<double, 3> aer_field2_a) -> void {
    Fa<double, 3> field = field_a;
    Fa<double, 3> aer_field1 = aer_field1_a;
    Fa<double, 3> aer_field2 = aer_field2_a;
    [[maybe_unused]] int k_lower = uninit_value<int>();
    [[maybe_unused]] int k_upper = uninit_value<int>();
    [[maybe_unused]] int k_dim = uninit_value<int>();
    [[maybe_unused]] int i_lower = uninit_value<int>();
    [[maybe_unused]] int i_upper = uninit_value<int>();
    [[maybe_unused]] int i_dim = uninit_value<int>();
    if ((field.p != nullptr)) {
      throw std::runtime_error("set_aerosol_prop: lines 1206-1287 not ported (not run in the reference cases)");
    }
  };
  auto sum_photol_channels = [&](Fa<double, 2> field_a, Fa<double, 4> field_channels_a, int i_pathway) -> void {
    Fa<double, 2> field = field_a;
    Fa<double, 4> field_channels = field_channels_a;
    [[maybe_unused]] Fal<double, 2> photol;
    throw std::runtime_error("sum_photol_channels: lines 793-805 not ported (not run in the reference cases)");
  };
  auto sum_photol_channels_all = [&](Fa<double, 3> field_a, Fa<double, 4> field_channels_a) -> void {
    Fa<double, 3> field = field_a;
    Fa<double, 4> field_channels = field_channels_a;
    [[maybe_unused]] Fal<double, 3> photol;
    if ((field.p != nullptr)) {
      throw std::runtime_error("sum_photol_channels_all: lines 821-833 not ported (not run in the reference cases)");
    }
  };
  if ((profile_list.p != nullptr)) {
    {
      const auto _l39 = fview(list);
      const auto _v38 = fview(profile_list.sec<1>(RG(1, n_profile, 1)));
      for (int _i31 = 1; _i31 <= _l39.ext[0]; ++_i31)
        _l39.at(_i31) = _v38.at(_i31);
    }
  } else {
    throw std::runtime_error("set_diag: lines 119-121 not ported (not run in the reference cases)");
  }
  layer_offset = 0;
  level_offset = 0;
  if ((l_invert_p != nullptr)) {
    if ((*l_invert_p)) {
      layer_offset = (n_layer + 1);
      level_offset = n_layer;
    }
  }
  if ((l_profile_last_p != nullptr)) {
    l_last = (*l_profile_last_p);
  } else {
    throw std::runtime_error("set_diag: lines 137-137 not ported (not run in the reference cases)");
  }
  if ((n_layer_stride_p != nullptr)) {
    stride_layer = (*n_layer_stride_p);
  } else {
    throw std::runtime_error("set_diag: lines 144-144 not ported (not run in the reference cases)");
  }
  if ((diag.heating_rate.p != nullptr)) {
    if (control.l_flux_div) {
      throw std::runtime_error("set_diag: lines 153-159 not ported (not run in the reference cases)");
    } else {
      { const int _e40 = n_layer;
      for (i = 1; i <= _e40; ++i) {
        ii = std::abs((layer_offset - i));
        { const int _e41 = n_profile;
        for (l = 1; l <= _e41; ++l) {
          flux_divergence(l, ii) = static_cast<double>(((([&]() { const auto _v49 = fview(radout.flux_down.sec<1>(IX(l), IX((i - 1)), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i42 = 1; _i42 <= _v49.ext[0]; ++_i42) { _acc = _acc + (_v49.at(_i42)); } return _acc; }() - [&]() { const auto _v57 = fview(radout.flux_down.sec<1>(IX(l), IX(i), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i50 = 1; _i50 <= _v57.ext[0]; ++_i50) { _acc = _acc + (_v57.at(_i50)); } return _acc; }()) + [&]() { const auto _v65 = fview(radout.flux_up.sec<1>(IX(l), IX(i), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i58 = 1; _i58 <= _v65.ext[0]; ++_i58) { _acc = _acc + (_v65.at(_i58)); } return _acc; }()) - [&]() { const auto _v73 = fview(radout.flux_up.sec<1>(IX(l), IX((i - 1)), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i66 = 1; _i66 <= _v73.ext[0]; ++_i66) { _acc = _acc + (_v73.at(_i66)); } return _acc; }()));
        } }
      } }
    }
    if ((layer_heat_capacity.p != nullptr)) {
      throw std::runtime_error("set_diag: lines 173-187 not ported (not run in the reference cases)");
    } else if ((layer_heat_capacity_1d.p != nullptr)) {
      if (l_last) {
        { const int _e74 = n_profile;
        for (l = 1; l <= _e74; ++l) {
          { const int _e75 = n_layer;
          for (i = 1; i <= _e75; ++i) {
            ll = ((stride_layer * ((list(l) - 1))) + i);
            diag.heating_rate(i, list(l)) = (flux_divergence(l, i) / layer_heat_capacity_1d(ll));
          } }
        } }
      } else {
        throw std::runtime_error("set_diag: lines 198-204 not ported (not run in the reference cases)");
      }
    } else {
      throw std::runtime_error("set_diag: lines 208-220 not ported (not run in the reference cases)");
    }
    if (l_last) {
      { const int _e76 = n_profile;
      for (l = 1; l <= _e76; ++l) {
        { const int _e77 = 0;
        for (i = diag.heating_rate.lbound(1); i <= _e77; ++i) {
          diag.heating_rate(i, list(l)) = 0.0;
        } }
        { const int _e78 = diag.heating_rate.ubound(1);
        for (i = (n_layer + 1); i <= _e78; ++i) {
          diag.heating_rate(i, list(l)) = 0.0;
        } }
      } }
    } else {
      throw std::runtime_error("set_diag: lines 233-242 not ported (not run in the reference cases)");
    }
  }
  sum_flux_channels(diag.flux_direct, radout.flux_direct, diag.flux_direct_surf, diag.flux_direct_toa);
  sum_flux_channels(diag.flux_down, radout.flux_down, diag.flux_down_surf, diag.flux_down_toa);
  sum_flux_channels(diag.flux_up, radout.flux_up, diag.flux_up_surf, diag.flux_up_toa);
  sum_flux_channels(diag.flux_direct_clear, radout.flux_direct_clear, diag.flux_direct_clear_surf, diag.flux_direct_clear_toa);
  sum_flux_channels(diag.flux_down_clear, radout.flux_down_clear, diag.flux_down_clear_surf, diag.flux_down_clear_toa);
  sum_flux_channels(diag.flux_up_clear, radout.flux_up_clear, diag.flux_up_clear_surf, diag.flux_up_clear_toa);
  sum_flux_channels(diag.flux_direct_clean, radout_clean.flux_direct, diag.flux_direct_clean_surf, diag.flux_direct_clean_toa);
  sum_flux_channels(diag.flux_down_clean, radout_clean.flux_down, diag.flux_down_clean_surf, diag.flux_down_clean_toa);
  sum_flux_channels(diag.flux_up_clean, radout_clean.flux_up, diag.flux_up_clean_surf, diag.flux_up_clean_toa);
  sum_flux_channels(diag.flux_direct_clear_clean, radout_clean.flux_direct_clear, diag.flux_direct_clear_clean_surf, diag.flux_direct_clear_clean_toa);
  sum_flux_channels(diag.flux_down_clear_clean, radout_clean.flux_down_clear, diag.flux_down_clear_clean_surf, diag.flux_down_clear_clean_toa);
  sum_flux_channels(diag.flux_up_clear_clean, radout_clean.flux_up_clear, diag.flux_up_clear_clean_surf, diag.flux_up_clear_clean_toa);
  sum_tile_channels(diag.flux_up_tile, radout.flux_up_tile);
  sum_tile_channels(diag.flux_up_blue_tile, radout.flux_up_blue_tile);
  if ((diag.flux_direct_blue_surf.p != nullptr)) {
    { const int _e79 = n_profile;
    for (l = 1; l <= _e79; ++l) {
      diag.flux_direct_blue_surf(list(l)) = static_cast<double>(radout.flux_direct_blue_surf(l));
    } }
  }
  if ((diag.flux_down_blue_surf.p != nullptr)) {
    { const int _e80 = n_profile;
    for (l = 1; l <= _e80; ++l) {
      diag.flux_down_blue_surf(list(l)) = static_cast<double>(radout.flux_down_blue_surf(l));
    } }
  }
  set_flux_bands(diag.flux_direct_band, radout.flux_direct_band);
  set_flux_bands(diag.flux_down_band, radout.flux_down_band);
  set_flux_bands(diag.flux_up_band, radout.flux_up_band);
  set_flux_bands(diag.flux_direct_clear_band, radout.flux_direct_clear_band);
  set_flux_bands(diag.flux_down_clear_band, radout.flux_down_clear_band);
  set_flux_bands(diag.flux_up_clear_band, radout.flux_up_clear_band);
  set_flux_bands(diag.flux_direct_clean_band, radout_clean.flux_direct_band);
  set_flux_bands(diag.flux_down_clean_band, radout_clean.flux_down_band);
  set_flux_bands(diag.flux_up_clean_band, radout_clean.flux_up_band);
  set_flux_bands(diag.flux_direct_clear_clean_band, radout_clean.flux_direct_clear_band);
  set_flux_bands(diag.flux_down_clear_clean_band, radout_clean.flux_down_clear_band);
  set_flux_bands(diag.flux_up_clear_clean_band, radout_clean.flux_up_clear_band);
  sum_surf_weight_bands(diag.flux_direct_uv_surf, radout.flux_direct_band);
  sum_surf_weight_bands(diag.flux_down_uv_surf, radout.flux_down_band);
  sum_surf_weight_bands(diag.flux_up_uv_surf, radout.flux_up_band);
  sum_surf_weight_bands(diag.flux_direct_uv_clear_surf, radout.flux_direct_clear_band);
  sum_surf_weight_bands(diag.flux_down_uv_clear_surf, radout.flux_down_clear_band);
  sum_surf_weight_bands(diag.flux_up_uv_clear_surf, radout.flux_up_clear_band);
  { const int _e81 = spectrum.photol.n_pathway;
  for (k = 1; k <= _e81; ++k) {
    sum_photol_channels(diag.photolysis(k).rate, radout.photolysis_rate, k);
    sum_photol_channels(diag.photolysis(k).rate_clear, radout.photolysis_rate_clear, k);
    sum_photol_channels(diag.photolysis(k).rate_clean, radout_clean.photolysis_rate, k);
    sum_photol_channels(diag.photolysis(k).rate_clear_clean, radout_clean.photolysis_rate_clear, k);
  } }
  sum_photol_channels_all(diag.photolysis_rate, radout.photolysis_rate);
  if ((diag.total_cloud_cover.p != nullptr)) {
    throw std::runtime_error("set_diag: lines 348-365 not ported (not run in the reference cases)");
  }
  if ((diag.n_subcol_cloud.p != nullptr)) {
    throw std::runtime_error("set_diag: lines 369-378 not ported (not run in the reference cases)");
  }
  if ((diag.total_cloud_fraction.p != nullptr)) {
    throw std::runtime_error("set_diag: lines 382-385 not ported (not run in the reference cases)");
  }
  set_layer_scalar(diag.liq_dim, 0.0);
  set_layer_scalar(diag.liq_incloud_mmr, 0.0);
  set_layer_scalar(diag.liq_mmr, 0.0);
  set_layer_scalar(diag.liq_frac, 0.0);
  set_layer_scalar(diag.liq_part_frac, 0.0);
  set_layer_scalar(diag.ice_dim, 0.0);
  set_layer_scalar(diag.ice_re, 0.0);
  set_layer_scalar(diag.ice_incloud_mmr, 0.0);
  set_layer_scalar(diag.ice_mmr, 0.0);
  set_layer_scalar(diag.ice_frac, 0.0);
  set_layer_scalar(diag.ice_part_frac, 0.0);
  set_layer_scalar(diag.liq_conv_dim, 0.0);
  set_layer_scalar(diag.liq_inconv_mmr, 0.0);
  set_layer_scalar(diag.liq_conv_mmr, 0.0);
  set_layer_scalar(diag.liq_conv_frac, 0.0);
  set_layer_scalar(diag.liq_conv_part_frac, 0.0);
  set_layer_scalar(diag.ice_conv_dim, 0.0);
  set_layer_scalar(diag.ice_conv_re, 0.0);
  set_layer_scalar(diag.ice_inconv_mmr, 0.0);
  set_layer_scalar(diag.ice_conv_mmr, 0.0);
  set_layer_scalar(diag.ice_conv_frac, 0.0);
  set_layer_scalar(diag.ice_conv_part_frac, 0.0);
  set_layer_scalar(diag.cloud_solar_extinction, 0.0);
  set_layer_scalar(diag.cloud_thermal_absorptivity, 0.0);
  set_list_scalar(diag.liq_path, 0.0);
  set_list_scalar(diag.ice_path, 0.0);
  set_list_scalar(diag.liq_conv_path, 0.0);
  set_list_scalar(diag.ice_conv_path, 0.0);
  set_3d_scalar(diag.liq_subcol_scaling, 0.0);
  set_3d_scalar(diag.ice_subcol_scaling, 0.0);
  if ((control.i_cloud_representation != ip_cloud_off)) {
    throw std::runtime_error("set_diag: lines 420-505 not ported (not run in the reference cases)");
  }
  if (((diag.cloud_top_liq_dim.p != nullptr) && (diag.cloud_top_liq_weight.p != nullptr))) {
    throw std::runtime_error("set_diag: lines 511-512 not ported (not run in the reference cases)");
  }
  if (((diag.cloud_top_warm_liq_dim.p != nullptr) && (diag.cloud_top_warm_liq_weight.p != nullptr))) {
    throw std::runtime_error("set_diag: lines 516-517 not ported (not run in the reference cases)");
  }
  if ((diag.cloud_absorptivity.p != nullptr)) set_layer_prop(diag.cloud_absorptivity, radout.cloud_absorptivity);
  if ((diag.cloud_weight_absorptivity.p != nullptr)) set_layer_prop(diag.cloud_weight_absorptivity, radout.cloud_weight_absorptivity);
  if ((diag.cloud_extinction.p != nullptr)) set_layer_prop(diag.cloud_extinction, radout.cloud_extinction);
  if ((diag.cloud_weight_extinction.p != nullptr)) set_layer_prop(diag.cloud_weight_extinction, radout.cloud_weight_extinction);
  if ((diag.cloud_solar_extinction.p != nullptr)) cloud_ext_diag(diag.cloud_solar_extinction, control, dimen, spectrum, atm, cld, list, layer_offset, l_last);
  if ((diag.cloud_thermal_absorptivity.p != nullptr)) cloud_abs_diag(diag.cloud_thermal_absorptivity, diag.cloud_absorptivity_wavelength, control, dimen, spectrum, atm, cld, list, layer_offset, l_last);
  set_aerosol_prop(diag.aerosol_optical_depth, radout.aerosol_absorption_band, radout.aerosol_scattering_band);
  set_aerosol_prop(diag.aerosol_scat_optical_depth, radout.aerosol_scattering_band, Fa<double, 3>());
  set_aerosol_prop(diag.aerosol_asymmetry_scat, radout.aerosol_asymmetry_band, Fa<double, 3>());
}

}  // namespace lfric::physics
