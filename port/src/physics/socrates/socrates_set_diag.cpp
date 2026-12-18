// socrates_set_diag (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_diag.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/rad_pcf.hpp"
#include "physics/socrates/socrates_cloud_level_diag.hpp"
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
  using rad_pcf::ip_mcica;
  using rad_pcf::ip_clcmp_st_water;
  using rad_pcf::ip_clcmp_st_ice;
  using rad_pcf::ip_clcmp_cnv_water;
  using rad_pcf::ip_clcmp_cnv_ice;
  using rad_pcf::ip_ice_adt;
  using rad_pcf::ip_ice_agg_de;
  using rad_pcf::ip_ice_agg_de_sun;
  using rad_pcf::ip_ice_baran;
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
      if (l_last) {
        { const int _e1 = n_layer;
        for (i = 0; i <= _e1; ++i) {
          ii = std::abs((level_offset - i));
          { const int _e2 = n_profile;
          for (l = 1; l <= _e2; ++l) {
            field(ii, list(l)) = static_cast<double>([&]() { const auto _v10 = fview(field_channels.sec<1>(IX(l), IX(i), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i3 = 1; _i3 <= _v10.ext[0]; ++_i3) { _acc = _acc + (_v10.at(_i3)); } return _acc; }());
          } }
        } }
        if ((surf.p != nullptr)) {
          if ((surf.p != nullptr)) {
            { const int _e11 = n_profile;
            for (l = 1; l <= _e11; ++l) {
              surf(list(l)) = field(std::abs((level_offset - n_layer)), list(l));
            } }
          }
        }
        if ((toa.p != nullptr)) {
          if ((toa.p != nullptr)) {
            { const int _e12 = n_profile;
            for (l = 1; l <= _e12; ++l) {
              toa(list(l)) = field(std::abs(level_offset), list(l));
            } }
          }
        }
      } else {
        { const int _e13 = n_layer;
        for (i = 0; i <= _e13; ++i) {
          ii = std::abs((level_offset - i));
          { const int _e14 = n_profile;
          for (l = 1; l <= _e14; ++l) {
            field(list(l), ii) = static_cast<double>([&]() { const auto _v22 = fview(field_channels.sec<1>(IX(l), IX(i), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i15 = 1; _i15 <= _v22.ext[0]; ++_i15) { _acc = _acc + (_v22.at(_i15)); } return _acc; }());
          } }
        } }
        if ((surf.p != nullptr)) {
          if ((surf.p != nullptr)) {
            { const int _e23 = n_profile;
            for (l = 1; l <= _e23; ++l) {
              surf(list(l)) = field(list(l), std::abs((level_offset - n_layer)));
            } }
          }
        }
        if ((toa.p != nullptr)) {
          if ((toa.p != nullptr)) {
            { const int _e24 = n_profile;
            for (l = 1; l <= _e24; ++l) {
              toa(list(l)) = field(list(l), std::abs(level_offset));
            } }
          }
        }
      }
    } else {
      if ((surf.p != nullptr)) {
        if ((surf.p != nullptr)) {
          { const int _e25 = n_profile;
          for (l = 1; l <= _e25; ++l) {
            surf(list(l)) = static_cast<double>([&]() { const auto _v33 = fview(field_channels.sec<1>(IX(l), IX(n_layer), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i26 = 1; _i26 <= _v33.ext[0]; ++_i26) { _acc = _acc + (_v33.at(_i26)); } return _acc; }());
          } }
        }
      }
      if ((toa.p != nullptr)) {
        if ((toa.p != nullptr)) {
          { const int _e34 = n_profile;
          for (l = 1; l <= _e34; ++l) {
            toa(list(l)) = static_cast<double>([&]() { const auto _v42 = fview(field_channels.sec<1>(IX(l), IX(0), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i35 = 1; _i35 <= _v42.ext[0]; ++_i35) { _acc = _acc + (_v42.at(_i35)); } return _acc; }());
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
        { const int _e43 = n_profile;
        for (l = 1; l <= _e43; ++l) {
          { const int _e44 = (*n_tile_p);
          for (i = 1; i <= _e44; ++i) {
            field(i, list(l)) = 0.0;
          } }
        } }
      } else {
        { const int _e45 = (*n_tile_p);
        for (i = 1; i <= _e45; ++i) {
          { const int _e46 = n_profile;
          for (l = 1; l <= _e46; ++l) {
            field(list(l), i) = 0.0;
          } }
        } }
      }
      if (control.l_tile) {
        if (l_last) {
          { const int _e47 = (*n_tile_p);
          for (i = 1; i <= _e47; ++i) {
            { const int _e48 = bound.n_point_tile;
            for (j = 1; j <= _e48; ++j) {
              l = bound.list_tile(j);
              field(i, list(l)) = static_cast<double>([&]() { const auto _v56 = fview(field_channels.sec<1>(IX(j), IX(i), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i49 = 1; _i49 <= _v56.ext[0]; ++_i49) { _acc = _acc + (_v56.at(_i49)); } return _acc; }());
            } }
          } }
        } else {
          { const int _e57 = (*n_tile_p);
          for (i = 1; i <= _e57; ++i) {
            { const int _e58 = bound.n_point_tile;
            for (j = 1; j <= _e58; ++j) {
              l = bound.list_tile(j);
              field(list(l), i) = static_cast<double>([&]() { const auto _v66 = fview(field_channels.sec<1>(IX(j), IX(i), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i59 = 1; _i59 <= _v66.ext[0]; ++_i59) { _acc = _acc + (_v66.at(_i59)); } return _acc; }());
            } }
          } }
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
      if (l_last) {
        i_dim = 1;
        k_dim = 2;
      } else {
        i_dim = 2;
        k_dim = 3;
      }
      k_lower = std::max<int>(field.lbound(k_dim), 1);
      k_upper = std::min<int>(field.ubound(k_dim), spectrum.basic.n_band);
      i_lower = std::max<int>(field.lbound(i_dim), 0);
      i_upper = std::min<int>(field.ubound(i_dim), n_layer);
      if (l_last) {
        { const int _e67 = n_profile;
        for (l = 1; l <= _e67; ++l) {
          { const int _e68 = k_upper;
          for (k = k_lower; k <= _e68; ++k) {
            { const int _e69 = (i_lower - 1);
            for (i = field.lbound(i_dim); i <= _e69; ++i) {
              field(i, k, list(l)) = 0.0;
            } }
            { const int _e70 = field.ubound(i_dim);
            for (i = (i_upper + 1); i <= _e70; ++i) {
              field(i, k, list(l)) = 0.0;
            } }
          } }
        } }
      } else {
        { const int _e71 = k_upper;
        for (k = k_lower; k <= _e71; ++k) {
          { const int _e72 = (i_lower - 1);
          for (i = field.lbound(i_dim); i <= _e72; ++i) {
            { const int _e73 = n_profile;
            for (l = 1; l <= _e73; ++l) {
              field(list(l), i, k) = 0.0;
            } }
          } }
          { const int _e74 = field.ubound(i_dim);
          for (i = (i_upper + 1); i <= _e74; ++i) {
            { const int _e75 = n_profile;
            for (l = 1; l <= _e75; ++l) {
              field(list(l), i, k) = 0.0;
            } }
          } }
        } }
      }
      if (l_last) {
        { const int _e76 = k_upper;
        for (k = k_lower; k <= _e76; ++k) {
          { const int _e77 = i_upper;
          for (i = i_lower; i <= _e77; ++i) {
            ii = std::abs((level_offset - i));
            { const int _e78 = n_profile;
            for (l = 1; l <= _e78; ++l) {
              field(i, k, list(l)) = static_cast<double>(field_bands(l, ii, k));
            } }
          } }
        } }
      } else {
        { const int _e79 = k_upper;
        for (k = k_lower; k <= _e79; ++k) {
          { const int _e80 = i_upper;
          for (i = i_lower; i <= _e80; ++i) {
            ii = std::abs((level_offset - i));
            { const int _e81 = n_profile;
            for (l = 1; l <= _e81; ++l) {
              field(list(l), i, k) = static_cast<double>(field_bands(l, ii, k));
            } }
          } }
        } }
      }
    }
  };
  auto sum_surf_weight_bands = [&](Fa<double, 1> field_a, Fa<double, 3> field_bands_a) -> void {
    Fa<double, 1> field = field_a;
    Fa<double, 3> field_bands = field_bands_a;
    if ((field.p != nullptr)) {
      { const int _e82 = n_profile;
      for (l = 1; l <= _e82; ++l) {
        field(list(l)) = 0.0;
      } }
      { const int _e83 = spectrum.basic.n_band;
      for (k = 1; k <= _e83; ++k) {
        if ((control.weight_diag(k) > 0.0)) {
          { const int _e84 = n_profile;
          for (l = 1; l <= _e84; ++l) {
            field(list(l)) = (field(list(l)) + static_cast<double>((control.weight_diag(k) * field_bands(l, n_layer, k))));
          } }
        }
      } }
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
    if ((field.p != nullptr)) {
      if (l_last) {
        i_dim = 1;
      } else {
        i_dim = 2;
      }
      if ((layer_offset == (n_layer + 1))) {
        i_lower = std::max<int>(((n_layer + 1) - field.ubound(i_dim)), dimen.id_cloud_top);
        i_upper = std::min<int>(((n_layer + 1) - field.lbound(i_dim)), n_layer);
      } else {
        i_lower = std::max<int>(field.lbound(i_dim), dimen.id_cloud_top);
        i_upper = std::min<int>(field.ubound(i_dim), n_layer);
      }
      if (((cld_field2.p != nullptr) && (cld_field3.p != nullptr))) {
        if (l_last) {
          { const int _e85 = i_upper;
          for (i = i_lower; i <= _e85; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e86 = n_profile;
            for (l = 1; l <= _e86; ++l) {
              field(ii, list(l)) = static_cast<double>(((cld_field1(l, i) * cld_field2(l, i)) * cld_field3(l, i)));
            } }
          } }
        } else {
          { const int _e87 = i_upper;
          for (i = i_lower; i <= _e87; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e88 = n_profile;
            for (l = 1; l <= _e88; ++l) {
              field(list(l), ii) = static_cast<double>(((cld_field1(l, i) * cld_field2(l, i)) * cld_field3(l, i)));
            } }
          } }
        }
      } else if ((cld_field2.p != nullptr)) {
        if (l_last) {
          { const int _e89 = i_upper;
          for (i = i_lower; i <= _e89; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e90 = n_profile;
            for (l = 1; l <= _e90; ++l) {
              field(ii, list(l)) = static_cast<double>((cld_field1(l, i) * cld_field2(l, i)));
            } }
          } }
        } else {
          { const int _e91 = i_upper;
          for (i = i_lower; i <= _e91; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e92 = n_profile;
            for (l = 1; l <= _e92; ++l) {
              field(list(l), ii) = static_cast<double>((cld_field1(l, i) * cld_field2(l, i)));
            } }
          } }
        }
      } else {
        if (l_last) {
          { const int _e93 = i_upper;
          for (i = i_lower; i <= _e93; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e94 = n_profile;
            for (l = 1; l <= _e94; ++l) {
              field(ii, list(l)) = static_cast<double>(cld_field1(l, i));
            } }
          } }
        } else {
          { const int _e95 = i_upper;
          for (i = i_lower; i <= _e95; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e96 = n_profile;
            for (l = 1; l <= _e96; ++l) {
              field(list(l), ii) = static_cast<double>(cld_field1(l, i));
            } }
          } }
        }
      }
    }
  };
  auto set_cloud_path = [&](Fa<double, 1> field_a, Fa<double, 2> d_mass_a, Fa<double, 2> cld_field1_a, Fa<double, 2> cld_field2_a, Fa<double, 2> cld_field3_a) -> void {
    Fa<double, 1> field = field_a;
    Fa<double, 2> d_mass = d_mass_a.rebase(1, 1);
    Fa<double, 2> cld_field1 = cld_field1_a.rebase(1, dimen.id_cloud_top);
    Fa<double, 2> cld_field2 = cld_field2_a.rebase(1, dimen.id_cloud_top);
    Fa<double, 2> cld_field3 = cld_field3_a.rebase(1, dimen.id_cloud_top);
    if ((field.p != nullptr)) {
      { const int _e97 = n_layer;
      for (i = dimen.id_cloud_top; i <= _e97; ++i) {
        { const int _e98 = n_profile;
        for (l = 1; l <= _e98; ++l) {
          field(list(l)) = (field(list(l)) + static_cast<double>((((d_mass(l, i) * cld_field1(l, i)) * cld_field2(l, i)) * cld_field3(l, i))));
        } }
      } }
    }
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
    if ((field.p != nullptr)) {
      if (l_last) {
        i_dim = 1;
        j_dim = 2;
      } else {
        i_dim = 2;
        j_dim = 3;
      }
      j_lower = std::max<int>(field.lbound(j_dim), 1);
      j_upper = std::min<int>(field.ubound(j_dim), dimen.nd_subcol_gen);
      if ((layer_offset == (n_layer + 1))) {
        i_lower = std::max<int>(((n_layer + 1) - field.ubound(i_dim)), dimen.id_cloud_top);
        i_upper = std::min<int>(((n_layer + 1) - field.lbound(i_dim)), n_layer);
      } else {
        i_lower = std::max<int>(field.lbound(i_dim), dimen.id_cloud_top);
        i_upper = std::min<int>(field.ubound(i_dim), n_layer);
      }
      if (l_last) {
        { const int _e99 = j_upper;
        for (j = j_lower; j <= _e99; ++j) {
          { const int _e100 = i_upper;
          for (i = i_lower; i <= _e100; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e101 = n_profile;
            for (l = 1; l <= _e101; ++l) {
              field(ii, j, list(l)) = static_cast<double>(cld_field(l, i, j));
            } }
          } }
        } }
      } else {
        { const int _e102 = j_upper;
        for (j = j_lower; j <= _e102; ++j) {
          { const int _e103 = i_upper;
          for (i = i_lower; i <= _e103; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e104 = n_profile;
            for (l = 1; l <= _e104; ++l) {
              field(list(l), ii, j) = static_cast<double>(cld_field(l, i, j));
            } }
          } }
        } }
      }
    }
  };
  auto set_layer_prop = [&](Fa<double, 2> field_a, Fa<double, 2> field_in_a) -> void {
    Fa<double, 2> field = field_a;
    Fa<double, 2> field_in = field_in_a;
    [[maybe_unused]] int i_lower = uninit_value<int>();
    [[maybe_unused]] int i_upper = uninit_value<int>();
    [[maybe_unused]] int i_dim = uninit_value<int>();
    if ((field.p != nullptr)) {
      if (l_last) {
        i_dim = 1;
      } else {
        i_dim = 2;
      }
      i_lower = std::max<int>(field.lbound(i_dim), 1);
      i_upper = std::min<int>(field.ubound(i_dim), n_layer);
      if (l_last) {
        { const int _e105 = n_profile;
        for (l = 1; l <= _e105; ++l) {
          { const int _e106 = (i_lower - 1);
          for (i = field.lbound(i_dim); i <= _e106; ++i) {
            field(i, list(l)) = 0.0;
          } }
          { const int _e107 = i_upper;
          for (i = i_lower; i <= _e107; ++i) {
            ii = std::abs((layer_offset - i));
            field(i, list(l)) = static_cast<double>(field_in(l, ii));
          } }
          { const int _e108 = field.ubound(i_dim);
          for (i = (i_upper + 1); i <= _e108; ++i) {
            field(i, list(l)) = 0.0;
          } }
        } }
      } else {
        { const int _e109 = (i_lower - 1);
        for (i = field.lbound(i_dim); i <= _e109; ++i) {
          { const int _e110 = n_profile;
          for (l = 1; l <= _e110; ++l) {
            field(list(l), i) = 0.0;
          } }
        } }
        { const int _e111 = i_upper;
        for (i = i_lower; i <= _e111; ++i) {
          ii = std::abs((layer_offset - i));
          { const int _e112 = n_profile;
          for (l = 1; l <= _e112; ++l) {
            field(list(l), i) = static_cast<double>(field_in(l, ii));
          } }
        } }
        { const int _e113 = field.ubound(i_dim);
        for (i = (i_upper + 1); i <= _e113; ++i) {
          { const int _e114 = n_profile;
          for (l = 1; l <= _e114; ++l) {
            field(list(l), i) = 0.0;
          } }
        } }
      }
    }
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
    if ((field.p != nullptr)) {
      if (l_last) {
        i_dim = 1;
        k_dim = 2;
      } else {
        i_dim = 2;
        k_dim = 3;
      }
      k_lower = std::max<int>(field.lbound(k_dim), 1);
      k_upper = std::min<int>(field.ubound(k_dim), fsize(field_in, 3));
      i_lower = std::max<int>(field.lbound(i_dim), 1);
      i_upper = std::min<int>(field.ubound(i_dim), n_layer);
      if (l_last) {
        { const int _e115 = n_profile;
        for (l = 1; l <= _e115; ++l) {
          { const int _e116 = k_upper;
          for (k = k_lower; k <= _e116; ++k) {
            { const int _e117 = (i_lower - 1);
            for (i = field.lbound(i_dim); i <= _e117; ++i) {
              field(i, k, list(l)) = 0.0;
            } }
            { const int _e118 = i_upper;
            for (i = i_lower; i <= _e118; ++i) {
              ii = std::abs((layer_offset - i));
              field(i, k, list(l)) = static_cast<double>(field_in(l, ii, k));
            } }
            { const int _e119 = field.ubound(i_dim);
            for (i = (i_upper + 1); i <= _e119; ++i) {
              field(i, k, list(l)) = 0.0;
            } }
          } }
        } }
      } else {
        { const int _e120 = k_upper;
        for (k = k_lower; k <= _e120; ++k) {
          { const int _e121 = (i_lower - 1);
          for (i = field.lbound(i_dim); i <= _e121; ++i) {
            { const int _e122 = n_profile;
            for (l = 1; l <= _e122; ++l) {
              field(list(l), i, k) = 0.0;
            } }
          } }
          { const int _e123 = i_upper;
          for (i = i_lower; i <= _e123; ++i) {
            ii = std::abs((layer_offset - i));
            { const int _e124 = n_profile;
            for (l = 1; l <= _e124; ++l) {
              field(list(l), i, k) = static_cast<double>(field_in(l, ii, k));
            } }
          } }
          { const int _e125 = field.ubound(i_dim);
          for (i = (i_upper + 1); i <= _e125; ++i) {
            { const int _e126 = n_profile;
            for (l = 1; l <= _e126; ++l) {
              field(list(l), i, k) = 0.0;
            } }
          } }
        } }
      }
    }
  };
  auto set_list_scalar = [&](Fa<double, 1> field_a, double scalar) -> void {
    Fa<double, 1> field = field_a;
    if ((field.p != nullptr)) {
      { const int _e127 = n_profile;
      for (l = 1; l <= _e127; ++l) {
        field(list(l)) = scalar;
      } }
    }
  };
  auto set_layer_scalar = [&](Fa<double, 2> field_a, double scalar) -> void {
    Fa<double, 2> field = field_a;
    if ((field.p != nullptr)) {
      if (l_last) {
        { const int _e128 = n_profile;
        for (l = 1; l <= _e128; ++l) {
          { const int _e129 = field.ubound(1);
          for (i = field.lbound(1); i <= _e129; ++i) {
            field(i, list(l)) = scalar;
          } }
        } }
      } else {
        { const int _e130 = field.ubound(2);
        for (i = field.lbound(2); i <= _e130; ++i) {
          { const int _e131 = n_profile;
          for (l = 1; l <= _e131; ++l) {
            field(list(l), i) = scalar;
          } }
        } }
      }
    }
  };
  auto set_3d_scalar = [&](Fa<double, 3> field_a, double scalar) -> void {
    Fa<double, 3> field = field_a;
    [[maybe_unused]] int j = uninit_value<int>();
    if ((field.p != nullptr)) {
      if (l_last) {
        { const int _e132 = n_profile;
        for (l = 1; l <= _e132; ++l) {
          { const int _e133 = field.ubound(2);
          for (j = field.lbound(2); j <= _e133; ++j) {
            { const int _e134 = field.ubound(1);
            for (i = field.lbound(1); i <= _e134; ++i) {
              field(i, j, list(l)) = scalar;
            } }
          } }
        } }
      } else {
        { const int _e135 = field.ubound(3);
        for (j = field.lbound(3); j <= _e135; ++j) {
          { const int _e136 = field.ubound(2);
          for (i = field.lbound(2); i <= _e136; ++i) {
            { const int _e137 = n_profile;
            for (l = 1; l <= _e137; ++l) {
              field(list(l), i, j) = scalar;
            } }
          } }
        } }
      }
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
      if (l_last) {
        i_dim = 1;
        k_dim = 2;
      } else {
        i_dim = 2;
        k_dim = 3;
      }
      k_lower = std::max<int>(field.lbound(k_dim), 1);
      k_upper = std::min<int>(field.ubound(k_dim), spectrum.basic.n_band);
      i_lower = std::max<int>(field.lbound(i_dim), 1);
      i_upper = std::min<int>(field.ubound(i_dim), n_layer);
      if (l_last) {
        { const int _e138 = n_profile;
        for (l = 1; l <= _e138; ++l) {
          { const int _e139 = k_upper;
          for (k = k_lower; k <= _e139; ++k) {
            { const int _e140 = (i_lower - 1);
            for (i = field.lbound(i_dim); i <= _e140; ++i) {
              field(i, k, list(l)) = 0.0;
            } }
            { const int _e141 = field.ubound(i_dim);
            for (i = (i_upper + 1); i <= _e141; ++i) {
              field(i, k, list(l)) = 0.0;
            } }
          } }
        } }
      } else {
        { const int _e142 = k_upper;
        for (k = k_lower; k <= _e142; ++k) {
          { const int _e143 = (i_lower - 1);
          for (i = field.lbound(i_dim); i <= _e143; ++i) {
            { const int _e144 = n_profile;
            for (l = 1; l <= _e144; ++l) {
              field(list(l), i, k) = 0.0;
            } }
          } }
          { const int _e145 = field.ubound(i_dim);
          for (i = (i_upper + 1); i <= _e145; ++i) {
            { const int _e146 = n_profile;
            for (l = 1; l <= _e146; ++l) {
              field(list(l), i, k) = 0.0;
            } }
          } }
        } }
      }
      if ((aer_field2.p != nullptr)) {
        if (l_last) {
          { const int _e147 = k_upper;
          for (k = k_lower; k <= _e147; ++k) {
            { const int _e148 = i_upper;
            for (i = i_lower; i <= _e148; ++i) {
              ii = std::abs((layer_offset - i));
              { const int _e149 = n_profile;
              for (l = 1; l <= _e149; ++l) {
                field(i, k, list(l)) = static_cast<double>((((aer_field1(l, ii, k) + aer_field2(l, ii, k))) * atm.mass(l, ii)));
              } }
            } }
          } }
        } else {
          { const int _e150 = k_upper;
          for (k = k_lower; k <= _e150; ++k) {
            { const int _e151 = i_upper;
            for (i = i_lower; i <= _e151; ++i) {
              ii = std::abs((layer_offset - i));
              { const int _e152 = n_profile;
              for (l = 1; l <= _e152; ++l) {
                field(list(l), i, k) = static_cast<double>((((aer_field1(l, ii, k) + aer_field2(l, ii, k))) * atm.mass(l, ii)));
              } }
            } }
          } }
        }
      } else {
        if (l_last) {
          { const int _e153 = k_upper;
          for (k = k_lower; k <= _e153; ++k) {
            { const int _e154 = i_upper;
            for (i = i_lower; i <= _e154; ++i) {
              ii = std::abs((layer_offset - i));
              { const int _e155 = n_profile;
              for (l = 1; l <= _e155; ++l) {
                field(i, k, list(l)) = static_cast<double>((aer_field1(l, ii, k) * atm.mass(l, ii)));
              } }
            } }
          } }
        } else {
          { const int _e156 = k_upper;
          for (k = k_lower; k <= _e156; ++k) {
            { const int _e157 = i_upper;
            for (i = i_lower; i <= _e157; ++i) {
              ii = std::abs((layer_offset - i));
              { const int _e158 = n_profile;
              for (l = 1; l <= _e158; ++l) {
                field(list(l), i, k) = static_cast<double>((aer_field1(l, ii, k) * atm.mass(l, ii)));
              } }
            } }
          } }
        }
      }
    }
  };
  auto sum_photol_channels = [&](Fa<double, 2> field_a, Fa<double, 4> field_channels_a, int i_pathway) -> void {
    Fa<double, 2> field = field_a;
    Fa<double, 4> field_channels = field_channels_a;
    [[maybe_unused]] Fal<double, 2> photol;
    if ((field.p != nullptr)) {
      photol.allocate(1, n_profile, 1, n_layer);
      {
        const auto _l166 = fview(photol);
        for (int _i160 = 1; _i160 <= _l166.ext[1]; ++_i160)
          for (int _i159 = 1; _i159 <= _l166.ext[0]; ++_i159)
            _l166.at(_i159, _i160) = 0.0;
      }
      { const int _e167 = control.n_channel;
      for (j = 1; j <= _e167; ++j) {
        { const int _e168 = n_layer;
        for (i = 1; i <= _e168; ++i) {
          { const int _e169 = n_profile;
          for (l = 1; l <= _e169; ++l) {
            photol(l, i) = (photol(l, i) + field_channels(l, i, i_pathway, j));
          } }
        } }
      } }
      set_layer_prop(field, photol);
      photol.deallocate();
    }
  };
  auto sum_photol_channels_all = [&](Fa<double, 3> field_a, Fa<double, 4> field_channels_a) -> void {
    Fa<double, 3> field = field_a;
    Fa<double, 4> field_channels = field_channels_a;
    [[maybe_unused]] Fal<double, 3> photol;
    if ((field.p != nullptr)) {
      photol.allocate(1, n_profile, 1, n_layer, 1, spectrum.photol.n_pathway);
      {
        const auto _l177 = fview(photol);
        for (int _i172 = 1; _i172 <= _l177.ext[2]; ++_i172)
          for (int _i171 = 1; _i171 <= _l177.ext[1]; ++_i171)
            for (int _i170 = 1; _i170 <= _l177.ext[0]; ++_i170)
              _l177.at(_i170, _i171, _i172) = 0.0;
      }
      { const int _e178 = control.n_channel;
      for (j = 1; j <= _e178; ++j) {
        { const int _e179 = spectrum.photol.n_pathway;
        for (k = 1; k <= _e179; ++k) {
          { const int _e180 = n_layer;
          for (i = 1; i <= _e180; ++i) {
            { const int _e181 = n_profile;
            for (l = 1; l <= _e181; ++l) {
              photol(l, i, k) = (photol(l, i, k) + field_channels(l, i, k, j));
            } }
          } }
        } }
      } }
      set_3d_prop(field, photol);
      photol.deallocate();
    }
  };
  if ((profile_list.p != nullptr)) {
    {
      const auto _l190 = fview(list);
      const auto _v189 = fview(profile_list.sec<1>(RG(1, n_profile, 1)));
      for (int _i182 = 1; _i182 <= _l190.ext[0]; ++_i182)
        _l190.at(_i182) = _v189.at(_i182);
    }
  } else {
    { const int _e191 = n_profile;
    for (l = 1; l <= _e191; ++l) {
      list(l) = l;
    } }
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
    l_last = false;
  }
  if ((n_layer_stride_p != nullptr)) {
    stride_layer = (*n_layer_stride_p);
  } else {
    stride_layer = n_layer;
  }
  if ((diag.heating_rate.p != nullptr)) {
    if (control.l_flux_div) {
      { const int _e192 = n_layer;
      for (i = 1; i <= _e192; ++i) {
        ii = std::abs((layer_offset - i));
        { const int _e193 = n_profile;
        for (l = 1; l <= _e193; ++l) {
          flux_divergence(l, ii) = static_cast<double>([&]() { const auto _v201 = fview(radout.flux_div.sec<1>(IX(l), IX(i), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i194 = 1; _i194 <= _v201.ext[0]; ++_i194) { _acc = _acc + (_v201.at(_i194)); } return _acc; }());
        } }
      } }
    } else {
      { const int _e202 = n_layer;
      for (i = 1; i <= _e202; ++i) {
        ii = std::abs((layer_offset - i));
        { const int _e203 = n_profile;
        for (l = 1; l <= _e203; ++l) {
          flux_divergence(l, ii) = static_cast<double>(((([&]() { const auto _v211 = fview(radout.flux_down.sec<1>(IX(l), IX((i - 1)), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i204 = 1; _i204 <= _v211.ext[0]; ++_i204) { _acc = _acc + (_v211.at(_i204)); } return _acc; }() - [&]() { const auto _v219 = fview(radout.flux_down.sec<1>(IX(l), IX(i), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i212 = 1; _i212 <= _v219.ext[0]; ++_i212) { _acc = _acc + (_v219.at(_i212)); } return _acc; }()) + [&]() { const auto _v227 = fview(radout.flux_up.sec<1>(IX(l), IX(i), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i220 = 1; _i220 <= _v227.ext[0]; ++_i220) { _acc = _acc + (_v227.at(_i220)); } return _acc; }()) - [&]() { const auto _v235 = fview(radout.flux_up.sec<1>(IX(l), IX((i - 1)), RG(1, control.n_channel, 1))); double _acc = double(0); for (int _i228 = 1; _i228 <= _v235.ext[0]; ++_i228) { _acc = _acc + (_v235.at(_i228)); } return _acc; }()));
        } }
      } }
    }
    if ((layer_heat_capacity.p != nullptr)) {
      if (l_last) {
        { const int _e236 = n_layer;
        for (i = 1; i <= _e236; ++i) {
          { const int _e237 = n_profile;
          for (l = 1; l <= _e237; ++l) {
            diag.heating_rate(i, list(l)) = (flux_divergence(l, i) / layer_heat_capacity(i, list(l)));
          } }
        } }
      } else {
        { const int _e238 = n_layer;
        for (i = 1; i <= _e238; ++i) {
          { const int _e239 = n_profile;
          for (l = 1; l <= _e239; ++l) {
            diag.heating_rate(list(l), i) = (flux_divergence(l, i) / layer_heat_capacity(list(l), i));
          } }
        } }
      }
    } else if ((layer_heat_capacity_1d.p != nullptr)) {
      if (l_last) {
        { const int _e240 = n_profile;
        for (l = 1; l <= _e240; ++l) {
          { const int _e241 = n_layer;
          for (i = 1; i <= _e241; ++i) {
            ll = ((stride_layer * ((list(l) - 1))) + i);
            diag.heating_rate(i, list(l)) = (flux_divergence(l, i) / layer_heat_capacity_1d(ll));
          } }
        } }
      } else {
        { const int _e242 = n_layer;
        for (i = 1; i <= _e242; ++i) {
          { const int _e243 = n_profile;
          for (l = 1; l <= _e243; ++l) {
            ll = ((n_profile * ((i - 1))) + list(l));
            diag.heating_rate(list(l), i) = (flux_divergence(l, i) / layer_heat_capacity_1d(ll));
          } }
        } }
      }
    } else {
      if (l_last) {
        { const int _e244 = n_layer;
        for (i = 1; i <= _e244; ++i) {
          { const int _e245 = n_profile;
          for (l = 1; l <= _e245; ++l) {
            diag.heating_rate(i, list(l)) = flux_divergence(l, i);
          } }
        } }
      } else {
        { const int _e246 = n_layer;
        for (i = 1; i <= _e246; ++i) {
          { const int _e247 = n_profile;
          for (l = 1; l <= _e247; ++l) {
            diag.heating_rate(list(l), i) = flux_divergence(l, i);
          } }
        } }
      }
    }
    if (l_last) {
      { const int _e248 = n_profile;
      for (l = 1; l <= _e248; ++l) {
        { const int _e249 = 0;
        for (i = diag.heating_rate.lbound(1); i <= _e249; ++i) {
          diag.heating_rate(i, list(l)) = 0.0;
        } }
        { const int _e250 = diag.heating_rate.ubound(1);
        for (i = (n_layer + 1); i <= _e250; ++i) {
          diag.heating_rate(i, list(l)) = 0.0;
        } }
      } }
    } else {
      { const int _e251 = 0;
      for (i = diag.heating_rate.lbound(2); i <= _e251; ++i) {
        { const int _e252 = n_profile;
        for (l = 1; l <= _e252; ++l) {
          diag.heating_rate(list(l), i) = 0.0;
        } }
      } }
      { const int _e253 = diag.heating_rate.ubound(2);
      for (i = (n_layer + 1); i <= _e253; ++i) {
        { const int _e254 = n_profile;
        for (l = 1; l <= _e254; ++l) {
          diag.heating_rate(list(l), i) = 0.0;
        } }
      } }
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
    { const int _e255 = n_profile;
    for (l = 1; l <= _e255; ++l) {
      diag.flux_direct_blue_surf(list(l)) = static_cast<double>(radout.flux_direct_blue_surf(l));
    } }
  }
  if ((diag.flux_down_blue_surf.p != nullptr)) {
    { const int _e256 = n_profile;
    for (l = 1; l <= _e256; ++l) {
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
  { const int _e257 = spectrum.photol.n_pathway;
  for (k = 1; k <= _e257; ++k) {
    sum_photol_channels(diag.photolysis(k).rate, radout.photolysis_rate, k);
    sum_photol_channels(diag.photolysis(k).rate_clear, radout.photolysis_rate_clear, k);
    sum_photol_channels(diag.photolysis(k).rate_clean, radout_clean.photolysis_rate, k);
    sum_photol_channels(diag.photolysis(k).rate_clear_clean, radout_clean.photolysis_rate_clear, k);
  } }
  sum_photol_channels_all(diag.photolysis_rate, radout.photolysis_rate);
  if ((diag.total_cloud_cover.p != nullptr)) {
    if ((control.i_cloud_representation == ip_cloud_off)) {
      { const int _e258 = n_profile;
      for (l = 1; l <= _e258; ++l) {
        diag.total_cloud_cover(list(l)) = 0.0;
      } }
    } else {
      if ((control.i_inhom == ip_mcica)) {
        { const int _e259 = n_profile;
        for (l = 1; l <= _e259; ++l) {
          diag.total_cloud_cover(list(l)) = (static_cast<double>(cld.n_subcol_cld(l)) / static_cast<double>(dimen.nd_subcol_gen));
        } }
      } else {
        { const int _e260 = n_profile;
        for (l = 1; l <= _e260; ++l) {
          diag.total_cloud_cover(list(l)) = static_cast<double>(radout.tot_cloud_cover(l));
        } }
      }
    }
  }
  if ((diag.n_subcol_cloud.p != nullptr)) {
    if (((control.i_cloud_representation != ip_cloud_off) && (control.i_inhom == ip_mcica))) {
      { const int _e261 = n_profile;
      for (l = 1; l <= _e261; ++l) {
        diag.n_subcol_cloud(list(l)) = cld.n_subcol_cld(l);
      } }
    } else {
      { const int _e262 = n_profile;
      for (l = 1; l <= _e262; ++l) {
        diag.n_subcol_cloud(list(l)) = 0;
      } }
    }
  }
  if ((diag.total_cloud_fraction.p != nullptr)) {
    set_layer_scalar(diag.total_cloud_fraction, 0.0);
    if ((control.i_cloud_representation != ip_cloud_off)) {
      set_cloud_prop(diag.total_cloud_fraction, cld.w_cloud, Fa<double, 2>(), Fa<double, 2>());
    }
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
    { const int _e263 = cld.n_condensed;
    for (k = 1; k <= _e263; ++k) {
      { const auto _c264 = cld.type_condensed(k);
      if (_c264 == ip_clcmp_st_water) {
        set_cloud_prop(diag.liq_dim, cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), Fa<double, 2>(), Fa<double, 2>());
        set_cloud_prop(diag.liq_incloud_mmr, cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), Fa<double, 2>(), Fa<double, 2>());
        set_cloud_prop(diag.liq_mmr, cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), cld.w_cloud, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))));
        set_cloud_prop(diag.liq_frac, cld.w_cloud, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))), Fa<double, 2>());
        set_cloud_prop(diag.liq_part_frac, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))), Fa<double, 2>(), Fa<double, 2>());
        set_cloud_path(diag.liq_path, atm.mass, cld.w_cloud, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))), cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)));
        if ((control.i_inhom == ip_mcica)) set_cloud_subcol(diag.liq_subcol_scaling, cld.c_sub.sec<3>(RG(cld.c_sub.lbound(1), cld.c_sub.ubound(1), 1), RG(cld.c_sub.lbound(2), cld.c_sub.ubound(2), 1), RG(cld.c_sub.lbound(3), cld.c_sub.ubound(3), 1), IX(cld.i_cloud_type(k))));
      }
      else if (_c264 == ip_clcmp_st_ice) {
        set_cloud_prop(diag.ice_dim, cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), Fa<double, 2>(), Fa<double, 2>());
        set_cloud_prop(diag.ice_incloud_mmr, cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), Fa<double, 2>(), Fa<double, 2>());
        set_cloud_prop(diag.ice_mmr, cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), cld.w_cloud, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))));
        set_cloud_prop(diag.ice_frac, cld.w_cloud, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))), Fa<double, 2>());
        set_cloud_prop(diag.ice_part_frac, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))), Fa<double, 2>(), Fa<double, 2>());
        set_cloud_path(diag.ice_path, atm.mass, cld.w_cloud, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))), cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)));
        if ((control.i_inhom == ip_mcica)) set_cloud_subcol(diag.ice_subcol_scaling, cld.c_sub.sec<3>(RG(cld.c_sub.lbound(1), cld.c_sub.ubound(1), 1), RG(cld.c_sub.lbound(2), cld.c_sub.ubound(2), 1), RG(cld.c_sub.lbound(3), cld.c_sub.ubound(3), 1), IX(cld.i_cloud_type(k))));
        if ((diag.ice_re.p != nullptr)) {
          set_cloud_prop(diag.ice_re, cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), Fa<double, 2>(), Fa<double, 2>());
          { const auto _c265 = cld.i_condensed_param(ip_clcmp_st_ice);
          if (_c265 == ip_ice_adt || _c265 == ip_ice_agg_de || _c265 == ip_ice_agg_de_sun || _c265 == ip_ice_baran) {
            if (l_last) {
              // (the effective dimension represents the diameter)
              for (int _l = 1; _l <= fsize(list); ++_l)
                for (int _ii = diag.ice_re.lbound(1); _ii <= diag.ice_re.ubound(1); ++_ii)
                  diag.ice_re(_ii, list(_l)) = (0.5 * diag.ice_re(_ii, list(_l)));
            } else {
              for (int _l = 1; _l <= fsize(list); ++_l)
                for (int _ii = diag.ice_re.lbound(2); _ii <= diag.ice_re.ubound(2); ++_ii)
                  diag.ice_re(list(_l), _ii) = (0.5 * diag.ice_re(list(_l), _ii));
            }
          }
          }
        }
      }
      else if (_c264 == ip_clcmp_cnv_water) {
        set_cloud_prop(diag.liq_conv_dim, cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), Fa<double, 2>(), Fa<double, 2>());
        set_cloud_prop(diag.liq_inconv_mmr, cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), Fa<double, 2>(), Fa<double, 2>());
        set_cloud_prop(diag.liq_conv_mmr, cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), cld.w_cloud, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))));
        set_cloud_prop(diag.liq_conv_frac, cld.w_cloud, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))), Fa<double, 2>());
        set_cloud_prop(diag.liq_conv_part_frac, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))), Fa<double, 2>(), Fa<double, 2>());
        set_cloud_path(diag.liq_conv_path, atm.mass, cld.w_cloud, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))), cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)));
      }
      else if (_c264 == ip_clcmp_cnv_ice) {
        set_cloud_prop(diag.ice_conv_dim, cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), Fa<double, 2>(), Fa<double, 2>());
        set_cloud_prop(diag.ice_inconv_mmr, cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), Fa<double, 2>(), Fa<double, 2>());
        set_cloud_prop(diag.ice_conv_mmr, cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)), cld.w_cloud, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))));
        set_cloud_prop(diag.ice_conv_frac, cld.w_cloud, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))), Fa<double, 2>());
        set_cloud_prop(diag.ice_conv_part_frac, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))), Fa<double, 2>(), Fa<double, 2>());
        set_cloud_path(diag.ice_conv_path, atm.mass, cld.w_cloud, cld.frac_cloud.sec<2>(RG(cld.frac_cloud.lbound(1), cld.frac_cloud.ubound(1), 1), RG(cld.frac_cloud.lbound(2), cld.frac_cloud.ubound(2), 1), IX(cld.i_cloud_type(k))), cld.condensed_mix_ratio.sec<2>(RG(cld.condensed_mix_ratio.lbound(1), cld.condensed_mix_ratio.ubound(1), 1), RG(cld.condensed_mix_ratio.lbound(2), cld.condensed_mix_ratio.ubound(2), 1), IX(k)));
        if ((diag.ice_conv_re.p != nullptr)) {
          set_cloud_prop(diag.ice_conv_re, cld.condensed_dim_char.sec<2>(RG(cld.condensed_dim_char.lbound(1), cld.condensed_dim_char.ubound(1), 1), RG(cld.condensed_dim_char.lbound(2), cld.condensed_dim_char.ubound(2), 1), IX(k)), Fa<double, 2>(), Fa<double, 2>());
          { const auto _c266 = cld.i_condensed_param(ip_clcmp_cnv_ice);
          if (_c266 == ip_ice_adt || _c266 == ip_ice_agg_de || _c266 == ip_ice_agg_de_sun || _c266 == ip_ice_baran) {
            if (l_last) {
              // (the effective dimension represents the diameter)
              for (int _l = 1; _l <= fsize(list); ++_l)
                for (int _ii = diag.ice_conv_re.lbound(1); _ii <= diag.ice_conv_re.ubound(1); ++_ii)
                  diag.ice_conv_re(_ii, list(_l)) = (0.5 * diag.ice_conv_re(_ii, list(_l)));
            } else {
              for (int _l = 1; _l <= fsize(list); ++_l)
                for (int _ii = diag.ice_conv_re.lbound(2); _ii <= diag.ice_conv_re.ubound(2); ++_ii)
                  diag.ice_conv_re(list(_l), _ii) = (0.5 * diag.ice_conv_re(list(_l), _ii));
            }
          }
          }
        }
      }
      }
    } }
  }
  if (((diag.cloud_top_liq_dim.p != nullptr) && (diag.cloud_top_liq_weight.p != nullptr))) {
    cloud_level_diag(control, dimen, atm, cld, true, list, diag.cloud_top_liq_dim, diag.cloud_top_liq_weight);
  }
  if (((diag.cloud_top_warm_liq_dim.p != nullptr) && (diag.cloud_top_warm_liq_weight.p != nullptr))) {
    cloud_level_diag(control, dimen, atm, cld, false, list, diag.cloud_top_warm_liq_dim, diag.cloud_top_warm_liq_weight);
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
